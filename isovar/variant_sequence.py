# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""
VariantSequence represents an assembled cDNA sequence containing a mutation.

Note on coverage trimming: trim_by_coverage() assumes that read coverage
drops off monotonically away from the variant locus. This is generally true
for short Illumina reads centered on a variant, but can be violated by
reads spanning splice junctions or by uneven fragment sizes, which may
create coverage "valleys". When the assumption fails, the trimmed interval
may include positions with sub-threshold coverage (if the valley is
interior) or the entire sequence may be discarded (if a variant base falls
below the threshold).
"""

from dataclasses import dataclass, field
from itertools import compress

import numpy as np


from .value_object import ValueObject
from .logging import get_logger
from .read_identity import alignment_constraints, observation_groups

logger = get_logger(__name__)
_EMPTY_PLACEMENT = object()


def _iter_merged_spans(flat_spans):
    """Yield disjoint sorted ``(lo, hi)`` spans from a flat ``[lo, hi, ...]`` list."""
    if len(flat_spans) == 2:
        yield flat_spans[0], flat_spans[1]
        return
    pairs = sorted(
        (flat_spans[i], flat_spans[i + 1]) for i in range(0, len(flat_spans), 2)
    )
    cur_lo, cur_hi = pairs[0]
    for lo, hi in pairs[1:]:
        if lo <= cur_hi:
            if hi > cur_hi:
                cur_hi = hi
        else:
            yield cur_lo, cur_hi
            cur_lo, cur_hi = lo, hi
    yield cur_lo, cur_hi


def build_read_pool_layout_masks(pool):
    """Group read indices in ``pool`` by ``(len(read.prefix), read.reference_blocks)``."""
    by_layout = {}
    for idx, read in enumerate(pool):
        if read is None:
            continue
        key = (len(read.prefix), read.reference_blocks)
        by_layout[key] = by_layout.get(key, 0) | (1 << idx)
    return tuple((lmask, p_len, rb) for (p_len, rb), lmask in by_layout.items())


def build_read_pool_delta_masks(pool):
    """Index ``pool`` blocks by locus-relative delta for O(1) span queries (#1107).

    Every aligned block ``(q0, q1, g0, g1)`` on a read with prefix length
    ``p_len`` maps to invariant ``abs_delta = g0 - q0 + p_len`` and
    variant-relative span ``[q0 - p_len, q1 - p_len)``. When all spans sharing
    ``abs_delta`` intersect a common point (the standard single-exon case), the
    union over any subset bitmask is ``[min_lo, max_hi)``, resolved by stopping
    at the first matching bit in sorted endpoint tables.
    """
    by_delta = {}
    for idx, read in enumerate(pool):
        if read is None:
            continue
        bit = 1 << idx
        p_len = len(read.prefix)
        previous_end = None
        for q0, q1, g0, _ in read.reference_blocks:
            if previous_end is not None and previous_end < q0:
                ins_lo = previous_end - p_len
                ins_hi = q0 - p_len
                by_delta.setdefault(None, []).append((bit, ins_lo, ins_hi))
            block_start = q0 if (previous_end is None or previous_end <= q0) else previous_end
            if block_start < q1:
                abs_delta = g0 - q0 + p_len
                by_delta.setdefault(abs_delta, []).append(
                    (bit, block_start - p_len, q1 - p_len)
                )
            previous_end = q1

    entries = []
    for abs_delta, items in by_delta.items():
        union_mask = 0
        max_lo = items[0][1]
        min_hi = items[0][2]
        for bit, rl, rh in items:
            union_mask |= bit
            if rl > max_lo:
                max_lo = rl
            if rh < min_hi:
                min_hi = rh
        if max_lo <= min_hi:
            lo_masks = {}
            hi_masks = {}
            for bit, rl, rh in items:
                lo_masks[rl] = lo_masks.get(rl, 0) | bit
                hi_masks[rh] = hi_masks.get(rh, 0) | bit
            by_lo = tuple(sorted(lo_masks.items()))
            by_hi = tuple(sorted(hi_masks.items(), reverse=True))
            entries.append((abs_delta, union_mask, True, by_lo, by_hi))
        else:
            span_masks = {}
            for bit, rl, rh in items:
                key = (rl, rh)
                span_masks[key] = span_masks.get(key, 0) | bit
            grouped = tuple((bm, rl, rh) for (rl, rh), bm in span_masks.items())
            entries.append((abs_delta, union_mask, False, grouped, ()))
    return tuple(entries)


@dataclass(frozen=True, slots=True)
class ReadPoolIdentitySummary:
    """Bitmask summary of segment and fragment identities across a locus read pool (#1107).

    Enables O(1) bitwise ``(num_supporting_reads, num_supporting_fragments)``
    computation for any subset mask without unpacking dense ``ReadSupportMask``
    collections back into individual ``AlleleRead`` objects.
    """

    seg_weight_masks: tuple[tuple[int, int], ...]
    shared_seg_masks: tuple[int, ...]
    shared_seg_union: int
    frag_weight_masks: tuple[tuple[int, int], ...]
    shared_frag_masks: tuple[int, ...]
    shared_frag_union: int
    has_legacy: bool

    def counts_for_mask(self, mask: int) -> tuple[int, int]:
        """Return exact ``(num_reads, num_fragments)`` for bitmask ``mask``."""
        if not mask:
            return 0, 0
        num_reads = 0
        for weight, wmask in self.seg_weight_masks:
            count = (mask & wmask).bit_count()
            if count:
                num_reads += weight * count
        if mask & self.shared_seg_union:
            for sm in self.shared_seg_masks:
                c = (mask & sm).bit_count()
                if c > 1:
                    num_reads -= c - 1

        num_frags = 0
        for weight, wmask in self.frag_weight_masks:
            count = (mask & wmask).bit_count()
            if count:
                num_frags += weight * count
        if mask & self.shared_frag_union:
            for fm in self.shared_frag_masks:
                c = (mask & fm).bit_count()
                if c > 1:
                    num_frags -= c - 1
        return num_reads, num_frags


def build_read_pool_identity_summary(pool) -> ReadPoolIdentitySummary:
    """Precompute segment/fragment bitmask identity tables once per locus pool (#1107)."""
    seg_to_mask: dict[object, int] = {}
    frag_to_mask: dict[object, int] = {}
    seg_weight_to_mask: dict[int, int] = {}
    frag_weight_to_mask: dict[int, int] = {}
    has_legacy = False
    for idx, read in enumerate(pool):
        if read is None:
            continue
        try:
            alignments = read.source_alignments
        except AttributeError:
            alignments = ()
        if not alignments:
            has_legacy = True
            break
        bit = 1 << idx
        seg_keys = {key for key, _ in alignments}
        frag_keys = {key[:2] for key in seg_keys}
        sw = len(seg_keys)
        seg_weight_to_mask[sw] = seg_weight_to_mask.get(sw, 0) | bit
        fw = len(frag_keys)
        frag_weight_to_mask[fw] = frag_weight_to_mask.get(fw, 0) | bit
        for sk in seg_keys:
            seg_to_mask[sk] = seg_to_mask.get(sk, 0) | bit
        for fk in frag_keys:
            frag_to_mask[fk] = frag_to_mask.get(fk, 0) | bit

    if has_legacy:
        return ReadPoolIdentitySummary((), (), 0, (), (), 0, True)

    shared_seg_masks = tuple(m for m in seg_to_mask.values() if m.bit_count() > 1)
    shared_seg_union = 0
    for m in shared_seg_masks:
        shared_seg_union |= m
    shared_frag_masks = tuple(m for m in frag_to_mask.values() if m.bit_count() > 1)
    shared_frag_union = 0
    for m in shared_frag_masks:
        shared_frag_union |= m
    return ReadPoolIdentitySummary(
        seg_weight_masks=tuple(sorted(seg_weight_to_mask.items())),
        shared_seg_masks=shared_seg_masks,
        shared_seg_union=shared_seg_union,
        frag_weight_masks=tuple(sorted(frag_weight_to_mask.items())),
        shared_frag_masks=shared_frag_masks,
        shared_frag_union=shared_frag_union,
        has_legacy=False,
    )


@dataclass(frozen=True, slots=True)
class ReadSupportMask:
    """Exact support using one bit per read in a shared, locus-local pool.

    Parameters
    ----------
    pool : tuple
        Reads in the order used to assign bits for this allele.
    mask : int
        Membership bits for this sequence, with bit zero selecting pool[0].
    layout_masks : tuple of (int, int, tuple), optional
        Precomputed ``(bitmask, len(read.prefix), read.reference_blocks)``
        entries for ``pool`` so ``aligned_positions`` avoids unpacking dense
        bitmasks per sequence (#1100).
    identity_summary : ReadPoolIdentitySummary or None, optional
        Precomputed segment/fragment bitmask tables for O(1) support counts (#1107).
    """

    pool: tuple
    mask: int
    layout_masks: tuple = field(default=(), repr=False, compare=False)
    identity_summary: ReadPoolIdentitySummary | None = field(
        default=None, repr=False, compare=False
    )
    delta_masks: tuple = field(default=(), repr=False, compare=False)

    def __len__(self):
        return self.mask.bit_count()

    def __iter__(self):
        packed = self.mask.to_bytes((self.mask.bit_length() + 7) // 8, "little")
        flags = np.unpackbits(np.frombuffer(packed, dtype=np.uint8), bitorder="little")
        return compress(self.pool, flags.tobytes())


class VariantSequence(ValueObject):
    """
    Representation of a cDNA sequence containing a mutation
    """

    __slots__ = [
        # nucleotides before a variant
        "prefix",
        # nucleotide sequence of a variant
        "alt",
        # nucleotides after a variant
        "suffix",
        # since we often want to look at prefix+alt+suffix, let's cache it
        "sequence",
        # reads which were used to determine this sequences
        "_read_support",
        # intersection of classified transcript paths supporting this sequence
        "compatible_transcript_ids",
        # private slots are derived from reads, not part of value identity
        "_coverage_cache",
        "_consensus_cache",
        "_aligned_spans_cache",
        "_aligned_positions_cache",
        "_aligned_position_counts_cache",
        "_prefix_mapping_cache",
        "_source_alignments_cache",
        "_hash_cache",
    ]

    def __init__(self, prefix, alt, suffix, reads):
        self.prefix = prefix
        self.alt = alt
        self.suffix = suffix
        self.sequence = prefix + alt + suffix
        self.reads = reads
        self._source_alignments_cache = alignment_constraints(self.reads)
        compatible_ids = None
        for read in self._read_support:
            ids = getattr(read, "compatible_transcript_ids", None)
            if ids is not None:
                if compatible_ids is None:
                    compatible_ids = ids
                elif ids is not compatible_ids:
                    compatible_ids = compatible_ids.intersection(ids)
        self.compatible_transcript_ids = compatible_ids
        self._coverage_cache = None
        self._consensus_cache = None
        self._aligned_spans_cache = None
        self._aligned_positions_cache = None
        self._aligned_position_counts_cache = None
        self._prefix_mapping_cache = None
        self._hash_cache = None

    @classmethod
    def _from_validated(
            cls,
            prefix,
            alt,
            suffix,
            reads,
            compatible_transcript_ids,
            source_alignments=None,
            coverage_cache=None):
        """Construct a VariantSequence when reads were already alignment-validated."""
        instance = cls.__new__(cls)
        instance.prefix = prefix
        instance.alt = alt
        instance.suffix = suffix
        instance.sequence = prefix + alt + suffix
        if isinstance(reads, ReadSupportMask):
            instance._read_support = reads
        else:
            instance.reads = reads
        instance.compatible_transcript_ids = compatible_transcript_ids
        instance._source_alignments_cache = source_alignments
        instance._coverage_cache = coverage_cache
        instance._consensus_cache = None
        instance._aligned_spans_cache = None
        instance._aligned_positions_cache = None
        instance._aligned_position_counts_cache = None
        instance._prefix_mapping_cache = None
        instance._hash_cache = None
        return instance

    @property
    def read_support(self):
        """Iterate or count supporting reads without expanding a dense mask."""
        return self._read_support

    @property
    def reads(self):
        """Return the original immutable read set, expanding dense masks on demand."""
        return frozenset(self._read_support)

    @reads.setter
    def reads(self, reads):
        self._read_support = frozenset(reads)

    @property
    def _source_alignments(self):
        cached = getattr(self, "_source_alignments_cache", None)
        if cached is None:
            cached = alignment_constraints(self.reads)
            self._source_alignments_cache = cached
        return cached

    @_source_alignments.setter
    def _source_alignments(self, value):
        self._source_alignments_cache = value

    def __hash__(self):
        cached = getattr(self, "_hash_cache", None)
        if cached is None:
            cached = hash((
                self.prefix,
                self.alt,
                self.suffix,
                self.sequence,
                self.reads,
                self.compatible_transcript_ids,
            ))
            self._hash_cache = cached
        return cached

    def __getstate__(self):
        # Never pickle process-local hash values across PYTHONHASHSEED boundaries.
        slots = (
            slot
            for cls in type(self).__mro__
            for slot in getattr(cls, "__slots__", ())
        )
        return {
            slot: getattr(self, slot)
            for slot in slots
            if slot not in ("_hash_cache", "_consensus_cache", "_aligned_spans_cache", "_prefix_mapping_cache")
            and hasattr(self, slot)
        }

    def __setstate__(self, state):
        if isinstance(state, tuple) and len(state) == 2 and isinstance(state[1], dict):
            state = state[1]
        for slot, value in state.items():
            if slot != "_hash_cache":
                setattr(self, slot, value)
        self._hash_cache = None

    def __eq__(self, other):
        if self is other:
            return True
        if self.__class__ is not other.__class__:
            return False
        return (
            self.prefix == other.prefix
            and self.alt == other.alt
            and self.suffix == other.suffix
            and self.compatible_transcript_ids == other.compatible_transcript_ids
            and self.reads == other.reads
        )

    def __len__(self):
        return len(self.sequence)

    def __str__(self):
        return (
            "VariantSequence("
            "prefix='%s', alt='%s', "
            "suffix='%s', sequence='%s', "
            "reads=<%d AlleleRead object%s>)") % (
                self.prefix,
                self.alt,
                self.suffix,
                self.sequence,
                len(self._read_support),
                "s" if len(self._read_support) == 0 or len(self._read_support) > 1 else "")

    def __repr__(self):
        return str(self)

    @property
    def read_names(self):
        """
        Unique read names from which this VariantSequence was constructed.

        Returns set of str
        """
        return {r.name for r in self._read_support}

    def contains(self, other):
        """
        Is the other VariantSequence a subsequence of this one?

        The two sequences must agree on the alt nucleotides, the prefix of the
        longer must contain the prefix of the shorter, and the suffix of the
        longer must contain the suffix of the shorter.
        """
        return (self.alt == other.alt and
                self.prefix.endswith(other.prefix) and
                self.suffix.startswith(other.suffix))

    def left_overlaps(self, other, min_overlap_size=1):
        """
        Does this VariantSequence overlap another on the left side?
        """

        if self.alt != other.alt:
            # allele must match!
            return False

        if len(other.prefix) > len(self.prefix):
            # only consider strings that overlap like:
            #   self: ppppAssss
            #   other:   ppAsssssss
            # which excludes cases where the other sequence has a longer
            # prefix
            return False
        elif len(other.suffix) < len(self.suffix):
            # similarly, we throw away cases where the other sequence is shorter
            # after the alt nucleotides than this sequence
            return False

        # is the other sequence a prefix of this sequence?
        # Example:
        # p1 a1 s1 = XXXXXXXX Y ZZZZZZ
        # p2 a2 s2 =       XX Y ZZZZZZZZZ
        # ...
        # then we can combine them into a longer sequence
        sequence_overlaps = (
            self.prefix.endswith(other.prefix) and
            other.suffix.startswith(self.suffix)
        )
        prefix_overlap_size = min(len(self.prefix), len(other.prefix))
        suffix_overlap_size = min(len(other.suffix), len(self.suffix))
        overlap_size = (
            prefix_overlap_size + suffix_overlap_size + len(self.alt))

        return sequence_overlaps and overlap_size >= min_overlap_size

    def add_reads(self, reads):
        """
        Create another VariantSequence with more supporting reads.
        """
        if len(reads) == 0:
            return self
        new_reads = self.reads.union(reads)
        if len(new_reads) > len(self._read_support):
            return VariantSequence(
                prefix=self.prefix,
                alt=self.alt,
                suffix=self.suffix,
                reads=new_reads)
        else:
            return self

    def transcript_compatible_with(self, other):
        """Whether two candidates share at least one possible transcript."""
        left = self.compatible_transcript_ids
        right = other.compatible_transcript_ids
        return left is None or right is None or bool(left.intersection(right))

    def _alignments_compatible_with(self, other_sequence):
        """Whether two VariantSequences share no conflicting segment placements."""
        left_sa = self._source_alignments
        right_sa = other_sequence._source_alignments
        if not left_sa or not right_sa:
            return True
        if len(left_sa) < len(right_sa):
            left_sa, right_sa = right_sa, left_sa
        return all(left_sa.get(k, p) == p for k, p in right_sa.items())

    def merge_overlap_size(self, other_sequence, min_overlap_size=1):
        """Return exact overlap length if ``combine`` would succeed, else ``None``.

        Performs the exact same compatibility and overlap checks as :meth:`combine`
        without allocating a merged ``VariantSequence``.
        """
        if other_sequence.alt != self.alt:
            return None
        if not self.transcript_compatible_with(other_sequence):
            return None
        if not self._alignments_compatible_with(other_sequence):
            return None
        if self.contains(other_sequence):
            return len(other_sequence) if len(other_sequence) >= min_overlap_size else None
        if other_sequence.contains(self):
            return len(self) if len(self) >= min_overlap_size else None
        if self.left_overlaps(other_sequence, min_overlap_size=min_overlap_size):
            return len(other_sequence.prefix) + len(self.alt) + len(self.suffix)
        if other_sequence.left_overlaps(self, min_overlap_size=min_overlap_size):
            return len(self.prefix) + len(self.alt) + len(other_sequence.suffix)
        return None

    def combine(self, other_sequence, min_overlap_size=1):
        """
        If this sequence is the prefix of another sequence, combine
        them into a single VariantSequence object. If the other sequence
        is contained in this one, then add its reads to this VariantSequence.
        Also tries to flip the order (e.g. this sequence is a suffix or
        this sequence is a subsequence). If sequences can't be combined
        then returns None.
        """
        if other_sequence.alt != self.alt:
            logger.warning(
                "Cannot combine %s and %s with mismatching alt sequences",
                self,
                other_sequence)
            return None
        elif not self.transcript_compatible_with(other_sequence):
            return None
        elif not self._alignments_compatible_with(other_sequence):
            return None
        elif self.contains(other_sequence):
            if len(other_sequence) >= min_overlap_size:
                return self.add_reads(other_sequence.reads)
            else:
                return None
        elif other_sequence.contains(self):
            if len(self) >= min_overlap_size:
                return other_sequence.add_reads(self.reads)
            else:
                return None
        elif self.left_overlaps(other_sequence, min_overlap_size=min_overlap_size):
            # If sequences are like AABC and ABCC
            return VariantSequence(
                prefix=self.prefix,
                alt=self.alt,
                suffix=other_sequence.suffix,
                reads=self.reads.union(other_sequence.reads))
        elif other_sequence.left_overlaps(self, min_overlap_size=min_overlap_size):
            return VariantSequence(
                prefix=other_sequence.prefix,
                alt=self.alt,
                suffix=self.suffix,
                reads=self.reads.union(other_sequence.reads))
        else:
            # sequences don't overlap
            return None

    def variant_indices(self):
        """
        When we combine prefix + alt + suffix into a single string,
        what are is base-0 index interval which gets us back the alt
        sequence? First returned index is inclusive, the second is exclusive.
        """
        variant_start_index = len(self.prefix)
        variant_len = len(self.alt)
        variant_end_index = variant_start_index + variant_len
        return variant_start_index, variant_end_index

    def coverage(self):
        """
        Returns NumPy array indicating number of reads covering each
        nucleotides of this sequence. Result is cached since
        VariantSequence is immutable after construction.
        """
        if self._coverage_cache is not None:
            return self._coverage_cache
        variant_start_index, variant_end_index = self.variant_indices()
        n_nucleotides = len(self)
        # A merged mate pair counts once. An alternative placement or a
        # retained single-mate view of an already counted segment does not.
        boundaries = [0] * (n_nucleotides + 1)
        # All intervals cover the focal allele, so each union is contiguous.
        for group in observation_groups(self.reads):
            start = max(0, variant_start_index - max(len(read.prefix) for read in group))
            end = min(n_nucleotides, variant_end_index + max(len(read.suffix) for read in group))
            boundaries[start] += 1
            boundaries[end] -= 1
        coverage_array = np.cumsum(boundaries, dtype="int32")[:-1]
        self._coverage_cache = coverage_array
        return coverage_array

    def _collect_spans_by_delta(self):
        """Deduplicate supporting read layouts into ``dict[int | None, list[int]]`` spans."""
        seq_len = len(self)
        prefix_len = len(self.prefix)
        support = self._read_support
        if isinstance(support, ReadSupportMask) and support.delta_masks:
            mask = support.mask
            spans_by_delta = {}
            for abs_delta, union_mask, is_contiguous, part_a, part_b in support.delta_masks:
                if not (mask & union_mask):
                    continue
                delta = None if abs_delta is None else abs_delta - prefix_len
                if is_contiguous:
                    min_lo = 0
                    for rl, bm in part_a:
                        if mask & bm:
                            min_lo = rl
                            break
                    max_hi = 0
                    for rh, bm in part_b:
                        if mask & bm:
                            max_hi = rh
                            break
                    lo = prefix_len + min_lo
                    if lo < 0:
                        lo = 0
                    hi = prefix_len + max_hi
                    if hi > seq_len:
                        hi = seq_len
                    if lo < hi:
                        spans_by_delta[delta] = [lo, hi]
                else:
                    flat = None
                    for bm, rl, rh in part_a:
                        if not (mask & bm):
                            continue
                        lo = prefix_len + rl
                        if lo < 0:
                            lo = 0
                        hi = prefix_len + rh
                        if hi > seq_len:
                            hi = seq_len
                        if lo < hi:
                            if flat is None:
                                flat = [lo, hi]
                            elif len(flat) == 2 and lo <= flat[1] and hi >= flat[0]:
                                if lo < flat[0]:
                                    flat[0] = lo
                                if hi > flat[1]:
                                    flat[1] = hi
                            else:
                                flat.append(lo)
                                flat.append(hi)
                    if flat is not None:
                        spans_by_delta[delta] = flat
            return spans_by_delta
        if isinstance(support, ReadSupportMask) and support.layout_masks:
            mask = support.mask
            unique_layouts = [
                (p_len, rb)
                for lmask, p_len, rb in support.layout_masks
                if mask & lmask
            ]
        else:
            seen_ids = set()
            unique_layouts = set()
            for read in support:
                rb = read.reference_blocks
                p_len = len(read.prefix)
                id_key = (p_len, id(rb))
                if id_key not in seen_ids:
                    seen_ids.add(id_key)
                    unique_layouts.add((p_len, rb))

        if len(unique_layouts) == 1:
            read_prefix_len, ref_blocks = next(iter(unique_layouts))
            if not ref_blocks:
                return {}
            if len(ref_blocks) == 1:
                shift = prefix_len - read_prefix_len
                (q0, q1, g0, _), = ref_blocks
                blk_lo = q0 + shift
                if blk_lo < 0:
                    blk_lo = 0
                blk_hi = q1 + shift
                if blk_hi > seq_len:
                    blk_hi = seq_len
                if blk_lo < blk_hi:
                    return {g0 - q0 - shift: [blk_lo, blk_hi]}
                return {}

        spans_by_delta = {}
        for read_prefix_len, ref_blocks in unique_layouts:
            shift = prefix_len - read_prefix_len
            previous_end = None
            for q0, q1, g0, _ in ref_blocks:
                # Query bases between blocks are insertions, not unobserved.
                if previous_end is not None and previous_end < q0:
                    ins_lo = previous_end + shift
                    if ins_lo < 0:
                        ins_lo = 0
                    ins_hi = q0 + shift
                    if ins_hi > seq_len:
                        ins_hi = seq_len
                    if ins_lo < ins_hi:
                        existing = spans_by_delta.get(None)
                        if existing is None:
                            spans_by_delta[None] = [ins_lo, ins_hi]
                        elif len(existing) == 2 and ins_lo <= existing[1] and ins_hi >= existing[0]:
                            if ins_lo < existing[0]:
                                existing[0] = ins_lo
                            if ins_hi > existing[1]:
                                existing[1] = ins_hi
                        else:
                            existing.append(ins_lo)
                            existing.append(ins_hi)
                if q0 + shift >= seq_len:
                    break
                if q1 + shift <= 0:
                    previous_end = q1
                    continue
                block_start = q0 if (previous_end is None or previous_end <= q0) else previous_end
                blk_lo = block_start + shift
                if blk_lo < 0:
                    blk_lo = 0
                blk_hi = q1 + shift
                if blk_hi > seq_len:
                    blk_hi = seq_len
                if blk_lo < blk_hi:
                    delta = g0 - q0 - shift
                    existing = spans_by_delta.get(delta)
                    if existing is None:
                        spans_by_delta[delta] = [blk_lo, blk_hi]
                    elif len(existing) == 2 and blk_lo <= existing[1] and blk_hi >= existing[0]:
                        if blk_lo < existing[0]:
                            existing[0] = blk_lo
                        if blk_hi > existing[1]:
                            existing[1] = blk_hi
                    else:
                        existing.append(blk_lo)
                        existing.append(blk_hi)
                previous_end = q1
        return spans_by_delta

    def aligned_position_spans(self):
        """Return compact disjoint ``(spans, has_disputes)`` without expanding per-base tuples (#1107).

        Returns
        -------
        tuple[tuple[tuple[int, int, int | None], ...] | None, bool]
            When no supporting reads disagree on any offset, returns
            ``(sorted_disjoint_spans, False)`` where each span ``(lo, hi, delta)``
            maps offset ``o in [lo, hi)`` to ``o + delta`` (or ``None`` for an
            insertion span) and gaps between spans are unobserved. When two
            distinct deltas overlap at any offset, returns ``(None, True)``.
        """
        cached = getattr(self, "_aligned_spans_cache", None)
        if cached is not None:
            return cached
        spans_by_delta = self._collect_spans_by_delta()
        n_deltas = len(spans_by_delta)
        if n_deltas == 0:
            result = ((), False)
        elif n_deltas == 1:
            (delta, flat_spans), = spans_by_delta.items()
            result = (
                tuple((lo, hi, delta) for lo, hi in _iter_merged_spans(flat_spans)),
                False,
            )
        else:
            all_spans = [
                (lo, hi, delta)
                for delta, flat_spans in spans_by_delta.items()
                for lo, hi in _iter_merged_spans(flat_spans)
            ]
            all_spans.sort()
            has_disputes = False
            for idx in range(1, len(all_spans)):
                if all_spans[idx][0] < all_spans[idx - 1][1]:
                    has_disputes = True
                    break
            result = (None, True) if has_disputes else (tuple(all_spans), False)
        self._aligned_spans_cache = result
        return result

    def aligned_positions(self):
        """
        Genomic placements that reads observe at each offset of this sequence.

        Returns
        -------
        tuple of tuple
            One entry per sequence offset: the distinct zero-based genomic
            positions its reads align that base to, with None for a base
            inserted relative to the reference. An offset without an aligned
            read is empty and disagreeing reads leave more than one placement.
            Result is cached since VariantSequence is immutable after
            construction.
        """
        # getattr: sequences pickled before this slot existed lack it.
        if getattr(self, "_aligned_positions_cache", None) is None:
            seq_len = len(self)
            spans, has_disputes = self.aligned_position_spans()
            if not has_disputes:
                if not spans:
                    self._aligned_positions_cache = ((),) * seq_len
                    return self._aligned_positions_cache
                if len(spans) == 1:
                    lo, hi, delta = spans[0]
                    mid = (
                        ((None,),) * (hi - lo)
                        if delta is None
                        else tuple(zip(range(lo + delta, hi + delta)))
                    )
                    self._aligned_positions_cache = (
                        ((),) * lo + mid + ((),) * (seq_len - hi)
                    )
                    return self._aligned_positions_cache
                parts = []
                cursor = 0
                for lo, hi, delta in spans:
                    if lo > cursor:
                        parts.append(((),) * (lo - cursor))
                    if delta is None:
                        parts.append(((None,),) * (hi - lo))
                    else:
                        parts.append(tuple(zip(range(lo + delta, hi + delta))))
                    cursor = hi
                if cursor < seq_len:
                    parts.append(((),) * (seq_len - cursor))
                out = []
                for chunk in parts:
                    out.extend(chunk)
                self._aligned_positions_cache = tuple(out)
                return self._aligned_positions_cache

            spans_by_delta = self._collect_spans_by_delta()
            first = [_EMPTY_PLACEMENT] * seq_len
            multi = None
            for delta, flat_spans in spans_by_delta.items():
                if delta is None:
                    for lo, hi in _iter_merged_spans(flat_spans):
                        for offset in range(lo, hi):
                            cur = first[offset]
                            if cur is _EMPTY_PLACEMENT:
                                first[offset] = None
                            elif cur is not None:
                                if multi is None:
                                    multi = {offset: {cur, None}}
                                elif offset in multi:
                                    multi[offset].add(None)
                                else:
                                    multi[offset] = {cur, None}
                else:
                    for lo, hi in _iter_merged_spans(flat_spans):
                        for offset in range(lo, hi):
                            g = offset + delta
                            cur = first[offset]
                            if cur is _EMPTY_PLACEMENT:
                                first[offset] = g
                            elif cur != g:
                                if multi is None:
                                    multi = {offset: {cur, g}}
                                elif offset in multi:
                                    multi[offset].add(g)
                                else:
                                    multi[offset] = {cur, g}

            empty = _EMPTY_PLACEMENT
            if multi is None:
                if empty not in first:
                    self._aligned_positions_cache = tuple(zip(first))
                else:
                    self._aligned_positions_cache = tuple(
                        [() if v is empty else (v,) for v in first]
                    )
            else:
                self._aligned_positions_cache = tuple([
                    tuple(sorted(multi[offset], key=lambda g: (g is None, g)))
                    if offset in multi
                    else (() if first[offset] is empty else (first[offset],))
                    for offset in range(seq_len)
                ])
        return self._aligned_positions_cache

    def aligned_position_counts(self):
        """Fragment-weighted genomic placement counts at disputed sequence offsets.

        Returns
        -------
        dict[int, dict[int | None, int]]
            Mapping from sequence offset (only offsets where
            ``len(self.aligned_positions()[offset]) > 1``) to a dictionary
            mapping each observed zero-based genomic coordinate (or ``None``
            for an aligned CIGAR insertion) to the number of distinct
            supporting fragments (via ``read_fragment_key``) observing that
            placement. Computed lazily and cached.
        """
        cached = getattr(self, "_aligned_position_counts_cache", None)
        if cached is not None:
            return cached

        placements = self.aligned_positions()
        disputed_offsets = {
            offset
            for offset, observed in enumerate(placements)
            if len(observed) > 1
        }
        if not disputed_offsets:
            self._aligned_position_counts_cache = {}
            return self._aligned_position_counts_cache

        from .read_identity import read_fragment_key

        seq_len = len(self)
        prefix_len = len(self.prefix)
        layouts_to_frags = {}
        for read in self._read_support:
            ref_blocks = read.reference_blocks
            if not ref_blocks:
                continue
            key = (len(read.prefix), ref_blocks)
            frag_set = layouts_to_frags.get(key)
            if frag_set is None:
                layouts_to_frags[key] = {read_fragment_key(read)}
            else:
                frag_set.add(read_fragment_key(read))

        offset_coord_frags = {offset: {} for offset in disputed_offsets}
        min_disputed = min(disputed_offsets)
        max_disputed = max(disputed_offsets)

        for (read_prefix_len, ref_blocks), frag_keys in layouts_to_frags.items():
            shift = prefix_len - read_prefix_len
            previous_end = None
            for q0, q1, g0, _ in ref_blocks:
                if previous_end is not None and previous_end < q0:
                    ins_lo = max(0, min_disputed, previous_end + shift)
                    ins_hi = min(seq_len, max_disputed + 1, q0 + shift)
                    if ins_lo < ins_hi:
                        for offset in range(ins_lo, ins_hi):
                            coord_map = offset_coord_frags.get(offset)
                            if coord_map is not None:
                                seen = coord_map.get(None)
                                if seen is None:
                                    coord_map[None] = set(frag_keys)
                                else:
                                    seen.update(frag_keys)
                block_start = q0 if (previous_end is None or previous_end <= q0) else previous_end
                blk_lo = max(0, min_disputed, block_start + shift)
                blk_hi = min(seq_len, max_disputed + 1, q1 + shift)
                if blk_lo < blk_hi:
                    delta = g0 - q0 - shift
                    for offset in range(blk_lo, blk_hi):
                        coord_map = offset_coord_frags.get(offset)
                        if coord_map is not None:
                            g = offset + delta
                            seen = coord_map.get(g)
                            if seen is None:
                                coord_map[g] = set(frag_keys)
                            else:
                                seen.update(frag_keys)
                previous_end = q1

        counts = {
            offset: {coord: len(frags) for coord, frags in coord_map.items()}
            for offset, coord_map in offset_coord_frags.items()
        }
        self._aligned_position_counts_cache = counts
        return counts

    def filter_to_consensus_alignment(
            self,
            *,
            reverse,
            min_coverage=1,
            min_consensus_numerator=17,
            min_consensus_denominator=20):
        """Exclude rare alignment-shifted outlier reads from disputed upstream offsets.

        When a ``VariantSequence`` carries a strong upstream alignment consensus
        (default ``>= 85%`` of distinct covering fragments, requiring at least
        6 vs 1) alongside a small minority of reads whose ``reference_blocks``
        disagree at one or more upstream offsets (e.g. repeat/homopolymer CIGAR
        jitter on a deep locus, #842), return a new ``VariantSequence``
        retaining only reads consistent with the consensus coordinates.

        Returns ``self`` unchanged when no upstream offset is disputed, and
        ``None`` when any disputed upstream offset lacks a strict consensus or
        when excluding discordant reads would drop coverage below
        ``min_coverage``.
        """
        # A locus can have many transcript contexts on the same strand. The
        # alignment vote is independent of their coding frames. Reuse only
        # this sequence's last filtered subset, never reads from another path.
        policy = (reverse, min_coverage, min_consensus_numerator, min_consensus_denominator)
        cached = getattr(self, "_consensus_cache", None)
        if cached is not None and cached[0] == policy:
            return cached[1]
        seq_len = len(self)
        if reverse:
            upstream_start = seq_len - len(self.suffix)
            upstream_end = seq_len
        else:
            upstream_start = 0
            upstream_end = len(self.prefix)

        if upstream_start >= upstream_end:
            self._consensus_cache = (policy, self)
            return self
        if type(self).aligned_positions is VariantSequence.aligned_positions:
            _, has_disputes = self.aligned_position_spans()
            if not has_disputes:
                self._consensus_cache = (policy, self)
                return self
        placements = self.aligned_positions()

        disputed = [
            offset
            for offset in range(upstream_start, upstream_end)
            if len(placements[offset]) > 1
        ]
        if not disputed:
            self._consensus_cache = (policy, self)
            return self

        position_counts = self.aligned_position_counts()
        consensus = {}
        for offset in disputed:
            counts = position_counts.get(offset)
            if not counts:
                self._consensus_cache = (policy, None)
                return None
            total = sum(counts.values())
            best_g = None
            best_count = 0
            second_count = 0
            for coord, count in counts.items():
                if count > best_count:
                    second_count = best_count
                    best_count = count
                    best_g = coord
                elif count > second_count:
                    second_count = count
            if (
                best_count == second_count
                or best_count * min_consensus_denominator < total * min_consensus_numerator
            ):
                self._consensus_cache = (policy, None)
                return None
            consensus[offset] = best_g

        prefix_len = len(self.prefix)
        min_disputed = disputed[0]
        max_disputed = disputed[-1]

        def _layout_consistent(read_prefix_len, ref_blocks):
            if not ref_blocks:
                return True
            shift = prefix_len - read_prefix_len
            previous_end = None
            for q0, q1, g0, _ in ref_blocks:
                if previous_end is not None and previous_end < q0:
                    ins_lo = max(min_disputed, previous_end + shift)
                    ins_hi = min(max_disputed + 1, q0 + shift)
                    if ins_lo < ins_hi:
                        for offset in range(ins_lo, ins_hi):
                            expected = consensus.get(offset, _EMPTY_PLACEMENT)
                            if expected is not _EMPTY_PLACEMENT and expected is not None:
                                return False
                block_start = q0 if (previous_end is None or previous_end <= q0) else previous_end
                blk_lo = max(min_disputed, block_start + shift)
                blk_hi = min(max_disputed + 1, q1 + shift)
                if blk_lo < blk_hi:
                    delta = g0 - q0 - shift
                    for offset in range(blk_lo, blk_hi):
                        expected = consensus.get(offset, _EMPTY_PLACEMENT)
                        if expected is not _EMPTY_PLACEMENT and expected != offset + delta:
                            return False
                previous_end = q1
            return True

        layout_ok = {}
        kept_reads = []
        for read in self._read_support:
            key = (len(read.prefix), read.reference_blocks)
            ok = layout_ok.get(key)
            if ok is None:
                ok = _layout_consistent(*key)
                layout_ok[key] = ok
            if ok:
                kept_reads.append(read)

        if not kept_reads:
            self._consensus_cache = (policy, None)
            return None
        if len(kept_reads) == len(self._read_support):
            self._consensus_cache = (policy, self)
            return self
        filtered = VariantSequence._from_validated(
            prefix=self.prefix,
            alt=self.alt,
            suffix=self.suffix,
            reads=frozenset(kept_reads),
            compatible_transcript_ids=self.compatible_transcript_ids,
        )
        if min_coverage > 0 and filtered.min_coverage() < min_coverage:
            filtered = None
        self._consensus_cache = (policy, filtered)
        return filtered

    def min_coverage(self):
        """
        Minimum number of reads covering any base in the cDNA sequence

        Returns int
        """
        return np.min(self.coverage())

    def mean_coverage(self):
        """
        Average number of reads covering each base in the cDNA sequence.

        Returns float
        """
        return np.mean(self.coverage())

    def trim_by_coverage(self, min_reads):
        """
        Given the min number of reads overlapping each nucleotide of
        a variant sequence, trim this sequence by getting rid of positions
        which are overlapped by fewer reads than specified.
        """
        read_count_array = self.coverage()
        logger.debug("Coverage: %s (len=%d)", read_count_array, len(read_count_array))
        sufficient_coverage_mask = read_count_array >= min_reads
        sufficient_coverage_indices = np.argwhere(sufficient_coverage_mask)
        if len(sufficient_coverage_indices) == 0:
            logger.debug("No bases in %s have coverage >= %d", self, min_reads)
            return VariantSequence(prefix="", alt="", suffix="", reads=self.reads)
        variant_start_index, variant_end_index = self.variant_indices()
        # assuming that coverage drops off monotonically away from
        # variant nucleotides
        first_covered_index = int(np.min(sufficient_coverage_indices))
        last_covered_index = int(np.max(sufficient_coverage_indices))
        # adding 1 to last_covered_index since it's an inclusive index
        # whereas variant_end_index is the end of a half-open interval
        if (first_covered_index > variant_start_index or
                last_covered_index + 1 < variant_end_index):
            # Example:
            #   Nucleotide sequence:
            #       ACCCTTTT|AA|GGCGCGCC
            #   Coverage:
            #       12222333|44|33333211
            # Then the mask for bases covered >= 4x would be:
            #       ________|**|________
            # with indices:
            #       first_covered_index = 9
            #       last_covered_index = 10
            #       variant_start_index = 9
            #       variant_end_index = 11
            logger.debug("Some variant bases in %s don't have coverage >= %d", self, min_reads)
            return VariantSequence(prefix="", alt="", suffix="", reads=self.reads)
        trimmed = VariantSequence._from_validated(
            prefix=self.prefix[first_covered_index:],
            alt=self.alt,
            suffix=self.suffix[:last_covered_index - variant_end_index + 1],
            reads=self.reads,
            compatible_transcript_ids=self.compatible_transcript_ids,
            source_alignments=self._source_alignments_cache,
            coverage_cache=read_count_array[first_covered_index:last_covered_index + 1].copy(),
        )
        return trimmed


# Private slots are internal caches, not part of value identity.
# Transcript compatibility is part of candidate identity even though it is
# derived from reads: identical cDNA on different splice paths must stay
# distinct through assembly.
VariantSequence._fields = tuple(
    "reads" if field == "_read_support" else field
    for field in VariantSequence._fields
    if field == "_read_support" or not field.startswith("_")
)
