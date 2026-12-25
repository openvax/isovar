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
Reads overlapping a locus of interest split into prefix,
allele (ref, alt, or otherwise), and suffix portions
"""

import array

from .logging import get_logger

from .string_helpers import convert_from_bytes_if_necessary, trim_N_nucleotides
from .value_object import ValueObject

logger = get_logger(__name__)


class AlleleRead(ValueObject):
    """
    Compact representation of a read at a locus. In addition to its sequence,
    it retains gapless genomic blocks and observed splice junctions so it can
    be classified against annotated transcript paths before assembly.

    When overlapping mates from the same fragment are merged upstream,
    `source_read_count` retains the number of raw reads represented by this
    fragment-level allele observation.

    ``source_alignments`` preserves the immutable segment/placement identities
    from SAM. It defaults to empty for existing manually constructed reads;
    public ``name`` remains the original QNAME string. Counts across collected
    observations must deduplicate segment IDs, not sum ``source_read_count``.
    Optional ``source_alignment_paths`` retains validated supplementary-path
    declarations separately; they allow cross-record phasing, not linear assembly.

    ``quality_scores`` is aligned to this view's sequence (None if unavailable;
    individual missing scores can also be None). Merged mates use the existing
    consensus qualities. ``source_allele_qualities`` instead preserves each
    original alignment's focal-allele footprint, before normalization, trimming
    and merging, for optional BaseQualityPolicy assessments. Neither quality
    field participates in observation identity or default table columns.
    """
    __slots__ = [
        "prefix",
        "allele",
        "suffix",
        "name",
        "_sequence",
        "source_read_count",
        "reference_blocks",
        "splice_junctions",
        "compatible_transcript_ids",
        "source_alignments",
        "source_alignment_paths",
        "source_read_views",
        "_quality_scores",
        "source_allele_qualities",
        "is_secondary",
        "_hash_cache",
    ]

    def __init__(
            self,
            prefix,
            allele,
            suffix,
            name,
            source_read_count=1,
            reference_blocks=(),
            splice_junctions=(),
            compatible_transcript_ids=None,
            source_alignments=(),
            source_alignment_paths=(),
            source_read_views=(),
            quality_scores=None,
            source_allele_qualities=(),
            is_secondary=None):
        self.prefix = prefix
        self.allele = allele
        self.suffix = suffix
        self.name = name
        self._sequence = None
        self.source_read_count = source_read_count
        self.source_alignments = tuple(source_alignments)
        self.source_alignment_paths = tuple(source_alignment_paths)
        self.source_read_views = tuple(source_read_views)
        self.quality_scores = quality_scores
        if self._quality_scores is not None and len(self._quality_scores) != len(self):
            raise ValueError("quality_scores must match the allele read sequence length")
        self.source_allele_qualities = tuple(source_allele_qualities)
        self.is_secondary = is_secondary
        self.reference_blocks = tuple(reference_blocks)
        self.splice_junctions = tuple(splice_junctions)
        self.compatible_transcript_ids = (
            None
            if compatible_transcript_ids is None
            else frozenset(compatible_transcript_ids))
        self._hash_cache = None

    @property
    def quality_scores(self):
        """Original quality tuple, unpacked only when a caller needs it."""
        return None if self._quality_scores is None else tuple(self._quality_scores)

    @quality_scores.setter
    def quality_scores(self, values):
        # A tuple retains a pointer per base for the lifetime of the entire
        # cohort. Store ordinary SAM scores in one byte each, without using
        # a sentinel for missing or nonstandard scores.
        if values is None or isinstance(values, bytes):
            self._quality_scores = values
            return
        if isinstance(values, bytearray):
            self._quality_scores = bytes(values)
            return
        if isinstance(values, array.array) and values.typecode == "B":
            self._quality_scores = values.tobytes()
            return
        scores = tuple(values)
        try:
            self._quality_scores = bytes(scores)
        except (ValueError, TypeError, OverflowError):
            self._quality_scores = scores

    @quality_scores.deleter
    def quality_scores(self):
        del self._quality_scores

    @property
    def sequence(self):
        """Assemble the full query on demand instead of storing the flanks twice."""
        if self._sequence is None:
            return self.prefix + self.allele + self.suffix
        return self._sequence

    @sequence.setter
    def sequence(self, value):
        # Preserve explicit overrides and the public field in older pickles.
        self._sequence = value
        self._hash_cache = None

    def __len__(self):
        if self._sequence is not None:
            return len(self._sequence)
        return len(self.prefix) + len(self.allele) + len(self.suffix)

    def __hash__(self):
        try:
            cached = self._hash_cache
        except AttributeError:
            cached = None
        if cached is None:
            override_seq = None
            if self._sequence is not None:
                expected = self.prefix + self.allele + self.suffix
                if self._sequence != expected:
                    override_seq = self._sequence
            cached = hash((
                self.prefix,
                self.allele,
                self.suffix,
                self.name,
                override_seq,
                self.source_read_count,
                self.source_alignments,
                self.source_alignment_paths,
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
            if slot != "_hash_cache" and hasattr(self, slot)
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
            and self.allele == other.allele
            and self.suffix == other.suffix
            and self.name == other.name
            and ((self._sequence is None and other._sequence is None) or self.sequence == other.sequence)
            and self.source_read_count == other.source_read_count
            and self.source_alignments == other.source_alignments
            and self.source_alignment_paths == other.source_alignment_paths
        )

    def with_compatible_transcript_ids(self, transcript_ids):
        """Return this observation classified against a transcript set."""
        cloned = AlleleRead(
            prefix=self.prefix,
            allele=self.allele,
            suffix=self.suffix,
            name=self.name,
            source_read_count=self.source_read_count,
            reference_blocks=self.reference_blocks,
            splice_junctions=self.splice_junctions,
            compatible_transcript_ids=transcript_ids,
            source_alignments=self.source_alignments,
            source_alignment_paths=self.source_alignment_paths,
            source_read_views=self.source_read_views,
            quality_scores=getattr(self, "_quality_scores", None),
            source_allele_qualities=getattr(self, "source_allele_qualities", ()),
            is_secondary=getattr(self, "is_secondary", None))
        cloned._sequence = self._sequence
        cloned._hash_cache = getattr(self, "_hash_cache", None)
        return cloned

    @staticmethod
    def _reference_blocks(reference_positions):
        """Compress mappings into query/genomic 0-based half-open blocks."""
        blocks = []
        query_start = reference_start = previous = None
        for query_position, position in enumerate(reference_positions):
            if position is None:
                if query_start is not None and previous is not None:
                    blocks.append((
                        query_start,
                        query_position,
                        reference_start,
                        previous + 1))
                    query_start = reference_start = previous = None
            elif query_start is None or previous is None:
                query_start = query_position
                reference_start = previous = position
            elif position == previous + 1:
                previous = position
            else:
                blocks.append((
                    query_start,
                    query_position,
                    reference_start,
                    previous + 1))
                query_start = query_position
                reference_start = previous = position
        if query_start is not None and previous is not None:
            blocks.append((
                query_start,
                len(reference_positions),
                reference_start,
                previous + 1))
        return tuple(blocks)

    @staticmethod
    def _slice_reference_blocks(reference_blocks, start, end):
        """Clip whole-read blocks to a query interval and rebase its offsets."""
        clipped = []
        for query_start, query_end, reference_start, _ in reference_blocks:
            clipped_start = max(query_start, start)
            clipped_end = min(query_end, end)
            if clipped_start >= clipped_end:
                continue
            clipped_reference_start = reference_start + clipped_start - query_start
            clipped.append((
                clipped_start - start,
                clipped_end - start,
                clipped_reference_start,
                clipped_reference_start + clipped_end - clipped_start,
            ))
        return tuple(clipped)

    @classmethod
    def from_locus_read(cls, locus_read):
        """
        Given a single LocusRead object, return either an AlleleRead or None

        Parameters
        ----------
        locus_read : LocusRead
            Read which overlaps a variant locus but doesn't necessarily contain the
            alternate nucleotides
        """
        sequence = locus_read.sequence
        read_name = locus_read.name

        reference_base0_start_inclusive = locus_read.reference_base0_start_inclusive
        reference_base0_end_exclusive = locus_read.reference_base0_end_exclusive

        read_base0_start_inclusive = locus_read.read_base0_start_inclusive
        read_base0_end_exclusive = locus_read.read_base0_end_exclusive

        if read_base0_start_inclusive is None or read_base0_end_exclusive is None:
            logger.debug(
                "Skipping read '%s' because required bases in reference interval %s:%s aren't mapped",
                read_name,
                reference_base0_start_inclusive,
                reference_base0_end_exclusive)
            return None

        n_ref_bases = reference_base0_end_exclusive - reference_base0_start_inclusive

        insertion = (n_ref_bases == 0)

        if type(sequence) is not str:
            sequence = convert_from_bytes_if_necessary(sequence)
        seq_len = len(sequence)

        # ReadCollector may canonicalize equivalent indels to a logical query
        # interval even when the aligner placed the indel elsewhere in a repeat.
        nucleotides_at_variant_locus = sequence[read_base0_start_inclusive:read_base0_end_exclusive]
        prefix = sequence[:read_base0_start_inclusive]
        suffix = sequence[read_base0_end_exclusive:]

        if "N" in sequence:
            if "N" in nucleotides_at_variant_locus:
                logger.debug(
                    "Skipping read '%s', found N nucleotides at variant locus",
                    read_name)
                return None
            if "N" in prefix or "N" in suffix:
                prefix, suffix = trim_N_nucleotides(prefix, suffix)
            retained_start = read_base0_start_inclusive - len(prefix)
            retained_end = read_base0_end_exclusive + len(suffix)
            untrimmed = retained_start == 0 and retained_end == seq_len
        else:
            retained_start = 0
            retained_end = seq_len
            untrimmed = True
        if hasattr(locus_read, "reference_blocks"):
            blocks = locus_read.reference_blocks
            if untrimmed and (not blocks or (blocks[0][0] >= 0 and blocks[-1][1] <= seq_len)):
                reference_blocks = blocks if type(blocks) is tuple else tuple(blocks)
            else:
                reference_blocks = cls._slice_reference_blocks(
                    blocks, retained_start, retained_end)
        else:
            reference_blocks = cls._reference_blocks(
                locus_read.reference_positions[retained_start:retained_end])
        if insertion and not nucleotides_at_variant_locus:
            # No inserted bases is reference evidence only when the alignment
            # spans both sides. A read end/clip is an unobserved allele, not an
            # observed empty allele. Check after mate merging; keep the original
            # LocusRead available to callers inspecting unassigned evidence.
            if not all(any(g0 <= anchor < g1 for _, _, g0, g1 in reference_blocks)
                       for anchor in (reference_base0_start_inclusive - 1,
                                      reference_base0_start_inclusive)):
                return None
        raw_junctions = locus_read.splice_junctions
        if raw_junctions:
            n_blocks = len(reference_blocks)
            if n_blocks < 2:
                splice_junctions = ()
            elif len(raw_junctions) * 6 < n_blocks:
                # Binary-search the few splice junctions directly instead of
                # hashing every indel gap across long PacBio/ONT alignments.
                kept_junctions = []
                for j_start, j_end in raw_junctions:
                    lo = 0
                    hi = n_blocks - 1
                    while lo < hi:
                        mid = (lo + hi) // 2
                        if reference_blocks[mid][3] < j_start:
                            lo = mid + 1
                        else:
                            hi = mid
                    if (
                        lo < n_blocks - 1
                        and reference_blocks[lo][3] == j_start
                        and reference_blocks[lo + 1][2] == j_end
                    ):
                        kept_junctions.append((j_start, j_end))
                splice_junctions = tuple(kept_junctions)
            else:
                observed_block_gaps = {
                    (left[3], right[2])
                    for left, right in zip(reference_blocks, reference_blocks[1:])
                }
                splice_junctions = tuple(
                    junction
                    for junction in raw_junctions
                    if junction in observed_block_gaps)
        else:
            splice_junctions = ()

        raw_qualities = locus_read.quality_scores
        return AlleleRead(
            prefix,
            nucleotides_at_variant_locus,
            suffix,
            name=read_name,
            source_read_count=locus_read.source_read_count,
            reference_blocks=reference_blocks,
            splice_junctions=splice_junctions,
            source_alignments=locus_read.source_alignments,
            source_alignment_paths=locus_read.source_alignment_paths,
            source_read_views=getattr(locus_read, "source_read_views", ()),
            quality_scores=(
                None if raw_qualities is None
                else raw_qualities if untrimmed
                else raw_qualities[retained_start:retained_end]
            ),
            source_allele_qualities=getattr(locus_read, "source_allele_qualities", ()),
            is_secondary=getattr(locus_read, "is_secondary", None))


# Branch-local transcript classifications are not distinct observations.
# source_alignments DOES participate in identity: retain competing placements
# as hypotheses, then deduplicate support by segment rather than object count.
AlleleRead._fields = tuple(
    "sequence" if field == "_sequence" else field
    for field in AlleleRead._fields
    if field not in {
        "reference_blocks",
        "splice_junctions",
        "compatible_transcript_ids",
        "source_read_views",
        "_quality_scores",
        "source_allele_qualities",
        "is_secondary",
        "_hash_cache",
    }
)
