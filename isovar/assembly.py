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
Greedy overlap assembly of VariantSequence objects.

This module assembles short cDNA sequences (centered on a variant locus) into
longer contiguous sequences by iteratively merging pairs with the largest
overlaps.

Assumptions / limitations:

- **Exact sequence match**: overlap detection requires exact prefix/suffix
  containment (str.endswith / str.startswith). A single sequencing error in
  the flanking sequence prevents a merge. This is suitable for Illumina
  short reads (~0.1% error rate) but will produce fragmented assemblies
  with long-read technologies (PacBio/ONT, ~5-10% indel error rate).

- **Shared alt allele**: all input VariantSequence objects must carry the
  same alt allele string. Reads with different alleles at the variant locus
  should be separated before assembly.
"""

from collections import defaultdict
from itertools import groupby

from .default_parameters import MIN_VARIANT_SEQUENCE_ASSEMBLY_OVERLAP_SIZE
from .logging import get_logger
from .read_identity import compatible_alignments, observation_groups, read_sort_key
from .variant_sequence import VariantSequence

logger = get_logger(__name__)

DEFAULT_ASSEMBLY_KMER_SIZE = 15


def _sequence_key(sequence):
    """Canonical identity, including variant position and transcript path."""
    compatible_ids = sequence.compatible_transcript_ids
    transcript_key = (
        (0, ())
        if compatible_ids is None
        else (1, tuple(sorted(compatible_ids))))
    return sequence.prefix, sequence.alt, sequence.suffix, transcript_key


def _candidate_sort_key(sequence):
    return _sequence_key(sequence), tuple(sorted(read_sort_key(r) for r in sequence.reads))


def _greedy_merge_candidate_pairs(
        variant_sequences,
        min_overlap_size=MIN_VARIANT_SEQUENCE_ASSEMBLY_OVERLAP_SIZE,
        max_kmer_size=DEFAULT_ASSEMBLY_KMER_SIZE):
    """
    Use an exact anchored prefix-tail and suffix-head index to enumerate only
    sequence pairs that satisfy prefix/suffix containment and overlap length.

    Any pair ``(a, b)`` that ``VariantSequence.combine`` can merge must share
    the same ``alt`` allele, satisfy both prefix containment
    (``longer.prefix.endswith(shorter.prefix)``) and suffix containment
    (``longer.suffix.startswith(shorter.suffix)``), and have overlap
    ``min(len(a.prefix), len(b.prefix)) + len(alt) + min(len(a.suffix), len(b.suffix)) >= min_overlap_size``.
    By the pigeonhole principle, at least one flanking side of the overlap must
    be at least ``threshold = max(0, (min_overlap_size - len(alt) + 1) // 2)``
    bases long. Indexing prefixes of length ``>= threshold`` by observed length
    and (when ``threshold > 0``) suffixes of length ``>= threshold`` by observed
    length finds every valid pair exactly while avoiding the O(N^2) collision
    blow-up of unanchored k-mers on noisy long reads.
    """
    del max_kmer_size
    if len(variant_sequences) < 2:
        return []

    by_alt = defaultdict(list)
    for i, seq in enumerate(variant_sequences):
        if len(seq) >= min_overlap_size:
            by_alt[seq.alt].append(i)

    candidate_pairs = set()
    for alt, indices in by_alt.items():
        if len(indices) < 2:
            continue
        alt_len = len(alt)
        threshold = max(0, (min_overlap_size - alt_len + 1) // 2)

        by_prefix_len = defaultdict(lambda: defaultdict(list))
        for i in indices:
            prefix = variant_sequences[i].prefix
            lp = len(prefix)
            if lp >= threshold:
                by_prefix_len[lp][prefix].append(i)

        if by_prefix_len:
            prefix_lens = sorted(by_prefix_len)
            for j in indices:
                seq_j = variant_sequences[j]
                pj = seq_j.prefix
                lp_j = len(pj)
                if lp_j < threshold:
                    continue
                sj = seq_j.suffix
                ls_j = len(sj)
                for lp in prefix_lens:
                    if lp > lp_j:
                        break
                    tail = pj[lp_j - lp:] if lp else ""
                    matches = by_prefix_len[lp].get(tail)
                    if not matches:
                        continue
                    need_suffix = min_overlap_size - alt_len - lp
                    same_len = lp == lp_j
                    for i in matches:
                        if i == j or (same_len and i > j):
                            continue
                        si = variant_sequences[i].suffix
                        ls_i = len(si)
                        if (ls_i if ls_i < ls_j else ls_j) < need_suffix:
                            continue
                        if ls_i <= ls_j:
                            if not sj.startswith(si):
                                continue
                        elif not si.startswith(sj):
                            continue
                        candidate_pairs.add((i, j) if i < j else (j, i))

        if threshold > 0:
            by_suffix_len = defaultdict(lambda: defaultdict(list))
            for i in indices:
                suffix = variant_sequences[i].suffix
                ls = len(suffix)
                if ls >= threshold:
                    by_suffix_len[ls][suffix].append(i)

            if by_suffix_len:
                suffix_lens = sorted(by_suffix_len)
                for j in indices:
                    seq_j = variant_sequences[j]
                    sj = seq_j.suffix
                    ls_j = len(sj)
                    if ls_j < threshold:
                        continue
                    pj = seq_j.prefix
                    lp_j = len(pj)
                    for ls in suffix_lens:
                        if ls > ls_j:
                            break
                        head = sj[:ls]
                        matches = by_suffix_len[ls].get(head)
                        if not matches:
                            continue
                        need_prefix = min_overlap_size - alt_len - ls
                        same_len = ls == ls_j
                        for i in matches:
                            if i == j or (same_len and i > j):
                                continue
                            pi = variant_sequences[i].prefix
                            lp_i = len(pi)
                            if (lp_i if lp_i < lp_j else lp_j) < need_prefix:
                                continue
                            if lp_i <= lp_j:
                                if not pj.endswith(pi):
                                    continue
                            elif not pi.endswith(pj):
                                continue
                            candidate_pairs.add((i, j) if i < j else (j, i))

    return sorted(candidate_pairs)


def _precompute_observation_group_masks(variant_sequences):
    """Precompute per-sequence bitmasks for O(1) ``len(observation_groups(a | b))``.

    Returns ``(obs_masks, needs_exact)`` where ``obs_masks[i]`` has one bit per
    distinct observation-group key in ``variant_sequences[i].reads`` and
    ``needs_exact[i]`` is True only when a segment key in sequence ``i`` belongs
    to more than one distinct observation-group key across ``variant_sequences``
    (e.g. a retained single-mate view coexisting with a merged-pair view of the
    same segment), in which case pairwise scoring falls back to exact
    ``observation_groups(left.reads | right.reads)``.
    """
    read_obs_key = {}
    seg_to_obs_key = {}
    shared_seg_keys = set()

    for seq in variant_sequences:
        for read in seq.reads:
            if read in read_obs_key:
                continue
            alignments = getattr(read, "source_alignments", ())
            if alignments:
                if len(alignments) == 1:
                    seg_key = alignments[0][0]
                    obs_key = (0, seg_key)
                    prev = seg_to_obs_key.get(seg_key)
                    if prev is None:
                        seg_to_obs_key[seg_key] = obs_key
                    elif prev != obs_key:
                        shared_seg_keys.add(seg_key)
                else:
                    seg_keys = frozenset(key for key, _ in alignments)
                    obs_key = (1, seg_keys)
                    for seg_key in seg_keys:
                        prev = seg_to_obs_key.get(seg_key)
                        if prev is None:
                            seg_to_obs_key[seg_key] = obs_key
                        elif prev != obs_key:
                            shared_seg_keys.add(seg_key)
            else:
                obs_key = (2, read)
            read_obs_key[read] = obs_key

    obs_key_bit = {}
    next_bit = 1
    obs_masks = []
    needs_exact = []
    for seq in variant_sequences:
        mask = 0
        seq_needs_exact = False
        for read in seq.reads:
            obs_key = read_obs_key[read]
            bit = obs_key_bit.get(obs_key)
            if bit is None:
                bit = next_bit
                obs_key_bit[obs_key] = bit
                next_bit <<= 1
            mask |= bit
            if shared_seg_keys and not seq_needs_exact:
                for seg_key, _ in getattr(read, "source_alignments", ()):
                    if seg_key in shared_seg_keys:
                        seq_needs_exact = True
                        break
        obs_masks.append(mask)
        needs_exact.append(seq_needs_exact)
    return obs_masks, needs_exact


def greedy_merge_helper(
        variant_sequences,
        min_overlap_size=MIN_VARIANT_SEQUENCE_ASSEMBLY_OVERLAP_SIZE):
    """
    Score all valid pairwise merges by overlap size and greedily accept
    the best non-conflicting merges (each sequence participates in at most
    one merge per round). This makes the output deterministic regardless
    of input order.

    Returns a list of merged VariantSequence objects, and True if any
    were successfully merged.
    """
    # Canonical indices make equal-score tie breaks independent of read/input
    # order. Merge identical candidates first so splitting their read sets
    # between duplicate entries cannot change their support score.
    variant_sequences = sorted(
        merge_identical_sequences(variant_sequences), key=_candidate_sort_key)
    candidate_pairs = _greedy_merge_candidate_pairs(
        variant_sequences,
        min_overlap_size=min_overlap_size)
    if not candidate_pairs:
        return list(variant_sequences), False

    obs_masks, needs_exact = _precompute_observation_group_masks(variant_sequences)
    obs_counts = [
        len(observation_groups(seq.reads)) if exact else mask.bit_count()
        for seq, mask, exact in zip(variant_sequences, obs_masks, needs_exact)
    ]

    # Score all valid pairwise merges without materializing VariantSequence
    # objects for pairs that will be discarded when a better merge wins.
    candidates = []
    for i, j in candidate_pairs:
        left = variant_sequences[i]
        right = variant_sequences[j]
        overlap = left.merge_overlap_size(right, min_overlap_size=min_overlap_size)
        if overlap is not None:
            if needs_exact[i] or needs_exact[j]:
                n_obs = len(observation_groups(left.reads | right.reads))
            else:
                n_obs = (obs_masks[i] | obs_masks[j]).bit_count()
            min_side = obs_counts[i] if obs_counts[i] < obs_counts[j] else obs_counts[j]
            candidates.append((overlap, n_obs, min_side, i, j))

    if not candidates:
        return list(variant_sequences), False

    # Prefer the largest overlapping base-observation support (min_side * overlap)
    # so multi-read consensus tiles always merge with each other before a 1-read
    # sequencing error with a +1 bp longer flank can hijack a clean contig (#842).
    # For equal-support inputs (e.g. unit singletons), min_side is identical and
    # overlap length decides exactly as before.
    candidates.sort(key=lambda c: (-(c[2] * c[0]), -c[1], -c[0], c[3], c[4]))

    used = set()
    merged_variant_sequences = []
    for overlap, n_reads, _min_side, i, j in candidates:
        if i in used or j in used:
            continue
        used.add(i)
        used.add(j)
        merged_variant_sequences.append(
            variant_sequences[i].combine(
                variant_sequences[j], min_overlap_size=min_overlap_size))

    unmerged = [
        variant_sequences[k]
        for k in range(len(variant_sequences))
        if k not in used
    ]
    result = merge_identical_sequences(merged_variant_sequences) + unmerged
    return result, True


def greedy_merge(
        variant_sequences,
        min_overlap_size=MIN_VARIANT_SEQUENCE_ASSEMBLY_OVERLAP_SIZE,
        preserve_intermediate_candidates=False):
    """
    Greedily merge overlapping sequences into longer sequences.

    Accepts a collection of VariantSequence objects and returns another
    collection of elongated variant sequences. The reads field of the
    returned VariantSequence object will contain reads which
    only partially overlap the full sequence. When
    ``preserve_intermediate_candidates`` is true, the result also contains
    the input and every intermediate assembly candidate, with reads from
    exact duplicates combined.
    """
    variant_sequences = list(variant_sequences)
    intermediate_candidates = []

    if preserve_intermediate_candidates:
        intermediate_candidates.extend(variant_sequences)
    merged_any = True
    while merged_any:
        variant_sequences, merged_any = greedy_merge_helper(
            variant_sequences,
            min_overlap_size=min_overlap_size)
        if preserve_intermediate_candidates and merged_any:
            intermediate_candidates.extend(variant_sequences)
    if preserve_intermediate_candidates:
        return sorted(
            merge_identical_sequences(intermediate_candidates),
            key=_candidate_sort_key)
    return variant_sequences


def collapse_substrings(variant_sequences):
    """
    Combine shorter sequences which are fully contained in longer sequences.

    Parameters
    ----------
    variant_sequences : list
       List of VariantSequence objects

    Returns a (potentially shorter) list without any contained subsequences.
    """
    variant_sequences = merge_identical_sequences(variant_sequences)
    if len(variant_sequences) <= 1:
        # if we don't have at least two VariantSequences then just
        # return your input
        return variant_sequences

    superstrings = []
    # Mutable per-superstring read pools and alignment constraints so absorbing
    # many contained reads constructs the updated VariantSequence once at the end.
    accumulated_reads = []
    accumulated_constraints = []
    # Partition existing superstrings into strictly longer (indexed by anchored
    # boundary k-mers in strictly increasing insertion order) vs equal length
    # (where containment requires identical (prefix, alt, suffix)). Because we
    # iterate in decreasing sequence length, all strictly longer superstrings
    # precede equal-length superstrings, preserving exact insertion order while
    # keeping equal-length noisy long-read pools O(N).
    anchor_k = 8
    by_prefix_last = defaultdict(list)
    by_prefix_tail = defaultdict(list)
    by_suffix_first = defaultdict(list)
    by_suffix_head = defaultdict(list)
    by_exact = defaultdict(list)
    current_len = None
    pending_for_longer_index = []

    def _flush_pending_to_longer_index():
        for idx, seq in pending_for_longer_index:
            prefix = seq.prefix
            suffix = seq.suffix
            if prefix:
                by_prefix_last[prefix[-1]].append(idx)
                if len(prefix) >= anchor_k:
                    by_prefix_tail[prefix[-anchor_k:]].append(idx)
            if suffix:
                by_suffix_first[suffix[0]].append(idx)
                if len(suffix) >= anchor_k:
                    by_suffix_head[suffix[:anchor_k]].append(idx)
        pending_for_longer_index.clear()
        by_exact.clear()

    def _try_absorb(candidate_indices, short_seq, short_sa):
        for i in candidate_indices:
            long_variant_sequence = superstrings[i]
            if not long_variant_sequence.contains(short_seq):
                continue
            constraints = accumulated_constraints[i]
            if not all(constraints.get(k, p) == p for k, p in short_sa.items()):
                continue
            compatible_ids = long_variant_sequence.compatible_transcript_ids
            if compatible_ids is None:
                if any(
                    getattr(r, "compatible_transcript_ids", None) is not None
                    for r in short_seq.reads
                ):
                    continue
            elif any(
                getattr(r, "compatible_transcript_ids", None) is not None
                and not compatible_ids.issubset(r.compatible_transcript_ids)
                for r in short_seq.reads
            ):
                continue
            accumulated_reads[i].update(short_seq.reads)
            constraints.update(short_sa)
            return True
        return False

    # Longest first, then highest observation-group support so high-support
    # consensus sequences absorb shorter contained reads before rare equal-length
    # sequencing errors that happen to sort earlier alphabetically (#842).
    # Content-based ties remain deterministic regardless of input order.
    n_strictly_longer = 0
    obs_by_idx = [len(observation_groups(seq.reads)) for seq in variant_sequences]
    ordered_indices = sorted(
        range(len(variant_sequences)),
        key=lambda idx: (
            -len(variant_sequences[idx]),
            -obs_by_idx[idx],
            _candidate_sort_key(variant_sequences[idx]),
        ),
    )
    for orig_idx in ordered_indices:
        short_variant_sequence = variant_sequences[orig_idx]
        seq_len = len(short_variant_sequence)
        if current_len is not None and seq_len < current_len:
            n_strictly_longer += len(pending_for_longer_index)
            _flush_pending_to_longer_index()
        current_len = seq_len

        short_sa = short_variant_sequence._source_alignments
        found_superstring = False
        if n_strictly_longer > 0:
            prefix = short_variant_sequence.prefix
            suffix = short_variant_sequence.suffix
            if len(prefix) >= anchor_k:
                longer_candidates = by_prefix_tail.get(prefix[-anchor_k:], ())
            elif prefix:
                longer_candidates = by_prefix_last.get(prefix[-1], ())
            elif len(suffix) >= anchor_k:
                longer_candidates = by_suffix_head.get(suffix[:anchor_k], ())
            elif suffix:
                longer_candidates = by_suffix_first.get(suffix[0], ())
            else:
                longer_candidates = range(n_strictly_longer)
            if longer_candidates:
                found_superstring = _try_absorb(
                    longer_candidates, short_variant_sequence, short_sa)

        exact_key = (
            short_variant_sequence.prefix,
            short_variant_sequence.alt,
            short_variant_sequence.suffix,
        )
        if not found_superstring:
            equal_candidates = by_exact.get(exact_key)
            if equal_candidates:
                found_superstring = _try_absorb(
                    equal_candidates, short_variant_sequence, short_sa)

        if not found_superstring:
            idx = len(superstrings)
            superstrings.append(short_variant_sequence)
            accumulated_reads.append(set(short_variant_sequence.reads))
            accumulated_constraints.append(dict(short_sa))
            by_exact[exact_key].append(idx)
            pending_for_longer_index.append((idx, short_variant_sequence))

    result_list = []
    for long_seq, reads, constraints in zip(
            superstrings, accumulated_reads, accumulated_constraints):
        if len(reads) > len(long_seq.reads):
            result_list.append(
                VariantSequence._from_validated(
                    prefix=long_seq.prefix,
                    alt=long_seq.alt,
                    suffix=long_seq.suffix,
                    reads=frozenset(reads),
                    compatible_transcript_ids=long_seq.compatible_transcript_ids,
                    source_alignments=constraints,
                )
            )
        else:
            result_list.append(long_seq)
    return result_list


def merge_identical_sequences(variant_sequences):
    """Union reads for exact candidates on the same transcript path.

    Distinct prefix/alt/suffix triples must remain distinct until transcript
    compatibility is known. Exact duplicates, including duplicates created by
    coverage trimming or retained assembly history, carry no extra sequence
    information and can be combined safely. Identical cDNA on disjoint
    transcript paths remains separate rather than manufacturing support for a
    path no read group shares. Competing placements of the same segment also
    remain separate, even when their local cDNA strings happen to be identical.
    """
    result = []
    for _, group in groupby(sorted(variant_sequences, key=_sequence_key), key=_sequence_key):
        group = list(group)
        # Detailed read ordering only breaks ties between identical candidates.
        if len(group) > 1:
            group.sort(key=_candidate_sort_key)
        alternatives = []
        for variant_sequence in group:
            for i, existing in enumerate(alternatives):
                if compatible_alignments(existing._source_alignments, variant_sequence.reads):
                    new_reads = existing.reads.union(variant_sequence.reads)
                    if len(new_reads) > len(existing.reads):
                        alternatives[i] = VariantSequence._from_validated(
                            prefix=existing.prefix,
                            alt=existing.alt,
                            suffix=existing.suffix,
                            reads=new_reads,
                            compatible_transcript_ids=existing.compatible_transcript_ids,
                        )
                    break
            else:
                alternatives.append(variant_sequence)
        result.extend(alternatives)
    return result


DEFAULT_MAX_ASSEMBLY_SEQUENCES = 1000


def iterative_overlap_assembly(
        variant_sequences,
        min_overlap_size=MIN_VARIANT_SEQUENCE_ASSEMBLY_OVERLAP_SIZE,
        max_assembly_sequences=DEFAULT_MAX_ASSEMBLY_SEQUENCES,
        preserve_candidate_sequences=False):
    """
    Assembles longer sequences from reads centered on a variant by
    merging all pairs of overlapping sequences and collapsing
    shorter sequences onto every longer sequence which contains them.

    Parameters
    ----------
    variant_sequences : list of VariantSequence

    min_overlap_size : int

    max_assembly_sequences : int or None
        Maximum number of collapsed input sequences passed to the O(n^2)-per-round
        greedy merge. When exceeded, the top ``max_assembly_sequences`` sequences
        by decreasing read support are assembled and remaining lower-support
        sequences are retained unmerged. Set to 0 to skip greedy merging, or
        None to disable the cap.

    preserve_candidate_sequences : bool
        Return the input and intermediate sequences as well as final assembled
        sequences. Translation pipelines must enable this: a contained or
        intermediate candidate can match a reference transcript even when its
        longer assembly cannot. Exact duplicate candidates are still merged.

    Returns a list of variant sequences, sorted by decreasing read support.
    """
    variant_sequences = list(variant_sequences)
    if len(variant_sequences) <= 1:
        return variant_sequences

    input_variant_sequences = variant_sequences
    n_before_collapse = len(variant_sequences)
    variant_sequences = collapse_substrings(variant_sequences)
    n_after_collapse = len(variant_sequences)
    logger.debug(
        "Collapsed %d -> %d sequences",
        n_before_collapse,
        n_after_collapse)

    if (max_assembly_sequences is not None
            and n_after_collapse > max_assembly_sequences):
        if max_assembly_sequences <= 0:
            logger.warning(
                "Too many variant sequences (%d > %d) for greedy assembly; "
                "skipping merge and returning sequences sorted by read support",
                n_after_collapse,
                max_assembly_sequences)
        else:
            logger.warning(
                "Too many variant sequences (%d > %d) for greedy assembly; "
                "merging top %d sequences by read support and retaining %d unmerged",
                n_after_collapse,
                max_assembly_sequences,
                max_assembly_sequences,
                n_after_collapse - max_assembly_sequences)
            ranked = sorted(
                variant_sequences,
                key=lambda seq: (
                    -len(observation_groups(seq.reads)),
                    seq.prefix,
                    seq.alt,
                    seq.suffix,
                ))
            top_sequences = ranked[:max_assembly_sequences]
            overflow_sequences = ranked[max_assembly_sequences:]
            merged_top = greedy_merge(
                top_sequences,
                min_overlap_size,
                preserve_intermediate_candidates=preserve_candidate_sequences)
            variant_sequences = merged_top + overflow_sequences
    else:
        variant_sequences = greedy_merge(
            variant_sequences,
            min_overlap_size,
            preserve_intermediate_candidates=preserve_candidate_sequences)

    if preserve_candidate_sequences:
        variant_sequences = merge_identical_sequences(
            input_variant_sequences + variant_sequences)

    return list(sorted(
        variant_sequences,
        key=lambda seq: (
            -len(observation_groups(seq.reads)),
            seq.prefix,
            seq.alt,
            seq.suffix,
        )))
