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
Functions for filtering, grouping, and summarizing collections of
AlleleRead objects.
"""

from bisect import bisect_left
from collections import Counter, defaultdict

import numpy as np

from .common import groupby
from .logging import get_logger
from .allele_read import AlleleRead

logger = get_logger(__name__)


def group_reads_by_allele(allele_reads):
    """
    Returns dictionary mapping each allele's nucleotide sequence to a list of
    supporting AlleleRead objects.
    """
    return groupby(allele_reads, lambda read: read.allele)


def get_single_allele_from_reads(allele_reads):
    """
    Given a sequence of AlleleRead objects which are expected to all have
    the same allele, return that allele and the reads supporting it.

    If reads carry different alleles (e.g. from indel representation
    ambiguity or subclonal mixtures), the most common allele is returned
    along with only the reads that match it. A warning is logged about
    the discarded minority alleles.

    Returns (allele_string, list_of_matching_reads)
    """
    allele_reads = list(allele_reads)

    if len(allele_reads) == 0:
        raise ValueError("Expected non-empty list of AlleleRead objects")

    allele_counts = Counter(read.allele for read in allele_reads)
    most_common_allele = allele_counts.most_common(1)[0][0]

    if len(allele_counts) > 1:
        logger.warning(
            "Expected all reads to have same allele but found %d distinct "
            "alleles: %s. Using most common allele '%s' (%d/%d reads).",
            len(allele_counts),
            dict(allele_counts),
            most_common_allele,
            allele_counts[most_common_allele],
            len(allele_reads))
        allele_reads = [
            r for r in allele_reads if r.allele == most_common_allele
        ]

    return most_common_allele, allele_reads


def group_unique_sequences(
        allele_reads,
        max_prefix_size=None,
        max_suffix_size=None):
    """
    Given a list of AlleleRead objects, extracts all unique
    (prefix, allele, suffix) sequences and associate each with a list
    of reads that contained that sequence.

    Flank limits are non-negative lengths: None leaves a flank unbounded,
    while zero removes it. Trimming always retains the bases nearest the
    variant and never modifies the allele itself.
    """
    for name, limit in (("max_prefix_size", max_prefix_size),
                        ("max_suffix_size", max_suffix_size)):
        if limit is not None and limit < 0:
            raise ValueError("%s must be non-negative or None" % name)
    groups = defaultdict(set)
    for r in allele_reads:
        prefix = r.prefix
        allele = r.allele
        suffix = r.suffix
        if max_prefix_size is not None and len(prefix) > max_prefix_size:
            prefix = prefix[len(prefix) - max_prefix_size:]
        if max_suffix_size is not None and len(suffix) > max_suffix_size:
            suffix = suffix[:max_suffix_size]
        key = (prefix, allele, suffix)
        groups[key].add(r)
    return groups


# Flank quality-trimming geometry constants (#834, unified terminal/column trim).
_FLANK_OSCILLATION_RADIUS = 75
_FLANK_OSCILLATION_MIN_INTERIOR_DIPS = 7
_DANGLING_INDEL_MAX_TAIL = 12
_DANGLING_INDEL_MAX_REF_GAP = 20
_COLUMN_CONSENSUS_MIN_FRAGMENTS = 3
_SYSTEMATIC_LOW_Q_MIN_BASE_FRACTION = 0.9
_SYSTEMATIC_LOW_Q_MIN_DIP_FRACTION = 0.5


def _read_fragment_key(read):
    """Read-group-aware fragment key for one AlleleRead without allocating sets."""
    alignments = getattr(read, "source_alignments", ())
    if alignments:
        return alignments[0][0][:2]
    return getattr(read, "name", read)


def _mott_usable_interval(qualities, threshold):
    """Return ``[left, right)`` after Mott/BWA inward terminal quality trimming.

    Walks inward from both read ends maximizing ``sum(threshold - q)``.
    Monotonic terminal decay and Illumina Q=2 B-tails climb monotonically and
    are cleanly stripped, while interior low-Q dips that recover outward (such
    as Dorado RNA004 modified-base dips or ONT direct-RNA pore oscillations)
    stay negative and are never amputated.
    """
    n = len(qualities)
    running = 0
    best = 0
    right = n
    for i in range(n - 1, -1, -1):
        q = qualities[i]
        if q is None:
            break
        running += threshold - q
        if running <= 0:
            break
        if running >= best:
            best = running
            right = i

    running = 0
    best = 0
    left = 0
    for i in range(right):
        q = qualities[i]
        if q is None:
            break
        running += threshold - q
        if running <= 0:
            break
        if running >= best:
            best = running
            left = i + 1

    return left, right


def _mott_covers_variant(mott_left, mott_right, plen, alen):
    """True when the Mott-trimmed usable read still covers the focal allele."""
    if alen > 0:
        return mott_left <= plen and mott_right >= plen + alen
    # Deletion junction lies at interbase offset ``plen``: require at least one
    # immediately adjacent surviving base touching the junction from either side.
    return mott_left <= plen <= mott_right and mott_right > mott_left


def _raw_quality_scores(read):
    """Return compact quality storage (``bytes`` when available) without tuple unpacking."""
    if isinstance(read, AlleleRead):
        return getattr(read, "_quality_scores", None)
    return getattr(read, "quality_scores", None)


def _genomic_pos_from_blocks(blocks, idx):
    """Map one query offset to its 0-based genomic coordinate via binary search."""
    lo = 0
    hi = len(blocks)
    while lo < hi:
        mid = (lo + hi) // 2
        qs, qe, rs, re = blocks[mid]
        if idx < qs:
            hi = mid
        elif idx >= qe:
            lo = mid + 1
        else:
            offset = idx - qs
            return rs + offset if rs + offset < re else None
    return None


def _read_genomic_positions(read):
    """Map query index -> 0-based genomic coordinate for aligned bases."""
    blocks = read.reference_blocks
    if not blocks:
        return None
    mapping = {}
    for qs, qe, rs, re in blocks:
        blen = qe - qs if (qe - qs) < (re - rs) else (re - rs)
        for offset in range(blen):
            mapping[qs + offset] = rs + offset
    return mapping


def _prune_sliced_splice_junctions(orig_blocks, splice_junctions, sliced_blocks):
    """Prune an already-validated AlleleRead's splice junctions after slicing (#990, #1029)."""
    if not orig_blocks:
        return splice_junctions
    if not splice_junctions or len(sliced_blocks) < 2:
        return ()
    # If every original alignment block survived slicing, every adjacent block
    # gap (and thus every previously validated splice junction) is intact.
    if len(sliced_blocks) == len(orig_blocks):
        return splice_junctions
    r_lo = sliced_blocks[0][2]
    r_hi = sliced_blocks[-1][3]
    return tuple(
        junction
        for junction in splice_junctions
        if r_lo < junction[0] and junction[1] < r_hi
    )


def _slice_allele_read(read, start, end, *, sliced_blocks=None):
    """Return ``read`` sliced to ``[start, end)``, or the exact object if unchanged."""
    if start == 0 and end == len(read):
        return read
    plen = len(read.prefix)
    alen = len(read.allele)
    p_keep = plen - start
    s_keep = end - (plen + alen)
    qualities = _raw_quality_scores(read)
    if sliced_blocks is None:
        sliced_blocks = AlleleRead._slice_reference_blocks(
            read.reference_blocks, start, end
        )
    sliced_junctions = _prune_sliced_splice_junctions(
        read.reference_blocks, read.splice_junctions, sliced_blocks
    )
    return AlleleRead(
        prefix=read.prefix[start:] if p_keep else "",
        allele=read.allele,
        suffix=read.suffix[:s_keep] if s_keep > 0 else "",
        name=read.name,
        source_read_count=read.source_read_count,
        reference_blocks=sliced_blocks,
        splice_junctions=sliced_junctions,
        compatible_transcript_ids=read.compatible_transcript_ids,
        source_alignments=read.source_alignments,
        source_alignment_paths=read.source_alignment_paths,
        source_read_views=read.source_read_views,
        quality_scores=qualities[start:end] if qualities is not None else None,
        source_allele_qualities=read.source_allele_qualities,
        is_secondary=getattr(read, "is_secondary", None),
    )


def _systematic_low_quality_columns(reads, min_flank_base_quality):
    """Find aligned genomic coordinates with systematic low-Q consensus dips.

    Protects reproducible chemistry/modification dips (e.g. Dorado RNA004 SUP
    m6A or pseudouridine sites) where at least ``_COLUMN_CONSENSUS_MIN_FRAGMENTS``
    independent fragments cover the coordinate, at least half show
    ``Q < min_flank_base_quality`` at that exact coordinate, and at least 90%
    agree on the same base. Stochastic per-read sequencing errors never satisfy
    both conditions and continue to trim cleanly.
    """
    # Process all observations of a fragment together. A per-column set of
    # every covering fragment can otherwise grow as depth times read length.
    fragments = defaultdict(list)
    for read in reads:
        if read.reference_blocks and _raw_quality_scores(read) is not None:
            fragments[_read_fragment_key(read)].append(read)

    lowq = Counter()
    for observations in fragments.values():
        dips = set()
        for read in observations:
            qualities = _raw_quality_scores(read)
            if isinstance(qualities, bytes):
                if not qualities:
                    continue
                q_arr = np.frombuffer(qualities, dtype=np.uint8)
                if int(np.min(q_arr)) >= min_flank_base_quality:
                    continue
                low_indices = np.flatnonzero(q_arr < min_flank_base_quality)
                blocks = read.reference_blocks
                b_idx = 0
                n_blocks = len(blocks)
                for raw_idx in low_indices:
                    idx = int(raw_idx)
                    while b_idx < n_blocks and blocks[b_idx][1] <= idx:
                        b_idx += 1
                    if b_idx >= n_blocks:
                        break
                    qs, qe, rs, re = blocks[b_idx]
                    if qs <= idx < qe:
                        offset = idx - qs
                        if rs + offset < re:
                            dips.add(rs + offset)
            else:
                for qs, qe, rs, re in read.reference_blocks:
                    for offset in range(min(qe - qs, re - rs)):
                        q = qualities[qs + offset]
                        if q is not None and q < min_flank_base_quality:
                            dips.add(rs + offset)
        if dips:
            lowq.update(dips)

    min_dip_frags = max(
        2,
        int(-(-_COLUMN_CONSENSUS_MIN_FRAGMENTS * _SYSTEMATIC_LOW_Q_MIN_DIP_FRACTION // 1)),
    )
    candidates = {pos for pos, count in lowq.items() if count >= min_dip_frags}
    if not candidates:
        return {}
    cand_sorted = sorted(candidates)
    depth = Counter()
    votes = Counter()
    for observations in fragments.values():
        if not candidates:
            return {}
        covered = set()
        bases = set()
        for read in observations:
            seq = None
            for qs, qe, rs, re in read.reference_blocks:
                blen = qe - qs if (qe - qs) < (re - rs) else (re - rs)
                end_r = rs + blen
                pos_i = bisect_left(cand_sorted, rs)
                while pos_i < len(cand_sorted) and cand_sorted[pos_i] < end_r:
                    pos = cand_sorted[pos_i]
                    if pos in candidates:
                        if seq is None:
                            seq = read.sequence
                        covered.add(pos)
                        bases.add((pos, seq[qs + (pos - rs)]))
                    pos_i += 1
        if bases:
            votes.update(bases)
        removed_any = False
        for pos in covered:
            depth[pos] += 1
            # The numerator is already final. A growing denominator can
            # only lower this fraction, so a failed site cannot recover.
            if lowq[pos] / depth[pos] < _SYSTEMATIC_LOW_Q_MIN_DIP_FRACTION:
                candidates.remove(pos)
                removed_any = True
        if removed_any and candidates:
            cand_sorted = sorted(candidates)

    best = {}
    for (pos, base), count in votes.items():
        if pos in candidates and depth[pos] >= _COLUMN_CONSENSUS_MIN_FRAGMENTS:
            best[pos] = max(best.get(pos, (0, "")), (count, base))
    protected = {pos: base for pos, (count, base) in best.items()
                 if count / depth[pos] >= _SYSTEMATIC_LOW_Q_MIN_BASE_FRACTION}
    return protected


def _count_interior_low_quality_dips(qualities, plen, alen, min_flank_base_quality):
    """Count distinct low-Q runs inside +/-75 bp that recover back to >= threshold.

    Terminal read-end decay never recovers outward and therefore contributes 0.
    Pervasive interior dips (7+ per read across the majority of reads, i.e. a
    dip roughly every ~20 bp as in native ONT direct-RNA pore-context
    oscillations) signal that outward single-base trimming would amputate valid
    coding flanks rather than remove rare tail errors (#834).
    """
    def _side_dips(seq):
        dips = 0
        in_low = False
        for q in seq:
            is_low = q is not None and q < min_flank_base_quality
            if is_low and not in_low:
                in_low = True
            elif not is_low and in_low:
                dips += 1
                in_low = False
        return dips

    p_start = max(0, plen - _FLANK_OSCILLATION_RADIUS)
    prefix_outward = qualities[p_start:plen][::-1]
    suffix_outward = qualities[plen + alen : plen + alen + _FLANK_OSCILLATION_RADIUS]
    return _side_dips(prefix_outward) + _side_dips(suffix_outward)


def _trim_back_dangling_indel(
        reference_blocks, start, end, plen, alen, *, trim_left, trim_right):
    """Pull a low-Q trim edge back past any short dangling post-indel block.

    Long-read basecallers frequently place low-Q bases immediately after a
    homopolymer CIGAR indel. Slicing right at the low-Q base can leave a short
    post-indel homopolymer tail whose characters accidentally match clean reads
    while disagreeing in genomic alignment coordinates, poisoning
    ``aligned_reference_prefix`` for the entire consensus candidate (#834).
    Annotated introns (``ref_gap >= 20``) are never pulled back.
    """
    if not reference_blocks:
        return start, end, ()
    sliced = AlleleRead._slice_reference_blocks(reference_blocks, start, end)
    if not sliced:
        return start, end, ()
    lo = 0
    hi = len(sliced)
    orig_start = start
    if trim_right:
        while hi - lo >= 2:
            b_prev, b_last = sliced[hi - 2], sliced[hi - 1]
            if orig_start + b_prev[1] < plen + alen:
                break
            q_gap = b_last[0] - b_prev[1]
            r_gap = b_last[2] - b_prev[3]
            block_len = b_last[1] - b_last[0]
            if (block_len <= _DANGLING_INDEL_MAX_TAIL
                    and ((q_gap > 0 and r_gap < _DANGLING_INDEL_MAX_REF_GAP)
                         or (0 < r_gap < _DANGLING_INDEL_MAX_REF_GAP))):
                end = orig_start + b_prev[1]
                hi -= 1
            else:
                break
        if (
            hi > lo
            and orig_start + sliced[hi - 1][1] < end
            and orig_start + sliced[hi - 1][1] >= plen + alen
        ):
            end = orig_start + sliced[hi - 1][1]
    if trim_left:
        while hi - lo >= 2:
            b_first, b_next = sliced[lo], sliced[lo + 1]
            if orig_start + b_next[0] > plen:
                break
            q_gap = b_next[0] - b_first[1]
            r_gap = b_next[2] - b_first[3]
            block_len = b_first[1] - b_first[0]
            if (block_len <= _DANGLING_INDEL_MAX_TAIL
                    and ((q_gap > 0 and r_gap < _DANGLING_INDEL_MAX_REF_GAP)
                         or (0 < r_gap < _DANGLING_INDEL_MAX_REF_GAP))):
                start = orig_start + b_next[0]
                lo += 1
            else:
                break
        if (
            hi > lo
            and sliced[lo][0] > start - orig_start
            and orig_start + sliced[lo][0] <= plen
        ):
            start = orig_start + sliced[lo][0]
    shift = start - orig_start
    if shift:
        final_blocks = tuple(
            (qs - shift, qe - shift, rs, re)
            for qs, qe, rs, re in sliced[lo:hi]
        )
    elif lo != 0 or hi != len(sliced):
        final_blocks = sliced[lo:hi]
    else:
        final_blocks = sliced
    return start, end, final_blocks


def trim_low_quality_flanks(allele_reads, min_flank_base_quality):
    """Trim low-quality flanking bases using modality-agnostic terminal and column rules.

    Mirrors ``trim_N_nucleotides`` using per-base Phred qualities so low-quality
    read-end decay (e.g. Illumina Q2-Q9 tails, Illumina Q=2 B-tails, or ONT
    Kit14 error bursts) does not fracture consensus read support or inflate
    unique assembly substrings.

    Safeguards across sequencing chemistries:
    - **Native ONT direct-RNA oscillations (#834):** when at least half of
      quality-bearing reads at the locus exhibit pervasive interior low-Q
      oscillations (7+ distinct dips within +/-75 bp that recover outward to
      ``>= min_flank_base_quality``), outward single-base trimming is skipped so
      valid coding windows are not amputated.
    - **Systematic site-specific low-Q dips (e.g. Dorado RNA004 m6A/pseudouridine):**
      aligned genomic coordinates where >=3 independent fragments show both a
      systematic low-Q dip (>=50% of fragments below threshold) and >=90% base
      consensus are stepped over rather than terminating flank extension.
    - **Terminal low-Q B-tails covering the variant allele (e.g. Illumina Q=2
      B-tails on EPHB4):** Mott/BWA inward terminal trimming identifies reads
      whose focal variant allele sits inside a degraded terminal tail. When
      clean variant-spanning reads exist at the locus, those dead-tail reads
      are excluded from cDNA consensus assembly (never laundered into support
      and never allowed to veto full-length consensus, while remaining intact
      in raw ``ReadEvidence.alt_reads``); if every read at the locus is low-Q,
      all reads are retained unchanged. Reads whose variant base is an isolated
      low-Q dip flanked by high-Q sequence have their flanks trimmed normally.
    - **Dangling post-indel homopolymer tails (#834):** whenever a flank is
      trimmed at a low-Q base, the boundary is pulled back past any short
      non-intron CIGAR indel block so shifted homopolymer tails cannot poison
      ``aligned_reference_prefix``.

    The variant allele itself is never modified. Reads with ``quality_scores``
    unavailable (``None``) or whose flanking bases require no trimming are
    returned as the exact original objects.
    """
    reads = list(allele_reads)
    if not min_flank_base_quality or min_flank_base_quality <= 0:
        return reads

    q_read_count = 0
    oscillating_count = 0
    clean_reads = []
    btail_flags = []
    has_low_flags = []

    for read in reads:
        qualities = _raw_quality_scores(read)
        if qualities is None:
            clean_reads.append(read)
            btail_flags.append(False)
            has_low_flags.append(False)
            continue
        q_read_count += 1
        plen = len(read.prefix)
        alen = len(read.allele)
        if isinstance(qualities, bytes):
            n_q = len(qualities)
            if not n_q or int(np.min(np.frombuffer(qualities, dtype=np.uint8))) >= min_flank_base_quality:
                has_low_flags.append(False)
                covers = (n_q > 0) if alen == 0 else True
                if covers:
                    clean_reads.append(read)
                    btail_flags.append(False)
                else:
                    btail_flags.append(True)
                continue
        has_low_flags.append(True)
        if (
            _count_interior_low_quality_dips(
                qualities, plen, alen, min_flank_base_quality
            )
            >= _FLANK_OSCILLATION_MIN_INTERIOR_DIPS
        ):
            oscillating_count += 1
        mott_left, mott_right = _mott_usable_interval(qualities, min_flank_base_quality)
        if _mott_covers_variant(mott_left, mott_right, plen, alen):
            clean_reads.append(read)
            btail_flags.append(False)
        else:
            btail_flags.append(True)

    if q_read_count == 0 or oscillating_count * 2 >= q_read_count:
        return reads

    # Never empty a locus where every read's variant allele sits in a low-Q tail.
    has_clean_reads = bool(clean_reads)
    if not any(has_low_flags):
        return [
            read for read, is_btail in zip(reads, btail_flags)
            if not (is_btail and has_clean_reads)
        ]
    active_reads = [
        read for read, is_btail in zip(reads, btail_flags)
        if not (is_btail and has_clean_reads)
    ]
    protected_cols = _systematic_low_quality_columns(active_reads, min_flank_base_quality)

    trimmed = []
    for read, is_btail, has_low in zip(reads, btail_flags, has_low_flags):
        if is_btail:
            if has_clean_reads:
                continue
            trimmed.append(read)
            continue
        if not has_low:
            trimmed.append(read)
            continue
        qualities = _raw_quality_scores(read)
        if qualities is None:
            trimmed.append(read)
            continue
        plen = len(read.prefix)
        alen = len(read.allele)
        slen = len(read.suffix)
        seq_len = plen + alen + slen
        blocks = read.reference_blocks

        if isinstance(qualities, bytes):
            low_idx = np.flatnonzero(
                np.frombuffer(qualities, dtype=np.uint8) < min_flank_base_quality
            )
            seq = read.sequence if protected_cols else None
            p_keep = plen
            left_pos = bisect_left(low_idx, plen) - 1
            while left_pos >= 0:
                idx = int(low_idx[left_pos])
                if seq is not None and protected_cols and blocks:
                    gpos = _genomic_pos_from_blocks(blocks, idx)
                    if gpos is not None and protected_cols.get(gpos) == seq[idx]:
                        left_pos -= 1
                        continue
                p_keep = plen - (idx + 1)
                break
            s_keep = slen
            right_pos = bisect_left(low_idx, plen + alen)
            n_low = len(low_idx)
            while right_pos < n_low:
                idx = int(low_idx[right_pos])
                if seq is not None and protected_cols and blocks:
                    gpos = _genomic_pos_from_blocks(blocks, idx)
                    if gpos is not None and protected_cols.get(gpos) == seq[idx]:
                        right_pos += 1
                        continue
                s_keep = idx - (plen + alen)
                break
        else:
            seq = read.sequence if protected_cols else None
            p_keep = 0
            for step in range(1, plen + 1):
                idx = plen - step
                q = qualities[idx]
                if q is not None and q < min_flank_base_quality:
                    gpos = _genomic_pos_from_blocks(blocks, idx) if (protected_cols and blocks) else None
                    if gpos is None or seq is None or protected_cols.get(gpos) != seq[idx]:
                        break
                p_keep = step
            s_keep = 0
            for step in range(slen):
                idx = plen + alen + step
                q = qualities[idx]
                if q is not None and q < min_flank_base_quality:
                    gpos = _genomic_pos_from_blocks(blocks, idx) if (protected_cols and blocks) else None
                    if gpos is None or seq is None or protected_cols.get(gpos) != seq[idx]:
                        break
                s_keep = step + 1

        if p_keep == 0 and s_keep == 0 and (plen > 0 or slen > 0):
            trimmed.append(read)
            continue
        start = plen - p_keep
        end = plen + alen + s_keep
        if start == 0 and end == seq_len:
            trimmed.append(read)
            continue
        start, end, sliced_blocks = _trim_back_dangling_indel(
            blocks,
            start,
            end,
            plen,
            alen,
            trim_left=(start > 0),
            trim_right=(end < seq_len),
        )
        p_keep = plen - start
        s_keep = end - (plen + alen)
        if p_keep == 0 and s_keep == 0 and (plen > 0 or slen > 0):
            trimmed.append(read)
            continue
        trimmed.append(_slice_allele_read(read, start, end, sliced_blocks=sliced_blocks))
    return trimmed


def allele_reads_from_locus_reads(locus_reads):
    """
    Attempt to convert each LocusRead object to an AlleleRead and return
    the successfully converted objects.

    Parameters
    ----------
    locus_reads : list of LocusRead

    Returns
    -------
    list of AlleleRead
    """
    allele_reads = []
    for locus_read in locus_reads:
        allele_read = AlleleRead.from_locus_read(locus_read)
        if allele_read is None:
            continue
        else:
            allele_reads.append(allele_read)
    return allele_reads


def split_reads_into_ref_alt_other(ref, alt, overlapping_reads):
    """
    Returns three lists of AlleleRead objects
        - reads which support the reference allele
        - reads which support the variant's alt allele
        - reads which support other alleles or have conflicting placements
    """
    # convert to list in case it's a generator since
    # we want to traverse the sequence repeatedly
    overlapping_reads = list(overlapping_reads)

    first_allele_by_segment = {}
    ambiguous = set()
    for read in overlapping_reads:
        allele = read.allele
        for key, _ in getattr(read, "source_alignments", ()):
            prev = first_allele_by_segment.get(key)
            if prev is None:
                first_allele_by_segment[key] = allele
            elif prev != allele:
                ambiguous.add(key)

    if ambiguous:
        # A collapsed consensus cannot attribute its allele to just one mate.
        # Keep every view of its component segments in the same uncertainty group.
        changed = True
        while changed:
            previous_size = len(ambiguous)
            for read in overlapping_reads:
                sa = getattr(read, "source_alignments", ())
                if len(sa) > 1:
                    keys = {key for key, _ in sa}
                    if keys & ambiguous:
                        ambiguous.update(keys)
            changed = len(ambiguous) > previous_size
        # A segment with competing allele calls is not definitive ref/alt support.
        # Retain all original observations in other_reads rather than picking one.
        uncertain_reads = []
        clean_reads = []
        for read in overlapping_reads:
            sa = getattr(read, "source_alignments", ())
            if any(key in ambiguous for key, _ in sa):
                uncertain_reads.append(read)
            else:
                clean_reads.append(read)
        overlapping_reads = clean_reads
    else:
        uncertain_reads = []

    ref_reads = []
    alt_reads = []
    other_reads = uncertain_reads
    for read in overlapping_reads:
        allele = read.allele
        if allele == ref:
            ref_reads.append(read)
        elif allele == alt:
            alt_reads.append(read)
        else:
            other_reads.append(read)
    return ref_reads, alt_reads, other_reads
