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

from collections import Counter, defaultdict

from .common import groupby
from .logging import get_logger
from .allele_read import AlleleRead
from .read_identity import source_read_ids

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


# Flank quality-trimming geometry constants (#834).
_FLANK_OSCILLATION_RADIUS = 75
_FLANK_OSCILLATION_MIN_INTERIOR_DIPS = 7
_DANGLING_INDEL_MAX_TAIL = 12
_DANGLING_INDEL_MAX_REF_GAP = 20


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
        return start, end
    sliced = AlleleRead._slice_reference_blocks(reference_blocks, start, end)
    if not sliced:
        return start, end
    if trim_right:
        while len(sliced) >= 2:
            b_prev, b_last = sliced[-2], sliced[-1]
            if start + b_prev[1] < plen + alen:
                break
            q_gap = b_last[0] - b_prev[1]
            r_gap = b_last[2] - b_prev[3]
            block_len = b_last[1] - b_last[0]
            if (block_len <= _DANGLING_INDEL_MAX_TAIL
                    and ((q_gap > 0 and r_gap < _DANGLING_INDEL_MAX_REF_GAP)
                         or (0 < r_gap < _DANGLING_INDEL_MAX_REF_GAP))):
                end = start + b_prev[1]
                sliced = sliced[:-1]
            else:
                break
        if sliced and start + sliced[-1][1] < end and start + sliced[-1][1] >= plen + alen:
            end = start + sliced[-1][1]
    if trim_left:
        while len(sliced) >= 2:
            b_first, b_next = sliced[0], sliced[1]
            if start + b_next[0] > plen:
                break
            q_gap = b_next[0] - b_first[1]
            r_gap = b_next[2] - b_first[3]
            block_len = b_first[1] - b_first[0]
            if (block_len <= _DANGLING_INDEL_MAX_TAIL
                    and ((q_gap > 0 and r_gap < _DANGLING_INDEL_MAX_REF_GAP)
                         or (0 < r_gap < _DANGLING_INDEL_MAX_REF_GAP))):
                new_start = start + b_next[0]
                shift = new_start - start
                start = new_start
                sliced = tuple(
                    (qs - shift, qe - shift, rs, re)
                    for qs, qe, rs, re in sliced[1:]
                )
            else:
                break
        if sliced and sliced[0][0] > 0 and start + sliced[0][0] <= plen:
            start = start + sliced[0][0]
    return start, end


def trim_low_quality_flanks(allele_reads, min_flank_base_quality):
    """Trim low-quality flanking bases outward from the variant locus.

    Mirrors ``trim_N_nucleotides`` using per-base Phred qualities so low-quality
    read-end decay (e.g. Illumina Q2-Q9 tails or ONT Kit14 quality error bursts)
    does not fracture consensus read support or inflate unique assembly
    substrings.

    Two safeguards prevent truncation on nanopore data (#834):
    - When at least half of quality-bearing reads at the locus exhibit pervasive
      interior low-Q oscillations (7+ distinct dips within +/-75 bp that recover
      back to ``>= min_flank_base_quality``, typical of native ONT direct-RNA),
      outward single-base trimming is skipped so valid coding windows are not
      amputated.
    - Whenever a flank is trimmed at a low-Q base, the trim boundary is pulled
      back past any short dangling non-intron CIGAR indel block so shifted
      homopolymer tails cannot merge into clean candidates and poison
      ``aligned_reference_prefix``.

    The variant allele itself is never modified. Reads with ``quality_scores``
    unavailable (``None``) or whose flanking bases all meet the threshold are
    returned as the exact original objects.
    """
    reads = list(allele_reads)
    if not min_flank_base_quality or min_flank_base_quality <= 0:
        return reads
    q_read_count = 0
    oscillating_count = 0
    for read in reads:
        qualities = getattr(read, "quality_scores", None)
        if qualities is None:
            continue
        q_read_count += 1
        if (
            _count_interior_low_quality_dips(
                qualities, len(read.prefix), len(read.allele), min_flank_base_quality
            )
            >= _FLANK_OSCILLATION_MIN_INTERIOR_DIPS
        ):
            oscillating_count += 1
    if q_read_count > 0 and oscillating_count * 2 >= q_read_count:
        return reads

    trimmed = []
    for read in reads:
        qualities = getattr(read, "quality_scores", None)
        if qualities is None:
            trimmed.append(read)
            continue
        plen = len(read.prefix)
        alen = len(read.allele)
        slen = len(read.suffix)
        # Never erase flanks on reads whose variant allele itself fails the quality
        # threshold; doing so would turn a low-quality discordant read into a
        # vacuous empty-flank match against every candidate sequence.
        if any(
            q is not None and q < min_flank_base_quality
            for q in qualities[plen : plen + alen]
        ):
            trimmed.append(read)
            continue
        p_keep = 0
        for step in range(1, plen + 1):
            q = qualities[plen - step]
            if q is not None and q < min_flank_base_quality:
                break
            p_keep = step
        s_keep = 0
        for step in range(slen):
            q = qualities[plen + alen + step]
            if q is not None and q < min_flank_base_quality:
                break
            s_keep = step + 1
        if p_keep == 0 and s_keep == 0 and (plen > 0 or slen > 0):
            trimmed.append(read)
            continue
        start = plen - p_keep
        end = plen + alen + s_keep
        start, end = _trim_back_dangling_indel(
            read.reference_blocks,
            start,
            end,
            plen,
            alen,
            trim_left=(start > 0),
            trim_right=(end < len(read.sequence)),
        )
        p_keep = plen - start
        s_keep = end - (plen + alen)
        if p_keep == 0 and s_keep == 0 and (plen > 0 or slen > 0):
            trimmed.append(read)
            continue
        if start == 0 and end == len(read.sequence):
            trimmed.append(read)
            continue
        trimmed.append(AlleleRead(
            prefix=read.prefix[start:] if p_keep else "",
            allele=read.allele,
            suffix=read.suffix[:s_keep],
            name=read.name,
            source_read_count=read.source_read_count,
            reference_blocks=AlleleRead._slice_reference_blocks(
                read.reference_blocks, start, end
            ),
            splice_junctions=read.splice_junctions,
            compatible_transcript_ids=read.compatible_transcript_ids,
            source_alignments=read.source_alignments,
            source_alignment_paths=read.source_alignment_paths,
            source_read_views=read.source_read_views,
            quality_scores=qualities[start:end],
            source_allele_qualities=read.source_allele_qualities,
            is_secondary=getattr(read, "is_secondary", None),
        ))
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

    alleles_by_segment = defaultdict(set)
    for read in overlapping_reads:
        for key in source_read_ids(read):
            alleles_by_segment[key].add(read.allele)
    ambiguous = {key for key, alleles in alleles_by_segment.items() if len(alleles) > 1}
    # A collapsed consensus cannot attribute its allele to just one mate.
    # Keep every view of its component segments in the same uncertainty group.
    changed = True
    while ambiguous and changed:
        previous_size = len(ambiguous)
        for read in overlapping_reads:
            keys = source_read_ids(read)
            if keys & ambiguous:
                ambiguous.update(keys)
        changed = len(ambiguous) > previous_size
    # A segment with competing allele calls is not definitive ref/alt support.
    # Retain all original observations in other_reads rather than picking one.
    uncertain_reads = [r for r in overlapping_reads if source_read_ids(r) & ambiguous]
    overlapping_reads = [r for r in overlapping_reads if not source_read_ids(r) & ambiguous]

    reads_grouped_by_allele = group_reads_by_allele(overlapping_reads)
    ref_reads = reads_grouped_by_allele.get(ref, [])
    alt_reads = reads_grouped_by_allele.get(alt, [])
    other_reads = uncertain_reads
    for allele, allele_reads in reads_grouped_by_allele.items():
        if allele in {ref, alt}:
            continue
        other_reads.extend(allele_reads)
    return ref_reads, alt_reads, other_reads
