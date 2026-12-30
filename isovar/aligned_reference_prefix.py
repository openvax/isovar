"""Transfer local coding phase through observed, transcript-compatible alignments."""

from __future__ import annotations

from bisect import bisect_right
from dataclasses import dataclass
from functools import lru_cache
from itertools import accumulate

from .dna import reverse_complement_dna
from .variant_helpers import base0_interval_for_variant
from .variant_sequence import VariantSequence


@dataclass(frozen=True, slots=True)
class AlignedPrefixRun:
    """Contiguous gapless alignment of ``prefix[query_start:query_end]`` to a genomic span.

    Intervals are zero-based and half-open with
    ``query_end - query_start == genomic_end - genomic_start > 0``.
    On positive-strand prefixes, ``prefix[query_start + k]`` maps to
    ``genomic_start + k``; on negative-strand prefixes, it maps to
    ``genomic_end - 1 - k``.
    """

    query_start: int
    query_end: int
    genomic_start: int
    genomic_end: int


@dataclass(frozen=True, slots=True)
class PrefixAlignment:
    """Transcript-oriented RNA prefix with its aligned genomic runs.

    Parameters
    ----------
    prefix : str
        RNA bases upstream of the variant in transcript 5' -> 3' orientation.
    runs : tuple of AlignedPrefixRun
        Non-overlapping aligned genomic runs in ascending ``query_start`` order.
        CIGAR insertions omit bases from ``runs`` without marking them unmapped.
    last_unmapped : int
        Largest query index in ``prefix`` with no read placement, or ``-1`` when
        every base in ``prefix`` is placed (either aligned or inserted).
    """

    prefix: str
    runs: tuple[AlignedPrefixRun, ...]
    last_unmapped: int


class SplicedCoordinates:
    """Strand-oriented transcript offsets of zero-based genomic coordinates.

    Parameters
    ----------
    transcript : object
        Supplies ``exon_intervals``: disjoint, one-based inclusive exons.
    reverse : bool
        Whether the transcript is on the negative strand.
    """

    def __init__(self, transcript, reverse):
        self.exons = sorted((a - 1, b) for a, b in transcript.exon_intervals)
        self.starts = [a for a, _ in self.exons]
        # Exonic bases before each exon; the last entry is the transcript length.
        self.before = list(accumulate((b - a for a, b in self.exons), initial=0))
        self.reverse = reverse

    def boundary(self, g):
        """Transcript offset of an interbase genomic coordinate.

        Parameters
        ----------
        g : int
            Zero-based interbase coordinate; exon edges, introns and
            insertion points are valid.

        Returns
        -------
        int
            Number of transcript bases upstream of the coordinate.
        """
        i = bisect_right(self.starts, g) - 1
        before = self.before[i] + min(g, self.exons[i][1]) - self.exons[i][0] if i >= 0 else 0
        return self.before[-1] - before if self.reverse else before

    def base(self, g):
        """Transcript offset of one genomic base.

        Parameters
        ----------
        g : int
            Zero-based genomic position.

        Returns
        -------
        int or None
            Offset of an exonic base; None for an intronic or flanking one.
        """
        i = bisect_right(self.starts, g) - 1
        if i < 0 or g >= self.exons[i][1]:
            return None
        before = self.before[i] + g - self.exons[i][0]
        return self.before[-1] - 1 - before if self.reverse else before

    def overlap_genomic_run(self, genomic_start: int, genomic_end: int):
        """Yield ``(run_offset, transcript_start, length)`` exon overlaps in transcript order.

        For a contiguous query run aligned to ``[genomic_start, genomic_end)``,
        yields each overlapping exonic segment in 5' -> 3' transcript orientation
        so positive- and negative-strand callers share one matching loop.

        Parameters
        ----------
        genomic_start : int
            Zero-based inclusive start of the genomic interval.
        genomic_end : int
            Zero-based exclusive end of the genomic interval.

        Yields
        ------
        tuple of (int, int, int)
            ``(run_offset, transcript_start, length)`` where ``run_offset`` is
            relative to the run's ``query_start`` in transcript orientation and
            ``transcript_start`` is the zero-based offset in spliced cDNA.
        """
        exons = self.exons
        starts = self.starts
        before = self.before
        if not self.reverse:
            n_exons = len(exons)
            ex_i = bisect_right(starts, genomic_start) - 1
            if ex_i < 0:
                ex_i = 0
            while ex_i < n_exons:
                ex_a, ex_b = exons[ex_i]
                if ex_a >= genomic_end:
                    break
                if ex_b > genomic_start:
                    ov_g0 = genomic_start if genomic_start > ex_a else ex_a
                    ov_g1 = genomic_end if genomic_end < ex_b else ex_b
                    yield (
                        ov_g0 - genomic_start,
                        before[ex_i] + (ov_g0 - ex_a),
                        ov_g1 - ov_g0,
                    )
                ex_i += 1
            return

        total_len = before[-1]
        ex_i = bisect_right(starts, genomic_end - 1) - 1
        while ex_i >= 0:
            ex_a, ex_b = exons[ex_i]
            if ex_b <= genomic_start:
                break
            if ex_a < genomic_end:
                ov_g0 = genomic_start if genomic_start > ex_a else ex_a
                ov_g1 = genomic_end if genomic_end < ex_b else ex_b
                yield (
                    genomic_end - ov_g1,
                    total_len - before[ex_i] - (ov_g1 - ex_a),
                    ov_g1 - ov_g0,
                )
            ex_i -= 1


class _ExonIntervalAdapter:
    __slots__ = ("exon_intervals",)

    def __init__(self, exon_intervals):
        self.exon_intervals = exon_intervals


@lru_cache(maxsize=4096)
def _cached_spliced_coordinates(exon_intervals, reverse):
    return SplicedCoordinates(_ExonIntervalAdapter(exon_intervals), reverse)


def _prefix_alignment_from_spans(
    variant_sequence: VariantSequence, reverse: bool
) -> PrefixAlignment | None:
    """Build a ``PrefixAlignment`` in O(#spans) from disjoint sequence spans."""
    if type(variant_sequence).aligned_positions is not VariantSequence.aligned_positions:
        return None
    spans, has_disputes = variant_sequence.aligned_position_spans()
    if has_disputes:
        return None

    if reverse:
        prefix = reverse_complement_dna(variant_sequence.suffix)
        prefix_len = len(prefix)
        seq_len = len(variant_sequence)
        win_lo = seq_len - prefix_len
        runs = []
        covered_end = 0
        last_unmapped = -1
        for s_lo, s_hi, delta in reversed(spans):
            if s_hi <= win_lo:
                break
            c_lo = s_lo if s_lo > win_lo else win_lo
            c_hi = s_hi if s_hi < seq_len else seq_len
            if c_lo >= c_hi:
                continue
            q_start = seq_len - c_hi
            q_end = seq_len - c_lo
            if q_start > covered_end:
                last_unmapped = q_start - 1
            covered_end = q_end
            if delta is not None:
                runs.append(AlignedPrefixRun(q_start, q_end, c_lo + delta, c_hi + delta))
        if covered_end < prefix_len:
            last_unmapped = prefix_len - 1
        return PrefixAlignment(prefix, tuple(runs), last_unmapped)

    prefix = variant_sequence.prefix
    prefix_len = len(prefix)
    runs = []
    covered_end = 0
    last_unmapped = -1
    for s_lo, s_hi, delta in spans:
        if s_lo >= prefix_len:
            break
        c_lo = s_lo if s_lo > 0 else 0
        c_hi = s_hi if s_hi < prefix_len else prefix_len
        if c_lo >= c_hi:
            continue
        if c_lo > covered_end:
            last_unmapped = c_lo - 1
        covered_end = c_hi
        if delta is not None:
            runs.append(AlignedPrefixRun(c_lo, c_hi, c_lo + delta, c_hi + delta))
    if covered_end < prefix_len:
        last_unmapped = prefix_len - 1
    return PrefixAlignment(prefix, tuple(runs), last_unmapped)


def _prefix_alignment_from_positions(
    variant_sequence, reverse: bool
) -> PrefixAlignment | None:
    """Build a ``PrefixAlignment`` from per-base ``aligned_positions()`` placements."""
    prefix = (
        reverse_complement_dna(variant_sequence.suffix)
        if reverse
        else variant_sequence.prefix
    )
    placements = variant_sequence.aligned_positions()
    prefix_len = len(prefix)
    last = len(variant_sequence) - 1

    runs: list[AlignedPrefixRun] = []
    last_unmapped = -1
    run_q0 = -1
    run_q1 = -1
    run_g0 = 0
    run_g1 = 0

    for q in range(prefix_len):
        observed = placements[last - q if reverse else q]
        n_obs = len(observed)
        if n_obs > 1:
            return None
        if n_obs == 0:
            if run_q0 >= 0:
                runs.append(AlignedPrefixRun(run_q0, run_q1, run_g0, run_g1))
                run_q0 = -1
            last_unmapped = q
            continue
        g = observed[0]
        if g is None:
            if run_q0 >= 0:
                runs.append(AlignedPrefixRun(run_q0, run_q1, run_g0, run_g1))
                run_q0 = -1
            continue
        if run_q0 >= 0 and run_q1 == q and (
            (g == run_g0 - 1) if reverse else (g == run_g1)
        ):
            run_q1 = q + 1
            if reverse:
                run_g0 = g
            else:
                run_g1 = g + 1
        else:
            if run_q0 >= 0:
                runs.append(AlignedPrefixRun(run_q0, run_q1, run_g0, run_g1))
            run_q0 = q
            run_q1 = q + 1
            run_g0 = g
            run_g1 = g + 1

    if run_q0 >= 0:
        runs.append(AlignedPrefixRun(run_q0, run_q1, run_g0, run_g1))
    return PrefixAlignment(prefix, tuple(runs), last_unmapped)


def extract_prefix_alignment(
    variant_sequence, reverse: bool
) -> PrefixAlignment | None:
    """Return cached ``PrefixAlignment`` for ``variant_sequence``, or ``None`` if disputed."""
    cached = getattr(variant_sequence, "_prefix_mapping_cache", None)
    if cached is not None and cached[0] == reverse:
        return cached[1]
    result = _prefix_alignment_from_spans(variant_sequence, reverse)
    if result is None:
        result = _prefix_alignment_from_positions(variant_sequence, reverse)
    try:
        variant_sequence._prefix_mapping_cache = (reverse, result)
    except AttributeError:
        pass
    return result


def _spliced_coords_for_context(reference_context, reverse):
    """Return deduplicated ``(g_anchor, tuple[SplicedCoordinates, ...])`` for ``reference_context``."""
    cached = getattr(reference_context, "_spliced_coords_cache", None)
    if cached is not None:
        return cached
    g_start, g_end = base0_interval_for_variant(reference_context.variant)
    g_anchor = g_end if reverse else g_start
    seen_exons = set()
    unique_spliced = []
    for transcript in reference_context.transcripts:
        exon_key = tuple((start, end) for start, end in transcript.exon_intervals)
        if exon_key in seen_exons:
            continue
        seen_exons.add(exon_key)
        unique_spliced.append(_cached_spliced_coordinates(exon_key, reverse))
    result = (g_anchor, tuple(unique_spliced))
    try:
        reference_context._spliced_coords_cache = result
    except AttributeError:
        pass
    return result


def aligned_reference_prefix(variant_sequence, reference_context):
    """Return RNA/reference prefixes, first-codon offset and edit distance.

    Only an observed aligned base can anchor the frame. Insertions consume RNA
    positions; deletions consume reference positions; annotated introns consume
    neither transcript positions nor phase (SAM v1.6 CIGAR semantics).

    Returns None for contradictory or missing alignment evidence. Callers must
    use the sequence-only compatibility path *only* when no reads have mappings.
    All offsets here are zero-based; genomic and query intervals are half-open.
    """
    reverse = reference_context.strand == "-"
    alignment = extract_prefix_alignment(variant_sequence, reverse)
    if alignment is None or not alignment.runs:
        return None

    prefix = alignment.prefix
    prefix_len = len(prefix)
    runs = alignment.runs
    last_unmapped = alignment.last_unmapped
    reference = reference_context.sequence_before_variant_locus
    ref_len = len(reference)
    g_anchor, spliced_list = _spliced_coords_for_context(reference_context, reverse)
    if not spliced_list:
        return None

    codon = reference_context.offset_to_first_complete_codon
    codon_end = codon + 3
    check_start = reference_context.contains_start_codon
    first_result = None

    for spliced in spliced_list:
        reference_start = spliced.boundary(g_anchor) - ref_len

        q_start = -1
        r_start = 0
        prev_r = -1
        n_pairs = 0
        mismatches = 0
        start_q0 = -1
        start_q_count = 0
        start_q_ok = True

        for run in runs:
            for run_offset, tx_start, seg_len in spliced.overlap_genomic_run(
                run.genomic_start, run.genomic_end
            ):
                ov_q0 = run.query_start + run_offset
                ov_q1 = ov_q0 + seg_len
                r0 = tx_start - reference_start
                r1 = r0 + seg_len
                if r0 < 0:
                    ov_q0 -= r0
                    r0 = 0
                if r1 > ref_len:
                    ov_q1 -= r1 - ref_len
                    r1 = ref_len
                if r0 >= r1:
                    continue

                if q_start < 0:
                    q_start = ov_q0
                    r_start = r0
                elif r0 <= prev_r:
                    return None
                prev_r = r1 - 1
                n_pairs += r1 - r0

                p_slice = prefix[ov_q0:ov_q1]
                r_slice = reference[r0:r1]
                if p_slice != r_slice:
                    mismatches += sum(x != y for x, y in zip(p_slice, r_slice))

                if check_start and r0 < codon_end and r1 > codon:
                    sc_r0 = r0 if r0 > codon else codon
                    sc_r1 = r1 if r1 < codon_end else codon_end
                    sc_q0 = ov_q0 + (sc_r0 - r0)
                    sc_len = sc_r1 - sc_r0
                    if start_q_count == 0:
                        start_q0 = sc_q0
                    elif sc_q0 != start_q0 + start_q_count:
                        start_q_ok = False
                    start_q_count += sc_len

        if q_start < 0 or last_unmapped > q_start:
            return None
        mismatches += (prefix_len - q_start - n_pairs) + (ref_len - r_start - n_pairs)
        if check_start and r_start <= codon:
            if (
                not start_q_ok
                or start_q_count != 3
                or prefix[start_q0 : start_q0 + 3] != reference[codon:codon_end]
            ):
                return None
            offset = start_q0 - q_start
        else:
            offset = (codon - r_start) % 3

        candidate = (prefix[q_start:], reference[r_start:], offset, mismatches)
        if first_result is None:
            first_result = candidate
        elif candidate != first_result:
            # A context may group several transcripts; never select one silently.
            return None
    return first_result
