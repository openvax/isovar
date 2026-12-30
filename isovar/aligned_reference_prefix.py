"""Transfer local coding phase through observed, transcript-compatible alignments."""

from bisect import bisect_right
from functools import lru_cache
from itertools import accumulate

from .dna import reverse_complement_dna
from .variant_helpers import base0_interval_for_variant
from .variant_sequence import VariantSequence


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


class _ExonIntervalAdapter:
    __slots__ = ("exon_intervals",)

    def __init__(self, exon_intervals):
        self.exon_intervals = exon_intervals


@lru_cache(maxsize=4096)
def _cached_spliced_coordinates(exon_intervals, reverse):
    return SplicedCoordinates(_ExonIntervalAdapter(exon_intervals), reverse)


_UNMAPPED = object()


def _prefix_runs_from_spans(variant_sequence, reverse):
    """Extract ``(prefix, aligned_runs, last_unmapped)`` directly from disjoint spans (#1107).

    Returns ``None`` if the sequence has disputed placements or a custom
    ``aligned_positions`` override.
    """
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
        aligned_runs = []
        covered_end = 0
        last_unmapped = -1
        for s_lo, s_hi, delta in reversed(spans):
            if s_hi <= win_lo:
                break
            c_lo = s_lo if s_lo > win_lo else win_lo
            c_hi = s_hi if s_hi < seq_len else seq_len
            if c_lo >= c_hi:
                continue
            a = seq_len - c_hi
            b = seq_len - c_lo
            if a > covered_end:
                last_unmapped = a - 1
            covered_end = b
            if delta is not None:
                aligned_runs.append((a, b, c_lo + delta, c_hi + delta))
        if covered_end < prefix_len:
            last_unmapped = prefix_len - 1
        return ("runs", prefix, tuple(aligned_runs), last_unmapped)

    prefix = variant_sequence.prefix
    prefix_len = len(prefix)
    aligned_runs = []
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
            aligned_runs.append((c_lo, c_hi, c_lo + delta, c_hi + delta))
    if covered_end < prefix_len:
        last_unmapped = prefix_len - 1
    return ("runs", prefix, tuple(aligned_runs), last_unmapped)


def _prefix_mappings_for_sequence(variant_sequence, reverse):
    """Return cached prefix runs or per-base ``q_to_g`` for ``variant_sequence``, or ``None`` if disputed."""
    cached = getattr(variant_sequence, "_prefix_mapping_cache", None)
    if cached is not None and cached[0] == reverse:
        return cached[1]
    fast = _prefix_runs_from_spans(variant_sequence, reverse)
    if fast is not None:
        try:
            variant_sequence._prefix_mapping_cache = (reverse, fast)
        except AttributeError:
            pass
        return fast
    prefix = (
        reverse_complement_dna(variant_sequence.suffix)
        if reverse
        else variant_sequence.prefix
    )
    placements = variant_sequence.aligned_positions()
    prefix_len = len(prefix)
    if reverse:
        last = len(variant_sequence) - 1
        q_to_g = []
        for q in range(prefix_len):
            observed = placements[last - q]
            n_obs = len(observed)
            if n_obs > 1:
                result = None
                break
            q_to_g.append(observed[0] if n_obs == 1 else _UNMAPPED)
        else:
            result = ("bases", prefix, tuple(q_to_g), -1)
    else:
        q_to_g = []
        for q in range(prefix_len):
            observed = placements[q]
            n_obs = len(observed)
            if n_obs > 1:
                result = None
                break
            q_to_g.append(observed[0] if n_obs == 1 else _UNMAPPED)
        else:
            result = ("bases", prefix, tuple(q_to_g), -1)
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
    extracted = _prefix_mappings_for_sequence(variant_sequence, reverse)
    if extracted is None:
        return None
    mode, prefix, payload, last_unmapped = extracted
    prefix_len = len(prefix)
    reference = reference_context.sequence_before_variant_locus
    ref_len = len(reference)
    g_anchor, spliced_list = _spliced_coords_for_context(reference_context, reverse)
    if not spliced_list:
        return None

    codon = reference_context.offset_to_first_complete_codon
    codon_end = codon + 3
    check_start = reference_context.contains_start_codon
    first_result = None

    if mode == "runs":
        if not payload:
            return None
        for spliced in spliced_list:
            exons = spliced.exons
            n_exons = len(exons)
            starts = spliced.starts
            before = spliced.before
            total_len = before[-1]
            reference_start = spliced.boundary(g_anchor) - ref_len

            q_start = -1
            r_start = 0
            prev_r = -1
            n_pairs = 0
            mismatches = 0
            start_q0 = -1
            start_q_count = 0
            start_q_ok = True

            if not reverse:
                for a, _b, g_lo, g_hi in payload:
                    ex_i = bisect_right(starts, g_lo) - 1
                    if ex_i < 0:
                        ex_i = 0
                    while ex_i < n_exons:
                        ex_a, ex_b = exons[ex_i]
                        if ex_a >= g_hi:
                            break
                        if ex_b > g_lo:
                            ov_g0 = g_lo if g_lo > ex_a else ex_a
                            ov_g1 = g_hi if g_hi < ex_b else ex_b
                            ov_q0 = a + (ov_g0 - g_lo)
                            ov_q1 = a + (ov_g1 - g_lo)
                            r0 = before[ex_i] + (ov_g0 - ex_a) - reference_start
                            r1 = r0 + (ov_g1 - ov_g0)
                            if r0 < 0:
                                ov_q0 -= r0
                                r0 = 0
                            if r1 > ref_len:
                                ov_q1 -= r1 - ref_len
                                r1 = ref_len
                            if r0 < r1:
                                if q_start < 0:
                                    q_start = ov_q0
                                    r_start = r0
                                elif r0 <= prev_r:
                                    return None
                                prev_r = r1 - 1
                                seg_len = r1 - r0
                                n_pairs += seg_len
                                p_slice = prefix[ov_q0:ov_q1]
                                r_slice = reference[r0:r1]
                                if p_slice != r_slice:
                                    mismatches += sum(
                                        x != y for x, y in zip(p_slice, r_slice)
                                    )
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
                        ex_i += 1
            else:
                for a, _b, g_lo, g_hi in payload:
                    ex_i = bisect_right(starts, g_hi - 1) - 1
                    while ex_i >= 0:
                        ex_a, ex_b = exons[ex_i]
                        if ex_b <= g_lo:
                            break
                        if ex_a < g_hi:
                            ov_g0 = g_lo if g_lo > ex_a else ex_a
                            ov_g1 = g_hi if g_hi < ex_b else ex_b
                            ov_q0 = a + (g_hi - ov_g1)
                            ov_q1 = a + (g_hi - ov_g0)
                            r0 = total_len - before[ex_i] - (ov_g1 - ex_a) - reference_start
                            r1 = r0 + (ov_g1 - ov_g0)
                            if r0 < 0:
                                ov_q0 -= r0
                                r0 = 0
                            if r1 > ref_len:
                                ov_q1 -= r1 - ref_len
                                r1 = ref_len
                            if r0 < r1:
                                if q_start < 0:
                                    q_start = ov_q0
                                    r_start = r0
                                elif r0 <= prev_r:
                                    return None
                                prev_r = r1 - 1
                                seg_len = r1 - r0
                                n_pairs += seg_len
                                p_slice = prefix[ov_q0:ov_q1]
                                r_slice = reference[r0:r1]
                                if p_slice != r_slice:
                                    mismatches += sum(
                                        x != y for x, y in zip(p_slice, r_slice)
                                    )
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
                        ex_i -= 1

            if q_start < 0 or last_unmapped > q_start:
                return None
            mismatches += (prefix_len - q_start - n_pairs) + (ref_len - r_start - n_pairs)
            if check_start and r_start <= codon:
                if (
                    not start_q_ok
                    or start_q_count != 3
                    or prefix[start_q0:start_q0 + 3] != reference[codon:codon_end]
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

    q_to_g = payload
    unmapped = _UNMAPPED

    for spliced in spliced_list:
        exons = spliced.exons
        starts = spliced.starts
        before = spliced.before
        total_len = before[-1]
        reference_start = spliced.boundary(g_anchor) - ref_len

        ex_a = -1
        ex_b = -1
        ex_before = 0
        q_start = -1
        r_start = 0
        prev_r = -1
        n_pairs = 0
        mismatches = 0
        start_q0 = -1
        start_q_count = 0
        start_q_ok = True

        for q in range(prefix_len):
            g = q_to_g[q]
            if g is unmapped:
                if q_start >= 0:
                    return None
                continue
            if g is None:
                continue
            if ex_a <= g < ex_b:
                ex_offset = ex_before + g - ex_a
                r_tx = total_len - 1 - ex_offset if reverse else ex_offset
            else:
                i = bisect_right(starts, g) - 1
                if i < 0 or g >= exons[i][1]:
                    continue
                ex_a, ex_b = exons[i]
                ex_before = before[i]
                ex_offset = ex_before + g - ex_a
                r_tx = total_len - 1 - ex_offset if reverse else ex_offset

            r = r_tx - reference_start
            if 0 <= r < ref_len:
                if q_start < 0:
                    q_start = q
                    r_start = r
                    prev_r = r
                else:
                    if r <= prev_r:
                        return None
                    prev_r = r
                n_pairs += 1
                if prefix[q] != reference[r]:
                    mismatches += 1
                if check_start and codon <= r < codon_end:
                    if start_q_count == 0:
                        start_q0 = q
                    elif q != start_q0 + start_q_count:
                        start_q_ok = False
                    start_q_count += 1

        if q_start < 0:
            return None
        mismatches += (prefix_len - q_start - n_pairs) + (ref_len - r_start - n_pairs)
        if check_start and r_start <= codon:
            if (
                not start_q_ok
                or start_q_count != 3
                or prefix[start_q0:start_q0 + 3] != reference[codon:codon_end]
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
