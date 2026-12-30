"""Transfer local coding phase through observed, transcript-compatible alignments."""

from bisect import bisect_right
from functools import lru_cache
from itertools import accumulate

from .dna import reverse_complement_dna
from .variant_helpers import base0_interval_for_variant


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


def _prefix_mappings_for_sequence(variant_sequence, reverse):
    """Return ``(prefix, q_to_g_tuple)`` for ``variant_sequence``, or ``None`` if disputed."""
    cached = getattr(variant_sequence, "_prefix_mapping_cache", None)
    if cached is not None and cached[0] == reverse:
        return cached[1]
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
            result = (prefix, tuple(q_to_g))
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
            result = (prefix, tuple(q_to_g))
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
    prefix, q_to_g = extracted
    prefix_len = len(prefix)
    reference = reference_context.sequence_before_variant_locus
    ref_len = len(reference)
    g_anchor, spliced_list = _spliced_coords_for_context(reference_context, reverse)
    if not spliced_list:
        return None

    codon = reference_context.offset_to_first_complete_codon
    codon_end = codon + 3
    check_start = reference_context.contains_start_codon
    unmapped = _UNMAPPED
    first_result = None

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
