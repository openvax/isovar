"""Conditional reading frames on observed RNA paths, shared across event types.

Placements and RNA sequence are observations supplied by the caller. Reference
transcripts supply coordinate-anchored frame hypotheses, never missing bases.
This module does not acquire reads, establish molecular linkage or measure
translation. All query and reference intervals are zero-based and half-open.
"""

from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass, replace
from functools import cached_property
from types import MappingProxyType
from typing import Any, Literal, NamedTuple

from .fusion import FusionReference
from .genetic_code import standard_genetic_code
from .rna_path_geometry import PathPositions, Position, position_runs

PlacementSequence = Sequence[Position | None]
FocalCoverage = Literal[
    "not_assessed", "covered", "partially_covered", "upstream_of_frame_anchor",
    "after_stop", "beyond_observed_translation",
]


class ExactAnchor(NamedTuple):
    """A contiguous exact RNA/transcript match and its transcript offset."""

    query_start: int
    query_end: int
    transcript_start: int


@dataclass(frozen=True)
class TranscriptPathModel:
    """A versioned transcript with reusable immutable coordinate indexes.

    ``reference`` uses the existing FusionReference model shared with supplied
    ORFs. It currently validates standard genetic code 1 only. Positions follow
    transcript orientation; offsets map those positions back to cDNA indices.
    """

    reference: FusionReference

    def __post_init__(self) -> None:
        if not isinstance(self.reference, FusionReference):
            raise TypeError("A transcript path model requires a FusionReference")

    @cached_property
    def positions(self) -> PathPositions:
        """Placed transcript bases, cached in transcript orientation with precomputed runs."""
        reference = self.reference
        contig = reference.contig
        strand = reference.strand
        positions = [(contig, base, strand)
                     for start, end in reference.exons for base in range(start, end)]
        runs = []
        q = 0
        if strand == "-":
            positions.reverse()
            for start, end in reversed(reference.exons):
                length = end - start
                if length <= 0:
                    continue
                if runs and runs[-1][3] == end:
                    prev = runs[-1]
                    runs[-1] = (prev[0], q + length, contig, start, prev[4], strand)
                else:
                    runs.append((q, q + length, contig, start, end, strand))
                q += length
        else:
            for start, end in reference.exons:
                length = end - start
                if length <= 0:
                    continue
                if runs and runs[-1][4] == start:
                    prev = runs[-1]
                    runs[-1] = (prev[0], q + length, contig, prev[3], end, strand)
                else:
                    runs.append((q, q + length, contig, start, end, strand))
                q += length
        return PathPositions(positions, runs)

    @cached_property
    def offsets(self) -> Mapping[Position, int]:
        """Read-only genomic placement to transcript-offset lookup."""
        return MappingProxyType({position: index for index, position in enumerate(self.positions)})

    @cached_property
    def protein(self) -> str | None:
        """Supplied reference CDS translation, or None for an absent CDS."""
        reference = self.reference
        return None if reference.cds_start is None else standard_genetic_code.translate(
            reference.sequence[reference.cds_start:reference.cds_end], first_codon_is_start=True)[0]

    @cached_property
    def splice_donors(self) -> tuple[int, ...]:
        """Last exonic bases before introns, in ascending genomic order."""
        exons = self.reference.exons
        return tuple(end - 1 if self.reference.strand == "+" else start
                     for (_, end), (start, _) in zip(exons, exons[1:]) if start > end)

    @cached_property
    def exon_index(self) -> tuple[tuple[int, ...], tuple[int, ...], tuple[int, ...]]:
        """Sorted exon starts, ends, and corresponding transcript cDNA offsets."""
        exons = self.reference.exons
        starts = tuple(start for start, _ in exons)
        ends = tuple(end for _, end in exons)
        offsets = [0] * len(exons)
        cursor = 0
        if self.reference.strand == "+":
            for i, (start, end) in enumerate(exons):
                offsets[i] = cursor
                cursor += end - start
        else:
            for i in range(len(exons) - 1, -1, -1):
                start, end = exons[i]
                offsets[i] = cursor
                cursor += end - start
        return starts, ends, tuple(offsets)

    def __reduce__(self):
        # Rebuild derived indexes; MappingProxyType is intentionally read-only
        # and is not itself pickleable.
        return type(self), (self.reference,)

    def junctions(self) -> set[tuple[Position, Position]]:
        """Return annotated exon joins in both path orientations."""
        return set(self.reference.junctions)


def exact_anchor_runs(
    sequence: str,
    positions: PlacementSequence,
    model: TranscriptPathModel,
    *,
    runs=None,
) -> list[ExactAnchor]:
    """Find maximal exact, collinear sequence matches to one transcript."""
    if len(sequence) != len(positions):
        raise ValueError("Observed RNA needs one placement per base")
    ref = model.reference
    ref_contig, ref_strand, ref_seq = ref.contig, ref.strand, ref.sequence
    exon_starts, exon_ends, exon_offsets = model.exon_index
    if runs is None:
        runs = position_runs(positions)
    anchors: list[ExactAnchor] = []
    cur_start = -1
    cur_end = -1
    cur_origin = 0
    for q0, q1, contig, low, high, strand in runs:
        if contig != ref_contig or strand != ref_strand:
            continue
        idx_lo = bisect_right(exon_ends, low)
        idx_hi = bisect_left(exon_starts, high)
        if idx_lo >= idx_hi:
            continue
        exon_order = range(idx_lo, idx_hi) if strand == "+" else range(idx_hi - 1, idx_lo - 1, -1)
        for k in exon_order:
            e_start = exon_starts[k]
            e_end = exon_ends[k]
            a = low if low > e_start else e_start
            b = high if high < e_end else e_end
            if a >= b:
                continue
            span = b - a
            if strand == "+":
                q_a = q0 + (a - low)
                t_a = exon_offsets[k] + (a - e_start)
            else:
                q_a = q0 + (high - b)
                t_a = exon_offsets[k] + (e_end - b)
            q_b = q_a + span
            if sequence[q_a:q_b] == ref_seq[t_a:t_a + span]:
                if cur_start >= 0 and cur_end == q_a and cur_origin + (q_a - cur_start) == t_a:
                    cur_end = q_b
                else:
                    if cur_start >= 0:
                        anchors.append(ExactAnchor(cur_start, cur_end, cur_origin))
                    cur_start, cur_end, cur_origin = q_a, q_b, t_a
            else:
                for step in range(span):
                    q_pos = q_a + step
                    t_pos = t_a + step
                    if sequence[q_pos] == ref_seq[t_pos]:
                        if cur_start >= 0 and cur_end == q_pos and cur_origin + (q_pos - cur_start) == t_pos:
                            cur_end = q_pos + 1
                        else:
                            if cur_start >= 0:
                                anchors.append(ExactAnchor(cur_start, cur_end, cur_origin))
                            cur_start, cur_end, cur_origin = q_pos, q_pos + 1, t_pos
                    elif cur_start >= 0:
                        anchors.append(ExactAnchor(cur_start, cur_end, cur_origin))
                        cur_start = -1
    if cur_start >= 0:
        anchors.append(ExactAnchor(cur_start, cur_end, cur_origin))
    return anchors

def retained_intron_departures(positions: PlacementSequence, model: TranscriptPathModel) -> dict[int, str]:
    """Find observed genomic continuations across this model's exon ends.

    The model would splice to its next exon, but the observed RNA instead
    continues into the intervening intron on the same strand. This is a path
    interpretation relative to one model, not a mature-isoform/causation claim.
    Unplaced sequence, terminal extensions and genomic jumps do not qualify.
    """
    return _departures_in_runs(position_runs(positions), model)


def _departures_in_runs(runs, model: TranscriptPathModel) -> dict[int, str]:
    """A donor and its next genomic base must lie in the same observed run."""
    departures = {}
    donors = model.splice_donors
    for begin, end, contig, low, high, strand in runs:
        if (contig, strand) != (model.reference.contig, model.reference.strand):
            continue
        for donor in donors[bisect_left(donors, low):bisect_left(donors, high)]:
            offset = begin + (donor - low if strand == "+" else high - 1 - donor) + 1
            if offset < end:
                departures[offset] = "retained_intron_entry"
    return departures


@dataclass(frozen=True)
class PathFrameReading:
    """One conditional coding frame over supplied, observed RNA sequence.

    ``translation_end`` includes an observed stop codon when present; amino
    acids exclude it. ``complete_5prime`` means the observed anchor includes
    the supplied CDS start, not that initiation was measured. ``departure``
    is the first positional departure from that model. Substitutions keep the
    frame. ``focal_coverage`` concerns only a caller-supplied allele interval.
    """

    translation_start: int
    translation_end: int
    amino_acids: str
    ends_with_stop_codon: bool
    complete_5prime: bool
    reference_start: int
    departure: int | None
    departure_relation: str | None
    substitutions: tuple[int, ...]
    anchors: tuple[ExactAnchor, ...]
    focal_coverage: FocalCoverage = "not_assessed"


@dataclass(frozen=True)
class TranscriptFrameAssessment:
    """Frame outcomes for one model; ordinary and departing paths stay distinct."""

    model: TranscriptPathModel
    anchors: tuple[ExactAnchor, ...]
    readings: tuple[PathFrameReading, ...] = ()
    collinear_readings: tuple[PathFrameReading, ...] = ()
    other_departures: int = 0
    reason: Literal["no_sequence_anchor", "CDS_unavailable", "no_coding_anchor"] | None = None


def _focal_coverage(reading: PathFrameReading, interval: tuple[int, int] | None) -> FocalCoverage:
    if interval is None:
        return "not_assessed"
    start, end = interval
    if start == end:
        # A deletion boundary requires translated RNA on both sides.
        covered = reading.translation_start < start < reading.translation_end
    else:
        covered = reading.translation_start <= start < end <= reading.translation_end
    if covered:
        return "covered"
    if end <= reading.translation_start:
        return "upstream_of_frame_anchor"
    if start >= reading.translation_end:
        return "after_stop" if reading.ends_with_stop_codon else "beyond_observed_translation"
    return "partially_covered"


def _reading_from_anchor(sequence: str, positions: PlacementSequence, model: TranscriptPathModel,
                         anchor: ExactAnchor, minimum: int) -> PathFrameReading | None:
    reference = model.reference
    assert reference.cds_start is not None and reference.cds_end is not None
    query_start, query_end, transcript_start = anchor
    low = max(query_start, query_start + reference.cds_start - transcript_start)
    high = min(query_end, query_start + reference.cds_end - 3 - transcript_start)
    if high - low < minimum:
        return None
    start = low + (reference.cds_start - (transcript_start + low - query_start)) % 3
    offset = transcript_start + start - query_start
    protein, stop = standard_genetic_code.translate(sequence[start:], first_codon_is_start=offset == reference.cds_start)
    end = start + 3 * (len(protein) + stop)
    # ``[start, min(end, query_end))`` is already guaranteed an exact collinear match
    # to ``model`` from ``exact_anchor_runs``; start scanning after ``query_end``.
    model_positions = model.positions
    ref_sequence = reference.sequence
    n_model = len(model_positions)
    scan_start = end if query_end >= end else (query_end if query_end > start else start)
    departure, substitutions = None, []
    if scan_start < end:
        limit = min(end, start + n_model - offset)
        t_scan = offset + scan_start - start
        t_limit = offset + limit - start
        if (
            scan_start < limit
            and sequence[scan_start:limit] == ref_sequence[t_scan:t_limit]
            and positions[scan_start:limit] == model_positions[t_scan:t_limit]
        ):
            if limit < end:
                departure = limit
        else:
            for query in range(scan_start, end):
                expected = offset + query - start
                if expected >= n_model or positions[query] not in (None, model_positions[expected]):
                    departure = query
                elif sequence[query] != ref_sequence[expected]:
                    if positions[query] is None:
                        departure = query
                    else:
                        substitutions.append(query)
                if departure is not None:
                    break
    return PathFrameReading(start, end, protein, bool(stop), offset == reference.cds_start,
                            offset, departure, None, tuple(substitutions), (anchor,))


def _retain_longest(readings: dict[int, PathFrameReading], reading: PathFrameReading) -> None:
    """Reads in one frame ending at the same codon share their longest context."""
    previous = readings.get(reading.translation_end)
    if previous is None:
        readings[reading.translation_end] = reading
        return
    longest = reading if reading.translation_start < previous.translation_start else previous
    readings[reading.translation_end] = replace(longest, anchors=previous.anchors + reading.anchors)


def assess_transcript_path(
        sequence: str, positions: PlacementSequence, model: TranscriptPathModel, *,
        min_anchor_bases: int = 12, permitted_departures: Mapping[int, str] | None = None,
        allow_retained_introns: bool = False,
        focal_interval: tuple[int, int] | None = None) -> TranscriptFrameAssessment:
    """Transfer a supplied CDS frame downstream over an observed RNA path.

    Parameters
    ----------
    sequence : str
        Uppercase observed RNA represented with DNA bases. No reference fill.
    positions : sequence of (contig, position, strand) or None
        One placement per nucleotide, in the path's 5-prime to 3-prime order.
        None means unplaced, not proof of a genomic or transcript match.
    model : TranscriptPathModel
        Explicit versioned transcript and reusable coordinate index.
    min_anchor_bases : int
        Minimum exact collinear coding match, at least one codon.
    permitted_departures : mapping of int to str, optional
        Query offsets whose observed departure has been assessed by the caller,
        such as an SV junction or a literal indel. Other departures are counted
        separately and cannot produce a supported reading.
    allow_retained_introns : bool
        Also permit observed exon-to-intron continuations relative to this model.
    focal_interval : pair of int, optional
        An already established allele's query interval. A deletion is an empty
        boundary. Each reading reports whether the allele lies in translation,
        after a stop, or outside the observed frame. This does not establish
        allele causation, phase, or a changed protein by itself.
    """
    return next(_assess_models(sequence, positions, (model,), min_anchor_bases,
                               permitted_departures, allow_retained_introns, focal_interval))


def _assess_models(sequence: str, positions: PlacementSequence, models: Sequence[TranscriptPathModel],
                   min_anchor_bases: int, permitted_departures: Mapping[int, str] | None,
                   allow_retained_introns: bool, focal_interval: tuple[int, int] | None
                   ) -> Iterator[TranscriptFrameAssessment]:
    """Validate and index a single observed path once across transcript models."""
    if len(sequence) != len(positions) or not sequence or set(sequence) - set("ACGT"):
        raise ValueError("Observed RNA needs explicit uppercase A/C/G/T bases and one placement per base")
    if any(position is not None and (not isinstance(position, tuple) or len(position) != 3 or
            not isinstance(position[0], str) or not position[0] or type(position[1]) is not int or
            position[1] < 0 or position[2] not in ("+", "-")) for position in positions):
        raise ValueError("Each placement needs a contig, nonnegative position and +/- strand")
    if type(min_anchor_bases) is not int or min_anchor_bases < 3:
        raise ValueError("A frame anchor needs at least three bases")
    if type(allow_retained_introns) is not bool:
        raise ValueError("allow_retained_introns must be a boolean")
    if focal_interval is not None and (len(focal_interval) != 2 or
            any(type(value) is not int for value in focal_interval) or
            not 0 <= focal_interval[0] <= focal_interval[1] <= len(sequence)):
        raise ValueError("The focal interval must lie within the observed RNA")
    departures = dict(permitted_departures or {})
    if any(type(offset) is not int or not 0 <= offset < len(sequence) or not isinstance(relation, str) or not relation
           for offset, relation in departures.items()):
        raise ValueError("Permitted departures need valid query offsets and nonempty relations")
    runs = position_runs(positions)
    strands = {(contig, strand) for _, _, contig, _, _, strand in runs}
    for model in models:
        ref = model.reference
        if strands and (ref.contig, ref.strand) not in strands:
            yield TranscriptFrameAssessment(model, (), reason="no_sequence_anchor")
            continue
        anchors = tuple(anchor for anchor in exact_anchor_runs(sequence, positions, model, runs=runs)
                        if anchor.query_end - anchor.query_start >= min_anchor_bases)
        if not anchors:
            yield TranscriptFrameAssessment(model, anchors, reason="no_sequence_anchor")
            continue
        if ref.cds_start is None:
            yield TranscriptFrameAssessment(model, anchors, reason="CDS_unavailable")
            continue
        assert ref.cds_end is not None
        # Explicit junction relations take precedence over model-specific
        # readthrough. Never carry a retained intron over to a different model.
        permitted = (_departures_in_runs(runs, model) | departures
                     if allow_retained_introns else departures)
        readings: dict[int, PathFrameReading] = {}
        collinear: dict[int, PathFrameReading] = {}
        coding_anchors = other_departures = 0
        # Collinear anchors split only by substitutions share the exact same
        # translation frame, stop, and departure as the earliest anchor covering
        # them; skip redundant translation and departure scans on long reads.
        covered_diagonals: dict[int, tuple[int, int, PathFrameReading, str]] = {}
        for anchor in anchors:
            low = max(anchor.query_start, anchor.query_start + ref.cds_start - anchor.transcript_start)
            high = min(anchor.query_end, anchor.query_start + ref.cds_end - 3 - anchor.transcript_start)
            if high - low < min_anchor_bases:
                continue
            a_start = low + (ref.cds_start - (anchor.transcript_start + low - anchor.query_start)) % 3
            a_offset = anchor.transcript_start + a_start - anchor.query_start
            diag = a_offset - a_start
            prev_entry = covered_diagonals.get(diag)
            if prev_entry is not None and prev_entry[0] <= a_start < prev_entry[1]:
                coding_anchors += 1
                prev_reading, bucket = prev_entry[2], prev_entry[3]
                if bucket == "collinear":
                    existing = collinear[prev_reading.translation_end]
                    collinear[prev_reading.translation_end] = replace(
                        existing, anchors=existing.anchors + (anchor,)
                    )
                elif bucket == "permitted":
                    existing = readings[prev_reading.translation_end]
                    readings[prev_reading.translation_end] = replace(
                        existing, anchors=existing.anchors + (anchor,)
                    )
                else:
                    other_departures += 1
                continue
            reading = _reading_from_anchor(sequence, positions, model, anchor, min_anchor_bases)
            if reading is None:
                continue
            coding_anchors += 1
            reading = replace(reading, focal_coverage=_focal_coverage(reading, focal_interval))
            limit = reading.departure if reading.departure is not None else reading.translation_end
            if reading.departure is None:
                _retain_longest(collinear, reading)
                covered_diagonals[diag] = (reading.translation_start, limit, reading, "collinear")
            elif reading.departure in permitted:
                reading = replace(reading, departure_relation=permitted[reading.departure])
                _retain_longest(readings, reading)
                covered_diagonals[diag] = (reading.translation_start, limit, reading, "permitted")
            else:
                other_departures += 1
                covered_diagonals[diag] = (reading.translation_start, limit, reading, "other")
        yield TranscriptFrameAssessment(
            model, anchors, tuple(sorted(readings.values(), key=lambda reading: reading.translation_start)),
            tuple(sorted(collinear.values(), key=lambda reading: reading.translation_start)), other_departures,
            None if coding_anchors else "no_coding_anchor")


def _legacy_readings(assessment: TranscriptFrameAssessment) -> dict | None:
    """Adapt the shared typed result to the existing SV grouping contract."""
    if assessment.reason == "no_sequence_anchor":
        return None
    anchors = [list(anchor) for anchor in assessment.anchors]
    if assessment.reason:
        return dict(reason=assessment.reason, anchors=anchors)
    return dict(readings=[dict(
        translation_start=reading.translation_start, translation_end=reading.translation_end,
        amino_acids=reading.amino_acids, ends_with_stop_codon=reading.ends_with_stop_codon,
        complete_5prime=reading.complete_5prime, departure=reading.departure,
        departure_relation=reading.departure_relation,
        substitutions=list(reading.substitutions), anchors=[list(anchor) for anchor in reading.anchors])
        for reading in assessment.readings], reference_reading=bool(assessment.collinear_readings),
        other_departures=assessment.other_departures, anchors=anchors)


def reference_panel(models):
    """Index the declared mRNAs and coding intervals once for translated SV paths."""
    from varcode import RealizedTranscriptProduct
    from varcode.product_comparison import NormalPanel

    products = []
    for model in models:
        ref = model.reference
        products.append(RealizedTranscriptProduct(
            ref, ref.sequence, model.protein,
            evidence=dict(base_origins=tuple((c, p + 1, strand) for c, p, strand in model.positions),
                          start_codon_offset=ref.cds_start,
                          protein_completeness="start_to_stop" if model.protein else None)))
    return NormalPanel(tuple(products))


def sv_frame_evidence(sequence: str, positions: PlacementSequence, departures: Mapping[int, str],
                      models: Sequence[TranscriptPathModel], min_anchor: int,
                      reference_peptides: set[str], lengths: Sequence[int],
                      *, allow_retained_introns: bool = False, normal_panel=None,
                      peptide_cache: dict | None = None) -> dict:
    """Group translations across all anchored models; keep every alternative."""
    from .sv_rna_reconciliation import peptide_report

    groups, unresolved, reference_readings, other_departures = {}, [], [], 0
    panel = None
    path_origins = None
    lengths_tuple = tuple(lengths)
    for assessment in _assess_models(sequence, positions, models, min_anchor, departures,
                                     allow_retained_introns, None):
        result = _legacy_readings(assessment)
        if result is None:
            continue
        reference = assessment.model.reference
        if "reason" in result:
            unresolved.append(dict(transcript_id=reference.transcript_id, annotation=reference.annotation,
                                   reason=result["reason"], anchors=result["anchors"]))
            continue
        if result["reference_reading"]:
            reference_readings.append(reference.transcript_id)
        other_departures += result["other_departures"]
        for reading in result["readings"]:
            key = (reading["translation_start"], reading["amino_acids"], reading["ends_with_stop_codon"])
            if key not in groups:
                protein = reading["amino_acids"]
                groups[key] = dict(
                    translation_start=reading["translation_start"], translation_end=reading["translation_end"],
                    amino_acids=protein, ends_with_stop_codon=reading["ends_with_stop_codon"],
                    transcript_ids=[], frame_evidence=[], competing_noncoding_models=[],
                    candidate_peptides=[], peptide_novelty="absent_from_supplied_reference_proteins",
                    translation_observed=False)
                if lengths_tuple:
                    cached_report: dict[str, Any] | None = None
                    cache_key = None
                    if peptide_cache is not None:
                        cache_key = (sequence, positions, reading["translation_start"], protein, lengths_tuple)
                        cached_report = peptide_cache.get(cache_key)
                    report: dict[str, Any]
                    if cached_report is not None:
                        report = {
                            "candidate_peptides": list(cached_report["candidate_peptides"]),
                            "novel_junctions": list(cached_report["novel_junctions"]),
                            "ambiguous_junctions": list(cached_report["ambiguous_junctions"]),
                            "novel_residues": [list(i) for i in cached_report["novel_residues"]],
                            "ambiguous_residues": [list(i) for i in cached_report["ambiguous_residues"]],
                        }
                    else:
                        if panel is None:
                            panel = normal_panel() if normal_panel is not None else reference_panel(models)
                        if path_origins is None:
                            path_origins = tuple((p[0], p[1] + 1, p[2]) if p else None for p in positions)
                        raw_report = peptide_report(panel, sequence, positions, reading, lengths_tuple, origins=path_origins)
                        if peptide_cache is not None and cache_key is not None:
                            peptide_cache[cache_key] = raw_report
                            report = {
                                "candidate_peptides": list(raw_report["candidate_peptides"]),
                                "novel_junctions": list(raw_report["novel_junctions"]),
                                "ambiguous_junctions": list(raw_report["ambiguous_junctions"]),
                                "novel_residues": [list(i) for i in raw_report["novel_residues"]],
                                "ambiguous_residues": [list(i) for i in raw_report["ambiguous_residues"]],
                            }
                        else:
                            report = raw_report
                    if reference_peptides:
                        report["candidate_peptides"] = [p for p in report["candidate_peptides"]
                                                        if p["sequence"] not in reference_peptides]
                    groups[key].update(report)
            groups[key]["transcript_ids"].append(reference.transcript_id)
            groups[key]["frame_evidence"].append(dict(
                transcript_id=reference.transcript_id, annotation=reference.annotation,
                basis="exact_collinear_CDS_anchor", anchors=reading["anchors"],
                departure=reading["departure"],
                departure_relation=reading["departure_relation"] or departures[reading["departure"]],
                frame_preserving_substitutions=reading["substitutions"],
                complete_5prime=reading["complete_5prime"],
                upstream_frame_assumed=not reading["complete_5prime"]))
    translations = sorted(groups.values(), key=lambda g: (g["translation_start"], g["amino_acids"]))
    for translation in translations:
        translation["departure_relations"] = sorted({e["departure_relation"] for e in translation["frame_evidence"]})
        translation["complete_5prime"] = any(e["complete_5prime"] for e in translation["frame_evidence"])
        # A noncoding model matching the same frame-anchor sequence is an
        # alternative explanation, not permission to drop the protein.
        spans = [a for e in translation["frame_evidence"] for a in e["anchors"]]
        translation["competing_noncoding_models"] = sorted(
            u["transcript_id"] for u in unresolved
            if any(a[0] < s[1] and s[0] < a[1] for a in u["anchors"] for s in spans))
    if not translations:
        # An exact coding anchor whose every reading leaves the model at an
        # indel or error is still a gene anchor, not the absence of one.
        status = ("reference_protein_only" if reference_readings else "unresolved" if unresolved
                  else "departs_elsewhere_only" if other_departures else "no_gene_anchor")
    elif len(translations) == 1 and not translations[0]["competing_noncoding_models"]:
        status = "translated"
    else:
        status = "ambiguous"
    return dict(frame_status=status, translations=translations, unresolved_models=unresolved,
                reference_readings=sorted(reference_readings), readings_departing_elsewhere=other_departures)
