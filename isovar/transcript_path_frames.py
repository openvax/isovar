"""Conditional reading frames on observed RNA paths, shared across event types.

Placements and RNA sequence are observations supplied by the caller. Reference
transcripts supply coordinate-anchored frame hypotheses, never missing bases.
This module does not acquire reads, establish molecular linkage or measure
translation. All query and reference intervals are zero-based and half-open.
"""

from __future__ import annotations

from bisect import bisect_left
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass, replace
from functools import cached_property
from types import MappingProxyType
from typing import Literal, NamedTuple

from .fusion import FusionReference
from .genetic_code import standard_genetic_code
from .rna_path_geometry import Position, next_position, position_runs, reverse_position

PathPositions = Sequence[Position | None]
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
    def positions(self) -> tuple[Position, ...]:
        """Placed transcript bases, cached in transcript orientation."""
        reference = self.reference
        positions = [(reference.contig, base, reference.strand)
                     for start, end in reference.exons for base in range(start, end)]
        if reference.strand == "-":
            positions.reverse()
        return tuple(positions)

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

    def __reduce__(self):
        # Rebuild derived indexes; MappingProxyType is intentionally read-only
        # and is not itself pickleable.
        return type(self), (self.reference,)

    def junctions(self) -> set[tuple[Position, Position]]:
        """Return annotated exon joins in both path orientations."""
        pairs = set()
        for left, right in zip(self.positions, self.positions[1:]):
            if right != next_position(left):
                pairs.update({(left, right), (reverse_position(right), reverse_position(left))})
        return pairs


def exact_anchor_runs(sequence: str, positions: PathPositions, model: TranscriptPathModel) -> list[ExactAnchor]:
    """Find maximal exact, collinear sequence matches to one transcript."""
    if len(sequence) != len(positions):
        raise ValueError("Observed RNA needs one placement per base")
    runs: list[ExactAnchor] = []
    offsets, reference = model.offsets, model.reference.sequence
    # Keep the open run in local coordinates. Materialize one anchor per
    # run instead of allocating a replacement tuple for every matching base.
    start, origin = -1, 0
    for query, (base, position) in enumerate(zip(sequence, positions)):
        offset = offsets.get(position) if position is not None else None
        if offset is None or reference[offset] != base:
            if start >= 0:
                runs.append(ExactAnchor(start, query, origin))
                start = -1
        elif start < 0:
            start, origin = query, offset
        elif origin + query - start != offset:
            runs.append(ExactAnchor(start, query, origin))
            start, origin = query, offset
    if start >= 0:
        runs.append(ExactAnchor(start, len(sequence), origin))
    return runs

def retained_intron_departures(positions: PathPositions, model: TranscriptPathModel) -> dict[int, str]:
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


def _reading_from_anchor(sequence: str, positions: PathPositions, model: TranscriptPathModel,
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
    departure, substitutions = None, []
    for query in range(start, end):
        expected = offset + query - start
        if expected >= len(model.positions) or positions[query] not in (None, model.positions[expected]):
            departure = query
        elif sequence[query] != reference.sequence[expected]:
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
        sequence: str, positions: PathPositions, model: TranscriptPathModel, *,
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


def _assess_models(sequence: str, positions: PathPositions, models: Sequence[TranscriptPathModel],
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
    runs = position_runs(positions) if allow_retained_introns or len(models) > 1 else ()
    strands = {(contig, strand) for _, _, contig, _, _, strand in runs}
    for model in models:
        ref = model.reference
        if strands and (ref.contig, ref.strand) not in strands:
            yield TranscriptFrameAssessment(model, (), reason="no_sequence_anchor")
            continue
        anchors = tuple(anchor for anchor in exact_anchor_runs(sequence, positions, model)
                        if anchor.query_end - anchor.query_start >= min_anchor_bases)
        if not anchors:
            yield TranscriptFrameAssessment(model, anchors, reason="no_sequence_anchor")
            continue
        if ref.cds_start is None:
            yield TranscriptFrameAssessment(model, anchors, reason="CDS_unavailable")
            continue
        # Explicit junction relations take precedence over model-specific
        # readthrough. Never carry a retained intron over to a different model.
        permitted = (_departures_in_runs(runs, model) | departures
                     if allow_retained_introns else departures)
        readings: dict[int, PathFrameReading] = {}
        collinear: dict[int, PathFrameReading] = {}
        coding_anchors = other_departures = 0
        for anchor in anchors:
            reading = _reading_from_anchor(sequence, positions, model, anchor, min_anchor_bases)
            if reading is None:
                continue
            coding_anchors += 1
            reading = replace(reading, focal_coverage=_focal_coverage(reading, focal_interval))
            if reading.departure is None:
                _retain_longest(collinear, reading)
            elif reading.departure in permitted:
                reading = replace(reading, departure_relation=permitted[reading.departure])
                _retain_longest(readings, reading)
            else:
                other_departures += 1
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


def sv_frame_evidence(sequence: str, positions: PathPositions, departures: Mapping[int, str],
                      models: Sequence[TranscriptPathModel], min_anchor: int,
                      reference_peptides: set[str], lengths: Sequence[int],
                      *, allow_retained_introns: bool = False, normal_panel=None) -> dict:
    """Group translations across all anchored models; keep every alternative."""
    from .sv_rna_reconciliation import peptide_report

    groups, unresolved, reference_readings, other_departures = {}, [], [], 0
    panel = None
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
                if lengths:
                    if panel is None:
                        panel = normal_panel() if normal_panel is not None else reference_panel(models)
                    report = peptide_report(panel, sequence, positions, reading, lengths)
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
