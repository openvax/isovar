"""Transcript-wide translation initiation site (TIS) selection and RNA evidence."""

from __future__ import annotations

import csv
from collections.abc import Iterable, Iterator, Sequence
from dataclasses import dataclass, field, replace
from typing import Any, TextIO

try:
    from orfdata.translation_initiation import (
        CandidateStart,
        CoordinateMap,
        InitiationAssessment,
        InitiationComparison,
        SiteScorer,
        TranscriptInput,
        compare_start_sites,
        predict_start_sites,
    )
except ImportError:  # pragma: no cover - fallback for orfdata < 0.87
    from orfdata.models import (
        CandidateStart,
        CoordinateMap,
        InitiationAssessment,
        InitiationComparison,
        SiteScorer,
        TranscriptInput,
        assess_initiation as predict_start_sites,
        compare_initiation as compare_start_sites,
    )
from varcode import RealizedTranscriptProduct

from .genetic_code import genetic_code_by_id
from .orf_start import initiation_prediction
from .rna_path_geometry import path_positions
from .sv_rna_path_support import PathMatch, interval_spots


@dataclass(frozen=True, slots=True)
class RNAInitiation:
    """Shared ORF model on one observed path, with optional paired interpretation.

    Use selection for the leading start, frame preservation and canonical
    output. The assessment retains every proposed site on the observed path.
    Check status before interpreting an unpaired or unassessed result.
    """

    path: dict = field(repr=False)
    status: str
    assessment: InitiationAssessment | None = field(default=None, repr=False)
    comparison: InitiationComparison | None = field(default=None, repr=False)
    observed_product: RealizedTranscriptProduct | None = field(default=None, repr=False)
    reference: RealizedTranscriptProduct | None = field(default=None, repr=False)

    @property
    def selection(self) -> InitiationComparison | InitiationAssessment | None:
        """Return paired conclusions when available, otherwise the path model."""
        return self.comparison or self.assessment

    def ranked_candidates(self, coding_interval: tuple[int, int] | None = None) -> Iterator[CandidateStart]:
        """Yield candidates in ORFdata order, optionally encoding a required window.

        Parameters
        ----------
        coding_interval : pair of int, optional
            Half-open window that must be contained in translated codons.
            An empty join needs coding bases on both sides. Neither the stop
            nor an incomplete trailing codon contributes coding bases.

        Yields
        ------
        CandidateStart
            Possible starts including ORFs with incomplete ends. Stop and
            ambiguous anchor triplets remain in the model for comparison.
        """
        if self.assessment is None:
            return
        if coding_interval is not None:
            a, b = coding_interval
            if not 0 <= a <= b <= self.assessment.transcript.length:
                raise ValueError("Coding interval outside observed path")
        candidates = {c.start_offset: c for c in self.assessment.candidates}
        for rank in self.assessment.ranked_candidates:
            site = candidates[rank.start_offset]
            if not site.aa_length or set(site.codon) - set("ACGT"):
                continue
            # ORFdata retains a destroyed CDS anchor for comparison. Its
            # presence alone cannot turn an arbitrary triplet into a start.
            if (site.codon_class == "other_supported" and not site.support
                    and site.start_offset not in self.assessment.transcript.supported_non_aug_offsets):
                continue
            if coding_interval is not None:
                start, end = site.start_offset, site.start_offset + site.aa_length * 3
                if not (start < a < end if a == b else start <= a and b <= end):
                    continue
            yield site

    def evidence(self, coding_interval: tuple[int, int] | None = None) -> Iterator[dict]:
        """Measure sites in path order without revisiting the BAM.

        Parameters
        ----------
        coding_interval : pair of int, optional
            Same window as in ranked_candidates. Whole-path ranks are preserved.

        Yields
        ------
        dict
            Exact RNA support with ORFdata candidate and rank records attached.
        """
        if self.assessment is None:
            return
        sites = {s.start_offset: s for s in self.ranked_candidates(coding_interval)}
        ranks = {r.start_offset: r for r in self.assessment.ranked_candidates}
        offsets = ((s.start_offset, s.stop_offset) for s in sites.values())
        table = self.assessment.transcript.translation_table
        for row in rna_initiation_evidence(self.path, offsets, translation_table=table):
            yield dict(row, candidate=sites[row["start"]], ranking=ranks[row["start"]])

    def compare_products(self, starts: Iterable[int], *, predictions=(), normals=(), peptide_lengths=(9,)):
        """Translate nominated sites and compare products through Varcode.

        Parameters
        ----------
        starts : iterable of int
            Candidate offsets in observed path coordinates.
        predictions : iterable of RealizedTranscriptProduct
            DNA predictions to include after the conditional RNA products.
            Use the returned protein groups to find agreements.
        normals : iterable of RealizedTranscriptProduct
            Additional compatible isoforms or haplotypes beyond the reference.
        peptide_lengths : iterable of int
            Requested peptide sizes for the normal panel.

        Returns
        -------
        varcode.ProductComparison
            Conditional protein differences. Initiation and expression
            conclusions remain available even without novel peptides.
        """
        from varcode import compare_transcript_products

        if self.observed_product is None or self.reference is None:
            raise ValueError("Product comparison requires a reference product")
        sites = {s.start_offset: s for s in self.ranked_candidates()}
        products = []
        for start in dict.fromkeys(starts):
            if start not in sites:
                raise ValueError(f"No candidate at path offset {start}")
            products.append(self.observed_product.translate_from(start, start_codon=sites[start].codon))
        return compare_transcript_products((*products, *predictions), normals=(self.reference, *normals),
                                           peptide_lengths=peptide_lengths)


def initiation_transcript(path, transcript, reference) -> TranscriptInput:
    """Keep path-specific annotations on exactly the observed sequence."""
    from varcode.effects.codon_tables import codon_table_for_transcript

    sequence = path["sequence"].upper().replace("U", "T")
    readings = (path.get("coding") or path.get("protein_candidates")
                or [p["candidate"] for p in path.get("proteins", ())])
    tables = {c["translation_table"] for c in readings if c.get("translation_table") is not None}
    if reference is not None:
        if reference.transcript is None or not reference.cdna_sequence:
            raise ValueError("Expected a reference transcript product with cDNA")
        tables.add(codon_table_for_transcript(reference.transcript).ncbi_id)
    if transcript is not None:
        if transcript.sequence != sequence:
            raise ValueError("Transcript sequence must match the entire observed path")
        tables.add(transcript.translation_table)
    if len(tables) > 1:
        raise ValueError("Conflicting genetic codes on one path")
    if transcript is None:
        anchors = {c["translation_start"] for c in readings if c.get("complete_5prime")}
        # A frame anchor may lie within a clipped CDS. In that case retain
        # only the phase, never promote the first observed codon to a start.
        phases = {start % 3 for c in readings
                  if (start := c.get("translation_start", c.get("coding_start"))) is not None}
        transcript = TranscriptInput(
            sequence, transcript_id=path["path_id"],
            cds_start=next(iter(anchors)) if len(anchors) == 1 else None,
            reference_frame_offset=next(iter(phases)) if not anchors and len(phases) == 1 else None,
            translation_table=next(iter(tables), 1),
        )
    junctions = set(transcript.junction_offsets)
    for join in path.get("junctions", ()):
        junctions.update(join["query_interval"])
    for feature in path.get("features", ()):
        if feature["id"].startswith("junction_"):
            junctions.update((feature["start"] + 1, feature["end"] - 1))
    return replace(transcript, junction_offsets=tuple(sorted(i for i in junctions if 0 < i < len(sequence))))


def assess_rna_initiation(
    path: dict,
    *,
    transcript: TranscriptInput | None = None,
    reference: RealizedTranscriptProduct | None = None,
    extra_scorers: Sequence[SiteScorer] = (),
    max_bases: int = 100_000,
) -> RNAInitiation:
    """Assess competing translation initiation sites (TIS) on one observed RNA path.

    Parameters
    ----------
    path : dict
        One assessed SV path or an observed path from reconstruct_cpx_rna
        or reconstruct_variant_rna_paths.
    transcript : orfdata.translation_initiation.TranscriptInput, optional
        Metadata for exactly this sequence, including verified ends, CDS
        anchors, genetic code and start-specific assays. Both ends default
        to unknown. An observed CDS start alone cannot establish a full leader.
    reference : varcode.RealizedTranscriptProduct, optional
        One normal isoform or haplotype with base origins on the same assembly.
        Only complete, unambiguously mapped paths receive paired conclusions.
    extra_scorers : sequence of orfdata.translation_initiation.SiteScorer
        Additional local TIS prediction models passed through to ORFdata.
        Reporting-only experimental scorers (``SiteScore.affects_selection=False``,
        the default for ``orfdata.translation_initiation.titer_site_scorer`` in
        ORFdata 0.87+ / ``orfdata.models.titer_site_scorer`` in 0.81+)
        record ``experimental_model_conflict:...`` notes in
        ``leading_initiation.model_conflicts`` while preserving the baseline
        leading TIS; scorers with ``affects_selection=True`` can mark
        disagreements ``unresolved_alternatives``.
    max_bases : int
        Per-sequence work limit. Larger inputs are flagged, never trimmed.

    Returns
    -------
    RNAInitiation
        Shared TIS model and lazy RNA evidence. Read counts do not select a TIS.
    """
    from varcode import product_coordinate_map

    from .sv_rna_reconciliation import observed_products

    if type(max_bases) is not int or max_bases < 1:
        raise ValueError("max_bases must be a positive integer")
    if path.get("origin", "observed_assembly") != "observed_assembly":
        raise ValueError("Expected an observed RNA path, not a reference competitor")
    if len(path["sequence"]) > max_bases:
        return RNAInitiation(path, "path_base_limit")
    if "mapping" in path:
        path = dict(path, path_id=path["id"], blocks=path["mapping"])
    tx = initiation_transcript(path, transcript, reference)
    observed = None
    status = "path_only"
    if reference is not None and len(reference.cdna_sequence or "") > max_bases:
        status = "reference_base_limit"
    elif reference is not None:
        contigs = {p[0] for p in reference.base_origins or () if p is not None}
        observed = next(observed_products(dict(sequence=tx.sequence, blocks=path.get("blocks", ())),
                                          reference.transcript, contigs))
        complete = tx.five_prime_complete is True and tx.three_prime_complete is True
        observed = replace(observed, evidence=dict(
            observed.evidence, rna_observation=True, path_id=path["path_id"], partial=not complete,
            five_prime_complete=tx.five_prime_complete, three_prime_complete=tx.three_prime_complete,
            junction_offsets=tx.junction_offsets))
        if not complete:
            status = "unverified_path_ends"
        elif (reference.evidence.get("partial") or reference.evidence.get("partial_sequence")
              or reference.evidence.get("five_prime_complete") is False
              or reference.evidence.get("three_prime_complete") is False):
            status = "partial_reference"
        else:
            origins = product_coordinate_map(reference, observed)
            if any(o is None or len(o) > 1 for o in origins):
                status = "unresolved_origins"
            elif not any(origins):
                status = "unmapped_reference"
            else:
                ref_sequence = reference.cdna_sequence or ""
                start = reference.evidence.get("start_codon_offset")
                end = None
                if (start is not None and reference.start_codon_present is not False and reference.protein_sequence
                        and reference.evidence.get("protein_completeness") == "start_to_stop"):
                    stop = start + 3 * len(reference.protein_sequence or "")
                    if ref_sequence[stop:stop + 3] in genetic_code_by_id(tx.translation_table).stop_codons:
                        end = stop + 3
                ref = TranscriptInput(ref_sequence, transcript_id=getattr(reference.transcript, "id", None),
                                      cds_start=start, cds_end=end, translation_table=tx.translation_table,
                                      junction_offsets=reference.evidence.get("junction_offsets", ()),
                                      five_prime_complete=reference.evidence.get("five_prime_complete"),
                                      three_prime_complete=reference.evidence.get("three_prime_complete"))
                mapping = CoordinateMap.from_alt_to_ref(ref.length, tuple(o[0] if o else None for o in origins))
                pair = compare_start_sites(ref, tx, mapping, extra_scorers=extra_scorers)
                return RNAInitiation(path, "paired", pair.alternate, pair, observed, reference)
    return RNAInitiation(path, status, predict_start_sites(tx, extra_scorers=extra_scorers),
                         observed_product=observed, reference=reference)


def rna_initiation_evidence(
    path: dict,
    sites: Iterable[tuple[int, int | None]] | None = None,
    *,
    translation_table: int = 1,
) -> Iterator[dict[str, Any]]:
    """Measure start and ORF support on one oriented RNA path.

    Parameters
    ----------
    path : dict
        One path from ``assess_sv_rna_paths``. Its exact matches are scoped
        to one source and subject to that assessment's minimum match length.
    sites : iterable of (int, int or None), optional
        Zero-based offsets of the first bases of each proposed start and its
        first in-frame stop. None as the stop means the path ends first.
        By default use the assessment's exploratory ORFs and complete CDS starts.
        Explicit sites may include non-AUGs or upstream and internal ORFs.
    translation_table : int
        NCBI genetic code used to check the proposed stop boundaries.

    Yields
    ------
    dict
        One record per distinct site. Fragment IDs are (read group, query
        name) within this source. Each interval requires a contiguous exact
        match on one read end. Support is compatible with the sequence,
        including possible alternative placements. It cannot establish
        initiation, translation, RNA polarity or a full-length transcript.
    """
    from .sv_rna_reconciliation import fragment_identity

    if path.get("path_match_timeout"):
        raise ValueError("Original RNA match collection timed out")
    if path.get("path_match_limit_reached"):
        raise ValueError("Original RNA evidence exceeded max_path_matches")
    if "exact_matches" not in path:
        raise ValueError("Expected exact_matches from SV assessment or a positive max_path_matches during reconstruction")
    sequence = path["sequence"].upper().replace("U", "T")
    size = len(sequence)
    if sites is None:
        sites = []
        for entry in path.get("exploratory_orfs", ()):
            candidate = entry["candidate"]
            start, end = candidate["query_interval"]
            sites.append((start, end - 3 if candidate["ends_with_stop_codon"] else None))
        for entry in path.get("proteins", ()):
            candidate = entry["candidate"]
            if candidate.get("complete_5prime"):
                stop = candidate["translation_end"] - 3 if candidate["ends_with_stop_codon"] else None
                sites.append((candidate["translation_start"], stop))

    # Check all supplied boundaries in one pass, even for overlapping ORFs.
    stops: dict[int, int | None] = {}
    for start, stop in sites:
        if type(start) is not int or not 0 <= start <= size - 3:
            raise ValueError("Start must identify a complete codon on the RNA path")
        if set(sequence[start:start + 3]) - set("ACGT"):
            raise ValueError("Ambiguous start codon on the RNA path")
        if stop is not None and type(stop) is not int:
            raise ValueError("Stop must be an integer offset or None")
        if start in stops and stops[start] != stop:
            raise ValueError("Conflicting stops for one start on the same RNA path")
        stops[start] = stop
    if not stops:
        return
    code = genetic_code_by_id(translation_table)
    next_stop: list[int | None] = [None, None, None]
    for offset in range(size - 3, min(stops) - 1, -1):
        if sequence[offset:offset + 3] in code.stop_codons:
            next_stop[offset % 3] = offset
        if offset in stops and (offset == next_stop[offset % 3] or stops[offset] != next_stop[offset % 3]):
            raise ValueError(f"Expected the first in-frame stop for start at {offset}")

    positions = path_positions(path)
    junctions: list[dict[str, Any]] = []
    for junction in path.get("junctions", ()):
        left, right = junction["query_interval"]
        a, b = junction["exact_sequence_support"]["interval"]
        if not 0 <= a <= left <= right <= b <= size or a == b:
            raise ValueError("Junction window outside RNA path")
        junctions.append(dict(
            junction_index=junction["junction_index"], relation=junction["relation"],
            interval=(a, b), query_interval=(left, right),
            fragments=[fragment_identity(f) for f in junction["exact_sequence_support"]["complete_fragments"]],
        ))

    # Sweep once over start-sorted matches. Only placements covering the
    # triplet can support a larger context, a joint link or the whole ORF.
    matches = sorted(path["exact_matches"], key=lambda m: m["path_interval"][0])
    for match in matches:
        left, right = match["path_interval"]
        if not 0 <= left < right <= size:
            raise ValueError("Exact match outside RNA path")

    def covering_fragments(a, b):
        return sorted({fragment_identity(m["fragment_id"]) for m in matches
                       if m["path_interval"][0] <= a and m["path_interval"][1] >= b})

    # Adaptive paths store whole-path witnesses on the original junction.
    # A read can cover that junction without reaching both path ends.
    if "spanning_fragment_ids" in path:
        for junction in junctions:
            junction["fragments"] = covering_fragments(*junction["interval"])
    for feature in path.get("features", ()):
        if feature["id"].startswith("junction_"):
            a, b = feature["start"], feature["end"]
            junctions.append(dict(junction_index=len(junctions), relation="path_discontinuity",
                                  interval=(a, b), query_interval=(a + 1, b - 1), fragments=covering_fragments(a, b)))
    cursor = 0
    active: list[PathMatch] = []
    for start, stop in sorted(stops.items()):
        active = [m for m in active if m.end >= start + 3]
        while cursor < len(matches) and matches[cursor]["path_interval"][0] <= start:
            match = matches[cursor]
            cursor += 1
            left, right = match["path_interval"]
            if right >= start + 3:
                active.append(PathMatch(fragment_identity(match["fragment_id"]), match["mate"], left, right))
        coding_end = stop if stop is not None else start + (size - start) // 3 * 3
        end = coding_end + (3 if stop is not None else 0)
        contexts = {}
        for label, before, after in (("codon", 0, 0), ("context_11nt", 6, 2), ("context_203nt", 100, 100)):
            a, b = start - before, start + 3 + after
            contexts[label + "_fragments"] = (
                interval_spots(active, a, b)
                if a >= 0 and b <= size and not set(sequence[a:b]) - set("ACGT") else None
            )
        joins = []
        for junction in junctions:
            left, right = junction["query_interval"]
            a, b = junction["interval"]
            # Require one continuous match, never a union of mates or alignments.
            joins.append(dict(
                **junction, crosses=start < left and right < coding_end,
                with_start=interval_spots(active, min(start, a), max(start + 3, b)),
            ))
        yield dict(
            path_id=path["path_id"], start=start, codon=sequence[start:start + 3],
            start_positions=tuple(positions[start:start + 3]), stop=stop,
            observed_end=end, amino_acid_count=(coding_end - start) // 3, translation_table=translation_table,
            initiation_efficiency=initiation_prediction(sequence, start) if translation_table == 1 else None,
            **contexts, through_stop_fragments=interval_spots(active, start, end) if stop is not None else None,
            junctions=joins, initiation_observed=False, translation_observed=False,
        )


def write_rna_initiation_tsv(snapshots: Iterable[dict], output: TextIO, *, ranked: bool = False) -> None:
    """Stream one row per proposed start from existing SV audit snapshots.

    Parameters
    ----------
    snapshots : iterable of dict
        Source-specific snapshots from ``run_sv_rna_audit``. Unassessed events
        and paths without retained starts get explicit status rows.
    output : text stream
        Open TSV destination. Counts are per site and cannot be summed
        across alternative sites or paths.
    ranked : bool
        Assess competing starts on each path through ORFdata before
        presentation limits. Rows remain in path order for streaming.

    Returns
    -------
    None
        Write counts only. Use ``rna_initiation_evidence`` to inspect identities.
    """
    fields = (
        "event_id", "source_id", "view_id", "path_id", "status", "site_status", "limitations",
        "candidate_limit_reached", "min_path_match", "start", "codon", "stop", "observed_end", "amino_acid_count",
        "start_contig", "start_position_1based", "start_strand", "noderer",
        "codon_fragments", "context_11nt_fragments", "context_203nt_fragments", "through_stop_fragments",
        "junction_indices", "junction_relations", "junction_fragments", "start_to_junction_fragments",
        "crossed_junction_indices", "translation_observed",
    )
    if ranked:
        fields += ("rank", "tier", "orf_class", "route", "noderer_unavailable", "selection_status",
                   "leading_start", "frame_start", "canonical_output", "access_uncertain",
                   "coding_window_indices")
    writer = csv.DictWriter(output, fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for snapshot in snapshots:
        assessment = snapshot.get("assessment", {})
        run = {key: snapshot[key] for key in ("event_id", "source_id", "view_id", "status")}
        run["limitations"] = ",".join(snapshot.get("limitations", assessment.get("limitations", ())))
        if not assessment.get("paths"):
            writer.writerow(dict(run, site_status="unassessed" if not assessment else "no_retained_path"))
            continue
        original = {p["path_id"]: p for p in snapshot["reconstruction"]["paths"]}
        for path in assessment["paths"]:
            native = original[path["path_id"]]
            base = dict(run, path_id=path["path_id"], min_path_match=assessment["parameters"]["min_path_match"],
                        candidate_limit_reached=native.get("exploratory_orfs", {}).get("candidate_limit_reached"))
            if ranked:
                result = assess_rna_initiation(path)
                model = result.selection
                if model is None:
                    writer.writerow(dict(base, site_status=result.status))
                    continue
                base.update(selection_status=model.leading_initiation.status,
                            leading_start=model.leading_initiation.primary_offset,
                            frame_start=model.frame_preserving.best_offset,
                            canonical_output=model.canonical_output.direction,
                            access_uncertain=model.leading_initiation.uncertain_access)
                sites = result.evidence()
            else:
                sites = rna_initiation_evidence(path)
            found = False
            for site in sites:
                found = True
                row = dict(base, site_status="ranked" if ranked else "retained")
                for key in ("start", "codon", "stop", "observed_end", "amino_acid_count", "translation_observed"):
                    row[key] = site[key]
                first = site["start_positions"][0]
                if first is not None:
                    row.update(start_contig=first[0], start_position_1based=first[1] + 1, start_strand=first[2])
                row["noderer"] = (site["initiation_efficiency"] or {}).get("efficiency")
                for key in ("codon_fragments", "context_11nt_fragments", "context_203nt_fragments",
                              "through_stop_fragments"):
                    if site[key] is not None:
                        row[key] = len(site[key])
                joins = site["junctions"]
                if ranked:
                    candidate, rank = site["candidate"], site["ranking"]
                    score = candidate.noderer_score
                    coding_end = site["start"] + 3 * site["amino_acid_count"]
                    row.update(rank=rank.rank, tier=rank.tier, orf_class=candidate.orf_class,
                               route=candidate.route.access_route,
                               noderer_unavailable=score.unavailable_reason if score else None,
                               coding_window_indices=",".join(
                                   str(j["junction_index"]) for j in joins
                                   if site["start"] <= j["interval"][0] and coding_end >= j["interval"][1]))
                row.update(
                    junction_indices=",".join(str(j["junction_index"]) for j in joins),
                    junction_relations=",".join(j["relation"] for j in joins),
                    junction_fragments=",".join(str(len(j["fragments"])) for j in joins),
                    start_to_junction_fragments=",".join(str(len(j["with_start"])) for j in joins),
                    crossed_junction_indices=",".join(str(j["junction_index"]) for j in joins if j["crosses"]),
                )
                writer.writerow(row)
            if not found:
                writer.writerow(dict(base, site_status="no_candidate" if ranked else "no_retained_start"))
