"""Competitive, coverage-aware reconciliation of nominated RNA hypotheses.

Comparisons concern observed nucleotide intervals, not absence of a transcript
from a sample. Conflicting reads can reflect coexisting isoforms. Predictions
without sequence and unexamined alternatives remain explicit.
"""

from copy import deepcopy
from hashlib import sha256
from functools import lru_cache


def _json_junctions(junctions):
    return [list(j) for j in (junctions or ())]


def hypotheses_from_varcode(effects, *, sequence_provider=None):
    """Preserve all Varcode EffectCandidates, including unresolved products.

    Varcode owns consequence prediction. This adapter reads its materialized
    ``MutantTranscript`` (spliced cDNA, predicted novel/back/wildtype splice
    junctions, and open rearrangement search templates); it neither chooses
    the first effect nor reconstructs missing cDNA from protein or partial
    reference segments.

    Parameters
    ----------
    effects : iterable of varcode.MutationEffect
        Effects returned by Varcode (default ``"dna"`` annotator or legacy
        annotators).
    sequence_provider : callable, optional
        Optional ``(contig, start_1based, end_1based) -> str`` DNA fetcher
        passed to ``MutantTranscript.template_sequence(sequence_provider)``
        to materialize oriented 5'->3' pre-mRNA search templates for open
        rearrangements (e.g. large insertions and gene-to-intergenic
        translocations). Stored separately in ``template_sequence``;
        ``sequence`` remains the spliced cDNA (``None`` for open templates).
    """
    import varcode

    rows, seen = [], set()
    for effect in effects:
        candidates = getattr(effect, "candidates", ())
        if not candidates:
            candidates = (varcode.EffectCandidate(effect=effect),)
        for candidate in candidates:
            inner = candidate.effect
            model = getattr(inner, "mutant_transcript", None)
            transcript = getattr(inner, "transcript", None)
            sequence = getattr(model, "cdna_sequence", None)
            protein = getattr(inner, "mutant_protein_sequence", None)
            evidence = deepcopy(dict(candidate.evidence))
            mechanisms = list(getattr(candidate, "mechanisms", ()) or ())
            phase = [[str(v), state] for v, state in (getattr(candidate, "phase", ()) or ())]
            uncertainty = list(getattr(candidate, "uncertainty", ()) or ())
            is_complete = getattr(model, "is_complete", None) if model is not None else None
            novel_junctions = _json_junctions(getattr(model, "novel_junctions", ()))
            back_junctions = _json_junctions(getattr(model, "back_junctions", ()))
            wildtype_junctions = _json_junctions(getattr(model, "wildtype_junctions", ()))
            mate_region_val = getattr(model, "mate_region", None) if model is not None else None
            mate_region = list(mate_region_val) if mate_region_val is not None else None
            exit_frame = getattr(model, "exit_frame", None) if model is not None else None
            template_sequence = None
            model_evidence = (getattr(model, "evidence", None) or {}) if model is not None else {}
            if (sequence_provider is not None and model is not None
                    and model_evidence.get("template_segments")
                    and callable(getattr(model, "template_sequence", None))):
                template_sequence = model.template_sequence(sequence_provider)
            row = dict(
                kind="varcode_prediction",
                sequence=sequence,
                amino_acids=protein,
                transcript_id=getattr(transcript, "id", None),
                effect_type=type(inner).__name__,
                description=inner.short_description,
                source=dict(producer=candidate.source, varcode_version=varcode.__version__),
                evidence=evidence,
                mechanisms=mechanisms,
                phase=phase,
                uncertainty=uncertainty,
                is_complete=is_complete,
                novel_junctions=novel_junctions,
                back_junctions=back_junctions,
                wildtype_junctions=wildtype_junctions,
                mate_region=mate_region,
                exit_frame=exit_frame,
                template_sequence=template_sequence,
            )
            if sequence and any(k in model_evidence for k in ("base_origins", "genomic_positions")):
                from .rna_path_geometry import position_runs

                product = varcode.RealizedTranscriptProduct(transcript, sequence, protein, evidence=model_evidence)
                row["blocks"] = position_runs(product_positions(product))
            # Ordinals retain genuinely separate hypotheses even when proteins
            # coincide; do not discard their phase/splice evidence.
            identifier = sha256(repr(row).encode()).hexdigest()
            if identifier not in seen:
                rows.append(dict(hypothesis_id="varcode:" + identifier, **row))
                seen.add(identifier)
    return rows


def fragment_identity(fragment):
    """Restore the library-scoped read group when replaying a saved path."""
    group, name = fragment
    return (tuple(group) if isinstance(group, list) else group), name


def _unique_offset(sequence, fragment):
    start = sequence.find(fragment)
    return start if start >= 0 and sequence.find(fragment, start + 1) < 0 else None


def product_positions(product):
    """Convert Varcode's one-based genomic origins to RNA placements."""
    return tuple((p[0], p[1] - 1, p[2]) if p else None for p in product.base_origins or ())


def _compare_window(sequence, window, flank, observed, target):
    if not sequence:
        return "unassessed", None
    start = sequence.find(window)
    if start >= 0:
        if target and any(observed):
            while target[start:start+len(window)] != observed:
                start = sequence.find(window, start + 1)
                if start < 0:
                    return "sequence_only", None
        return "compatible", [start, start + len(window)]
    # Only two unique, collinear exact flanks make the intervening difference
    # informative. A missing match, one flank or repeat placement is unknown.
    left = _unique_offset(sequence, window[:flank])
    right = _unique_offset(sequence, window[-flank:])
    if left is not None and right is not None and right >= left + flank:
        if target and any(observed) and (
                observed[:flank] != target[left:left+flank] or observed[-flank:] != target[right:right+flank]):
            return "unassessed", None
        return "contradicted_by_informative_evidence", [left, right + flank]
    return "unassessed", None


def product_record(product):
    """Keep the model identity and assumptions without copying whole sequences."""
    from varcode.reference_metadata import reference_metadata

    tx = product.transcript
    evidence = product.evidence
    fields = ("source", "sample", "phase_assignment", "phase_assignment_count", "phase_uncertain",
              "germline_completeness", "start_codon_offset", "protein_completeness", "partial",
              "partial_sequence", "skip_exons")
    return dict(
        transcript_id=getattr(tx, "id", getattr(tx, "transcript_id", None)),
        reference=reference_metadata(tx.genome) if hasattr(tx, "genome") else None,
        cdna_sha256=sha256(product.cdna_sequence.encode()).hexdigest() if product.cdna_sequence else None,
        start_codon_present=product.start_codon_present,
        variants=[str(v) for v in evidence.get("variants", ())],
        **{k: evidence[k] for k in fields if k in evidence},
    )


def product_difference(change):
    """Serialize Varcode's intervals without traversing the source transcript."""
    from dataclasses import asdict, fields

    return {**{f.name: getattr(change, f.name) for f in fields(change) if f.name not in ("source", "peptides")},
            "peptides": [asdict(window) for window in change.peptides]}


def observed_products(path, transcript, contigs):
    """Adapt only observed bases and independently anchored local reading frames."""
    from varcode import RealizedTranscriptProduct
    from .contig_resolution import reference_contig_key
    from .rna_path_geometry import path_positions

    reference = getattr(getattr(transcript, "genome", None), "reference_name", None)
    names = {}
    for name in contigs:
        key = reference_contig_key(name, reference_name=reference)
        names[key] = name if key not in names else None

    @lru_cache(maxsize=None)
    def resolve(name):
        return names.get(reference_contig_key(name, reference_name=reference)) or name

    origins = tuple(None if pos is None else (resolve(pos[0]), pos[1] + 1, pos[2])
                    for pos in path_positions(path))
    readings = (path.get("protein_candidates") or path.get("translations")
                or [p["candidate"] for p in path.get("proteins", ())])
    for reading in readings or [{}]:
        start = reading.get("coding_start", reading.get("translation_start"))
        frame = {key: reading[key] for key in ("transcript_id", "transcript_ids", "translation_table",
                                               "frame_evidence", "ends_with_stop_codon") if key in reading}
        yield RealizedTranscriptProduct(
            transcript, path["sequence"], reading.get("amino_acids"),
            evidence=dict(base_origins=origins, partial=True, start_codon_offset=start, frame=frame))


def peptide_report(panel, sequence, positions, reading, lengths, *, origins=None):
    """Use the same origin-aware comparison for local and structural translations.

    Preserve the existing list of candidates absent from the supplied proteins.
    A missing normal coding model can still make such a peptide ambiguous.
    """
    from varcode import RealizedTranscriptProduct

    start = reading.get("translation_start", reading.get("coding_start"))
    amino = reading["amino_acids"]
    if origins is None:
        origins = tuple((p[0], p[1] + 1, p[2]) if p else None for p in positions)
    observed = RealizedTranscriptProduct(
        None, sequence, amino, evidence=dict(partial=True, base_origins=origins, start_codon_offset=start))
    difference = panel.compare(observed, tuple(lengths))
    candidates = [dict(sequence=w.sequence, protein_interval=[w.start, w.start + len(w.sequence)],
                       status=w.status, ambiguity_reasons=list(w.ambiguity_reasons))
                  for w in difference.peptides if not w.normal_matches]
    return dict(candidate_peptides=candidates, novel_junctions=list(difference.novel_junctions),
                ambiguous_junctions=list(difference.ambiguous_junctions),
                novel_residues=[list(i) for i in difference.novel_residues],
                ambiguous_residues=[list(i) for i in difference.ambiguous_residues])


def placed_matches(sequence, origins, target, target_origins, flank):
    """Keep tied offsets. An equal string alone cannot establish an exon path."""
    if not target or not sequence:
        return dict(status="unassessed", intervals=[])
    if target_origins is not None and len(target_origins) != len(target):
        raise ValueError("Expected one origin per product base")
    matches = []
    left = target.find(sequence)
    while left >= 0:
        right = left + len(sequence)
        matches.append([left, right])
        left = target.find(sequence, left + 1)
    if not target_origins or not any(origins):
        return dict(status="sequence_only" if matches else "unassessed", intervals=matches)
    placed = [span for span in matches if origins == target_origins[span[0]:span[1]]]
    if placed:
        return dict(status="compatible" if None not in origins else "unresolved_origins",
                    intervals=placed, sequence_intervals=matches)
    if matches:
        return dict(status="sequence_only", intervals=matches)
    # Match a product ending within the observed interval only where both
    # sequence and coordinates agree. A repeat can supply several offsets.
    ends = {origins[0], origins[-1]} - {None}
    offsets = {i - q for i, base in enumerate(target_origins) if base in ends
               for q in (0, len(sequence) - 1) if origins[q] == base}
    partial = []
    for offset in sorted(offsets):
        a, b = max(0, -offset), min(len(sequence), len(target) - offset)
        if b - a < flank:
            continue
        left, right = offset + a, offset + b
        if sequence[a:b] == target[left:right] and origins[a:b] == target_origins[left:right]:
            partial.append(dict(path_interval=[a, b], product_interval=[left, right]))
    if partial:
        return dict(status="partial", intervals=[], overlaps=partial)
    status = "incompatible" if len(ends) == 2 and ends.issubset(target_origins) else "unassessed"
    return dict(status=status, intervals=[])


def compare_path_products(paths, products, normals, germline, lengths, flank, reference_name):
    """Compare one set of observed paths to the same complete, ordered panel."""
    from varcode import (
        RealizedTranscriptProduct, compare_transcript_products, germline_transcript_products, transcript_product,
    )
    from varcode.effect_hypotheses import ClassifiedOutcome

    panel = []
    for model in normals:
        if isinstance(model, RealizedTranscriptProduct):
            panel.append(model)
        elif germline is not None:
            panel.extend(germline_transcript_products(model, germline))
        else:
            panel.append(transcript_product(model))
    paired = [s.baseline for s in products if isinstance(s, ClassifiedOutcome)]
    predicted = [s.mutant if isinstance(s, ClassifiedOutcome) else s for s in products]
    models = predicted + panel + paired
    transcript = next((p.transcript for p in models if p.transcript is not None), None)
    if reference_name and any(p.transcript is not None and p.transcript.genome.reference_name != reference_name
                              for p in models):
        raise ValueError("Product reference assembly mismatch")
    placements = [p.base_origins for p in models]
    contigs = {base[0] for positions in placements for base in positions or () if base is not None}
    observed, rows = [], []
    for path in paths:
        readings = list(observed_products(path, transcript, contigs))
        origins = readings[0].base_origins
        matches = [dict(kind="prediction" if k < len(products) else "normal",
                        index=k if k < len(products) else k - len(products),
                        **placed_matches(path["sequence"], origins, p.cdna_sequence, mapping, flank))
                   for k, (p, mapping) in enumerate(zip(models, placements))]
        rows.append(dict(path_id=path["path_id"], matches=matches, readings=[]))
        for reading in readings:
            rows[-1]["readings"].append(dict(coding_start=reading.evidence["start_codon_offset"],
                                              amino_acids=reading.protein_sequence, frame=reading.evidence["frame"]))
            observed.append(reading)
    predictions = [product_record(p) for p in predicted]
    result = dict(normal_products=[product_record(p) for p in panel + paired], predictions=predictions,
                  paths=rows, status="unassessed", scope="relative_to_supplied_normal_products")
    if not (panel or paired) or transcript is None:
        return result, models
    comparison = compare_transcript_products([*products, *observed], normals=panel, peptide_lengths=lengths)
    result.update(status="compared", incomplete_normal_proteins=list(comparison.incomplete_normal_proteins),
                  unresolved_normal_cdna=list(comparison.unresolved_normal_cdna))
    changes = iter(comparison.paths)
    baseline = len(panel)
    for row, source in zip(predictions, products):
        if isinstance(source, ClassifiedOutcome):
            row["paired_normal_index"] = baseline
            row["phase"] = [[str(v), state] for v, state in source.hypothesis.phase]
            row["phase_probability"] = source.hypothesis.phase_probability
            baseline += 1
        row["difference"] = product_difference(next(changes))
    for row in rows:
        for reading in row["readings"]:
            reading["difference"] = product_difference(next(changes))
    return result, models


def local_windows(assessment, flank):
    """Group identical observed windows only when their placements agree."""
    from .rna_path_geometry import path_positions, position_runs

    windows = {}
    for path in assessment["paths"]:
        positions = path_positions(path)
        for junction in path.get("junctions", ()):
            window = junction["window_sequence"]
            if len(window) < 2 * flank:
                continue
            interval = junction.get("query_interval")
            start = max(0, interval[0] - flank) if interval else 0
            blocks = tuple(position_runs(positions[start:start + len(window)]))
            entry = windows.setdefault((window, blocks), dict(path_ids=set(), fragments=set(), relations=set()))
            entry["path_ids"].add(path["path_id"])
            entry["relations"].add(junction["relation"])
            entry["fragments"].update(fragment_identity(f) for f in junction["exact_sequence_support"]["complete_fragments"])
        # Local branch windows can distinguish RNA paths that share a join.
        branch = path.get("local_branch_support") or {}
        interval = branch.get("query_interval")
        if interval and interval[1] - interval[0] >= 2 * flank:
            a, b = interval
            key = path["sequence"][a:b], tuple(position_runs(positions[a:b]))
            entry = windows.setdefault(key, dict(path_ids=set(), fragments=set(), relations=set()))
            entry["path_ids"].add(path["path_id"])
            entry["relations"].add("local_branch")
            entry["fragments"].update(fragment_identity(m["fragment_id"]) for m in path["exact_matches"]
                                       if m["path_interval"][0] <= a and m["path_interval"][1] >= b)
    return windows


def reconcile_sv_rna_hypotheses(assessment, hypotheses=(), *, include_references=True,
                                products=(), normals=(), germline=None, peptide_lengths=(9,)):
    """Reconcile local RNA evidence without selecting a single DNA cause.

    Parameters
    ----------
    assessment : dict
        Saved structural assessment or result of reconstruct_cpx_rna.
    hypotheses : iterable of dict
        Sequence hypotheses with distinct IDs and source provenance.
    include_references : bool
        Include annotated transcripts in sequence competition.
    products : iterable of RealizedTranscriptProduct or ClassifiedOutcome
        Varcode predictions. Each paired outcome contributes a normal copy.
    normals : iterable of Transcript or RealizedTranscriptProduct
        Compatible normal isoforms or explicitly modeled copies.
    germline : varcode.GermlineContext, optional
        Model each normal transcript on the compatible patient haplotypes.
    peptide_lengths : iterable of int
        Lengths to compare for independently framed products.

    Returns
    -------
    dict
        Original-fragment support and contradictions per local window.
        Product comparisons distinguish observed intervals from predictions.
        Compatible paths can coexist. Neither translation nor causation is proven.
    """
    from .contig_resolution import reference_contig_key
    from .fusion import FusionReference
    from .rna_path_geometry import path_positions
    from .transcript_path_frames import TranscriptPathModel

    @lru_cache(maxsize=None)
    def contig(name):
        return reference_contig_key(name, reference_name=assessment["reference_name"])

    def coordinates(positions):
        return tuple((contig(p[0]), p[1], p[2]) if p else None for p in positions)

    products, normals = tuple(products), tuple(normals)
    candidates = [deepcopy(h) for h in hypotheses]
    flank = assessment["parameters"]["junction_flank"]
    placements = {h["hypothesis_id"]: coordinates(path_positions(h)) for h in candidates if h.get("blocks")}
    product_ids = set()
    comparison = None
    if products or normals:
        comparison, models = compare_path_products(
            assessment["paths"], products, normals, germline, peptide_lengths, flank, assessment["reference_name"])
        # Feed the very same copies into original-witness competition.
        for n, product in enumerate(models):
            kind = "prediction" if n < len(products) else "normal"
            index = n if kind == "prediction" else n - len(products)
            key = f"{kind}:{index}"
            product_ids.add(key)
            placements[key] = coordinates(product_positions(product))
            candidates.append(dict(hypothesis_id=key, kind=kind,
                                   sequence=product.cdna_sequence,
                                   source=dict(producer="varcode", product_index=index)))
    for path in assessment["paths"]:
        key = "rna:" + path["path_id"]
        if path.get("blocks"):
            placements[key] = coordinates(path_positions(path))
        candidates.append(dict(hypothesis_id=key, kind="reconstructed_rna",
                               sequence=path["sequence"], path_id=path["path_id"],
                               source=assessment["source"]))
    if include_references:
        for reference in assessment["reference_models"]:
            key = "reference:" + reference["annotation"] + ":" + reference["transcript_id"]
            if reference.get("exons"):
                placements[key] = coordinates(TranscriptPathModel(FusionReference(**reference)).positions)
            candidates.append(dict(hypothesis_id=key,
                                   kind="ordinary_transcript", sequence=reference["sequence"],
                                   transcript_id=reference["transcript_id"],
                                   source=dict(reference_name=reference["reference_name"],
                                               annotation=reference["annotation"])))
    for placement in assessment.get("alternative_placements", []):
        candidates.append(dict(hypothesis_id="placement:" + placement["placement_id"],
                               kind="alternative_original_alignment", sequence=placement["sequence"],
                               source=dict(source_id=assessment["source"], alignment=placement["original_alignment"]),
                               placement=deepcopy(placement), scope="local_alignment_only"))
    ids = [h["hypothesis_id"] for h in candidates]
    if len(set(ids)) != len(ids):
        raise ValueError("Hypothesis IDs must be unique across supplied, RNA and reference candidates")
    for candidate in candidates:
        sequence = candidate.get("sequence")
        if not candidate.get("source") or not candidate["hypothesis_id"]:
            raise ValueError("Every hypothesis needs source provenance and an identity")
        alphabet = "ACGTN" if candidate["hypothesis_id"] in product_ids else "ACGT"
        if sequence is not None and set(sequence) - set(alphabet):
            raise ValueError("Hypotheses require uppercase DNA, a predicted empty transcript, or unresolved null")
        if candidate.get("reference_name", assessment["reference_name"]) != assessment["reference_name"]:
            raise ValueError("Hypothesis reference assembly mismatch")
    observations, matrix = [], {identifier: [] for identifier in ids}
    for (window, blocks), evidence in sorted(local_windows(assessment, flank).items()):
        identifier = sha256((window + (repr(blocks) if blocks else "")).encode()).hexdigest()
        observed = coordinates(path_positions(dict(sequence=window, blocks=blocks)))
        comparisons = [_compare_window(h.get("sequence"), window, flank, observed,
                                       placements.get(h["hypothesis_id"])) for h in candidates]
        compatible = [h["hypothesis_id"] for h, (status, _) in zip(candidates, comparisons)
                      if status == "compatible"]
        contradicted = [h["hypothesis_id"] for h, (status, _) in zip(candidates, comparisons)
                        if status == "contradicted_by_informative_evidence" and evidence["fragments"]]
        observations.append(dict(evidence_id=identifier, sequence=window, blocks=list(blocks),
                                 fragment_ids=[list(f) for f in sorted(evidence["fragments"])],
                                 path_ids=sorted(evidence["path_ids"]), relations=sorted(evidence["relations"]),
                                 compatible_hypothesis_ids=compatible, contradicted_hypothesis_ids=contradicted))
        for hypothesis, (status, interval) in zip(candidates, comparisons):
            if not evidence["fragments"]:
                status = "insufficient_RNA"
            elif status == "compatible":
                status = "supported" if contradicted else "indistinguishable_in_observed_RNA"
            matrix[hypothesis["hypothesis_id"]].append(dict(evidence_id=identifier, status=status,
                                                         hypothesis_interval=interval))
    rows = []
    for hypothesis in candidates:
        comparisons = matrix[hypothesis["hypothesis_id"]]
        states = {row["status"] for row in comparisons}
        if not hypothesis.get("sequence"):
            status = "unassessed"
        elif "supported" in states and "contradicted_by_informative_evidence" in states:
            status = "mixed_support_and_contradiction"
        elif "supported" in states:
            status = "supported"
        elif "contradicted_by_informative_evidence" in states:
            status = "contradicted_by_informative_evidence"
        elif "indistinguishable_in_observed_RNA" in states:
            status = "indistinguishable_in_observed_RNA"
        else:
            status = "insufficient_RNA"
        rows.append(dict(hypothesis=hypothesis, status=status, comparisons=comparisons,
                         sequence_state=("unavailable" if hypothesis.get("sequence") is None else
                                         "predicted_empty_transcript" if hypothesis["sequence"] == "" else "materialized")))
        # The supplied products are already identified by digest and panel index.
        if hypothesis["hypothesis_id"] in product_ids:
            hypothesis.pop("sequence")
    result = dict(schema="isovar.sv_rna_reconciliation.v1", event_id=assessment["event_id"],
                reference_name=assessment["reference_name"], sample_id=assessment["sample_id"],
                source=assessment["source"], hypotheses=rows, evidence=observations,
                limitations=deepcopy(assessment["limitations"]),
                scope="local_observed_intervals; coexisting_hypotheses_retained",
                translation_observed=False, somatic_causation_proven=False)

    result["search_status"] = assessment.get("search_status", assessment.get("status"))
    for key in ("event_provenance", "parameters", "budget", "normal_rna"):
        if key in assessment:
            result[key] = deepcopy(assessment[key])
    result["observed_paths"] = [
        dict(junctions=[{k: j[k] for k in ("query_interval", "relation", "kinds") if k in j}
                        for j in path.get("junctions", ())],
             **{key: deepcopy(path[key]) for key in (
            "path_id", "blocks", "unplaced_intervals", "event_linkage", "full_sequence_support",
            "spanning_fragment_ids", "assembly_fragment_ids", "anchors", "frame_status", "protein_status",
            "reference_status", "reference_match_ids", "unassessed_reference_ids", "transcript_ids") if key in path})
        for path in assessment["paths"]]
    if comparison is not None:
        result["product_comparison"] = comparison
    return result
