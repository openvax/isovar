"""Explicit reconstruction pools and conservative attribution of local RNA sequences.

Discovery retains the existing assembler's coverage floor. Attribution tests
original observations against all discovered candidates, including reference
allele competitors, without turning pooled support into per-cell confidence.
"""

from collections import defaultdict

from .base_quality import STATUSES
from .cell_evidence import CellUmiAlleles
from .cell_umi import UNTRUSTED_CELL_STATUSES
from .default_parameters import CELL_RECONSTRUCTION_MODES as MODES, NUM_RNA_DECOMPRESSION_THREADS
from .protein_hypotheses import protein_hypothesis_records, variant_event_id
from .protein_sequence_creator import ProteinSequenceCreator
from .read_evidence import ReadEvidence
from .read_identity import observation_groups, read_sort_key, source_read_ids
from .rna_candidate_support import (
    COMPARISON_POLICY,
    attribute_candidate_proteins,
    attribute_read_observations,
    score_fragments,
    summarize_fragments,
    translation_rna_candidate,
    validate_comparison_settings,
)
from .rna_evidence import ScopedEvidenceSets, canonical_json, content_identifier
from .sample_manifest import SampleManifest, run_isovar_samples

SCHEMA = "isovar.cell_reconstruction.v1"
MULTI_SAMPLE_SCHEMA = "isovar.multi_sample_cell_reconstruction.v1"


def _cell(row):
    if row["cell_barcode"] is None or row["status"] in UNTRUSTED_CELL_STATUSES:
        return None
    return dict(cell_id=content_identifier("cell", [row["scope"], row["cell_barcode"]]),
                scope=row["scope"], cell_barcode=row["cell_barcode"],
                library_scope_known=row["library_scope_known"])


def _read_cell(read, labels):
    cells = [_cell(labels.row(key)) for key in sorted(source_read_ids(read))]
    if not cells or any(cell is None for cell in cells):
        return None
    return cells[0] if len({cell["cell_id"] for cell in cells}) == 1 else None


def _pool(read, labels, mode, cell_groups):
    rows = [labels.row(key) for key in sorted(source_read_ids(read))]
    if not rows or any(row["scope"] is None for row in rows):
        return None
    if mode in ("cell", "group"):
        cell = _read_cell(read, labels)
        if cell is None:
            return None
        group = cell["cell_id"] if mode == "cell" else cell_groups.get(cell["cell_id"])
        if group is None:
            return None
        # Group names never erase the declared biological sample boundary.
        return dict(mode=mode, source=labels.source, sample_id=labels.sample_id,
                    header_sample=cell["scope"]["header_sample"], group=group)
    scopes = [row["scope"] for row in rows]
    if mode == "sample":
        scopes = [{key: scope[key] for key in ("source", "sample_id", "header_sample")} for scope in scopes]
    return dict(mode=mode, scope=scopes[0]) if len({canonical_json(s) for s in scopes}) == 1 else None


def _partition(reads, labels, mode, cell_groups):
    pools, excluded = {}, []
    for read in reads:
        description = _pool(read, labels, mode, cell_groups)
        if description is None:
            excluded.append(read)
            continue
        key = content_identifier("pool", description)
        pools.setdefault(key, (description, []))[1].append(read)
    return pools, excluded


def _cell_support(cells, key, ids_field, status_field, quality_enabled=False):
    result = {}
    base_quality = {status: {} for status in STATUSES} if quality_enabled else None
    if base_quality is not None:
        result["base_quality"] = base_quality
    for category, status in (("unique", "unique_within_catalog"), ("ambiguous", "ambiguous")):
        cell_ids = sorted(cell_id for cell_id, cell in cells.items()
                          if any(o[status_field] == status and key in o[ids_field] for o in cell["observations"]))
        result[category + "_cell_ids"] = cell_ids
        result["num_" + category + "_cells"] = len(cell_ids)
        if base_quality is not None:
            for quality_status in STATUSES:
                qualified = [cell_id for cell_id in cell_ids if any(
                    o[status_field] == status and key in o[ids_field]
                    and o["rna_support"]["base_quality"][quality_status]["reads"] > 0
                    for o in cells[cell_id]["observations"])]
                base_quality[quality_status].update({
                    category + "_cell_ids": qualified, "num_" + category + "_cells": len(qualified)})
    return result


def _detailed_no_result_reason(reads, read_evidence, pools, candidates, ordered_cells, mode):
    """Explicit no-result classification for downstream consumers such as Vaxrank."""
    if not reads:
        return "no_reads"
    if not read_evidence.alt_reads:
        return "no_alt_reads"
    if not pools:
        if mode in ("cell", "group") and not ordered_cells:
            return "unlabeled_only"
        if mode == "group" and ordered_cells:
            return "unmapped_cell_groups"
        return "no_eligible_pools"
    if not candidates:
        return "no_reconstructed_candidates"
    return None


def _sample_aggregation(
    *,
    mode,
    sample_id,
    source,
    reads,
    read_evidence,
    pools,
    pool_rows,
    candidates,
    protein_support,
    ordered_cells,
    hypothesis_meta,
):
    """Traceable sample-level aggregation without merging incompatible haplotypes.

    Aggregates per-protein-hypothesis evidence across observed scoped cells and
    discovery pools while preserving distinct evidence_set_ids, flagging
    multi-candidate / incompatible-observation cells, and documenting any raw
    cell barcodes kept separate across libraries.
    """
    input_libraries = sorted(
        {
            lib
            for cell in ordered_cells
            if (lib := cell["scope"].get("input_library")) is not None
        }
        | {
            lib
            for row in pool_rows
            if (lib := row["description"].get("scope", {}).get("input_library")) is not None
        }
    )

    # Track raw CB strings appearing under >1 distinct scoped cell_id
    # (e.g. same barcode string in two technical libraries or two SM headers).
    raw_barcode_cells = defaultdict(set)
    for cell in ordered_cells:
        raw_barcode_cells[cell["cell_barcode"]].add(cell["cell_id"])
    shared_raw_barcodes = sorted(
        cb for cb, ids in raw_barcode_cells.items() if len(ids) > 1
    )

    cell_by_id = {cell["cell_id"]: cell for cell in ordered_cells}
    candidates_by_hypothesis = defaultdict(list)
    pools_by_hypothesis = defaultdict(set)
    for candidate in candidates:
        for hid in candidate["hypothesis_ids"]:
            candidates_by_hypothesis[hid].append(candidate["candidate_id"])
            pools_by_hypothesis[hid].update(candidate["pool_ids"])

    cells_with_multiple_candidates = []
    cells_with_multiple_proteins = []
    cells_with_incompatible_observations = []
    hypothesis_evidence_sets = defaultdict(set)

    for cell in ordered_cells:
        cid = cell["cell_id"]
        compatible_candidates = set()
        compatible_proteins = set()
        has_incompatible = False
        for obs in cell["observations"]:
            status = obs.get("status")
            if status in ("unique_within_catalog", "ambiguous"):
                compatible_candidates.update(obs.get("candidate_ids", ()))
                compatible_proteins.update(obs.get("hypothesis_ids", ()))
                ev_id = obs.get("rna_support", {}).get("evidence_set_id")
                if ev_id is not None:
                    for hid in obs.get("hypothesis_ids", ()):
                        hypothesis_evidence_sets[hid].add(ev_id)
            else:
                has_incompatible = True
        if len(compatible_candidates) > 1:
            cells_with_multiple_candidates.append(cid)
        if len(compatible_proteins) > 1:
            cells_with_multiple_proteins.append(cid)
        if has_incompatible:
            cells_with_incompatible_observations.append(cid)

    hypotheses = []
    for ps in protein_support:
        hid = ps["hypothesis_id"]
        meta = hypothesis_meta.get(hid, {})
        unique_ids = list(ps["unique_cell_ids"])
        ambiguous_ids = list(ps["ambiguous_cell_ids"])
        union_ids = sorted(set(unique_ids) | set(ambiguous_ids))
        supporting_libraries = sorted(
            {
                lib
                for cid in union_ids
                if (lib := cell_by_id[cid]["scope"].get("input_library")) is not None
            }
        )
        hypotheses.append(
            dict(
                hypothesis_id=hid,
                amino_acids=meta.get("amino_acids"),
                mutant_amino_acids=meta.get("mutant_amino_acids"),
                candidate_ids=sorted(set(candidates_by_hypothesis.get(hid, ()))),
                pool_ids=sorted(pools_by_hypothesis.get(hid, ())),
                supporting_libraries=supporting_libraries,
                unique_cell_ids=unique_ids,
                ambiguous_cell_ids=ambiguous_ids,
                attributed_cell_ids=union_ids,
                num_unique_cells=len(unique_ids),
                num_ambiguous_cells=len(ambiguous_ids),
                total_attributed_cells=len(union_ids),
                evidence_set_ids=sorted(hypothesis_evidence_sets.get(hid, ())),
            )
        )

    detailed_reason = _detailed_no_result_reason(
        reads, read_evidence, pools, candidates, ordered_cells, mode
    )
    return dict(
        mode=mode,
        sample_id=sample_id,
        source=source,
        input_libraries=input_libraries,
        no_result_reason=detailed_reason,
        num_observed_trusted_cells=len(ordered_cells),
        hypotheses=hypotheses,
        cells_with_multiple_candidates=sorted(cells_with_multiple_candidates),
        cells_with_multiple_proteins=sorted(cells_with_multiple_proteins),
        cells_with_incompatible_observations=sorted(cells_with_incompatible_observations),
        shared_raw_barcodes_across_libraries=shared_raw_barcodes,
        counts_are_not_prevalence=True,
        incompatible_haplotypes_not_merged=True,
    )


def _event(result, labels, evidence, mode, cell_groups, max_edits, min_overlap, transcript_id_whitelist,
           partial_read_support=False):
    read_evidence, variant = result.read_evidence, result.variant
    reads = sorted(set(read_evidence.ref_reads + read_evidence.alt_reads + read_evidence.other_reads), key=read_sort_key)
    event_id = variant_event_id(variant)
    pools, excluded = _partition(reads, labels, mode, cell_groups)
    settings = result.protein_sequence_settings
    if settings is None:
        raise ValueError("Cell reconstruction requires recorded protein_sequence_settings")
    # Attribution must see all alternatives, not only the ordinary top-protein cap.
    creator = ProteinSequenceCreator(**dict(settings, max_protein_sequences_per_variant=0))
    known_variants = next((p.known_variants for p in result.sorted_protein_sequences
                           if p.known_variants is not None), None)
    candidates, transcripts, pool_rows, hypothesis_meta = {}, {}, [], {}
    for pool_id, (description, pool_reads) in sorted(pools.items()):
        selected = set(pool_reads)
        subset = ReadEvidence(read_evidence.trimmed_base1_start, read_evidence.trimmed_ref, read_evidence.trimmed_alt,
                              *[[r for r in getattr(read_evidence, allele + "_reads") if r in selected]
                                for allele in ("ref", "alt", "other")])
        proteins = creator.sorted_protein_sequences_for_variant(variant, subset, transcript_id_whitelist)
        if known_variants is not None:
            proteins = [p.with_known_variants(known_variants) for p in proteins]
        exported = protein_hypothesis_records(proteins, event_id, evidence, labels)
        for protein, row in zip(proteins, exported):
            hypothesis_meta.setdefault(
                row["hypothesis_id"],
                dict(
                    amino_acids=getattr(protein, "amino_acids", None),
                    mutant_amino_acids=getattr(protein, "mutant_amino_acids", None),
                ),
            )
            for translation in protein.translations:
                candidate, tx = translation_rna_candidate(translation, event_id)
                key = candidate["candidate_id"]
                existing = candidates.setdefault(key, candidate)
                existing["pool_ids"].append(pool_id)
                existing["hypothesis_ids"].append(row["hypothesis_id"])
                transcripts[key] = tx
        pool_rows.append(dict(pool_id=pool_id, description=description,
                              rna_support=evidence.support(pool_reads, "reads_in_reconstruction_pool", labels),
                              protein_hypotheses=exported,
                              no_result_reason=None if proteins else "no_alt_reads" if not subset.alt_reads
                              else "no_protein_at_configured_coverage_and_reference_settings"))
    candidates = [candidates[key] for key in sorted(candidates)]
    for candidate in candidates:
        for field in ("pool_ids", "hypothesis_ids"):
            candidate[field] = sorted(set(candidate[field]))
    cells, unassigned = {}, []
    for observations in observation_groups(reads):
        cell_rows = [_read_cell(read, labels) for read in observations]
        cell = cell_rows[0]
        if cell is None or any(c != cell for c in cell_rows):
            unassigned.extend(observations)
            continue
        row = cells.setdefault(cell["cell_id"], dict(cell, observations=[]))
        eligible_pools = {pool_id for pool_id, (description, _) in pools.items()
                          if description.get("header_sample", description.get("scope", {}).get("header_sample"))
                          == cell["scope"]["header_sample"]}
        eligible_candidates = [c for c in candidates if eligible_pools.intersection(c["pool_ids"])]
        attribution = attribute_read_observations(observations, eligible_candidates, transcripts,
                                 read_evidence.trimmed_ref, max_edits, min_overlap)
        row["observations"].append(dict(attribution, **attribute_candidate_proteins(attribution, eligible_candidates),
                                        rna_support=evidence.support(
            observations, "original_observations_compared_with_candidate_catalog", labels)))
    # A synonymous RNA ambiguity may still identify one protein. A cell can
    # carry unique and ambiguous observations, or express multiple proteins.
    for candidate in candidates:
        candidate.update(_cell_support(cells, candidate["candidate_id"], "candidate_ids", "status",
                                       evidence.base_quality_policy is not None))
    protein_support = [dict(hypothesis_id=key, **_cell_support(cells, key, "hypothesis_ids", "protein_status",
                                                            evidence.base_quality_policy is not None))
                       for key in sorted({h for c in candidates for h in c["hypothesis_ids"]})]
    no_result = ("no_reads" if not reads else "no_eligible_pools" if not pools
                 else "no_reconstructed_candidates" if not candidates else None)
    ordered_cells = [cells[key] for key in sorted(cells)]
    aggregation = _sample_aggregation(
        mode=mode,
        sample_id=labels.sample_id,
        source=labels.source,
        reads=reads,
        read_evidence=read_evidence,
        pools=pools,
        pool_rows=pool_rows,
        candidates=candidates,
        protein_support=protein_support,
        ordered_cells=ordered_cells,
        hypothesis_meta=hypothesis_meta,
    )
    event = dict(event_id=event_id, reconstruction_settings=creator.settings(), pools=pool_rows, candidates=candidates,
                no_result_reason=no_result, protein_attribution=protein_support,
                sample_aggregation=aggregation,
                cells=ordered_cells,
                excluded_from_pool=evidence.support(excluded, "reads_without_requested_pool", labels),
                unresolved_cell_support=evidence.support(unassigned, "reads_without_resolved_cell", labels),
                input_support=evidence.support(reads, "all_input_observations", labels))

    if partial_read_support:
        def eligible(group):
            scopes = [_pool(read, labels, "sample", {}) for read in group]
            if any(scope is None for scope in scopes):
                return []
            samples = {scope["scope"]["header_sample"] for scope in scopes}
            if len(samples) != 1:
                return []
            sample, = samples
            eligible_pools = {key for key, (description, _) in pools.items()
                              if description.get("header_sample", description.get("scope", {}).get("header_sample"))
                              == sample}
            return [c for c in candidates if eligible_pools.intersection(c["pool_ids"])]

        def cell_id(group):
            rows = [_read_cell(read, labels) for read in group]
            return rows[0]["cell_id"] if rows and rows[0] is not None and all(r == rows[0] for r in rows) else None

        scored = score_fragments(reads, candidates, transcripts, read_evidence.trimmed_ref, evidence, labels,
                                 max_edits=max_edits, min_overlap=min_overlap, catalog_complete=True,
                                 eligible_candidates=eligible, cell_for_fragment=cell_id)
        event["partial_read_support"] = scored
        # The enclosing event already exports this exact candidate catalog.
        del scored["candidates"]
        scored["unresolved_cell_fragments"] = sum(f["cell_id"] is None for f in scored["fragments"])
        rna_scores = {r["candidate_id"]: r for r in scored["candidate_scores"]}
        protein_scores = {r["hypothesis_id"]: r for r in scored["protein_scores"]}
        for candidate in candidates:
            candidate["partial_read_support"] = rna_scores[candidate["candidate_id"]]
        for protein in protein_support:
            protein["partial_read_support"] = protein_scores[protein["hypothesis_id"]]
        for cell in ordered_cells:
            cell["partial_read_support"] = summarize_fragments(
                [f for f in scored["fragments"] if f["cell_id"] == cell["cell_id"]],
                rna_scores, protein_scores, evidence.base_quality_policy is not None)
    return event


def reconstruct_cell_groups(isovar_results, alignment_file, *, sample_id, source, mode="sample",
                            cell_groups=None, max_edits=1, min_overlap=10, read_collector=None,
                            transcript_id_whitelist=None, base_quality_policy=None, partial_read_support=False):
    """Reconstruct local protein candidates by pool and attribute original cell evidence.

    Parameters
    ----------
    isovar_results : iterable of IsovarResult
        Collected input evidence and recorded reconstruction settings. Pool
        discovery keeps all hypotheses regardless of the original protein cap.
    alignment_file : pysam.AlignmentFile
        Original alignments, used only to resolve cell/UMI labels.
    sample_id, source : str
        Explicit biological sample/timepoint and input namespaces.
    mode : {'sample', 'library', 'cell', 'group'}
        Discovery pool. Sample and group modes retain header SM boundaries;
        library and cell modes also retain the existing library/RG namespace.
    cell_groups : dict, optional
        Exported scoped cell ID to externally supplied group name. Required
        only for group mode; unmapped cells are excluded from discovery.
    max_edits : int
        Maximum anchored edit cost for compatibility (default 1). This is not
        a calibrated error probability. Every compatible alternative remains.
    min_overlap : int
        Minimum compared read bases including the allele (default 10).
    read_collector : ReadCollector, optional
        Collector used for the input, for metadata eligibility.
    transcript_id_whitelist : set of str, optional
        Restrict reconstruction to these reference transcripts.
    base_quality_policy : BaseQualityPolicy, optional
        Add reported focal-allele quality categories to support and cell counts.
        Does not filter reconstruction or attribution, or score the full ORF.
    partial_read_support : bool
        Add catalog-relative fractional fragment scores for RNA and protein
        hypotheses, including per-cell summaries. Default False.

    Returns
    -------
    dict
        Versioned JSON-ready export with pools, candidates, original observation
        assignments, scoped cell IDs and evidence sets. Unique means only within
        the discovered catalog; it does not establish full-ORF expression.
    """
    if mode not in MODES:
        raise ValueError("Unknown cell reconstruction mode: %s" % mode)
    validate_comparison_settings(max_edits, min_overlap)
    if mode == "group":
        if not isinstance(cell_groups, dict) or any(not isinstance(k, str) or not isinstance(v, str) or not v.strip()
                                                  for k, v in cell_groups.items()):
            raise ValueError("group mode requires a cell ID to nonempty group-name mapping")
    elif cell_groups is not None:
        raise ValueError("cell_groups applies only to group mode")
    evidence = ScopedEvidenceSets([sample_id, source], base_quality_policy)
    resolver = CellUmiAlleles(alignment_file, sample_id=sample_id, source=source, read_collector=read_collector)
    events = []
    for result in isovar_results:
        reads = result.read_evidence
        identities = {key for read in reads.ref_reads + reads.alt_reads + reads.other_reads for key in source_read_ids(read)}
        labels = resolver.labels(result.variant, identities)
        events.append(_event(result, labels, evidence, mode, cell_groups, max_edits, min_overlap,
                             transcript_id_whitelist, partial_read_support))
    return dict(**({} if base_quality_policy is None else dict(base_quality_policy=base_quality_policy.description())),
                **({} if not partial_read_support else dict(partial_read_support=True)),
                schema=SCHEMA, mode=mode, sample_id=sample_id, source=source, max_edits=max_edits,
                min_overlap=min_overlap, cell_groups=cell_groups, score_policy=COMPARISON_POLICY,
                interpretation="Observed RNA compatibility within a discovered local candidate catalog; "
                               "not calibrated expression probabilities, independent molecules or cell prevalence.",
                events=events, evidence_sets={key: evidence.sets[key] for key in sorted(evidence.sets)})


def reconstruct_cell_groups_from_sample_results(
    results_by_sample,
    manifest,
    *,
    mode="sample",
    cell_groups_by_sample=None,
    max_edits=1,
    min_overlap=10,
    read_collector=None,
    transcript_id_whitelist=None,
    base_quality_policy=None,
    partial_read_support=False,
    decompression_threads=NUM_RNA_DECOMPRESSION_THREADS,
):
    """Run cell-stratified reconstruction separately for each sample in a manifest.

    Biological samples and timepoints remain strictly separate: each sample gets
    its own candidate discovery, cell attribution, and traceable sample-level
    aggregation. Pooled technical libraries within one ``SampleGroup`` keep
    distinct ``input_library`` scopes so matching barcode strings never merge
    across libraries or timepoints.

    Parameters
    ----------
    results_by_sample : mapping of str to iterable of IsovarResult
        Per-sample results produced by `run_isovar_samples`.
    manifest : SampleManifest or sequence of SampleGroup
        Declared biological samples and technical libraries.
    mode : {'sample', 'library', 'cell', 'group'}
        Discovery pool mode applied independently within each sample.
    cell_groups_by_sample : mapping of str to dict, optional
        Required when ``mode == 'group'``: maps each ``sample_id`` to its
        scoped ``cell_id -> group_name`` dictionary.
    max_edits : int
        Maximum anchored edit cost for cell compatibility (default 1).
    min_overlap : int
        Minimum compared read bases including the allele (default 10).
    read_collector : ReadCollector, optional
        Collector used to build ``results_by_sample``.
    transcript_id_whitelist : set of str, optional
        Restrict reconstruction to these reference transcripts.
    base_quality_policy : BaseQualityPolicy, optional
        Add reported focal-allele quality categories without filtering.
    partial_read_support : bool
        Add fractional fragment scores per candidate/protein/cell.
    decompression_threads : int
        Threads per opened alignment handle.

    Returns
    -------
    dict
        Versioned multi-sample export (``isovar.multi_sample_cell_reconstruction.v1``)
        containing per-sample reconstructions, a traceable cross-sample summary,
        and an audit of raw cell barcodes kept strictly separate across samples
        or libraries.
    """
    sample_manifest = manifest if isinstance(manifest, SampleManifest) else SampleManifest(manifest)
    if mode == "group":
        if not isinstance(cell_groups_by_sample, dict):
            raise ValueError("group mode requires cell_groups_by_sample keyed by sample_id")
    elif cell_groups_by_sample is not None:
        raise ValueError("cell_groups_by_sample applies only to group mode")

    sample_reports = []
    raw_barcodes_to_cell_ids = defaultdict(set)
    raw_barcodes_to_samples = defaultdict(set)
    event_order = []
    event_rows = defaultdict(list)

    for group in sample_manifest.samples:
        if group.sample_id not in results_by_sample:
            raise KeyError(
                f"Sample {group.sample_id!r} in manifest is missing from results_by_sample"
            )
        sample_results = list(results_by_sample[group.sample_id])
        source_label = (
            f"pooled:{group.sample_id}[{','.join(group.library_ids)}]"
            if group.is_pooled
            else group.library_ids[0]
        )
        groups_for_sample = None
        if mode == "group":
            assert cell_groups_by_sample is not None
            if group.sample_id not in cell_groups_by_sample:
                raise KeyError(
                    f"cell_groups_by_sample is missing entry for sample {group.sample_id!r}"
                )
            groups_for_sample = cell_groups_by_sample[group.sample_id]

        with group.open_alignments(decompression_threads=decompression_threads) as alignment_file:
            report = reconstruct_cell_groups(
                sample_results,
                alignment_file,
                sample_id=group.sample_id,
                source=source_label,
                mode=mode,
                cell_groups=groups_for_sample,
                max_edits=max_edits,
                min_overlap=min_overlap,
                read_collector=read_collector,
                transcript_id_whitelist=transcript_id_whitelist,
                base_quality_policy=base_quality_policy,
                partial_read_support=partial_read_support,
            )
        sample_entry = dict(
            sample_id=group.sample_id,
            library_ids=list(group.library_ids),
            is_pooled=group.is_pooled,
            source=source_label,
            reconstruction=report,
        )
        sample_reports.append(sample_entry)

        for event in report["events"]:
            eid = event["event_id"]
            if eid not in event_rows:
                event_order.append(eid)
            agg = event["sample_aggregation"]
            for cell in event["cells"]:
                raw_barcodes_to_cell_ids[cell["cell_barcode"]].add(cell["cell_id"])
                raw_barcodes_to_samples[cell["cell_barcode"]].add(group.sample_id)
            event_rows[eid].append(
                dict(
                    sample_id=group.sample_id,
                    library_ids=list(group.library_ids),
                    no_result_reason=agg["no_result_reason"],
                    num_observed_trusted_cells=agg["num_observed_trusted_cells"],
                    cells_complete=event["input_support"]["cells_complete"],
                    umis_complete=event["input_support"]["umis_complete"],
                    hypotheses=[
                        dict(
                            hypothesis_id=h["hypothesis_id"],
                            amino_acids=h["amino_acids"],
                            mutant_amino_acids=h["mutant_amino_acids"],
                            num_unique_cells=h["num_unique_cells"],
                            num_ambiguous_cells=h["num_ambiguous_cells"],
                            total_attributed_cells=h["total_attributed_cells"],
                            supporting_libraries=h["supporting_libraries"],
                            evidence_set_ids=h["evidence_set_ids"],
                        )
                        for h in agg["hypotheses"]
                    ],
                )
            )

    shared_across_samples = sorted(
        cb for cb, sids in raw_barcodes_to_samples.items() if len(sids) > 1
    )
    shared_across_scopes = sorted(
        cb for cb, cids in raw_barcodes_to_cell_ids.items() if len(cids) > 1
    )
    cross_sample_summary = [
        dict(event_id=eid, samples=event_rows[eid]) for eid in event_order
    ]

    return dict(
        schema=MULTI_SAMPLE_SCHEMA,
        mode=mode,
        sample_ids=[group.sample_id for group in sample_manifest.samples],
        samples=sample_reports,
        cross_sample_summary=cross_sample_summary,
        shared_raw_barcodes_kept_separate=dict(
            across_samples=shared_across_samples,
            across_any_scope=shared_across_scopes,
        ),
        interpretation=(
            "Per-sample cell-stratified reconstruction keeping biological samples, "
            "timepoints, and pooled technical libraries strictly separate; counts across "
            "samples or libraries are not additive and do not estimate cell prevalence."
        ),
    )


def reconstruct_cell_groups_for_samples(
    variants,
    manifest,
    *,
    mode="sample",
    cell_groups_by_sample=None,
    max_edits=1,
    min_overlap=10,
    read_collector=None,
    protein_sequence_creator=None,
    transcript_id_whitelist=None,
    base_quality_policy=None,
    partial_read_support=False,
    decompression_threads=NUM_RNA_DECOMPRESSION_THREADS,
    **run_isovar_kwargs,
):
    """Run Isovar and cell-stratified reconstruction for every sample in a manifest.

    Convenience wrapper combining `run_isovar_samples` and
    `reconstruct_cell_groups_from_sample_results`. Biological samples/timepoints
    are never pooled across ``sample_id`` boundaries.
    """
    sample_manifest = manifest if isinstance(manifest, SampleManifest) else SampleManifest(manifest)
    results_by_sample = run_isovar_samples(
        variants=variants,
        manifest=sample_manifest,
        read_collector=read_collector,
        protein_sequence_creator=protein_sequence_creator,
        transcript_id_whitelist=transcript_id_whitelist,
        decompression_threads=decompression_threads,
        **run_isovar_kwargs,
    )
    return reconstruct_cell_groups_from_sample_results(
        results_by_sample,
        sample_manifest,
        mode=mode,
        cell_groups_by_sample=cell_groups_by_sample,
        max_edits=max_edits,
        min_overlap=min_overlap,
        read_collector=read_collector,
        transcript_id_whitelist=transcript_id_whitelist,
        base_quality_policy=base_quality_policy,
        partial_read_support=partial_read_support,
        decompression_threads=decompression_threads,
    )
