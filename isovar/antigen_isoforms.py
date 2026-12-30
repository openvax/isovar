"""Variant-free, targeted RNA reconstruction with conservative attribution.

Uses the same observed placements, exact overlaps and original segment
identities as SV reconstruction. Reference models are competitors, never
sequence donors. Transcript abundance is estimated separately by Salmon.
"""

from __future__ import annotations

from bisect import bisect_left
from collections import defaultdict
from collections.abc import Iterable
from dataclasses import asdict
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any, Literal

import pysam

from .antigen_reference import IsoformTarget
from .genetic_code import standard_genetic_code
from .read_collector import ReadCollector
from .rna_library import RnaLibraryIndex, original_library_context
from .rna_path_geometry import (
    PathPositions,
    PlacementIndex,
    path_contains,
    position_runs,
    prune_contained_paths,
)
from .rna_reconstruction import discover_rna_paths, support_rna_paths
from .transcript_path_frames import TranscriptPathModel
from .variant_library_counts import VariantLibraryCounts


def _coding(sequence, positions, models):
    readings = {}
    for model in models:
        reference = model.reference
        if reference.cds_start is None:
            continue
        # Transfer a frame through an observed, collinear complete codon.
        # Never choose a longest ORF or fill an uncovered start with reference.
        for q in range(len(sequence) - 2):
            offset = model.offsets.get(positions[q])
            if (offset is None or not reference.cds_start <= offset < reference.cds_end - 3
                    or (offset - reference.cds_start) % 3
                    or tuple(positions[q:q + 3]) != model.positions[offset:offset + 3]):
                continue
            complete_start = offset == reference.cds_start and sequence[q:q + 3] in standard_genetic_code.start_codons
            protein, stop = standard_genetic_code.translate(sequence[q:], first_codon_is_start=complete_start)
            if not protein:
                break
            key = (q, protein, complete_start, stop)
            row = readings.setdefault(key, dict(
                query_start=q, query_end=q + 3 * (len(protein) + stop), amino_acids=protein,
                complete_start=complete_start, observed_stop=stop,
                status="complete_CDS" if complete_start and stop else "partial_CDS", transcript_ids=[]))
            row["transcript_ids"].append(reference.transcript_id)
            break
    return sorted(readings.values(), key=lambda row: (row["query_start"], row["amino_acids"]))


def _candidate(sequence, positions, targets, models, model_index, annotated=()):
    positions = positions if isinstance(positions, PathPositions) else PathPositions(positions)
    if annotated:
        genes = sorted({t.gene_id for t in targets if t.reference.transcript_id in annotated})
    else:
        coordinates = defaultdict(set)
        for position in positions:
            if position is not None:
                contig, base, strand = position
                coordinates[contig, strand].add(base)
        coordinates = {key: sorted(bases) for key, bases in coordinates.items()}
        genes_set = set()
        for target in targets:
            reference = target.reference
            bases = coordinates.get((reference.contig, reference.strand), ())
            start = bisect_left(bases, reference.exons[0][0])
            if start < len(bases) and bases[start] < reference.exons[-1][1]:
                genes_set.add(target.gene_id)
        genes = sorted(genes_set)
    relevant = sorted({i for i, _ in model_index.overlapping(positions, 0, len(positions))})
    models = [models[i] for i in relevant]
    key = repr((sequence, positions)).encode()
    reaches_ends = any(positions[0] == model.positions[0] and positions[-1] == model.positions[-1]
                       for model in models)
    return dict(id="isovar_isoform_" + sha256(key).hexdigest()[:24], sequence=sequence,
                placements=positions, gene_ids=genes, annotated_transcript_ids=sorted(annotated),
                origin="reference_model" if annotated else "observed_assembly",
                reaches_annotated_transcript_ends=reaches_ends,
                coding=_coding(sequence, positions, models))


def _discover_gene_paths(
    groups,
    targets,
    collector,
    max_discovery_reads,
    max_paths,
    min_overlap,
    *,
    min_allele_support=2,
    min_allele_fraction=0.20,
    reference_paths_by_gene=None,
    max_error_rate: float | str | None = 0.0,
    calibration_by_read_group=None,
    default_calibration=None,
):
    """Budget each gene independently, then reconcile/support the combined paths."""
    by_gene = defaultdict(lambda: defaultdict(set))
    for target in targets:
        reference = target.reference
        by_gene[target.gene_id][reference.contig].add(
            (reference.exons[0][0], reference.exons[-1][1], reference.strand))
    paths, searches = {}, []
    for gene_id, regions in sorted(by_gene.items()):
        gene_refs = (
            reference_paths_by_gene.get(gene_id, ())
            if reference_paths_by_gene is not None
            else ()
        )
        found, discovery = discover_rna_paths(
            groups,
            regions,
            collector,
            max_discovery_reads,
            max_paths,
            min_overlap,
            min_allele_support=min_allele_support,
            min_allele_fraction=min_allele_fraction,
            reference_paths=gene_refs,
            max_error_rate=max_error_rate,
            calibration_by_read_group=calibration_by_read_group,
            default_calibration=default_calibration,
        )
        paths.update((path, None) for path in found)
        searches.append(dict(gene_id=gene_id, paths=len(found), **discovery))
    # Cross-gene maximality pruning avoids order-dependent partial sequences when genes overlap.
    maximal_paths = prune_contained_paths(paths)
    # A segment can occur in several gene partitions. Keep those counts local;
    # the one subsequent support pass supplies unique panel fragment counts.
    summary = dict(scope='per_gene', genes=searches,
                   max_discovery_reads=max_discovery_reads, max_paths=max_paths,
                   min_overlap=min_overlap, truncated=any(row['truncated'] for row in searches))
    use_consensus = max_error_rate is None or float(max_error_rate) > 0.0
    if use_consensus:
        summary["consensus_mode"] = "error_tolerant"
        summary["min_allele_support"] = min_allele_support
        summary["min_allele_fraction"] = min_allele_fraction
    return maximal_paths, summary


def _protein_groups(candidates, support):
    groups: dict[str, dict[str, Any]] = defaultdict(
        lambda: dict(isoform_ids=[], fully_covered_isoform_ids=[], whole_cds_segments=set()))
    for row in candidates:
        products = {c["amino_acids"] for c in row["coding"] if c["status"] == "complete_CDS"}
        for protein in sorted(products):
            group = groups[protein]
            group["isoform_ids"].append(row["id"])
            matching = [c for c in row["coding"] if c["amino_acids"] == protein and c["status"] == "complete_CDS"]
            if any(c["all_bases_observed"] for c in matching):
                group["fully_covered_isoform_ids"].append(row["id"])
            group["whole_cds_segments"].update(tuple(key) for c in matching for key in c["whole_cds_segments"])
    output = []
    for protein, group in sorted(groups.items()):
        ids = set(group["isoform_ids"])
        group["whole_cds_segments"] = [list(key) for key in sorted(group["whole_cds_segments"])]
        group["compatible_fragments"] = sum(c["fragments"] for c in support["equivalence_classes"] if ids.intersection(c["isoform_ids"]))
        output.append(dict(amino_acids=protein, **group))
    return output


def reconstruct_antigen_isoforms(
        bam: pysam.AlignmentFile, *, targets: Iterable[IsoformTarget], sample_id: str, source: str,
        reference_identity: dict[str, Any] | None = None,
        max_discovery_reads: int = 10000, max_paths: int = 256, min_overlap: int = 30,
        discovery_partition: Literal['panel', 'gene'] = 'panel',
        scratch_dir: str | Path | None = None, read_collector: ReadCollector | None = None,
        library_index: RnaLibraryIndex | None = None, read_filter_identity: str | None = None,
        library_counts: VariantLibraryCounts | None = None,
        max_error_rate: float | str | None = 0.0,
        min_allele_support: int = 2,
        min_allele_fraction: float = 0.20) -> dict[str, Any]:
    """Reconstruct targeted RNA without a nominated mutation.

    Parameters
    ----------
    bam : pysam.AlignmentFile
        Complete declared input; BAM, SAM and CRAM use the shared original-template index.
    targets : iterable of IsoformTarget
        All annotated competitors of the explicitly selected genes. Include
        related loci when shared reads could otherwise be misattributed.
    sample_id, source : str
        Explicit namespaces retained alongside original RG/QNAME identities.
    reference_identity : dict, optional
        Alignment/annotation identity and file checksums supplied by the caller.
    max_discovery_reads, max_paths, min_overlap : int
        Discovery resource limits and minimum exact overlap. All eligible
        records are subsequently checked for support, including omitted reads.
    discovery_partition : {"panel", "gene"}
        Apply discovery budgets across the panel (compatibility default), or
        independently to each gene for large catalogues. Gene mode reports
        counts/truncation per gene; overlapping memberships are never summed
        as unique reads. Both modes use one joint original-fragment support pass.
    read_collector : ReadCollector, optional
        Shared record/sequence policy for discovery and support. Defaults to
        ReadCollector.for_rna_paths(). Original mate identities are retained;
        the small-variant merge_overlapping_fragments override is unsupported.
    library_index : RnaLibraryIndex, optional
        Open index for this same BAM, reference and eligibility policy. Reuse
        avoids another whole-library scan; ownership remains with the caller.
    read_filter_identity : str, optional
        Stable identity required when reusing an index with a custom filter.
    scratch_dir : str or Path, optional
        Temporary index/conversion directory when no library index is supplied.
    library_counts : VariantLibraryCounts, optional
        Precomputed whole-library denominators (for example from
        :meth:`VariantLibraryCounts.from_flagstat`) used to attach uniform
        ``reads_per_million`` / ``fragments_per_million`` (and ``aligned_*``
        rates) to isoforms, partial sequences, and protein groups without
        rescanning the BAM/CRAM.
    max_error_rate : float, ``"auto"``, or None, optional
        Alignment edit-rate tolerance controlling consensus polishing and
        support attribution: ``0.0`` (default) runs strict exact preservation;
        ``"auto"`` or ``None`` calibrates per-read-group tolerances from
        :class:`LibraryCalibration` (auto-calibrating from ``bam`` when no
        ``read_end_profile`` was supplied); a float in ``(0, 0.5)`` sets an
        explicit edit-rate tolerance.
    min_allele_support : int, optional
        Minimum distinct fragments required to call a segregating allele when
        ``max_error_rate`` enables consensus polishing (default 2).
    min_allele_fraction : float, optional
        Minimum covering-fragment fraction required to treat an allele as
        segregating via the fraction gate (default 0.20).

    Returns
    -------
    dict
        Versioned sequence/evidence result. Compatible fragments are not TPM or
        independent molecules. Exact mode (``max_error_rate=0.0``) leaves noisy
        reads unassigned unless calibrated (``"auto"``) or nonzero tolerance is
        requested.
    """
    targets = tuple(targets)
    if discovery_partition not in {'panel', 'gene'}:
        raise ValueError("discovery_partition must be 'panel' or 'gene'")
    if not targets or not all(isinstance(t, IsoformTarget) for t in targets):
        raise ValueError("Provide at least one IsoformTarget")
    targets = tuple(sorted(targets, key=lambda t: t.reference.transcript_id))
    if not sample_id or not source:
        raise ValueError("Explicit sample_id and source are required")
    if library_counts is not None:
        if not isinstance(library_counts, VariantLibraryCounts):
            raise TypeError("library_counts must be a VariantLibraryCounts instance or None")
        if library_counts.sample_id != sample_id:
            raise ValueError(
                "library_counts sample_id %r disagrees with sample_id %r"
                % (library_counts.sample_id, sample_id)
            )
    samples = {row["SM"] for row in bam.header.to_dict().get("RG", []) if row.get("SM")}
    if len(samples) > 1:
        raise ValueError("The BAM declares multiple samples; reconstruct each sample separately")
    if len({t.reference.reference_name for t in targets}) != 1:
        raise ValueError("Targets must share one alignment assembly")
    from .rna_consensus import parse_max_error_rate

    for name, value in (("max_discovery_reads", max_discovery_reads), ("max_paths", max_paths), ("min_overlap", min_overlap), ("min_allele_support", min_allele_support)):
        if type(value) is not int or value < 1:
            raise ValueError("%s must be a positive integer" % name)
    resolved_max_error_rate = parse_max_error_rate(max_error_rate)
    use_consensus = resolved_max_error_rate is None or resolved_max_error_rate > 0.0
    if isinstance(min_allele_fraction, bool) or not isinstance(min_allele_fraction, (int, float)) or not 0.0 < float(min_allele_fraction) <= 0.5:
        raise ValueError("min_allele_fraction must be in (0.0, 0.5]")
    names = [t.reference.transcript_id for t in targets]
    if len(set(names)) != len(names):
        raise ValueError("Reference transcript IDs must be unique")
    lengths = dict(zip(bam.references, bam.lengths))
    for target in targets:
        r = target.reference
        if r.contig not in lengths or r.exons[-1][1] > lengths[r.contig]:
            raise ValueError("Target transcript lies outside the BAM reference: %s" % r.transcript_id)
    collector = read_collector if read_collector is not None else ReadCollector.for_rna_paths()
    collector = collector.resolve_for_alignment(bam)
    if not collector.merge_overlapping_fragments:
        raise ValueError('merge_overlapping_fragments is not a control for original RNA paths')
    cal_by_rg, default_cal = collector.calibrations_by_read_group()
    if resolved_max_error_rate is None and not cal_by_rg and default_cal is None:
        from .adapter_profile_inference import calibrate_alignment_by_read_group

        cal_by_rg, default_cal = calibrate_alignment_by_read_group(bam)
    regions = defaultdict(set)
    for t in targets:
        r = t.reference
        regions[r.contig].add((r.exons[0][0], r.exons[-1][1], r.strand))
    models = [TranscriptPathModel(t.reference) for t in targets]
    model_index = PlacementIndex({i: model.positions for i, model in enumerate(models)})
    reference_paths = tuple(
        (target.reference.sequence, model.positions)
        for target, model in zip(targets, models)
    )
    reference_paths_by_gene: dict[str, list[tuple[str, PathPositions]]] = defaultdict(list)
    for target, model in zip(targets, models):
        reference_paths_by_gene[target.gene_id].append(
            (target.reference.sequence, model.positions)
        )
    with TemporaryDirectory(dir=scratch_dir, prefix="isovar-isoforms-") as directory, original_library_context(
            bam, collector, directory, library_index=library_index,
            reference_name=targets[0].reference.reference_name, read_filter_identity=read_filter_identity) as groups:
        statistics = groups.statistics
        if discovery_partition == 'gene':
            paths, discovery = _discover_gene_paths(
                groups,
                targets,
                collector,
                max_discovery_reads,
                max_paths,
                min_overlap,
                min_allele_support=min_allele_support,
                min_allele_fraction=min_allele_fraction,
                reference_paths_by_gene=reference_paths_by_gene,
                max_error_rate=resolved_max_error_rate,
                calibration_by_read_group=cal_by_rg,
                default_calibration=default_cal,
            )
        else:
            paths, discovery = discover_rna_paths(
                groups,
                regions,
                collector,
                max_discovery_reads,
                max_paths,
                min_overlap,
                min_allele_support=min_allele_support,
                min_allele_fraction=min_allele_fraction,
                reference_paths=reference_paths,
                max_error_rate=resolved_max_error_rate,
                calibration_by_read_group=cal_by_rg,
                default_calibration=default_cal,
            )
        candidates = {}
        for target, model in zip(targets, models):
            r = target.reference
            key = r.sequence, model.positions
            if key in candidates:
                candidates[key]["annotated_transcript_ids"].append(r.transcript_id)
                candidates[key]["gene_ids"] = sorted(set(candidates[key]["gene_ids"]) | {target.gene_id})
            else:
                candidates[key] = _candidate(*key, targets, models, model_index, [r.transcript_id])
        # Build all candidate rows first and admit full-length novel isoforms before
        # computing partial container compatibility so discovery order never affects results.
        pending_rows = []
        for sequence, positions in paths:
            key = sequence, positions
            if key in candidates:
                continue
            pending_rows.append((key, _candidate(*key, targets, models, model_index)))
        ref_keys = list(candidates.keys())
        novel_full = []
        potential_partials = []
        for key, row in pending_rows:
            contained_in_ref = any(path_contains(rk, key) for rk in ref_keys)
            if not contained_in_ref and row["reaches_annotated_transcript_ends"]:
                novel_full.append((key, row))
            else:
                potential_partials.append((key, row))
        for key, row in novel_full:
            candidates[key] = row
        # Index candidates by every placed (contig, strand) they touch to avoid
        # cross-chromosome scans while preserving chimeric container matches.
        cands_by_cs: dict[tuple[str, str], list[tuple[tuple[Any, ...], dict[str, Any]]]] = defaultdict(list)
        all_cand_items = list(candidates.items())
        for ck, crow in all_cand_items:
            seen_cs = {(p[0], p[2]) for p in ck[1] if p is not None}
            for cs in seen_cs:
                cands_by_cs[cs].append((ck, crow))
        partial = []
        for key, row in potential_partials:
            first_p = next((p for p in key[1] if p is not None), None)
            search_pool = (
                all_cand_items
                if first_p is None
                else cands_by_cs.get((first_p[0], first_p[2]), ())
            )
            containers = [
                c["id"]
                for k, c in search_pool
                if path_contains(k, key)
            ]
            row["compatible_models"] = sorted(containers)
            partial.append(row)
        candidates = sorted(candidates.values(), key=lambda c: c["id"])
        support = support_rna_paths(
            groups,
            candidates + partial,
            regions,
            collector,
            bam.header.to_dict(),
            sample_id,
            source,
            max_error_rate=resolved_max_error_rate,
            calibration_by_read_group=cal_by_rg,
            default_calibration=default_cal,
        )
        full_ids = {c["id"] for c in candidates}
        support["fragments_without_full_transcript_assignment"] = sum(
            row["fragments"] for row in support["equivalence_classes"] if not full_ids.intersection(row["isoform_ids"]))
    for row in candidates + partial:
        # Compact placed runs leave insertions explicitly unplaced; query
        # sequence length remains available to reconstruct the placement map.
        row["mapping"] = [list(run) for run in position_runs(row.pop("placements"))]
        if row.get("sequence_status") == "not_observed":
            row["coverage"] = []
        if library_counts is not None:
            row.update(
                library_counts.normalize_counts(
                    reads=row["supporting_segments"],
                    fragments=row["supporting_fragments"],
                )
            )
            compat_rates = library_counts.normalize_counts(fragments=row["compatible_fragments"])
            uniq_rates = library_counts.normalize_counts(fragments=row["unique_fragments"])
            row["compatible_fragments_per_million"] = compat_rates["fragments_per_million"]
            row["compatible_aligned_fragments_per_million"] = compat_rates[
                "aligned_fragments_per_million"
            ]
            row["unique_fragments_per_million"] = uniq_rates["fragments_per_million"]
            row["unique_aligned_fragments_per_million"] = uniq_rates[
                "aligned_fragments_per_million"
            ]
    protein_groups = _protein_groups(candidates + partial, support)
    if library_counts is not None:
        for group in protein_groups:
            group_rates = library_counts.normalize_counts(fragments=group["compatible_fragments"])
            group["compatible_fragments_per_million"] = group_rates["fragments_per_million"]
            group["compatible_aligned_fragments_per_million"] = group_rates[
                "aligned_fragments_per_million"
            ]
    limitations = [
        "error_tolerant_consensus_reconstruction" if use_consensus else "exact_overlap_reconstruction",
        "RNA_does_not_establish_translation",
        "fragment_counts_are_not_molecule_counts",
        "unreported_alignments_not_recovered",
        "overlap_assembly_does_not_establish_end_to_end_phase",
    ]
    payload = dict(schema="isovar.antigen_isoforms.v1", sample_id=sample_id, source=source,
                collection=dict(collector.collection_parameters(), read_filter_identity=read_filter_identity),
                reference=reference_identity or {}, targets=[asdict(t) for t in targets],
                input=dict(records=statistics['records_scanned'], unique_records=statistics['unique_records'],
                           eligible_segments=statistics['eligible_segments'], excluded_records=statistics['excluded_records'], header=bam.header.to_dict()),
                discovery=discovery, isoforms=candidates, partial_sequences=partial, support=support,
                protein_groups=protein_groups, quantification=None,
                limitations=limitations)
    if library_counts is not None:
        payload["library_counts"] = library_counts.to_dict()
    return payload
