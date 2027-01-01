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

"""Unified nomination execution engine for local and breakpoint-junction reconstruction.

Owns the single serial/worker-pool lifecycle (persistent open BAM/CRAM handles,
adaptive worker budgeting, shared Tier-2 unmapped-tail rescue precomputation,
and reciprocal breakend deduplication) shared by ``run_isovar``,
``run_sv_variants``, and ``protein-sequences``.
"""

from __future__ import annotations

import atexit
from collections import OrderedDict, defaultdict
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from copy import deepcopy
from dataclasses import dataclass, field
import multiprocessing
import pickle
from typing import Any

from pysam import AlignmentFile
from varcode import ContigResolver, DEFAULT_RAISE_ON_ERROR, StructuralVariant, Variant, VariantCollection

from .alignment_open import (
    open_worker_alignment,
    resolve_cram_reference,
    resolve_worker_alignment_spec,
)
from .allele_read import AlleleRead
from .contig_resolution import resolve_reference_contig
from .default_parameters import (
    DEFAULT_SV_SOURCE_PROFILE,
    NUM_RNA_DECOMPRESSION_THREADS,
    SV_BREAKPOINT_WINDOW,
    SV_MAX_PATHS,
    SV_MAX_QUERIES,
    SV_MAX_QUERY_BASES,
    SV_MAX_READ_GROUPS,
    SV_MAX_RECORDS,
    SV_MAX_SCANNED_RECORDS,
    SV_MIN_ANCHOR_BASES,
    SV_TIMEOUT_SECONDS,
)
from .dna import reverse_complement_dna
from .dna_annotation import DNAAnnotationOptions
from .effect_prediction import (
    refine_germline_singleton_batch,
    refine_germline_singleton_effect,
    refine_somatic_cluster_effects,
    top_varcode_effect,
)
from .filtering import apply_filters
from .fusion import FusionBreakpoint
from .isovar_result import IsovarResult
from .logging import get_logger
from .ncorf_catalog import assess_variant_nc_orfs, resolve_nc_orf_catalog
from .protein_sequence import ProteinSequence
from .protein_sequence_creator import ProteinSequenceCreator
from .read_collector import (
    ReadCollector,
    WINDOWED_FETCH_MAX_BATCH,
    WINDOWED_FETCH_MAX_GAP_BP,
)
from .read_evidence import LocusReadActivity, ReadEvidence
from .rescue_paths import (
    insertion_rescue_targets,
    rescued_insertion_to_allele_read,
    rescued_junction_paths,
    run_unmapped_rescue_for_targets,
    sv_junction_rescue_targets,
)
from .rna_path_geometry import merge_intervals
from .sv_rna import reconstruct_sv_rna
from .sv_rna_collection import PooledIndexedAlignments, SVBudgetExceeded, SVSearchBudget
from .sv_rna_relations import EVENT_LINKED_RELATIONS, RETAINED_INTRON_RELATIONS
from .sv_source_preparation import breakend_to_fusion_breakpoint, prepare_sv_source_record
from .translation import SVTranslation
from .unmapped_rescue import RescueTarget, UnmappedRescueReport, rescue_unmapped_tail_by_group
from .variant_helpers import literal_indel_for_junction, rebind_unpickled_genome
from .variant_nomination import VariantNomination, nominate_sv_inputs
from .worker_budget import (
    adaptive_worker_budget,
    resolve_worker_decompression_threads,
    run_adaptive_pool_tasks,
    worker_budget_decision,
)

logger = get_logger(__name__)

SV_ANNOTATION_FLANK = 10000


class LazyPredictedEffect:
    """Picklable on-demand loader for top DNA effect prediction on zero-alt variants."""

    __slots__ = (
        "variant",
        "transcript_id_whitelist",
        "germline",
        "literal_fallback",
        "extra_orfs",
        "annotator",
        "raise_on_error",
    )

    def __init__(
        self,
        variant,
        transcript_id_whitelist=None,
        germline=None,
        *,
        literal_fallback=None,
        extra_orfs=None,
        annotator=None,
        raise_on_error=DEFAULT_RAISE_ON_ERROR,
    ):
        self.variant = variant
        self.transcript_id_whitelist = transcript_id_whitelist
        self.germline = germline
        self.literal_fallback = literal_fallback
        self.extra_orfs = extra_orfs
        self.annotator = annotator
        self.raise_on_error = raise_on_error

    def __call__(self):
        if self.literal_fallback is not None:
            opts = DNAAnnotationOptions(
                extra_orfs=self.extra_orfs,
                annotator=self.annotator,
                raise_on_error=self.raise_on_error,
            )
            return top_sv_effect(
                self.variant,
                transcript_id_whitelist=self.transcript_id_whitelist,
                literal_fallback=self.literal_fallback,
                germline=self.germline,
                dna_annotation_options=opts,
            )
        kwargs: dict[str, Any] = dict(
            variant=self.variant,
            transcript_id_whitelist=self.transcript_id_whitelist,
            raise_on_error=self.raise_on_error,
        )
        if self.germline is not None:
            kwargs["germline"] = self.germline
        if self.extra_orfs is not None:
            kwargs["extra_orfs"] = self.extra_orfs
        if self.annotator is not None:
            kwargs["annotator"] = self.annotator
        return top_varcode_effect(**kwargs)


def assess_and_select(
    creator,
    variant,
    read_evidence,
    transcript_id_whitelist,
    *,
    annotator=None,
    raise_on_error=DEFAULT_RAISE_ON_ERROR,
    precomputed_effects=None,
    coding_transcript_ids=None,
):
    """Run RNA read assessment and protein selection, honoring custom creator hooks."""
    effective_whitelist = (
        frozenset(coding_transcript_ids)
        if coding_transcript_ids is not None
        else transcript_id_whitelist
    )
    standard_hooks = all(
        getattr(getattr(creator, name, None), "__func__", None)
        is getattr(ProteinSequenceCreator, name)
        for name in ("translate_variant_reads", "sorted_protein_sequences_for_variant")
    )
    if not standard_hooks:
        return None, creator.sorted_protein_sequences_for_variant(
            variant=variant,
            read_evidence=read_evidence,
            transcript_id_whitelist=effective_whitelist,
        )
    assess_fn = getattr(creator.assess_variant_reads, "__func__", None)
    if assess_fn is ProteinSequenceCreator.assess_variant_reads:
        assessment = creator.assess_variant_reads(
            variant,
            read_evidence.alt_reads,
            transcript_id_whitelist,
            annotator=annotator,
            raise_on_error=raise_on_error,
            precomputed_effects=precomputed_effects,
            coding_transcript_ids=coding_transcript_ids,
        )
    else:
        assessment = creator.assess_variant_reads(
            variant, read_evidence.alt_reads, effective_whitelist
        )
    return assessment, creator.protein_sequences_from_assessment(assessment)


def assess_nc_orf_for_run(
    variant,
    read_evidence,
    resolved_nc_catalog,
    resolved_nc_index,
    protein_sequence_creator,
    *,
    sample_id,
    source,
    known_variants,
    library_counts,
):
    """Run ncORF assessment and attach library-normalized support counts when provided."""
    nc_orf_result = assess_variant_nc_orfs(
        variant,
        read_evidence,
        resolved_nc_catalog,
        resolved_nc_index,
        protein_sequence_creator,
        sample_id=sample_id,
        source=source,
        known_variants=known_variants,
    )
    if library_counts is not None and isinstance(nc_orf_result, dict):
        nc_inner = nc_orf_result.get("result")
        if isinstance(nc_inner, dict):
            nc_inner = dict(nc_inner)
            nc_inner["library_counts"] = library_counts.to_dict()
            enriched_cands = []
            for cand in nc_inner.get("protein_candidates", ()):
                cand_copy = dict(cand)
                sup = cand_copy.get("rna_support") or {}
                cand_copy.update(
                    library_counts.normalize_counts(
                        reads=sup.get("reads"), fragments=sup.get("fragments")
                    )
                )
                enriched_cands.append(cand_copy)
            nc_inner["protein_candidates"] = enriched_cands
            nc_orf_result = dict(nc_orf_result, result=nc_inner)
    return nc_orf_result


def alignment_contig_mapped_counts(alignment_file):
    """Return BAM/CRAM mapped read counts per contig from the index header, or ``{}``."""
    from .sample_manifest import PooledAlignmentFiles

    handles = (
        [lib_bam for _, lib_bam in alignment_file.libraries]
        if isinstance(alignment_file, PooledAlignmentFiles)
        else [alignment_file]
    )
    counts: dict[str, int] = {}
    for handle in handles:
        get_stats = getattr(handle, "get_index_statistics", None)
        if not callable(get_stats):
            continue
        try:
            stats = get_stats()
        except Exception:
            continue
        for entry in stats:
            contig = getattr(entry, "contig", None)
            mapped = getattr(entry, "mapped", 0)
            if contig is None:
                continue
            mapped_int = int(mapped or 0)
            counts[contig] = counts.get(contig, 0) + mapped_int
            stripped = contig.removeprefix("chr")
            if stripped != contig:
                counts[stripped] = counts.get(stripped, 0) + mapped_int
    return counts


def partition_variant_batches(
    variants,
    num_workers,
    *,
    max_batch_size=None,
    contig_weights=None,
):
    """Partition variants or nominations into locality-preserving work-stealing batches (#922)."""
    n = len(variants)
    k = min(num_workers, n)
    if k <= 1:
        return [list(enumerate(variants))]

    if max_batch_size is None:
        max_batch_size = max(1, min(64, (n + k * 4 - 1) // (k * 4)))

    def coord_target(item):
        local = getattr(item, "local_variant", None)
        if local is not None:
            return local
        return getattr(item, "variant", item)

    by_contig: OrderedDict[Any, list[tuple[int, Any]]] = OrderedDict()
    for idx, item in enumerate(variants):
        target = coord_target(item)
        by_contig.setdefault(getattr(target, "contig", None), []).append((idx, item))

    weights = contig_weights or {}
    batches: list[tuple[Any, list[tuple[int, Any]]]] = []
    for contig, entries in by_contig.items():
        entries.sort(key=lambda pair: (getattr(coord_target(pair[1]), "start", 0), pair[0]))
        runs: list[list[tuple[int, Any]]] = []
        current_run = [entries[0]]
        run_end = getattr(coord_target(entries[0][1]), "start", 0)
        for pair in entries[1:]:
            pos = getattr(coord_target(pair[1]), "start", 0)
            if (
                pos - run_end <= WINDOWED_FETCH_MAX_GAP_BP
                and len(current_run) < WINDOWED_FETCH_MAX_BATCH
            ):
                current_run.append(pair)
                if pos > run_end:
                    run_end = pos
            else:
                runs.append(current_run)
                current_run = [pair]
                run_end = pos
        runs.append(current_run)

        current_batch: list[tuple[int, Any]] = []
        for run in runs:
            if current_batch and len(current_batch) + len(run) > max_batch_size:
                batches.append((contig, current_batch))
                current_batch = list(run)
            else:
                current_batch.extend(run)
        if current_batch:
            batches.append((contig, current_batch))

    def batch_priority(entry):
        contig, batch = entry
        contig_str = "" if contig is None else str(contig)
        weight = weights.get(contig_str, weights.get(contig_str.removeprefix("chr"), 0))
        return (-weight, -len(batch), batch[0][0])

    batches.sort(key=batch_priority)
    return [batch for _, batch in batches]


def rescue_local_insertion_reads(
    nomination: VariantNomination,
    local_variant: Variant,
    read_evidence: ReadEvidence,
    alignment_file,
    *,
    genome,
    read_collector,
    transcript_id_whitelist=None,
    rescue_unmapped_oea: bool = True,
    rescue_unmapped_tail: bool = False,
    precomputed_tail_report: tuple[UnmappedRescueReport, int] | None = None,
) -> tuple[ReadEvidence, dict[str, Any] | None]:
    """Run unified Tier-1 OEA / Tier-2 unmapped-tail rescue for any bounded insertion."""
    from .sample_manifest import PooledAlignmentFiles
    from .sv_integration import build_bam_contig_resolver, resolve_bam_contig

    if not (rescue_unmapped_oea or rescue_unmapped_tail):
        return read_evidence, None
    inserted_seq = getattr(local_variant, "alt", None)
    if not inserted_seq or getattr(local_variant, "ref", ""):
        return read_evidence, None

    rescue_bam = (
        PooledIndexedAlignments(alignment_file, None, read_collector)
        if isinstance(alignment_file, PooledAlignmentFiles)
        else alignment_file
    )
    bam_resolver = build_bam_contig_resolver(rescue_bam, genome)
    if bam_resolver is None:
        return read_evidence, None
    bam_c = resolve_bam_contig(local_variant.contig, bam_resolver) or local_variant.contig
    ins_targets = insertion_rescue_targets(
        local_variant,
        inserted_seq,
        record_id=nomination.record_id,
        bam_contig=bam_c,
        transcript_id_whitelist=transcript_id_whitelist,
    )
    if not ins_targets:
        return read_evidence, None

    rescued_ins, rescue_reports = run_unmapped_rescue_for_targets(
        rescue_bam,
        ins_targets,
        rescue_unmapped_oea=rescue_unmapped_oea,
        rescue_unmapped_tail=rescue_unmapped_tail,
        precomputed_tail_report=precomputed_tail_report,
    )
    if not rescued_ins:
        return read_evidence, rescue_reports

    targets_by_id = {t.target_id: t for t in ins_targets}
    existing_segs = {
        sa[0]
        for r in read_evidence.alt_reads
        for sa in (getattr(r, "source_alignments", ()) or ())
    }
    extra_reads: list[AlleleRead] = []
    for rr in rescued_ins:
        if rr.segment_identity in existing_segs:
            continue
        converted = rescued_insertion_to_allele_read(rr, targets_by_id[rr.target_id])
        if converted is not None:
            existing_segs.add(rr.segment_identity)
            extra_reads.append(converted)
    if not extra_reads:
        return read_evidence, rescue_reports

    updated = ReadEvidence(
        trimmed_base1_start=read_evidence.trimmed_base1_start,
        trimmed_ref=read_evidence.trimmed_ref,
        trimmed_alt=read_evidence.trimmed_alt,
        ref_reads=read_evidence.ref_reads,
        alt_reads=tuple(read_evidence.alt_reads) + tuple(extra_reads),
        other_reads=read_evidence.other_reads,
    )
    return updated, rescue_reports


def literal_sv_summary(
    nomination: VariantNomination,
    variant,
    local_variant: Variant,
    protein_sequences: Sequence[ProteinSequence],
    *,
    genome,
    rescue_reports: dict[str, Any] | None = None,
    library_counts=None,
    filter_thresholds=None,
) -> dict[str, Any]:
    """Build ``sv_rna_result`` provenance for a symbolic SV assembled on the local route."""
    gene_names = sorted(
        {g for p in protein_sequences for g in getattr(p, "gene_names", ()) if g}
    )
    if not gene_names and genome is not None:
        try:
            gene_names = sorted(
                {
                    g.name
                    for g in genome.genes_at_locus(
                        local_variant.contig,
                        max(1, local_variant.start - 1),
                        local_variant.start + 1,
                    )
                    if g.name
                }
            )
        except Exception:
            gene_names = []
    inserted_seq = (
        nomination.geometry.literal_insertion_sequence
        if nomination.geometry is not None and nomination.geometry.literal_insertion_sequence
        else (local_variant.alt if getattr(local_variant, "is_insertion", False) else None)
    )
    summary: dict[str, Any] = dict(
        event_id=nomination.record_id,
        sv_type=getattr(variant, "sv_type", None),
        resolution_mode="literal_alt_assembly",
        inserted_sequence=inserted_seq,
        gene_names=gene_names,
        limitations=list(nomination.geometry.limitations) if nomination.geometry is not None else [],
        views=[],
        exploratory_orfs=None,
    )
    if rescue_reports is not None:
        summary["unmapped_rescue"] = rescue_reports
    if library_counts is not None:
        summary["library_counts"] = library_counts.to_dict()
    if filter_thresholds is not None:
        summary["junction_thresholds"] = {
            k: v
            for k, v in filter_thresholds.items()
            if k in ("min_num_alt_reads", "min_num_alt_fragments")
        }
    return summary


def resolve_nomination_result_variant(
    nomination: VariantNomination,
    genome,
    resolver: ContigResolver | None,
):
    """Return the caller-facing variant bound to ``genome`` when needed."""
    if nomination.from_literal or nomination.structural_record is None or genome is None or resolver is None:
        return nomination.variant
    from .sv_integration import sv_variant_for_result

    bound = sv_variant_for_result(nomination.structural_record, genome, resolver)
    return nomination.variant if bound == nomination.variant else bound


def reconstruct_local_nomination_standalone(
    nomination: VariantNomination,
    alignment_file,
    *,
    genome,
    resolver: ContigResolver,
    read_collector,
    protein_sequence_creator,
    transcript_id_whitelist=None,
    rescue_unmapped_oea: bool = True,
    rescue_unmapped_tail: bool = False,
    local_evidence=None,
    precomputed_tail_report: tuple[UnmappedRescueReport, int] | None = None,
):
    """Attempt local allele assembly + insertion rescue for standalone SV callers."""
    local_variant = nomination.resolve_local_variant(genome, resolver)
    if local_variant is None:
        return local_evidence, None, None
    result_variant = resolve_nomination_result_variant(nomination, genome, resolver)
    read_evidence = local_evidence
    rescue_reports = None
    protein_sequences: list[ProteinSequence] = []
    try:
        if read_evidence is None:
            read_evidence = read_collector.read_evidence_for_variant(
                variant=local_variant,
                alignment_file=alignment_file,
            )
            _, protein_sequences = assess_and_select(
                protein_sequence_creator,
                local_variant,
                read_evidence,
                transcript_id_whitelist,
            )
        if not protein_sequences and getattr(local_variant, "is_insertion", False):
            updated_ev, rescue_reports = rescue_local_insertion_reads(
                nomination,
                local_variant,
                read_evidence,
                alignment_file,
                genome=genome,
                read_collector=read_collector,
                transcript_id_whitelist=transcript_id_whitelist,
                rescue_unmapped_oea=rescue_unmapped_oea,
                rescue_unmapped_tail=rescue_unmapped_tail,
                precomputed_tail_report=precomputed_tail_report,
            )
            if updated_ev is not read_evidence:
                read_evidence = updated_ev
                _, protein_sequences = assess_and_select(
                    protein_sequence_creator,
                    local_variant,
                    read_evidence,
                    transcript_id_whitelist,
                )
    except Exception as error:
        logger.debug(
            "Local reconstruction for %s fell back to breakpoint junction path: %s",
            nomination.record_id,
            error,
        )
        protein_sequences = []
    if not protein_sequences:
        return read_evidence, rescue_reports, None
    summary = literal_sv_summary(
        nomination,
        result_variant,
        local_variant,
        protein_sequences,
        genome=genome,
        rescue_reports=rescue_reports,
    )
    return read_evidence, rescue_reports, (result_variant, read_evidence, protein_sequences, summary)


def should_attempt_local_insertion_rescue(
    nomination: VariantNomination,
    locus_activity: LocusReadActivity | None,
    *,
    has_precomputed_tail: bool = False,
) -> bool:
    """Decide whether a local insertion with zero proteins warrants unmapped-mate rescue."""
    local_variant = nomination.local_variant
    if local_variant is None or not getattr(local_variant, "is_insertion", False):
        return False
    if not nomination.from_literal or has_precomputed_tail:
        return True
    if locus_activity is not None and locus_activity.has_breakpoint_signal:
        return True
    alt_len = len(getattr(local_variant, "alt", "") or "")
    if locus_activity is not None and locus_activity.max_read_length > 0:
        return 2 * alt_len > locus_activity.max_read_length
    return alt_len >= 2 * SV_MIN_ANCHOR_BASES


def should_attempt_indel_junction_fallback(
    nomination: VariantNomination,
    local_result: IsovarResult | None,
    locus_activity: LocusReadActivity | None,
) -> bool:
    """Decide whether a nomination with no local protein should enter junction reconstruction.

    Explicit structural variants and unbounded literal indels (exceeding
    ``SV_BREAKPOINT_WINDOW``) remain unconditionally junction-eligible. Bounded
    literal indels (simple or compound, of any length) fall back ONLY when local
    locus inspection observed breakpoint evidence (unconsumed biological
    soft-clips, split/``SA`` alignments, ``OEA`` unmapped mates, or
    event-matching CIGAR ``N`` skips) OR the edit span exceeds single-CIGAR
    reach relative to observed read length. Single-base SNVs and quiet or
    unexpressed short-indel loci perform zero extra BAM seeks.
    """
    if local_result is not None and local_result.sorted_protein_sequences:
        return False
    if not nomination.supports_junction_reconstruction:
        return False
    if not nomination.from_literal or nomination.local_variant is None:
        return True
    edit = literal_indel_for_junction(nomination.local_variant)
    if edit is None:
        return False
    if locus_activity is not None and locus_activity.has_breakpoint_signal:
        return True
    edit_span = max(edit.end0 - edit.start0, len(edit.alt))
    if locus_activity is not None and locus_activity.max_read_length > 0:
        return 2 * edit_span > locus_activity.max_read_length
    return edit_span >= 2 * SV_MIN_ANCHOR_BASES


def top_sv_effect(
    variant,
    transcript_id_whitelist=None,
    *,
    literal_fallback=None,
    germline=None,
    precomputed_effects=None,
    dna_annotation_options=None,
):
    """Select the highest-priority Varcode effect for an SV or bounded literal fallback."""
    opts = (
        DNAAnnotationOptions.coerce(dna_annotation_options)
        if dna_annotation_options is not None
        else None
    )
    raise_on_error = opts.raise_on_error if opts is not None else None
    has_custom_opts = opts is not None and (
        opts.extra_orfs is not None
        or opts.annotator is not None
        or opts.raise_on_error is not None
    )
    effect = None
    try:
        if precomputed_effects is not None:
            effects = precomputed_effects.effects_for_variant(variant)
        elif (has_custom_opts or germline is not None) and isinstance(
            variant, (Variant, StructuralVariant)
        ):
            effect_kwargs = (
                opts.to_effect_kwargs(germline=germline)
                if opts is not None
                else {"germline": germline}
            )
            effects = VariantCollection([variant]).effects(**effect_kwargs)
        else:
            effects = variant.effects()
        if transcript_id_whitelist is not None:
            filtered = effects.filter(
                lambda e: getattr(e, "transcript_id", None) in transcript_id_whitelist
            )
            if len(filtered) > 0:
                effects = filtered
        if len(effects) > 0:
            effect = effects.top_priority_effect()
    except Exception:
        if raise_on_error is True:
            raise
        effect = None
    if literal_fallback is not None and (
        effect is None or getattr(effect, "mutant_protein_sequence", None) is None
    ):
        try:
            literal_kwargs = {}
            if opts is not None:
                literal_kwargs = {
                    "extra_orfs": opts.extra_orfs,
                    "annotator": opts.annotator,
                    "raise_on_error": opts.raise_on_error,
                }
            literal_effect = top_varcode_effect(
                variant=literal_fallback,
                transcript_id_whitelist=transcript_id_whitelist,
                germline=germline,
                precomputed_effects=precomputed_effects,
                **literal_kwargs,
            )
            if literal_effect is not None:
                return literal_effect
        except Exception:
            if raise_on_error is True:
                raise
    return effect


def unassessed_rna_result(
    variant, reason, *, transcript_id_whitelist, germline_context, dna_opts,
    precomputed_dna_effects, retain_varcode_effects, protein_sequence_creator,
    sample_id, library_ids, library_counts, phasing_settings, filter_thresholds, filter_flags,
):
    """Keep annotation and sample provenance for a deliberately unfetched literal allele."""
    loader = effect = retained = None
    annotation = dict(
        transcript_id_whitelist=transcript_id_whitelist, germline=germline_context,
        extra_orfs=dna_opts.extra_orfs, annotator=dna_opts.annotator, raise_on_error=dna_opts.raise_on_error,
    )
    if precomputed_dna_effects is None:
        loader = LazyPredictedEffect(variant, **annotation)
    else:
        effect = top_varcode_effect(variant, precomputed_effects=precomputed_dna_effects, **annotation)
        if retain_varcode_effects:
            retained = precomputed_dna_effects.effects_for_variant(variant)
    result = IsovarResult(
        variant=variant, read_evidence=ReadEvidence.from_variant_and_allele_reads(variant, []),
        predicted_effect=effect, _predicted_effect_loader=loader, varcode_effects=retained,
        rna_fetch_skip_reason=reason, protein_sequence_settings=protein_sequence_creator.settings(),
        sample_id=sample_id, library_ids=library_ids, library_counts=library_counts,
        phasing_settings=phasing_settings,
    )
    return apply_filters(result, filter_thresholds=filter_thresholds, filter_flags=filter_flags)


def reconstruct_local_nominations(
    indexed_nominations: Sequence[tuple[int, VariantNomination]],
    alignment_file,
    *,
    genome,
    transcript_id_whitelist,
    read_collector,
    protein_sequence_creator,
    filter_thresholds,
    filter_flags,
    known_variants,
    germline_context,
    resolved_nc_catalog,
    resolved_nc_index,
    resolved_sample_id,
    resolved_library_ids,
    rna_source_name,
    library_counts=None,
    retain_rna_assessment=True,
    dna_annotation_options=None,
    precomputed_effects=None,
    precomputed_coding_transcript_ids=None,
    retain_varcode_effects=False,
    defer_dna_effects=False,
    sv_options=None,
    precomputed_literal_tails: dict[int, tuple[UnmappedRescueReport, int]] | None = None,
    resolver: ContigResolver | None = None,
) -> list[tuple[int, IsovarResult, LocusReadActivity]]:
    """Run unified local read collection, optional insertion rescue, translation, and ncORF assessment."""
    effective_sample_id = resolved_sample_id or "sample"
    dna_opts = DNAAnnotationOptions.coerce(dna_annotation_options)
    opts = dict(sv_options or {})
    rescue_unmapped_oea = bool(opts.get("rescue_unmapped_oea", True))
    rescue_unmapped_tail = bool(opts.get("rescue_unmapped_tail", False))
    tails_by_idx = precomputed_literal_tails or {}

    if resolver is None and genome is not None and callable(getattr(genome, "contigs", None)):
        try:
            resolver = ContigResolver(genome.contigs(), reference_name=genome.reference_name)
        except Exception:
            resolver = None

    chunk_local_variants = []
    for _, nomination in indexed_nominations:
        assert nomination.local_variant is not None
        chunk_local_variants.append(nomination.local_variant)

    table_effects: dict[int, Any] = {}
    if (
        not defer_dna_effects
        and precomputed_effects is None
        and germline_context is not None
        and not retain_rna_assessment
    ):
        import gc

        for orig_idx, nomination in indexed_nominations:
            local_variant = nomination.local_variant
            assert local_variant is not None
            result_variant = resolve_nomination_result_variant(nomination, genome, resolver)
            if nomination.from_literal:
                table_effects[orig_idx] = top_varcode_effect(
                    variant=result_variant,
                    transcript_id_whitelist=transcript_id_whitelist,
                    germline=germline_context,
                    extra_orfs=dna_opts.extra_orfs,
                    annotator=dna_opts.annotator,
                    raise_on_error=dna_opts.raise_on_error,
                )
            else:
                table_effects[orig_idx] = top_sv_effect(
                    result_variant,
                    transcript_id_whitelist=transcript_id_whitelist,
                    literal_fallback=local_variant,
                    germline=germline_context,
                    dna_annotation_options=dna_opts,
                )
        gc.collect()

    if hasattr(read_collector, "read_evidence_and_activity_generator"):
        evidence_stream = read_collector.read_evidence_and_activity_generator(
            variants=chunk_local_variants,
            alignment_file=alignment_file,
        )
    else:
        evidence_stream = (
            (variant, ev, LocusReadActivity())
            for variant, ev in read_collector.read_evidence_generator(
                variants=chunk_local_variants,
                alignment_file=alignment_file,
            )
        )
    chunk_results: list[tuple[int, IsovarResult, LocusReadActivity]] = []
    for (orig_idx, nomination), (_, read_evidence, locus_activity) in zip(
        indexed_nominations, evidence_stream
    ):
        local_variant = nomination.local_variant
        assert local_variant is not None
        result_variant = resolve_nomination_result_variant(nomination, genome, resolver)
        variant_coding_transcript_ids = (
            precomputed_coding_transcript_ids.get(orig_idx)
            if precomputed_coding_transcript_ids is not None
            else None
        )
        assessment, protein_sequences = assess_and_select(
            protein_sequence_creator,
            local_variant,
            read_evidence,
            transcript_id_whitelist,
            annotator=dna_opts.annotator,
            raise_on_error=dna_opts.raise_on_error,
            precomputed_effects=precomputed_effects,
            coding_transcript_ids=variant_coding_transcript_ids,
        )
        rescue_reports = None
        if (
            not protein_sequences
            and (rescue_unmapped_oea or rescue_unmapped_tail)
            and should_attempt_local_insertion_rescue(
                nomination,
                locus_activity,
                has_precomputed_tail=orig_idx in tails_by_idx,
            )
        ):
            try:
                updated_ev, rescue_reports = rescue_local_insertion_reads(
                    nomination,
                    local_variant,
                    read_evidence,
                    alignment_file,
                    genome=genome,
                    read_collector=read_collector,
                    transcript_id_whitelist=transcript_id_whitelist,
                    rescue_unmapped_oea=rescue_unmapped_oea,
                    rescue_unmapped_tail=rescue_unmapped_tail,
                    precomputed_tail_report=tails_by_idx.get(orig_idx),
                )
                if updated_ev is not read_evidence:
                    read_evidence = updated_ev
                    assessment, protein_sequences = assess_and_select(
                        protein_sequence_creator,
                        local_variant,
                        read_evidence,
                        transcript_id_whitelist,
                        annotator=dna_opts.annotator,
                        raise_on_error=dna_opts.raise_on_error,
                        precomputed_effects=precomputed_effects,
                        coding_transcript_ids=variant_coding_transcript_ids,
                    )
            except Exception as error:
                logger.debug(
                    "Unmapped insertion rescue skipped for %s: %s",
                    nomination.record_id,
                    error,
                )

        if not retain_rna_assessment:
            assessment = None
        protein_sequences = [p.with_known_variants(known_variants) for p in protein_sequences]
        nc_orf_result = assess_nc_orf_for_run(
            local_variant,
            read_evidence,
            resolved_nc_catalog,
            resolved_nc_index,
            protein_sequence_creator,
            sample_id=effective_sample_id,
            source=rna_source_name,
            known_variants=known_variants,
            library_counts=library_counts,
        )

        predicted_effect_loader = None
        retained_effects = None
        if defer_dna_effects:
            predicted_effect = None
        elif precomputed_effects is not None:
            if nomination.from_literal:
                predicted_effect = top_varcode_effect(
                    variant=result_variant,
                    transcript_id_whitelist=transcript_id_whitelist,
                    germline=germline_context,
                    extra_orfs=dna_opts.extra_orfs,
                    annotator=dna_opts.annotator,
                    raise_on_error=dna_opts.raise_on_error,
                    precomputed_effects=precomputed_effects,
                )
            else:
                predicted_effect = top_sv_effect(
                    result_variant,
                    transcript_id_whitelist=transcript_id_whitelist,
                    literal_fallback=local_variant,
                    germline=germline_context,
                    precomputed_effects=precomputed_effects,
                    dna_annotation_options=dna_opts,
                )
            if retain_varcode_effects:
                retained_effects = precomputed_effects.effects_for_variant(result_variant)
        elif orig_idx in table_effects:
            predicted_effect = table_effects.pop(orig_idx)
        else:
            predicted_effect_loader = LazyPredictedEffect(
                result_variant,
                transcript_id_whitelist,
                germline_context,
                literal_fallback=None if nomination.from_literal else local_variant,
                extra_orfs=dna_opts.extra_orfs,
                annotator=dna_opts.annotator,
                raise_on_error=dna_opts.raise_on_error,
            )
            predicted_effect = None
            if read_evidence.alt_reads:
                predicted_effect = predicted_effect_loader()
                predicted_effect_loader = None

        sv_rna_result = None
        if not nomination.from_literal and protein_sequences:
            sv_rna_result = literal_sv_summary(
                nomination,
                result_variant,
                local_variant,
                protein_sequences,
                genome=genome,
                rescue_reports=rescue_reports,
                library_counts=library_counts,
                filter_thresholds=filter_thresholds,
            )

        isovar_result = IsovarResult(
            variant=result_variant,
            predicted_effect=predicted_effect,
            read_evidence=read_evidence,
            sorted_protein_sequences=protein_sequences,
            protein_sequence_settings=protein_sequence_creator.settings(),
            rna_assessment=assessment,
            nc_orf_result=nc_orf_result,
            sv_rna_result=sv_rna_result,
            sample_id=resolved_sample_id,
            library_ids=resolved_library_ids,
            library_counts=library_counts,
            _predicted_effect_loader=predicted_effect_loader,
            varcode_effects=retained_effects,
        )
        if not defer_dna_effects:
            isovar_result = apply_filters(
                isovar_result,
                filter_thresholds=filter_thresholds,
                filter_flags=filter_flags,
            )
        chunk_results.append((orig_idx, isovar_result, locus_activity))
    return chunk_results


def select_junction_nominations(
    nominations: Sequence[VariantNomination],
    local_results_by_idx: dict[int, IsovarResult],
    locus_activities_by_idx: dict[int, LocusReadActivity] | None = None,
) -> tuple[tuple[int, VariantNomination], ...]:
    """Return ``(orig_idx, nomination)`` entries requiring breakpoint-junction reconstruction."""
    activities = locus_activities_by_idx or {}
    selected: list[tuple[int, VariantNomination]] = []
    for idx, nomination in enumerate(nominations):
        local_result = local_results_by_idx.get(idx)
        if local_result is not None and nomination.local_variant is None:
            # Already reconstructed concurrently with the local batches.
            continue
        if not should_attempt_indel_junction_fallback(
            nomination, local_result, activities.get(idx)
        ):
            continue
        materialized = nomination.ensure_junction_geometry()
        if materialized is not None and materialized.supports_junction_reconstruction:
            selected.append((idx, materialized))
    return tuple(selected)


def sv_nomination_priority_key(
    index: int, nomination: VariantNomination
) -> tuple[int, int, int, int, int]:
    """Order heavier SV nominations first for dynamic work-stealing dispatch (#972)."""
    geometry = nomination.geometry
    if geometry is None:
        return (0, 0, 0, 0, index)
    n_junctions = len(geometry.junctions)
    interchromosomal = any(
        first.contig != second.contig for first, second in geometry.junctions
    )
    n_single = len(geometry.single_breakends)
    has_literal_ins = bool(geometry.literal_insertion_sequence)
    return (
        -n_junctions,
        -int(interchromosomal),
        -n_single,
        -int(has_literal_ins),
        index,
    )


def _canonical_breakend(end, resolver: ContigResolver) -> tuple[str, int, str | None]:
    resolved = resolve_reference_contig(resolver, end.contig).resolved_name or end.contig
    return (resolved, int(end.position), end.keeps)


def _junction_inserted_dna(variant, first, second) -> str:
    get_ins = getattr(variant, "junction_inserted_sequence", None)
    if not callable(get_ins):
        return ""
    try:
        raw = get_ins((first, second))
    except (TypeError, ValueError):
        return ""
    return raw.upper() if isinstance(raw, str) and raw else ""


def canonical_sv_geometry_key(
    nomination: VariantNomination,
    genome,
    resolver: ContigResolver,
) -> tuple | None:
    """Return an orientation-invariant key for deduplicating reciprocal SV nominations (#1068)."""
    if nomination.from_literal or nomination.local_variant is not None:
        return None
    record = nomination.structural_record
    geometry = nomination.geometry
    if record is None or geometry is None or geometry.literal_insertion_sequence is not None:
        return None
    if nomination.resolve_local_variant(genome, resolver) is not None:
        return None
    canon_junctions_list = []
    for first, second in geometry.junctions:
        fwd_ins = _junction_inserted_dna(record.variant, first, second)
        rev_ins = reverse_complement_dna(fwd_ins) if fwd_ins else ""
        a = _canonical_breakend(first, resolver)
        b = _canonical_breakend(second, resolver)
        canon_junctions_list.append(min((a, b, fwd_ins), (b, a, rev_ins)))
    canon_junctions = tuple(sorted(canon_junctions_list))
    canon_singles = tuple(
        sorted(_canonical_breakend(end, resolver) for end in geometry.single_breakends)
    )
    is_deletion = getattr(record.variant, "sv_type", None) == "DEL"
    return (
        is_deletion,
        canon_junctions,
        canon_singles,
        tuple(sorted(set(geometry.limitations))),
    )


def _oriented_view_signatures(
    nomination: VariantNomination, resolver: ContigResolver
) -> list[tuple[str, tuple]]:
    geometry = nomination.geometry
    assert geometry is not None
    record = nomination.structural_record

    def norm_bp(end, is_donor: bool):
        bp = breakend_to_fusion_breakpoint(end, is_donor)
        resolved = resolve_reference_contig(resolver, bp.contig).resolved_name or bp.contig
        return (resolved, bp.position, bp.strand)

    sigs: list[tuple[str, tuple]] = []
    for index, (first, second) in enumerate(geometry.junctions, 1):
        fwd_ins = _junction_inserted_dna(record.variant, first, second) if record is not None else ""
        rev_ins = reverse_complement_dna(fwd_ins) if fwd_ins else ""
        for orientation, (left, right), ins in (
            ("forward", (first, second), fwd_ins),
            ("reverse", (second, first), rev_ins),
        ):
            sigs.append(
                (f"{index}-{orientation}", (norm_bp(left, True), norm_bp(right, False), ins))
            )
    for index, end in enumerate(geometry.single_breakends, 1):
        sigs.append((f"single-{index}-donor", (norm_bp(end, True), None, "")))
        sigs.append((f"single-{index}-acceptor", (None, norm_bp(end, False), "")))
    return sigs


def sv_view_id_mapping(
    representative: VariantNomination,
    mate: VariantNomination,
    resolver: ContigResolver,
) -> tuple[dict[str, str], list[str]]:
    """Map representative view IDs onto a reciprocal mate's view IDs and order."""
    rep_by_sig: dict[tuple, list[str]] = defaultdict(list)
    for vid, sig in _oriented_view_signatures(representative, resolver):
        rep_by_sig[sig].append(vid)
    rep_to_mate: dict[str, str] = {}
    mate_order: list[str] = []
    for mate_vid, sig in _oriented_view_signatures(mate, resolver):
        mate_order.append(mate_vid)
        rep_vids = rep_by_sig.get(sig)
        if rep_vids:
            rep_to_mate[rep_vids.pop(0)] = mate_vid
    return rep_to_mate, mate_order


def adapt_sv_reconstruction_for_mate(
    rep_nomination: VariantNomination,
    rep_result: tuple[Any, ReadEvidence, list[ProteinSequence], dict[str, Any]],
    mate_nomination: VariantNomination,
    *,
    genome,
    resolver: ContigResolver,
) -> tuple[Any, ReadEvidence, list[ProteinSequence], dict[str, Any]]:
    """Project a deduplicated SV RNA reconstruction onto its reciprocal breakend mate."""
    from .sv_integration import sv_variant_for_result

    _rep_variant, rep_read_evidence, rep_proteins, rep_summary = rep_result
    mate_record = mate_nomination.structural_record
    assert mate_record is not None
    mate_variant = sv_variant_for_result(mate_record, genome, resolver)
    mate_id = mate_record.record_id
    mate_sv_type = getattr(mate_variant, "sv_type", None)
    rep_to_mate, mate_order = sv_view_id_mapping(rep_nomination, mate_nomination, resolver)

    mate_read_evidence = ReadEvidence(
        trimmed_base1_start=getattr(mate_variant, "start", 0),
        trimmed_ref=getattr(mate_variant, "ref", "") or "",
        trimmed_alt=getattr(mate_variant, "alt", "") or "",
        ref_reads=rep_read_evidence.ref_reads,
        alt_reads=rep_read_evidence.alt_reads,
        other_reads=rep_read_evidence.other_reads,
    )

    mate_proteins: list[ProteinSequence] = []
    for protein in rep_proteins:
        cloned_translations = []
        for tr in protein.translations:
            if isinstance(tr, SVTranslation):
                new_vid = rep_to_mate.get(tr.view_id, tr.view_id)
                new_rf = [
                    (rep_to_mate.get(vid, vid), phase, table)
                    for vid, phase, table in tr.reading_frame_keys
                ]
                cloned_translations.append(
                    SVTranslation(
                        amino_acids=tr.amino_acids,
                        contains_mutation=tr.contains_mutation,
                        mutation_start_idx=tr.mutation_start_idx,
                        mutation_end_idx=tr.mutation_end_idx,
                        ends_with_stop_codon=tr.ends_with_stop_codon,
                        frameshift=tr.frameshift,
                        cdna_sequence=tr.cdna_sequence,
                        reads=tr.reads,
                        reference_context=tr.reference_context,
                        event_id=mate_id,
                        view_id=new_vid,
                        path_id=tr.path_id,
                        departure_relations=tr.departure_relations,
                        source_kind=tr.source_kind,
                        reading_frame_keys=new_rf,
                    )
                )
            else:
                cloned_translations.append(tr)
        mate_proteins.append(ProteinSequence.from_translations(cloned_translations))

    mate_summary = deepcopy(rep_summary)
    mate_summary["event_id"] = mate_id
    mate_summary["sv_type"] = mate_sv_type
    order_index = {vid: pos for pos, vid in enumerate(mate_order)}
    views = mate_summary.get("views")
    if isinstance(views, list) and views:
        remapped_views = []
        for view in views:
            prov = view.get("event_provenance")
            old_vid = (
                prov.get("view_id")
                if isinstance(prov, dict) and prov.get("view_id")
                else str(view.get("event_id", "")).rsplit(":", 1)[-1]
            )
            new_vid = rep_to_mate.get(old_vid, old_vid)
            view["event_id"] = f"{mate_id}:{new_vid}"
            if isinstance(prov, dict):
                prov["record_id"] = mate_id
                prov["view_id"] = new_vid
                prov["sv_type"] = mate_sv_type
            remapped_views.append((order_index.get(new_vid, len(order_index)), view))
        remapped_views.sort(key=lambda item: item[0])
        mate_summary["views"] = [view for _, view in remapped_views]
    exploratory = mate_summary.get("exploratory_orfs")
    if isinstance(exploratory, list):
        for exp in exploratory:
            if isinstance(exp, dict) and isinstance(exp.get("event_id"), str):
                old_vid = exp["event_id"].rsplit(":", 1)[-1]
                new_vid = rep_to_mate.get(old_vid, old_vid)
                exp["event_id"] = f"{mate_id}:{new_vid}"
    return mate_variant, mate_read_evidence, mate_proteins, mate_summary


def precompute_shared_unmapped_tail_rescue(
    nominations: Sequence[VariantNomination],
    alignment_file,
    *,
    genome,
    resolver: ContigResolver,
    transcript_id_whitelist=None,
    sv_options: dict[str, Any],
    include_junction_targets: bool = True,
) -> tuple[dict[tuple[int, str], tuple[UnmappedRescueReport, int]], dict[int, Any]]:
    """Scan ``bam.fetch('*')`` once across all nominations before reconstruction (#1027)."""
    from .sample_manifest import PooledAlignmentFiles
    from .sv_integration import (
        adapt_prepared_references,
        annotation_label,
        build_bam_contig_resolver,
        resolve_bam_contig,
    )

    if len(nominations) <= 1 or isinstance(alignment_file, PooledAlignmentFiles):
        return {}, {}

    bam_resolver = build_bam_contig_resolver(alignment_file, genome)
    annotation = annotation_label(genome)
    annotation_flank = sv_options.get("annotation_flank", SV_ANNOTATION_FLANK)
    region_flank = sv_options.get("region_flank", SV_BREAKPOINT_WINDOW)
    target_groups: dict[tuple[int, str], list[RescueTarget]] = {}
    prepared_by_idx: dict[int, Any] = {}

    for idx, nomination in enumerate(nominations):
        local_variant = nomination.resolve_local_variant(genome, resolver)
        if (
            local_variant is not None
            and getattr(local_variant, "is_insertion", False)
            and bam_resolver is not None
        ):
            bam_c = resolve_bam_contig(local_variant.contig, bam_resolver) or local_variant.contig
            ins_targets = insertion_rescue_targets(
                local_variant,
                local_variant.alt,
                record_id=nomination.record_id,
                bam_contig=bam_c,
                transcript_id_whitelist=transcript_id_whitelist,
            )
            if ins_targets:
                target_groups[(idx, "literal")] = ins_targets

        if not include_junction_targets:
            continue
        record = nomination.structural_record
        geometry = nomination.geometry
        if record is None or geometry is None:
            continue
        prepared = prepare_sv_source_record(
            record,
            genome,
            resolver,
            annotation=annotation,
            annotation_flank=annotation_flank,
            region_flank=region_flank,
            geometry=geometry,
            include_hypotheses=False,
        )
        prepared_by_idx[idx] = prepared
        refs = adapt_prepared_references(prepared.references, bam_resolver, transcript_id_whitelist)
        junc_targets: list[RescueTarget] = []
        for view in prepared.views:
            if view.donor is not None:
                donor_c = resolve_bam_contig(view.donor.contig, bam_resolver)
                if donor_c is None:
                    continue
                donor = FusionBreakpoint(donor_c, view.donor.position, view.donor.strand)
            else:
                donor = None
            if view.acceptor is not None:
                acc_c = resolve_bam_contig(view.acceptor.contig, bam_resolver)
                if acc_c is None:
                    continue
                acceptor = FusionBreakpoint(acc_c, view.acceptor.position, view.acceptor.strand)
            else:
                acceptor = None
            if donor is None and acceptor is None:
                continue
            junc_targets.extend(
                sv_junction_rescue_targets(
                    record_id=record.record_id,
                    view_id=view.view_id,
                    donor=donor,
                    acceptor=acceptor,
                    refs=refs,
                    inserted_sequence=view.inserted_sequence,
                )
            )
        if junc_targets:
            target_groups[(idx, "junction")] = junc_targets

    if not target_groups:
        return {}, prepared_by_idx

    has_literal_targets = any(kind == "literal" for _idx, kind in target_groups)
    max_scan = (
        None
        if has_literal_targets
        else sv_options.get("max_scanned_records", SV_MAX_SCANNED_RECORDS)
    )
    try:
        reports_by_group, total_iterated = rescue_unmapped_tail_by_group(
            alignment_file,
            target_groups,
            max_unmapped_records=max_scan,
        )
    except Exception as error:
        logger.debug("Shared Tier 2 unmapped-tail rescue pre-pass skipped: %s", error)
        return {}, prepared_by_idx
    return (
        {key: (report, total_iterated) for key, report in reports_by_group.items()},
        prepared_by_idx,
    )


_NOMINATION_WORKER_STATE: dict[str, Any] = {}


def close_nomination_worker() -> None:
    """Close any open BAM/CRAM handle held by a nomination worker process."""
    stack = _NOMINATION_WORKER_STATE.pop("stack", None)
    _NOMINATION_WORKER_STATE.clear()
    if stack is not None:
        stack.close()


def init_nomination_worker(config, worker_decompression_threads: int) -> None:
    """Initialize persistent BAM/CRAM handle, contig resolver, and optional ncORF catalog once per worker."""
    close_nomination_worker()
    (
        alignment_spec,
        reference_filename,
        genome,
        transcript_id_whitelist,
        read_collector,
        protein_sequence_creator,
        filter_thresholds,
        filter_flags,
        known_variants,
        germline_context,
        nc_orf_catalog,
        resolved_sample_id,
        resolved_library_ids,
        rna_source_name,
        library_counts,
        retain_rna_assessment,
        raise_on_error,
        defer_dna_effects,
        precomputed_coding_transcript_ids,
        sv_options,
    ) = config

    if nc_orf_catalog is not None:
        resolved_nc_catalog, resolved_nc_index = resolve_nc_orf_catalog(
            nc_orf_catalog, genome=genome
        )
    else:
        resolved_nc_catalog, resolved_nc_index = None, None

    stack = ExitStack()
    aln = open_worker_alignment(
        alignment_spec,
        stack=stack,
        reference_filename=reference_filename,
        threads=worker_decompression_threads,
        alignment_file_cls=AlignmentFile,
    )
    resolver = (
        ContigResolver(genome.contigs(), reference_name=genome.reference_name)
        if genome is not None and callable(getattr(genome, "contigs", None))
        else None
    )
    _NOMINATION_WORKER_STATE.update(
        stack=stack,
        alignment=aln,
        genome=genome,
        resolver=resolver,
        transcript_id_whitelist=transcript_id_whitelist,
        read_collector=read_collector,
        protein_sequence_creator=protein_sequence_creator,
        filter_thresholds=filter_thresholds,
        filter_flags=filter_flags,
        known_variants=known_variants,
        germline_context=germline_context,
        resolved_nc_catalog=resolved_nc_catalog,
        resolved_nc_index=resolved_nc_index,
        resolved_sample_id=resolved_sample_id,
        resolved_library_ids=resolved_library_ids,
        rna_source_name=rna_source_name,
        library_counts=library_counts,
        retain_rna_assessment=retain_rna_assessment,
        raise_on_error=raise_on_error,
        defer_dna_effects=defer_dna_effects,
        precomputed_coding_transcript_ids=precomputed_coding_transcript_ids,
        sv_options=sv_options,
    )
    atexit.register(close_nomination_worker)


def worker_run_local_batch(task):
    """Run one dynamic local nomination batch on the worker's persistent BAM handle (#922, #1062)."""
    if isinstance(task, tuple) and len(task) == 2 and isinstance(task[1], dict):
        indexed_nominations, batch_literal_tails = task
    else:
        indexed_nominations, batch_literal_tails = task, {}
    state = _NOMINATION_WORKER_STATE
    rebind_unpickled_genome(indexed_nominations, state["genome"])
    chunk_results = reconstruct_local_nominations(
        indexed_nominations,
        state["alignment"],
        genome=state["genome"],
        transcript_id_whitelist=state["transcript_id_whitelist"],
        read_collector=state["read_collector"],
        protein_sequence_creator=state["protein_sequence_creator"],
        filter_thresholds=state["filter_thresholds"],
        filter_flags=state["filter_flags"],
        known_variants=state["known_variants"],
        germline_context=state["germline_context"],
        resolved_nc_catalog=state["resolved_nc_catalog"],
        resolved_nc_index=state["resolved_nc_index"],
        resolved_sample_id=state["resolved_sample_id"],
        resolved_library_ids=state["resolved_library_ids"],
        rna_source_name=state["rna_source_name"],
        library_counts=state["library_counts"],
        retain_rna_assessment=state["retain_rna_assessment"],
        dna_annotation_options=DNAAnnotationOptions(raise_on_error=state["raise_on_error"]),
        precomputed_coding_transcript_ids=state["precomputed_coding_transcript_ids"],
        defer_dna_effects=state["defer_dna_effects"],
        sv_options=state["sv_options"],
        precomputed_literal_tails=batch_literal_tails,
        resolver=state["resolver"],
    )
    for _, res, _activity in chunk_results:
        for protein in res.sorted_protein_sequences:
            protein.known_variants = None
        loader = getattr(res, "_predicted_effect_loader", None)
        if loader is not None:
            loader.germline = None
    return chunk_results


def worker_collect_germline_batch(indexed_qname_triples):
    """Collect filtered germline read evidence on the worker's persistent BAM handle."""
    state = _NOMINATION_WORKER_STATE
    rebind_unpickled_genome(indexed_qname_triples, state["genome"])
    variants = [variant for _, variant, _ in indexed_qname_triples]
    qnames_map = {variant: qnames for _, variant, qnames in indexed_qname_triples}
    collected = list(
        state["read_collector"].read_evidence_generator(
            variants,
            state["alignment"],
            allowed_query_names_by_variant=qnames_map,
            include_consensus_clips=False,
        )
    )
    return [
        (g_idx, ev)
        for (g_idx, _, _), (_, ev) in zip(indexed_qname_triples, collected)
    ]


def worker_refine_phasing_task(task):
    """Refine one independent phased cluster or germline singleton batch on a warm worker."""
    state = _NOMINATION_WORKER_STATE
    kind, indexed_payload, context_results = task
    rebind_unpickled_genome(indexed_payload, state["genome"])
    rebind_unpickled_genome(context_results, state["genome"])
    if kind == "cluster":
        stubs = [stub for _, stub in indexed_payload]
        refined = refine_somatic_cluster_effects(
            stubs,
            transcript_id_whitelist=state["transcript_id_whitelist"],
            germline=state["germline_context"],
            raise_on_error=state["raise_on_error"],
            context_results=context_results,
        )
        return [
            (result_idx, refined[stub.variant])
            for result_idx, stub in indexed_payload
            if stub.variant in refined
        ]
    if kind == "singleton_batch":
        stubs = [stub for _, stub in indexed_payload]
        refined = refine_germline_singleton_batch(
            stubs,
            transcript_id_whitelist=state["transcript_id_whitelist"],
            germline=state["germline_context"],
            raise_on_error=state["raise_on_error"],
            context_results=context_results,
        )
        return [
            (result_idx, refined[stub.variant])
            for result_idx, stub in indexed_payload
            if stub.variant in refined
        ]
    result_idx, stub = indexed_payload
    top = refine_germline_singleton_effect(
        stub,
        transcript_id_whitelist=state["transcript_id_whitelist"],
        germline=state["germline_context"],
        raise_on_error=state["raise_on_error"],
        context_results=context_results,
    )
    return [] if top is None else [(result_idx, top)]


def reconstruct_single_junction_nomination(
    nomination: VariantNomination,
    alignment_file,
    *,
    genome,
    resolver: ContigResolver,
    read_collector,
    protein_sequence_creator,
    transcript_id_whitelist=None,
    sample_id="sample",
    source="rna",
    local_evidence=None,
    prepared=None,
    precomputed_literal_tail: tuple[UnmappedRescueReport, int] | None = None,
    precomputed_junction_tail: tuple[UnmappedRescueReport, int] | None = None,
    skip_local: bool = False,
    sv_options: dict[str, Any] | None = None,
):
    """Run optional standalone local pass then breakpoint-window junction reconstruction."""
    from . import sv_integration

    opts = dict(sv_options or {})
    literal_ev = local_evidence
    literal_rescue_reports = None
    if not skip_local and local_evidence is None:
        literal_ev, literal_rescue_reports, assembled = reconstruct_local_nomination_standalone(
            nomination,
            alignment_file,
            genome=genome,
            resolver=resolver,
            read_collector=read_collector,
            protein_sequence_creator=protein_sequence_creator,
            transcript_id_whitelist=transcript_id_whitelist,
            rescue_unmapped_oea=bool(opts.get("rescue_unmapped_oea", True)),
            rescue_unmapped_tail=bool(opts.get("rescue_unmapped_tail", False)),
            local_evidence=None,
            precomputed_tail_report=precomputed_literal_tail,
        )
        if assembled is not None:
            return assembled
    return sv_integration.reconstruct_nomination(
        nomination,
        alignment_file,
        genome=genome,
        resolver=resolver,
        read_collector=read_collector,
        protein_sequence_creator=protein_sequence_creator,
        transcript_id_whitelist=transcript_id_whitelist,
        sample_id=sample_id,
        source=source,
        local_evidence=literal_ev,
        prepared=prepared,
        precomputed_junction_tail=precomputed_junction_tail,
        literal_rescue_reports=literal_rescue_reports,
        **opts,
    )


def worker_reconstruct_junction(task):
    """Run junction reconstruction for one nomination on the warm worker's persistent BAM handle."""
    (
        slot,
        nomination,
        local_ev,
        precomputed_literal_tail,
        precomputed_junction_tail,
        sample_id,
        source,
        sv_options,
        skip_local,
    ) = task
    state = _NOMINATION_WORKER_STATE
    genome = state["genome"]
    resolver = state["resolver"]
    if resolver is None and genome is not None:
        resolver = ContigResolver(genome.contigs(), reference_name=genome.reference_name)
        state["resolver"] = resolver
    rebind_unpickled_genome(nomination, genome)
    variant, read_evidence, protein_sequences, sv_rna_summary = (
        reconstruct_single_junction_nomination(
            nomination,
            state["alignment"],
            genome=genome,
            resolver=resolver,
            read_collector=state["read_collector"],
            protein_sequence_creator=state["protein_sequence_creator"],
            transcript_id_whitelist=state["transcript_id_whitelist"],
            sample_id=sample_id,
            source=source,
            local_evidence=local_ev,
            precomputed_literal_tail=precomputed_literal_tail,
            precomputed_junction_tail=precomputed_junction_tail,
            skip_local=skip_local,
            sv_options=sv_options,
        )
    )
    reused_local = local_ev is not None and read_evidence is local_ev
    return (
        slot,
        variant,
        None if reused_local else read_evidence,
        protein_sequences,
        sv_rna_summary,
        reused_local,
    )


def worker_reconstruct_nomination_task(task):
    """Run one local batch or one independent junction on the same worker."""
    kind, payload = task
    if kind == "junction":
        return kind, worker_reconstruct_junction(payload)
    if kind == "local":
        return kind, worker_run_local_batch(payload)
    raise ValueError(f"Unknown reconstruction task {kind!r}")


@dataclass(slots=True)
class LocalReconstructionBatches:
    """Share one adaptive concurrency limit with sorted independent junction tasks."""

    tasks: list
    results: list = field(default_factory=list)

    def run(self, executor, max_workers, junctions=()):
        """Dispatch the heaviest junction first, reserving initial slots for local work."""
        # Interleave the queues so neither a large SV callset nor many small
        # batches can occupy the whole pool while the other queue waits.
        tasks = []
        for index in range(max(len(junctions), len(self.tasks))):
            if index < len(junctions):
                tasks.append(("junction", junctions[index]))
            if index < len(self.tasks):
                tasks.append(("local", self.tasks[index]))
        completed = run_adaptive_pool_tasks(
            executor, worker_reconstruct_nomination_task, tasks,
            max_workers=max_workers, budget_fn=adaptive_worker_budget,
        )
        self.tasks.clear()
        sv_results = []
        for kind, result in completed:
            if kind == "local":
                self.results.extend(result)
            else:
                sv_results.append(result)
        return sv_results


def iter_junction_reconstructions(
    nominations: Sequence[VariantNomination],
    alignment_file,
    *,
    genome,
    transcript_id_whitelist=None,
    read_collector=None,
    protein_sequence_creator=None,
    sample_id="sample",
    source="rna",
    sv_options=None,
    local_evidence=None,
    num_workers: int = 1,
    decompression_threads: int | str = NUM_RNA_DECOMPRESSION_THREADS,
    alignment_spec=None,
    reference_filename=None,
    executor=None,
    local_batches: LocalReconstructionBatches | None = None,
    skip_local: bool = False,
):
    """Yield reconstruction outputs for each junction-capable ``VariantNomination``."""
    if isinstance(num_workers, bool) or not isinstance(num_workers, int) or num_workers < 1:
        raise ValueError(f"num_workers must be a positive integer, got {num_workers!r}")
    if not nominations:
        return
    if genome is None:
        raise ValueError(
            "SV RNA reconstruction requires a genome (pass --genome or variants with a genome)."
        )

    collector = ReadCollector() if read_collector is None else read_collector
    creator = (
        ProteinSequenceCreator()
        if protein_sequence_creator is None
        else protein_sequence_creator
    )
    opts = dict(sv_options or {})
    local_map = local_evidence or {}
    resolver = ContigResolver(genome.contigs(), reference_name=genome.reference_name)

    rep_index_by_key: dict[tuple, int] = {}
    unique_orig_indices: list[int] = []
    duplicate_to_rep_slot: dict[int, int] = {}
    for orig_idx, nomination in enumerate(nominations):
        geom_key = canonical_sv_geometry_key(nomination, genome, resolver)
        if geom_key is not None and geom_key in rep_index_by_key:
            duplicate_to_rep_slot[orig_idx] = rep_index_by_key[geom_key]
        else:
            slot = len(unique_orig_indices)
            unique_orig_indices.append(orig_idx)
            if geom_key is not None:
                rep_index_by_key[geom_key] = slot

    unique_nominations = [nominations[idx] for idx in unique_orig_indices]

    precomputed_tail: dict[tuple[int, str], tuple[UnmappedRescueReport, int]] = {}
    prepared_by_slot: dict[int, Any] = {}
    if opts.get("rescue_unmapped_tail", False) and len(unique_nominations) > 1:
        precomputed_tail, prepared_by_slot = precompute_shared_unmapped_tail_rescue(
            unique_nominations,
            alignment_file,
            genome=genome,
            resolver=resolver,
            transcript_id_whitelist=transcript_id_whitelist,
            sv_options=opts,
        )

    slot_by_orig_idx = {orig_idx: slot for slot, orig_idx in enumerate(unique_orig_indices)}
    reconstructed_by_slot: dict[int, tuple[Any, Any, list[ProteinSequence], dict[str, Any]]] = {}

    def emit_ordered():
        for orig_idx, nomination in enumerate(nominations):
            rep_slot = duplicate_to_rep_slot.get(orig_idx)
            if rep_slot is None:
                slot = slot_by_orig_idx[orig_idx]
                variant, read_evidence, protein_sequences, sv_rna_summary = reconstructed_by_slot[
                    slot
                ]
            else:
                rep_nomination = unique_nominations[rep_slot]
                variant, read_evidence, protein_sequences, sv_rna_summary = (
                    adapt_sv_reconstruction_for_mate(
                        rep_nomination,
                        reconstructed_by_slot[rep_slot],
                        nomination,
                        genome=genome,
                        resolver=resolver,
                    )
                )
            yield nomination, variant, read_evidence, protein_sequences, sv_rna_summary, creator

    def local_ev_for(nomination: VariantNomination):
        if nomination.variant in local_map:
            return local_map[nomination.variant]
        if nomination.local_variant is not None:
            return local_map.get(nomination.local_variant)
        return None

    def build_pool_tasks():
        return [
            (
                slot,
                nomination,
                local_ev_for(nomination),
                precomputed_tail.get((slot, "literal")),
                precomputed_tail.get((slot, "junction")),
                sample_id,
                source,
                opts,
                skip_local,
            )
            for slot, nomination in enumerate(unique_nominations)
        ]

    def store_completed(completed):
        for slot, variant, read_evidence, protein_sequences, sv_rna_summary, reused_local in completed:
            nomination = unique_nominations[slot]
            rebind_unpickled_genome((variant, protein_sequences, sv_rna_summary), genome)
            if variant == nomination.variant:
                variant = nomination.variant
            elif nomination.local_variant is not None and variant == nomination.local_variant:
                variant = nomination.local_variant
            if reused_local:
                read_evidence = local_ev_for(nomination)
            reconstructed_by_slot[slot] = (
                variant,
                read_evidence,
                protein_sequences,
                sv_rna_summary,
            )

    if executor is not None and (len(unique_nominations) > 1 or local_batches is not None):
        shared_tasks = build_pool_tasks()
        try:
            pickle.dumps(shared_tasks[0])
        except (pickle.PicklingError, TypeError, AttributeError) as error:
            logger.warning(
                "Falling back to serial SV RNA reconstruction because inputs are not picklable: %s",
                error,
            )
        else:
            dispatched = sorted(
                shared_tasks,
                key=lambda item: sv_nomination_priority_key(item[0], item[1]),
            )
            if local_batches is not None:
                completed = local_batches.run(executor, num_workers, dispatched)
            else:
                completed = run_adaptive_pool_tasks(
                    executor,
                    worker_reconstruct_junction,
                    dispatched,
                    max_workers=max(1, num_workers),
                    budget_fn=adaptive_worker_budget,
                )
            store_completed(completed)
            yield from emit_ordered()
            return

    worker_spec = (
        alignment_spec
        if alignment_spec is not None
        else (resolve_worker_alignment_spec(alignment_file) if num_workers > 1 else None)
    )
    if executor is None and num_workers > 1 and len(unique_nominations) > 1 and worker_spec is not None:
        from .sample_manifest import SampleGroup

        requested = min(num_workers, len(unique_nominations))
        workers = adaptive_worker_budget(requested)
        if workers < requested:
            detail = worker_budget_decision(requested).describe_reduction()
            logger.warning(
                "Reducing SV RNA workers from %d to %d due to system strain (%s).",
                requested,
                workers,
                detail,
            )
        if workers > 1:
            effective_ref = reference_filename
            if effective_ref is None:
                if isinstance(worker_spec, SampleGroup):
                    for lib in worker_spec.libraries:
                        if lib.path is not None:
                            candidate = resolve_cram_reference(lib.path, genome=genome)
                            if candidate is not None:
                                effective_ref = candidate
                                break
                else:
                    effective_ref = resolve_cram_reference(worker_spec, genome=genome)

            worker_decompression_threads = resolve_worker_decompression_threads(
                decompression_threads, workers
            )
            worker_config = (
                worker_spec,
                effective_ref,
                genome,
                transcript_id_whitelist,
                collector,
                creator,
                None,
                None,
                None,
                None,
                None,
                sample_id,
                None,
                source,
                None,
                False,
                DEFAULT_RAISE_ON_ERROR,
                False,
                None,
                opts,
            )
            tasks = build_pool_tasks()
            try:
                pickle.dumps((worker_config, tasks[0]))
            except (pickle.PicklingError, TypeError, AttributeError) as error:
                logger.warning(
                    "Falling back to num_workers=1 for SV RNA reconstruction because inputs "
                    "are not picklable: %s",
                    error,
                )
            else:
                dispatched = sorted(
                    tasks,
                    key=lambda item: sv_nomination_priority_key(item[0], item[1]),
                )
                mp_context = multiprocessing.get_context("spawn")
                with ProcessPoolExecutor(
                    max_workers=workers,
                    mp_context=mp_context,
                    initializer=init_nomination_worker,
                    initargs=(worker_config, worker_decompression_threads),
                ) as pool:
                    completed = run_adaptive_pool_tasks(
                        pool,
                        worker_reconstruct_junction,
                        dispatched,
                        max_workers=workers,
                        budget_fn=adaptive_worker_budget,
                    )
                store_completed(completed)
                yield from emit_ordered()
                return

    for slot, nomination in enumerate(unique_nominations):
        reconstructed_by_slot[slot] = reconstruct_single_junction_nomination(
            nomination,
            alignment_file,
            genome=genome,
            resolver=resolver,
            read_collector=collector,
            protein_sequence_creator=creator,
            transcript_id_whitelist=transcript_id_whitelist,
            sample_id=sample_id,
            source=source,
            local_evidence=local_ev_for(nomination),
            prepared=prepared_by_slot.get(slot),
            precomputed_literal_tail=precomputed_tail.get((slot, "literal")),
            precomputed_junction_tail=precomputed_tail.get((slot, "junction")),
            skip_local=skip_local,
            sv_options=opts,
        )
    yield from emit_ordered()


def junction_matches_literal_indel(
    junction: dict[str, Any],
    edit,
    *,
    allow_splice_ambiguous: bool = False,
) -> bool:
    """Return True when an observed SV RNA junction reproduces a bounded literal indel.

    Requires a directly supported, both-sides-placed ``breakpoint_junction``
    (or ``splice_ambiguous_event_junction`` when ``allow_splice_ambiguous=True``)
    whose observed deletion span and inserted sequence match ``edit`` exactly.
    Rejects unplaced soft clips (``breakpoint_clip_partner_unplaced``),
    zero-direct-fragment paths, wrong-length indels, and homopolymer sequence
    mismatches (#1155).
    """
    allowed = (
        ("breakpoint_junction", "splice_ambiguous_event_junction")
        if allow_splice_ambiguous
        else ("breakpoint_junction",)
    )
    if junction.get("relation") not in allowed:
        return False
    direct_fragments = int((junction.get("direct_support") or {}).get("fragments") or 0)
    if direct_fragments <= 0:
        return False
    left = junction.get("left")
    right = junction.get("right")
    if not left or not right or len(left) < 3 or len(right) < 3:
        return False
    if left[0] != right[0] or left[2] != right[2] or left[2] not in ("+", "-"):
        return False
    strand = left[2]
    left_pos = int(left[1])
    right_pos = int(right[1])
    obs_del = (right_pos - left_pos - 1) if strand == "+" else (left_pos - right_pos - 1)
    if obs_del < 0:
        return False
    raw_ins = (junction.get("unplaced_bases") or "").upper()
    obs_ins = raw_ins if strand == "+" else reverse_complement_dna(raw_ins)
    expected_del = edit.end0 - edit.start0
    expected_ins = (edit.alt or "").upper()
    if expected_del == 0:
        return obs_del == 0 and obs_ins == expected_ins
    if not expected_ins:
        return obs_del >= expected_del and (obs_del - len(obs_ins)) == expected_del
    if (len(obs_ins) - obs_del) != (len(expected_ins) - expected_del):
        return False
    if obs_del == expected_del:
        return obs_ins == expected_ins
    return True


def sv_rna_has_matching_literal_junction(sv_rna_result: dict[str, Any] | None, edit) -> bool:
    """Return True when ``sv_rna_result`` records an exact-edit splice-ambiguous/competing junction."""
    if not isinstance(sv_rna_result, dict) or edit is None:
        return False
    expected_del = edit.end0 - edit.start0
    expected_ins = (edit.alt or "").upper()
    for view in sv_rna_result.get("views") or ():
        for path in view.get("paths") or ():
            for junction in path.get("junctions") or ():
                if (
                    junction.get("relation") == "splice_ambiguous_event_junction"
                    and junction_matches_literal_indel(
                        junction, edit, allow_splice_ambiguous=True
                    )
                ):
                    return True
        if expected_del > 0 and not expected_ins:
            for comp in view.get("competing_annotated_junctions") or ():
                left = comp.get("left")
                right = comp.get("right")
                if (
                    int(comp.get("fragments") or 0) > 0
                    and left
                    and right
                    and len(left) >= 3
                    and len(right) >= 3
                    and left[0] == right[0]
                    and left[2] == right[2]
                    and left[2] in ("+", "-")
                ):
                    obs_del = (
                        int(right[1]) - int(left[1]) - 1
                        if left[2] == "+"
                        else int(left[1]) - int(right[1]) - 1
                    )
                    if obs_del == expected_del:
                        return True
    return False


def reconstruct_sv_nomination(
    nomination: VariantNomination,
    alignment_file,
    *,
    genome,
    resolver: ContigResolver,
    read_collector,
    protein_sequence_creator,
    transcript_id_whitelist=None,
    sample_id="sample",
    source="rna",
    annotation_flank=SV_ANNOTATION_FLANK,
    region_flank=SV_BREAKPOINT_WINDOW,
    max_records=SV_MAX_RECORDS,
    max_queries=SV_MAX_QUERIES,
    max_paths=SV_MAX_PATHS,
    max_scanned_records=SV_MAX_SCANNED_RECORDS,
    max_read_groups=SV_MAX_READ_GROUPS,
    max_query_bases=SV_MAX_QUERY_BASES,
    timeout_seconds=SV_TIMEOUT_SECONDS,
    include_regional_candidates=True,
    include_retained_introns=True,
    exon_anchored_clips=False,
    include_exploratory_orfs=False,
    rescue_unmapped_oea=True,
    rescue_unmapped_tail=False,
    local_evidence=None,
    prepared=None,
    precomputed_junction_tail: tuple[UnmappedRescueReport, int] | None = None,
    literal_rescue_reports: dict[str, Any] | None = None,
):
    """Run breakpoint-window RNA reconstruction for one :class:`VariantNomination`."""
    from .sample_manifest import PooledAlignmentFiles
    from .sv_integration import (
        adapt_prepared_references,
        annotated_sv_translations,
        annotation_label,
        build_bam_contig_resolver,
        build_tid_lookup,
        collect_exploratory_sv_translations,
        group_and_rank_sv_proteins,
        resolve_bam_contig,
        sv_variant_for_result,
        witness_reads_from_path,
    )

    materialized = nomination.ensure_junction_geometry()
    if materialized is not None:
        nomination = materialized
    record = nomination.structural_record
    geometry = nomination.geometry
    if record is None or geometry is None:
        raise ValueError(f"Nomination {nomination.record_id!r} has no actionable junction geometry")

    # Bounded literal-indel junction fallback runs event-linked direct breakpoint
    # matching ONLY so unrelated wild-type retained-intron reads, unplaced soft clips,
    # and wrong-sequence indels never produce false-positive proteins (#1085, #1155).
    is_bounded_literal_fallback = bool(
        nomination.from_literal and nomination.local_variant is not None
    )
    literal_edit = (
        literal_indel_for_junction(nomination.local_variant)
        if is_bounded_literal_fallback
        else None
    )
    if is_bounded_literal_fallback:
        include_regional_candidates = False
        include_retained_introns = False

    annotation = annotation_label(genome)
    variant = sv_variant_for_result(record, genome, resolver)
    literal_read_evidence = local_evidence

    if isinstance(alignment_file, PooledAlignmentFiles):
        alignment_file = PooledIndexedAlignments(alignment_file, None, read_collector)
    budget = SVSearchBudget(
        flank=max(annotation_flank, region_flank, SV_BREAKPOINT_WINDOW),
        max_scanned_records=max_scanned_records,
        max_read_groups=max_read_groups,
        max_query_bases=max_query_bases,
        timeout_seconds=timeout_seconds,
    )
    if prepared is None:
        prepared = prepare_sv_source_record(
            record,
            genome,
            resolver,
            annotation=annotation,
            annotation_flank=annotation_flank,
            region_flank=region_flank,
            geometry=geometry,
            include_hypotheses=False,
        )

    bam_resolver = build_bam_contig_resolver(alignment_file, genome)
    default_tids, tids_by_library = build_tid_lookup(alignment_file)
    refs = adapt_prepared_references(prepared.references, bam_resolver, transcript_id_whitelist)
    use_exon_clips = bool(
        exon_anchored_clips
        and getattr(read_collector, "soft_clips", "none") != "none"
    )

    results_by_view = {}
    exploratory_exports = []
    sv_translations: list[SVTranslation] = []
    all_event_reads: OrderedDict[tuple, AlleleRead] = OrderedDict()
    sv_rescue_targets: list[RescueTarget] = []
    covered_oea_windows: dict[str, list[tuple[int, int]]] = {}
    cached_oea_reads: dict[Any, Any] = {}
    regional_covered_loci: set[frozenset] = set()

    def unassessed(reason):
        logger.warning(
            "Stopped SV RNA reconstruction for %s (%s): %s",
            record.record_id,
            reason,
            budget.summary(),
        )
        evidence = ReadEvidence(variant.start, variant.ref or "", variant.alt or "", (), (), ())
        return variant, evidence, [], dict(
            event_id=record.record_id,
            sv_type=variant.sv_type,
            gene_names=list(prepared.gene_names),
            status="unassessed",
            budget_exceeded=str(reason),
            budget=budget.summary(),
            limitations=[*prepared.limitations, str(reason)],
            views=[],
            exploratory_orfs=None,
        )

    for view in prepared.views:
        if view.donor is not None:
            donor_c = resolve_bam_contig(view.donor.contig, bam_resolver)
            if donor_c is None:
                continue
            donor = FusionBreakpoint(donor_c, view.donor.position, view.donor.strand)
        else:
            donor = None
        if view.acceptor is not None:
            acc_c = resolve_bam_contig(view.acceptor.contig, bam_resolver)
            if acc_c is None:
                continue
            acceptor = FusionBreakpoint(acc_c, view.acceptor.position, view.acceptor.strand)
        else:
            acceptor = None
        if donor is None and acceptor is None:
            continue

        regions = []
        for contig, start, end in view.regions:
            resolved_c = resolve_bam_contig(contig, bam_resolver)
            if resolved_c is not None:
                regions.append((resolved_c, start, end))

        loci_sig = frozenset(regions) | frozenset(
            (bp.contig, bp.position) for bp in (donor, acceptor) if bp is not None
        )
        view_include_regional = include_regional_candidates and (loci_sig not in regional_covered_loci)
        view_include_retained = include_retained_introns and (loci_sig not in regional_covered_loci)

        try:
            res = reconstruct_sv_rna(
                alignment_file,
                event_id=f"{record.record_id}:{view.view_id}",
                reference_name=genome.reference_name,
                donor=donor,
                acceptor=acceptor,
                regions=regions,
                references=refs,
                sample_id=sample_id,
                source=source,
                event_provenance={
                    "record_id": record.record_id,
                    "view_id": view.view_id,
                    "sv_type": variant.sv_type,
                },
                read_collector=read_collector,
                max_records=max_records,
                max_queries=max_queries,
                max_paths=max_paths,
                include_regional_candidates=view_include_regional,
                include_retained_introns=view_include_retained,
                exon_anchored_clips=use_exon_clips,
                budget=budget,
            )
        except SVBudgetExceeded as error:
            return unassessed(error)
        regional_covered_loci.add(loci_sig)
        results_by_view[view.view_id] = res
        if rescue_unmapped_oea:
            cs = budget.completed_search
            if (
                cs is not None
                and cs.bam is alignment_file
                and "record_limit" not in cs.audit.get("limitations", ())
            ):
                for row in cs.audit.get("region_queries", ()):
                    if row.get("complete"):
                        c_name = row["contig"]
                        covered_oea_windows[c_name] = merge_intervals(
                            covered_oea_windows.get(c_name, [])
                            + [(int(row["start"]), int(row["end"]))]
                        )
                for r_key, r_obj in cs.records.items():
                    if (
                        r_obj.is_unmapped
                        and not r_obj.is_qcfail
                        and not (r_obj.is_paired and r_obj.mate_is_unmapped)
                    ):
                        cached_oea_reads.setdefault(r_key, r_obj)
        if rescue_unmapped_oea or rescue_unmapped_tail:
            sv_rescue_targets.extend(
                sv_junction_rescue_targets(
                    record_id=record.record_id,
                    view_id=view.view_id,
                    donor=donor,
                    acceptor=acceptor,
                    refs=refs,
                    inserted_sequence=view.inserted_sequence,
                )
            )
        observations = res.get("observations") or {}
        original_records = res.get("original_records") or {}

        for path in res.get("paths") or ():
            if literal_edit is not None:
                if not any(
                    junction_matches_literal_indel(j, literal_edit)
                    for j in (path.get("junctions") or ())
                ):
                    continue
                path_reads = witness_reads_from_path(
                    path,
                    observations,
                    include_retained_introns=False,
                    original_records=original_records,
                    tid_by_contig=default_tids,
                    tid_by_library=tids_by_library,
                    literal_edit=literal_edit,
                )
                for rd in path_reads:
                    all_event_reads.setdefault(rd.source_alignments, rd)
                sv_translations.extend(
                    annotated_sv_translations(
                        path,
                        path_reads,
                        record.record_id,
                        view.view_id,
                        genome,
                        False,
                        allowed_event_relations=("breakpoint_junction",),
                    )
                )
                continue

            path_reads = witness_reads_from_path(
                path,
                observations,
                include_retained_introns=include_retained_introns,
                original_records=original_records,
                tid_by_contig=default_tids,
                tid_by_library=tids_by_library,
            )
            path_has_event_junction = any(
                j.get("relation") in EVENT_LINKED_RELATIONS
                for j in (path.get("junctions") or ())
            )
            path_has_retained_intron = include_retained_introns and any(
                j.get("relation") in RETAINED_INTRON_RELATIONS
                for j in (path.get("junctions") or ())
            )
            if path_has_event_junction or path_has_retained_intron:
                for rd in path_reads:
                    all_event_reads.setdefault(rd.source_alignments, rd)

            sv_translations.extend(
                annotated_sv_translations(
                    path,
                    path_reads,
                    record.record_id,
                    view.view_id,
                    genome,
                    include_retained_introns,
                )
            )

        if include_exploratory_orfs:
            exp, exp_translations = collect_exploratory_sv_translations(
                res,
                record_id=record.record_id,
                view_id=view.view_id,
                tid_by_contig=default_tids,
                tid_by_library=tids_by_library,
            )
            exploratory_exports.append(exp)
            sv_translations.extend(exp_translations)

    sv_rescue_reports = literal_rescue_reports
    if sv_rescue_targets and (rescue_unmapped_oea or rescue_unmapped_tail):
        try:
            rescued_sv, junction_reports = run_unmapped_rescue_for_targets(
                alignment_file,
                sv_rescue_targets,
                rescue_unmapped_oea=rescue_unmapped_oea,
                rescue_unmapped_tail=rescue_unmapped_tail,
                budget=budget,
                preloaded_oea_reads=list(cached_oea_reads.values()) if covered_oea_windows else None,
                covered_oea_windows=covered_oea_windows if covered_oea_windows else None,
                precomputed_tail_report=precomputed_junction_tail,
            )
        except SVBudgetExceeded as error:
            return unassessed(error)
        if junction_reports is not None:
            sv_rescue_reports = junction_reports
        try:
            for view_id, path, reads in rescued_junction_paths(
                rescued_sv, sv_rescue_targets, refs, all_event_reads, budget, max_paths
            ):
                results_by_view[view_id].setdefault("rescued_paths", []).append(path)
                sv_translations.extend(
                    annotated_sv_translations(
                        path, reads, record.record_id, view_id, genome, False
                    )
                )
        except SVBudgetExceeded as error:
            return unassessed(error)

    max_prots = getattr(protein_sequence_creator, "max_protein_sequences_per_variant", 0)
    protein_sequences = group_and_rank_sv_proteins(
        sv_translations,
        max_prots,
        protein_sequence_creator=protein_sequence_creator,
    )
    if is_bounded_literal_fallback:
        min_cov = getattr(protein_sequence_creator, "min_variant_sequence_coverage", 1)
        if min_cov > 0:
            protein_sequences = [
                p for p in protein_sequences if p.num_supporting_reads >= min_cov
            ]

    if (
        (not protein_sequences and is_bounded_literal_fallback and literal_read_evidence is not None)
        or (not all_event_reads and not protein_sequences and literal_read_evidence is not None)
    ):
        read_evidence = literal_read_evidence
    else:
        read_evidence = ReadEvidence(
            trimmed_base1_start=getattr(variant, "start", 0),
            trimmed_ref=getattr(variant, "ref", "") or "",
            trimmed_alt=getattr(variant, "alt", "") or "",
            ref_reads=(),
            alt_reads=tuple(all_event_reads.values()),
            other_reads=(),
        )
    sv_rna_summary = dict(
        event_id=record.record_id,
        sv_type=getattr(variant, "sv_type", None),
        gene_names=list(prepared.gene_names),
        limitations=list(prepared.limitations),
        views=list(results_by_view.values()),
        budget=budget.summary(),
        exploratory_orfs=exploratory_exports if include_exploratory_orfs else None,
    )
    if sv_rescue_reports is not None:
        sv_rna_summary["unmapped_rescue"] = sv_rescue_reports
    return variant, read_evidence, protein_sequences, sv_rna_summary


def run_nomination_junctions(
    nominations: Sequence[VariantNomination],
    alignment_file,
    *,
    genome,
    transcript_id_whitelist=None,
    read_collector=None,
    protein_sequence_creator=None,
    filter_thresholds=None,
    filter_flags=None,
    sample_id="sample",
    source="rna",
    sv_options=None,
    local_evidence=None,
    germline=None,
    precomputed_effects=None,
    dna_annotation_options=None,
    retain_varcode_effects=False,
    num_workers: int = 1,
    decompression_threads: int | str = NUM_RNA_DECOMPRESSION_THREADS,
    alignment_spec=None,
    reference_filename=None,
    executor=None,
    local_batches: LocalReconstructionBatches | None = None,
    skip_local: bool = False,
) -> list[IsovarResult]:
    """Reconstruct junctions for pre-normalized :class:`VariantNomination` objects."""
    from . import sv_integration

    junction_thresholds = {
        key: value
        for key, value in (filter_thresholds or {}).items()
        if key in ("min_num_alt_reads", "min_num_alt_fragments")
    }
    results: list[IsovarResult] = []
    for nomination, variant, read_evidence, protein_sequences, sv_rna_summary, creator in sv_integration.iter_nomination_reconstructions(
        nominations,
        alignment_file,
        genome=genome,
        transcript_id_whitelist=transcript_id_whitelist,
        read_collector=read_collector,
        protein_sequence_creator=protein_sequence_creator,
        sample_id=sample_id,
        source=source,
        sv_options=sv_options,
        local_evidence=local_evidence,
        num_workers=num_workers,
        decompression_threads=decompression_threads,
        alignment_spec=alignment_spec,
        reference_filename=reference_filename,
        executor=executor,
        local_batches=local_batches,
        skip_local=skip_local,
    ):
        literal_fallback = None
        if sv_rna_summary.get("resolution_mode") == "literal_alt_assembly":
            literal_fallback = protein_sequences[0].translations[0].reference_context.variant
        result_variant = nomination.variant if nomination.from_literal else variant
        predicted_effect = top_sv_effect(
            result_variant,
            transcript_id_whitelist=transcript_id_whitelist,
            literal_fallback=literal_fallback,
            germline=germline,
            precomputed_effects=precomputed_effects,
            dna_annotation_options=dna_annotation_options,
        )
        summary_with_thresholds = dict(sv_rna_summary, junction_thresholds=junction_thresholds)
        retained_effects = None
        if retain_varcode_effects and precomputed_effects is not None:
            retained_effects = precomputed_effects.effects_for_variant(result_variant)
        isovar_result = IsovarResult(
            variant=result_variant,
            predicted_effect=predicted_effect,
            read_evidence=read_evidence,
            sorted_protein_sequences=protein_sequences,
            protein_sequence_settings=creator.settings(),
            sv_rna_result=summary_with_thresholds,
            varcode_effects=retained_effects,
        )
        isovar_result = apply_filters(
            isovar_result,
            filter_thresholds=filter_thresholds,
            filter_flags=filter_flags,
        )
        results.append(isovar_result)
    return results


def iter_nomination_proteins(
    nominations: Sequence[VariantNomination],
    alignment_file,
    *,
    genome,
    transcript_id_whitelist=None,
    read_collector=None,
    protein_sequence_creator=None,
    sample_id="sample",
    source="rna",
    sv_options=None,
    num_workers: int = 1,
    decompression_threads: int | str = NUM_RNA_DECOMPRESSION_THREADS,
    alignment_spec=None,
    reference_filename=None,
):
    """Yield ``(variant, list[ProteinSequence])`` pairs for junction-capable nominations."""
    from . import sv_integration

    for nomination, variant, _read_evidence, protein_sequences, _summary, _creator in sv_integration.iter_nomination_reconstructions(
        nominations,
        alignment_file,
        genome=genome,
        transcript_id_whitelist=transcript_id_whitelist,
        read_collector=read_collector,
        protein_sequence_creator=protein_sequence_creator,
        sample_id=sample_id,
        source=source,
        sv_options=sv_options,
        num_workers=num_workers,
        decompression_threads=decompression_threads,
        alignment_spec=alignment_spec,
        reference_filename=reference_filename,
    ):
        yield (nomination.variant if nomination.from_literal else variant), protein_sequences


def run_sv_variants(
    sv_variants,
    alignment_file,
    *,
    genome=None,
    reference_name=None,
    sv_source_profile=DEFAULT_SV_SOURCE_PROFILE,
    transcript_id_whitelist=None,
    read_collector=None,
    protein_sequence_creator=None,
    filter_thresholds=None,
    filter_flags=None,
    sample_id="sample",
    source="rna",
    sv_options=None,
    record_ids=None,
    record_info=None,
    local_evidence=None,
    num_workers: int = 1,
    decompression_threads: int | str = NUM_RNA_DECOMPRESSION_THREADS,
    reference_filename=None,
) -> list[IsovarResult]:
    """Reconstruct junctions and return one ``IsovarResult`` per resolved SV nomination."""
    nominations, resolved_genome = nominate_sv_inputs(
        sv_variants,
        genome=genome,
        reference_name=reference_name,
        sv_source_profile=sv_source_profile,
        record_ids=record_ids,
        record_info=record_info,
    )
    return run_nomination_junctions(
        nominations,
        alignment_file,
        genome=resolved_genome,
        transcript_id_whitelist=transcript_id_whitelist,
        read_collector=read_collector,
        protein_sequence_creator=protein_sequence_creator,
        filter_thresholds=filter_thresholds,
        filter_flags=filter_flags,
        sample_id=sample_id,
        source=source,
        sv_options=sv_options,
        local_evidence=local_evidence,
        num_workers=num_workers,
        decompression_threads=decompression_threads,
        reference_filename=reference_filename,
    )


def sv_protein_sequences_generator(
    sv_variants,
    alignment_file,
    *,
    genome=None,
    reference_name=None,
    sv_source_profile=DEFAULT_SV_SOURCE_PROFILE,
    transcript_id_whitelist=None,
    read_collector=None,
    protein_sequence_creator=None,
    sample_id="sample",
    source="rna",
    sv_options=None,
    record_ids=None,
    record_info=None,
    num_workers: int = 1,
    decompression_threads: int | str = NUM_RNA_DECOMPRESSION_THREADS,
    reference_filename=None,
):
    """Yield ``(variant, list[ProteinSequence])`` pairs for ``protein-sequences``."""
    nominations, resolved_genome = nominate_sv_inputs(
        sv_variants,
        genome=genome,
        reference_name=reference_name,
        sv_source_profile=sv_source_profile,
        record_ids=record_ids,
        record_info=record_info,
    )
    yield from iter_nomination_proteins(
        nominations,
        alignment_file,
        genome=resolved_genome,
        transcript_id_whitelist=transcript_id_whitelist,
        read_collector=read_collector,
        protein_sequence_creator=protein_sequence_creator,
        sample_id=sample_id,
        source=source,
        sv_options=sv_options,
        num_workers=num_workers,
        decompression_threads=decompression_threads,
        reference_filename=reference_filename,
    )
