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


"""Top-level ``run_isovar`` pipeline entry point combining read collection, assembly, translation, and filtering."""

import atexit
from collections import OrderedDict
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
import multiprocessing
import os
import pickle

from pysam import AlignmentFile
from varcode import (
    ContigResolver,
    DNAAnnotation,
    GermlineContext,
    StructuralVariant,
    Variant,
    VariantCollection,
    as_literal_variant,
    load_vcf,
)
from varcode import DEFAULT_GERMLINE_OVERLAP, DEFAULT_GERMLINE_WINDOW_BP, DEFAULT_ONLY_PASSING, DEFAULT_RAISE_ON_ERROR
from varcode.germline import detect_germline_overlap

from .alignment_open import (
    open_alignment_file,
    open_worker_alignment,
    resolve_cram_reference,
    resolve_worker_alignment_spec,
)
from .default_parameters import (
    DEFAULT_FILTER_FLAGS as DEFAULT_FILTER_FLAGS,
)
from .default_parameters import (
    DEFAULT_FILTER_THRESHOLDS as DEFAULT_FILTER_THRESHOLDS,
)
from .default_parameters import (
    DEFAULT_NC_ORF_CATALOG,
    DEFAULT_NUM_WORKERS,
    DEFAULT_SV_SOURCE_PROFILE,
    MAX_P_VALUE_FOR_PHASING,
    MIN_SHARED_FRAGMENTS_FOR_PHASING,
    NUM_RNA_DECOMPRESSION_THREADS,
    PHASING_ERROR_RATE,
    SV_BREAKPOINT_WINDOW,
)
from .dna_annotation import (
    DNAAnnotationOptions,
    annotate_input_dna_effects,
    annotate_phase_refined_dna_effects,
    write_dna_annotation_archive,
)
from .effect_prediction import (
    PhasingTaskResult,
    plan_phasing_refinement_tasks,
    reference_coding_transcripts_for_variant,
    refine_germline_singleton_batch,
    refine_germline_singleton_effect,
    refine_predicted_effects_with_phasing,
    refine_somatic_cluster_effects,
    top_varcode_effect,
)
from .filtering import apply_filters
from .germline_evidence import (
    discover_covered_germline_variants,
    filter_read_evidence_by_fragments,
    germline_read_evidence,
)
from .isovar_result import IsovarResult
from .known_variants import KnownVariants
from .logging import get_logger
from .ncorf_catalog import (
    assess_variant_nc_orfs,
    is_nc_orf_catalog_disabled,
    resolve_nc_orf_catalog,
    subset_nc_orf_catalog_for_variants,
)
from .phasing import (
    annotate_phased_variants,
    validate_locus_error_rates,
    validate_phasing_rates,
)
from .protein_sequence_creator import ProteinSequenceCreator
from .read_collector import (
    ReadCollector,
    WINDOWED_FETCH_MAX_BATCH,
    WINDOWED_FETCH_MAX_GAP_BP,
)
from .variant_helpers import (
    rebind_unpickled_genome,
    require_literal_variant,
    same_biological_allele,
    variant_allele_key,
)
from .variant_nomination import nominate_sv_inputs, nominate_variants
from .worker_budget import (
    adaptive_worker_budget as adaptive_worker_budget,
    linux_worker_budget as linux_worker_budget,
    run_adaptive_pool_tasks,
    worker_budget_decision,
)

logger = get_logger(__name__)


class _LazyPredictedEffect:
    """Picklable on-demand loader for ``top_varcode_effect`` on zero-alt variants."""

    __slots__ = (
        "variant",
        "transcript_id_whitelist",
        "germline",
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
        extra_orfs=None,
        annotator=None,
        raise_on_error=DEFAULT_RAISE_ON_ERROR,
    ):
        self.variant = variant
        self.transcript_id_whitelist = transcript_id_whitelist
        self.germline = germline
        self.extra_orfs = extra_orfs
        self.annotator = annotator
        self.raise_on_error = raise_on_error

    def __call__(self):
        kwargs = dict(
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


def _assess_and_select(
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
    """Keep legacy injected list-only creators authoritative about their output.

    Standard creators assemble once. A caller that replaces either old list
    hook still controls protein creation; no RNA assessment is invented for it.
    New subclasses customize ``assess_variant_reads`` and
    ``protein_sequences_from_assessment`` to retain the complete result.
    """
    effective_whitelist = (
        frozenset(coding_transcript_ids)
        if coding_transcript_ids is not None
        else transcript_id_whitelist
    )
    standard_hooks = all(
        getattr(getattr(creator, name, None), "__func__", None) is getattr(ProteinSequenceCreator, name)
        for name in ("translate_variant_reads", "sorted_protein_sequences_for_variant"))
    if not standard_hooks:
        return None, creator.sorted_protein_sequences_for_variant(
            variant=variant, read_evidence=read_evidence,
            transcript_id_whitelist=effective_whitelist)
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


def alignment_contig_mapped_counts(alignment_file):
    """Return BAM/CRAM mapped read counts per contig from the index header, or ``{}``.

    Uses ``get_index_statistics()`` (O(1) index footer read, zero alignment scan)
    so dynamic worker batch scheduling can prioritize heavily expressed contigs
    first (#922). Falls back cleanly to ``{}`` on unindexed or mock handles.
    """
    from .sample_manifest import PooledAlignmentFiles

    handles = (
        [lib_bam for _, lib_bam in alignment_file.libraries]
        if isinstance(alignment_file, PooledAlignmentFiles)
        else [alignment_file]
    )
    counts = {}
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
    """Partition ``variants`` into dynamic, locality-preserving work-stealing batches (#922).

    Variants on each contig are sorted by genomic start so nearby variants
    within ``WINDOWED_FETCH_MAX_GAP_BP`` stay in the same BAM fetch window,
    while large contigs are split into small dynamic batches so hyper-expressed
    loci never starve idle workers. Original indices are preserved for exact
    order restoration.

    Parameters
    ----------
    variants : sequence of varcode.Variant
        Input variants.
    num_workers : int
        Number of worker processes.
    max_batch_size : int or None
        Maximum variants per dynamic batch (nearby variants sharing one BAM
        window stay together up to ``WINDOWED_FETCH_MAX_BATCH``). Defaults to
        a bounded size producing ~4+ dynamic batches per worker (at most 6).
    contig_weights : mapping of str to int, optional
        Optional per-contig mapped-read weights from the BAM/CRAM index used
        to schedule heavier contigs first (LPT order).

    Returns
    -------
    list[list[tuple[int, varcode.Variant]]]
        Ordered list of ``(original_index, variant)`` batches.
    """
    n = len(variants)
    k = min(num_workers, n)
    if k <= 1:
        return [list(enumerate(variants))]

    if max_batch_size is None:
        # Target >= 4 dynamic batches per worker (capped at 64) so heavy loci
        # split cleanly across workers while avoiding tiny-batch IPC overhead (#1062).
        max_batch_size = max(1, min(64, (n + k * 4 - 1) // (k * 4)))

    by_contig = OrderedDict()
    for idx, variant in enumerate(variants):
        by_contig.setdefault(getattr(variant, "contig", None), []).append((idx, variant))

    weights = contig_weights or {}
    batches = []
    for contig, entries in by_contig.items():
        entries.sort(key=lambda item: (getattr(item[1], "start", 0), item[0]))
        # First keep variants within one BAM fetch window together as atomic runs.
        runs = []
        current_run = [entries[0]]
        run_end = getattr(entries[0][1], "start", 0)
        for item in entries[1:]:
            pos = getattr(item[1], "start", 0)
            if (
                pos - run_end <= WINDOWED_FETCH_MAX_GAP_BP
                and len(current_run) < WINDOWED_FETCH_MAX_BATCH
            ):
                current_run.append(item)
                if pos > run_end:
                    run_end = pos
            else:
                runs.append(current_run)
                current_run = [item]
                run_end = pos
        runs.append(current_run)

        # Pack consecutive proximity runs on the same contig up to max_batch_size.
        current_batch = []
        for run in runs:
            if current_batch and len(current_batch) + len(run) > max_batch_size:
                batches.append((contig, current_batch))
                current_batch = list(run)
            else:
                current_batch.extend(run)
        if current_batch:
            batches.append((contig, current_batch))

    def _batch_priority(item):
        contig, batch = item
        contig_str = "" if contig is None else str(contig)
        weight = weights.get(contig_str, weights.get(contig_str.removeprefix("chr"), 0))
        return (-weight, -len(batch), batch[0][0])

    batches.sort(key=_batch_priority)
    return [batch for _, batch in batches]


def _assess_nc_orf_for_run(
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


def _has_literal_read_evidence(read_evidence) -> bool:
    """Return True when ``read_evidence`` carries concrete literal nucleotide alleles."""
    if read_evidence is None:
        return False
    ref = getattr(read_evidence, "trimmed_ref", None)
    alt = getattr(read_evidence, "trimmed_alt", None)
    return (
        isinstance(ref, str)
        and isinstance(alt, str)
        and not any(c in ref or c in alt for c in "<>[]*.")
    )


def _literal_variant_for_sv_result(result, nomination, genome, resolver):
    """Resolve the equivalent literal ``Variant`` for a literal-assembled SV result, or ``None``."""
    if not getattr(result.variant, "is_structural", False):
        return result.variant
    for protein in result.sorted_protein_sequences:
        for translation in getattr(protein, "translations", ()):
            context = getattr(translation, "reference_context", None)
            candidate = getattr(context, "variant", None)
            if candidate is not None and not getattr(candidate, "is_structural", False):
                return candidate
    if nomination is not None and genome is not None and resolver is not None:
        candidate = nomination.resolve_local_variant(genome, resolver)
        if candidate is not None:
            return candidate
    try:
        return as_literal_variant(result.variant, max_ref_bases=SV_BREAKPOINT_WINDOW)
    except Exception:
        return None


def _apply_filters_preserving_sv_budget(result, *, filter_thresholds, filter_flags):
    """Re-evaluate standard filters while retaining ``sv_rna_within_budget`` on SV results."""
    filtered = apply_filters(
        result,
        filter_thresholds=filter_thresholds,
        filter_flags=filter_flags,
    )
    if result.sv_rna_result is None:
        return filtered
    filter_values = OrderedDict(filtered.filter_values.items())
    filter_values["sv_rna_within_budget"] = not (result.sv_rna_result or {}).get("budget_exceeded")
    return filtered.clone_with_updates(filter_values=filter_values)


def _run_phase1_for_variants(
    indexed_variants,
    alignment_file,
    *,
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
):
    effective_sample_id = resolved_sample_id or "sample"
    dna_opts = DNAAnnotationOptions.coerce(dna_annotation_options)
    chunk_variants = [v for _, v in indexed_variants]
    # Table exports need every DNA effect, including zero-ALT loci. With a
    # matched normal, long-transcript haplotype enumeration has a large
    # transient working set. Finish it before retaining the cohort's RNA.
    table_effects = {}
    if (
        not defer_dna_effects
        and precomputed_effects is None
        and germline_context is not None
        and not retain_rna_assessment
    ):
        import gc

        table_effects = {
            i: top_varcode_effect(
                variant=v,
                transcript_id_whitelist=transcript_id_whitelist,
                germline=germline_context,
                extra_orfs=dna_opts.extra_orfs,
                annotator=dna_opts.annotator,
                raise_on_error=dna_opts.raise_on_error,
            )
            for i, v in indexed_variants
        }
        # Release cycles in discarded alternative effects at the phase boundary.
        gc.collect()
    read_evidence_gen = read_collector.read_evidence_generator(
        variants=chunk_variants,
        alignment_file=alignment_file,
    )
    chunk_results = []
    for (orig_idx, _), (variant, read_evidence) in zip(indexed_variants, read_evidence_gen):
        variant_coding_transcript_ids = (
            precomputed_coding_transcript_ids.get(orig_idx)
            if precomputed_coding_transcript_ids is not None
            else None
        )
        assessment, protein_sequences = _assess_and_select(
            protein_sequence_creator,
            variant,
            read_evidence,
            transcript_id_whitelist,
            annotator=dna_opts.annotator,
            raise_on_error=dna_opts.raise_on_error,
            precomputed_effects=precomputed_effects,
            coding_transcript_ids=variant_coding_transcript_ids,
        )
        # Table consumers never use the full assembly, including unselected
        # translations and unmatched RNA. Release it before the next locus
        # and before returning results across worker process boundaries.
        if not retain_rna_assessment:
            assessment = None
        protein_sequences = [p.with_known_variants(known_variants) for p in protein_sequences]
        nc_orf_result = _assess_nc_orf_for_run(
            variant,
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
            predicted_effect = top_varcode_effect(
                variant=variant,
                transcript_id_whitelist=transcript_id_whitelist,
                germline=germline_context,
                extra_orfs=dna_opts.extra_orfs,
                annotator=dna_opts.annotator,
                raise_on_error=dna_opts.raise_on_error,
                precomputed_effects=precomputed_effects,
            )
            if retain_varcode_effects:
                retained_effects = precomputed_effects.effects_for_variant(variant)
        elif orig_idx in table_effects:
            predicted_effect = table_effects.pop(orig_idx)
        else:
            predicted_effect_loader = _LazyPredictedEffect(
                variant,
                transcript_id_whitelist,
                germline_context,
                extra_orfs=dna_opts.extra_orfs,
                annotator=dna_opts.annotator,
                raise_on_error=dna_opts.raise_on_error,
            )
            predicted_effect = None
            if read_evidence.alt_reads:
                predicted_effect = predicted_effect_loader()
                predicted_effect_loader = None
        isovar_result = IsovarResult(
            variant=variant,
            predicted_effect=predicted_effect,
            read_evidence=read_evidence,
            sorted_protein_sequences=protein_sequences,
            protein_sequence_settings=protein_sequence_creator.settings(),
            rna_assessment=assessment,
            nc_orf_result=nc_orf_result,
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
        chunk_results.append((orig_idx, isovar_result))
    return chunk_results


_WORKER_STATE: dict = {}


def _close_isovar_worker():
    stack = _WORKER_STATE.pop("stack", None)
    _WORKER_STATE.clear()
    if stack is not None:
        stack.close()


def _init_isovar_worker(config):
    """Initialize persistent BAM/CRAM handle and ncORF catalog once per worker (#922)."""
    _close_isovar_worker()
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
    ) = config

    resolved_nc_catalog, resolved_nc_index = resolve_nc_orf_catalog(
        nc_orf_catalog, genome=genome
    )
    stack = ExitStack()
    # Each worker uses 1 htslib decompression thread to avoid N*M oversubscription.
    aln = open_worker_alignment(
        alignment_spec,
        stack=stack,
        reference_filename=reference_filename,
        threads=1,
        alignment_file_cls=AlignmentFile,
    )
    _WORKER_STATE.update(
        stack=stack,
        alignment=aln,
        genome=genome,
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
    )
    atexit.register(_close_isovar_worker)


def _worker_run_phase1_batch(indexed_variants):
    """Run one dynamic Phase-1 batch on the worker's persistent handles (#922, #1036, #1062)."""
    state = _WORKER_STATE
    rebind_unpickled_genome(indexed_variants, state["genome"])
    chunk_results = _run_phase1_for_variants(
        indexed_variants,
        state["alignment"],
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
    )
    # Strip cohort-wide KnownVariants and GermlineContext references before IPC
    # pickling; the parent reattaches its own shared instances immediately (#1062).
    for _, res in chunk_results:
        for protein in res.sorted_protein_sequences:
            protein.known_variants = None
        loader = getattr(res, "_predicted_effect_loader", None)
        if loader is not None:
            loader.germline = None
    return chunk_results


def _worker_collect_germline_batch(indexed_qname_triples):
    """Collect filtered germline read evidence on the worker's open BAM handle (#922, #1025, #1036)."""
    state = _WORKER_STATE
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


def _worker_reconstruct_sv_nomination(task):
    """Run ``reconstruct_nomination`` on the warm ``run_isovar`` worker's open BAM handle (#1069)."""
    from varcode import ContigResolver

    from .sv_integration import reconstruct_nomination

    (
        slot,
        nomination,
        local_ev,
        precomputed_literal_tail,
        precomputed_junction_tail,
        sample_id,
        source,
        sv_options,
    ) = task
    state = _WORKER_STATE
    genome = state["genome"]
    resolver = state.get("resolver")
    if resolver is None:
        resolver = ContigResolver(genome.contigs(), reference_name=genome.reference_name)
        state["resolver"] = resolver
    rebind_unpickled_genome(nomination, genome)
    variant, read_evidence, protein_sequences, sv_rna_summary = reconstruct_nomination(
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
        **sv_options,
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


def _worker_refine_phasing_task(task):
    """Refine one independent phased cluster or germline singleton batch on a warm worker (#922, #1023, #1036)."""
    state = _WORKER_STATE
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


def matched_germline_context(normal, variants, genome, *, window_bp, overlap_policy):
    """Resolve the patient baseline for annotation without flattening VCF metadata.

    File paths are scoped to the nominated calls. Already loaded collections
    and contexts retain their supplied scope.
    """
    if normal is None:
        return None
    if isinstance(normal, GermlineContext):
        context = normal
    elif isinstance(normal, VariantCollection):
        context = GermlineContext.from_variants(normal)
    else:
        items = (normal,) if isinstance(normal, (str, os.PathLike)) else tuple(normal)
        if items and all(isinstance(item, (str, os.PathLike)) for item in items):
            return GermlineContext.from_germline_vcf(
                items, genome=genome, somatic_variants=variants, window_bp=window_bp,
                overlap_policy=overlap_policy, only_passing=DEFAULT_ONLY_PASSING)
        context = GermlineContext.from_variants(items)
    return context.resolve_overlaps(variants, overlap_policy)


def run_isovar(
        variants,
        alignment_file,
        transcript_id_whitelist=None,
        read_collector=None,
        protein_sequence_creator=None,
        filter_thresholds=None,
        filter_flags=None,
        min_shared_fragments_for_phasing=MIN_SHARED_FRAGMENTS_FOR_PHASING,
        decompression_threads=NUM_RNA_DECOMPRESSION_THREADS,
        germline_variants=None,
        phasing_error_rate=PHASING_ERROR_RATE,
        max_p_value_for_phasing=MAX_P_VALUE_FOR_PHASING,
        phasing_error_rates=None,
        nc_orf_catalog=DEFAULT_NC_ORF_CATALOG,
        sv_variants=None,
        sv_source_profile=DEFAULT_SV_SOURCE_PROFILE,
        sv_genome=None,
        sv_options=None,
        sample_id=None,
        library_ids=None,
        num_workers=DEFAULT_NUM_WORKERS,
        reference_filename=None,
        library_counts=None,
        *,
        germline_window_bp=DEFAULT_GERMLINE_WINDOW_BP,
        germline_overlap=DEFAULT_GERMLINE_OVERLAP,
        retain_rna_assessment=True,
        normal_bam=None,
        normal_cram_reference=None,
        source=None,
        dna_annotation_options=None,
        dna_annotation=None,
        output_varcode_effects=None,
        output_phase_refined_effects=None,
        retain_varcode_effects=False):
    """
    This is the main entrypoint into the Isovar library, which collects
    RNA reads supporting variants and translates their coding sequence
    into amino acid sequences. Collects both the read evidence and
    protein sequences into IsovarResult objects. Filter results are
    attached to each IsovarResult's filter_values field; failing a filter
    never removes a result.

    Parameters
    ----------
    variants : varcode.VariantCollection, iterable of varcode.Variant / StructuralVariant, or path-like
        Somatic variants, or the path of a VCF file (including structural
        variants). Pure indels of at least 50 bases can use the same junction
        reconstruction as symbolic calls. Deletions longer than 1,000 bases
        go directly to breakpoint windows. Shorter literal indels retain
        local assembly and phasing first.

    alignment_file : pysam.AlignmentFile, SampleGroup, PooledAlignmentFiles, or str
        Aligned tumor RNA reads, the path of a BAM/CRAM file, or an explicitly
        grouped single-sample ``SampleGroup`` / ``PooledAlignmentFiles``.

    normal_bam : path-like, optional
        Separate indexed matched-normal RNA BAM/CRAM. Annotates local alleles
        and precise deletions independently of tumor assembly, phasing and filters.

    normal_cram_reference : path-like, optional
        FASTA used only for decoding the matched-normal CRAM.

    transcript_id_whitelist : set of str or None
        Which transcripts should be considered when predicting DNA-only
        coding effects of mutations and also when trying to establish a
        reading frame for identified cDNA sequences.

    read_collector : ReadCollector or None
        Object used to collect ReadEvidence for each variant, created
        with default settings if not supplied.

    protein_sequence_creator : ProteinSequenceCreator or None
        Object used to turn (Variant, ReadEvidence) into one or more
        ProteinSequence objects. Created with default settings if not
        supplied.

    filter_thresholds : dict or None
        Dictionary whose entries have names like "min_num_alt_reads"
        mapping to a numerical threshold value. In general, the keys
        must start with either "min_" or "max_" followed by a property
        of the IsovarResult class. None uses DEFAULT_FILTER_THRESHOLDS; a
        dictionary replaces the defaults rather than extending them.

    filter_flags : list of str or None
        List of boolean fields of IsovarResult used for filtering,
        they can also be negated by prepending "not_",
        such as "not_has_mutant_protein_sequence_from_rna". None uses
        DEFAULT_FILTER_FLAGS.

    min_shared_fragments_for_phasing : int
        Number of RNA fragments two variants must share, with compatible
        placements, before they are reported as phased. Shared alleles must
        also exceed the read-error background, as in IsovarReadPhasing.in_cis.

    phasing_error_rate : float
        Probability of a wrong allele at a locus, used for partner lists and
        phase groups. Downstream IsovarReadPhasing adapters inherit this value.

    phasing_error_rates : dict or None
        Variant to (ref-to-alt, alt-to-ref) error probabilities from external
        calibration. Each direction is bounded below by phasing_error_rate.
        Other-allele counts alone cannot calibrate target-specific RNA editing.

    max_p_value_for_phasing : float
        Maximum one-sided binomial p-value for an allele combination to count
        beyond errors. Downstream adapters inherit this value.

    decompression_threads : int
        Number of threads used by htslib to decompress BAM/CRAM files opened
        from a path. Accelerates BGZF/CRAM I/O decoding only, not Python read
        filtering, assembly, translation, or phasing.

    num_workers : int
        Maximum worker processes used to parallelize independent per-variant
        read collection, assembly, and translation (default ``1``, serial).
        Cross-variant phasing, germline phasing, input ordering, fragment
        identities, and competing paths are preserved identically across worker
        counts. Workers open BAM/CRAM handles with 1 htslib decompression
        thread each to bound total CPU usage. On Linux the pool can be reduced
        to fit available memory (including cgroup v2 limits).

    germline_variants : varcode.GermlineContext, varcode.VariantCollection, iterable of varcode.Variant, path-like, sequence of paths, or None
        Variants from a matched normal sample, a ``varcode.GermlineContext``,
        or the path(s) of their VCF(s) (loaded with the somatic variants'
        genome, PASS records only). An assembled cDNA edit that is one of
        these is reported as known germline. Edits that are other input
        `variants` are co-somatic; anything else stays unexplained. Reads are
        also collected at each germline variant that a result's reads cover
        (`IsovarResult.germline_read_evidence`), so `IsovarReadPhasing` can
        tell whether it is in cis or trans.
    retain_rna_assessment : bool
        Keep the full assembly and pre-selection frame candidates on each
        result for detailed evidence exchange (default True). Set False for
        table output. Selected proteins, read evidence and phasing remain available.
        With matched-normal DNA the table path resolves all baseline effects
        before collecting RNA, including at variants without ALT reads.
    germline_window_bp : int or None
        For normal VCF paths load somatic spans and breakend mates with
        this many flanking bases (default 10,000). Use None for all loci,
        including distant alleles on long transcripts. Patient-wide proteome
        screening needs the complete normal, including variants far from
        any nominated somatic call.
    germline_overlap : {"keep", "drop", "error"}
        Keep exact shared alleles in Varcode's annotation context (default),
        warn and drop them from the normal, or raise. A nominated allele
        is never a second phasing observation or a second edit origin.

    nc_orf_catalog : {"bundled", True, False, None, "none"} or path-like or orfdata.ORFCatalog
        Non-canonical ORF (uORF/dORF/intORF/lncORF) catalog used to reconstruct
        RNA-backed mutant ncORF candidates alongside canonical CDS translation.
        ``"bundled"`` (default) automatically uses the bundled ``orfdata`` human
        GRCh38 catalog when the variants' genome matches GRCh38 and skips
        non-matching builds/species without error. Pass ``None`` or ``False``
        to disable, or a path / ``orfdata.ORFCatalog`` to use a custom catalog.

    sv_variants : str, Path, SVSourceRecord, StructuralVariant, iterable, or None
        Optional structural-variant nominations (e.g. a Manta/Delly SV VCF path,
        ``SVSourceRecord``s, or ``varcode.StructuralVariant``s) to reconstruct
        from the same ``alignment_file`` via ``reconstruct_sv_rna`` and append
        as unified ``IsovarResult`` objects.

    sv_source_profile : str
        Source profile passed to :func:`isovar.read_sv_source` when loading an
        SV VCF path (default ``"standard"``).

    sv_genome : pyensembl.Genome, str, or None
        Explicit genome/reference assembly for ``sv_variants`` when ``variants``
        is empty or does not supply a genome.

    sv_options : dict or None
        Optional keyword overrides forwarded to
        :func:`isovar.sv_integration.reconstruct_nomination`
        (e.g. ``max_scanned_records``, ``max_read_groups``, ``max_query_bases``,
        ``timeout_seconds``, ``max_records``, ``max_queries``, ``max_paths``,
        ``include_exploratory_orfs``, ``exon_anchored_clips``).

    sample_id : str or None
        Optional biological sample label attached to each returned
        ``IsovarResult`` (inferred automatically when ``alignment_file`` is a
        ``SampleGroup`` or ``PooledAlignmentFiles``).

    source : str or None
        Optional RNA alignment/library source label scoping attached ncORF and
        SV evidence records (defaults to the alignment file's filename or
        ``"rna"``).

    library_ids : sequence of str or None
        Optional technical-library provenance labels attached to each returned
        ``IsovarResult`` (inferred automatically when ``alignment_file`` is a
        ``SampleGroup`` or ``PooledAlignmentFiles``).

    reference_filename : str or os.PathLike or None
        Optional reference genome FASTA for decoding CRAM alignment inputs.
        When omitted, CRAM paths automatically fall back to an attached
        alignment handle's ``reference_filename``, an installed
        ``genome.genome_fasta_path``, or htslib's built-in resolution.

    library_counts : VariantLibraryCounts or None
        Optional whole-library denominator object (for example computed once
        via :meth:`VariantLibraryCounts.from_flagstat`) attached to every
        returned ``IsovarResult`` (small variants, ncORFs, and structural
        variants) so RPM/FPM rates on ``N_total`` and ``N_aligned`` are
        available without rescanning the BAM/CRAM.

    dna_annotation_options : DNAAnnotationOptions, mapping, or None
        Resolved Varcode DNA annotation options (``extra_orfs``, ``annotator``,
        ``raise_on_error``, ``input_settings``) applied consistently across
        initial DNA annotation and any RNA-phase-refined reannotation.

    dna_annotation : varcode.DNAAnnotation or None
        Optional pre-computed unfiltered ``stage="input"`` Varcode annotation
        reused directly for transcript selection without recomputing DNA
        effects.

    output_varcode_effects : str, os.PathLike, or None
        Optional path to write the complete pre-selection Varcode
        ``varcode.dna.v1`` JSON archive (including zero-ALT loci and failures)
        via Varcode's shared writer.

    output_phase_refined_effects : str, os.PathLike, or None
        Optional path to write a separate ``stage="phase_refined"`` Varcode
        ``varcode.dna.v1`` JSON archive evaluated with observed RNA phasing.

    retain_varcode_effects : bool
        When True, attach each variant's unfiltered original DNA
        ``EffectCollection`` onto ``IsovarResult.varcode_effects`` (default
        False to avoid eager retention for callers that do not need it).

    Returns
    -------
    list of IsovarResult
        One per small variant followed by one per resolved structural variant,
        in input order. `sorted_protein_sequences` is empty if no sequences
        could be determined.
    """
    results, _, _ = execute_isovar_run(
        variants=variants,
        alignment_file=alignment_file,
        transcript_id_whitelist=transcript_id_whitelist,
        read_collector=read_collector,
        protein_sequence_creator=protein_sequence_creator,
        filter_thresholds=filter_thresholds,
        filter_flags=filter_flags,
        min_shared_fragments_for_phasing=min_shared_fragments_for_phasing,
        decompression_threads=decompression_threads,
        germline_variants=germline_variants,
        phasing_error_rate=phasing_error_rate,
        max_p_value_for_phasing=max_p_value_for_phasing,
        phasing_error_rates=phasing_error_rates,
        nc_orf_catalog=nc_orf_catalog,
        sv_variants=sv_variants,
        sv_source_profile=sv_source_profile,
        sv_genome=sv_genome,
        sv_options=sv_options,
        sample_id=sample_id,
        library_ids=library_ids,
        num_workers=num_workers,
        reference_filename=reference_filename,
        library_counts=library_counts,
        germline_window_bp=germline_window_bp,
        germline_overlap=germline_overlap,
        retain_rna_assessment=retain_rna_assessment,
        normal_bam=normal_bam,
        normal_cram_reference=normal_cram_reference,
        source=source,
        dna_annotation_options=dna_annotation_options,
        dna_annotation=dna_annotation,
        output_varcode_effects=output_varcode_effects,
        output_phase_refined_effects=output_phase_refined_effects,
        retain_varcode_effects=retain_varcode_effects,
        capture_dna_annotation=False,
    )
    return results


def execute_isovar_run(
        *,
        variants,
        alignment_file,
        transcript_id_whitelist=None,
        read_collector=None,
        protein_sequence_creator=None,
        filter_thresholds=None,
        filter_flags=None,
        min_shared_fragments_for_phasing=MIN_SHARED_FRAGMENTS_FOR_PHASING,
        decompression_threads=NUM_RNA_DECOMPRESSION_THREADS,
        germline_variants=None,
        phasing_error_rate=PHASING_ERROR_RATE,
        max_p_value_for_phasing=MAX_P_VALUE_FOR_PHASING,
        phasing_error_rates=None,
        nc_orf_catalog=DEFAULT_NC_ORF_CATALOG,
        sv_variants=None,
        sv_source_profile=DEFAULT_SV_SOURCE_PROFILE,
        sv_genome=None,
        sv_options=None,
        sample_id=None,
        library_ids=None,
        num_workers=DEFAULT_NUM_WORKERS,
        reference_filename=None,
        library_counts=None,
        germline_window_bp=DEFAULT_GERMLINE_WINDOW_BP,
        germline_overlap=DEFAULT_GERMLINE_OVERLAP,
        retain_rna_assessment=True,
        normal_bam=None,
        normal_cram_reference=None,
        source=None,
        dna_annotation_options=None,
        dna_annotation=None,
        output_varcode_effects=None,
        output_phase_refined_effects=None,
        retain_varcode_effects=False,
        capture_dna_annotation=False):
    """Execute one Isovar run and return ``(results, dna_annotation, phase_refined_annotation)``."""
    validate_phasing_rates(phasing_error_rate, max_p_value_for_phasing)
    phasing_error_rates = validate_locus_error_rates(phasing_error_rates)
    if isinstance(num_workers, bool) or not isinstance(num_workers, int) or num_workers < 1:
        raise ValueError(f"num_workers must be a positive integer, got {num_workers!r}")
    if library_counts is not None:
        from .variant_library_counts import VariantLibraryCounts

        if not isinstance(library_counts, VariantLibraryCounts):
            raise TypeError(
                "library_counts must be a VariantLibraryCounts instance or None"
            )

    from .sample_manifest import PooledAlignmentFiles, SampleGroup

    if sample_id is not None and (not isinstance(sample_id, str) or not sample_id.strip()):
        raise ValueError(f"sample_id must be a nonempty string or None, got {sample_id!r}")
    resolved_sample_id = sample_id.strip() if sample_id is not None else None
    if library_ids is not None:
        if isinstance(library_ids, (str, bytes)):
            raise ValueError(
                f"library_ids must be a sequence of strings, not a single string: {library_ids!r}"
            )
        cleaned_libs = []
        for lib_id in library_ids:
            if not isinstance(lib_id, str) or not lib_id.strip():
                raise ValueError(
                    f"library_ids entries must be nonempty strings, got {lib_id!r}"
                )
            cleaned_libs.append(lib_id.strip())
        resolved_library_ids = tuple(cleaned_libs)
    else:
        resolved_library_ids = None
    if isinstance(alignment_file, SampleGroup):
        if resolved_sample_id is not None and resolved_sample_id != alignment_file.sample_id:
            raise ValueError(
                f"sample_id {resolved_sample_id!r} conflicts with SampleGroup "
                f"sample_id {alignment_file.sample_id!r}"
            )
        if (
            resolved_library_ids is not None
            and resolved_library_ids != alignment_file.library_ids
        ):
            raise ValueError(
                f"library_ids {resolved_library_ids!r} conflicts with SampleGroup "
                f"library_ids {alignment_file.library_ids!r}"
            )
        resolved_sample_id = alignment_file.sample_id
        resolved_library_ids = alignment_file.library_ids
    elif isinstance(alignment_file, PooledAlignmentFiles):
        if resolved_sample_id is not None and resolved_sample_id != alignment_file.sample_id:
            raise ValueError(
                f"sample_id {resolved_sample_id!r} conflicts with PooledAlignmentFiles "
                f"sample_id {alignment_file.sample_id!r}"
            )
        if (
            resolved_library_ids is not None
            and resolved_library_ids != alignment_file.library_ids
        ):
            raise ValueError(
                f"library_ids {resolved_library_ids!r} conflicts with PooledAlignmentFiles "
                f"library_ids {alignment_file.library_ids!r}"
            )
        resolved_sample_id = alignment_file.sample_id
        resolved_library_ids = alignment_file.library_ids

    if (
        library_counts is not None
        and resolved_sample_id is not None
        and library_counts.sample_id != resolved_sample_id
    ):
        raise ValueError(
            f"library_counts sample_id {library_counts.sample_id!r} disagrees with "
            f"sample_id {resolved_sample_id!r}"
        )

    effective_sample_id = resolved_sample_id or "sample"

    # Validate output paths against the raw input bindings before loading VCFs,
    # reassigning local germline_variants, or writing any DNA annotation archive (#1018).
    if output_varcode_effects is not None or output_phase_refined_effects is not None:
        from .live_export import ExportOutputPlan, planned_live_export_paths

        planned_dna_outputs = planned_live_export_paths(
            output_varcode_effects=output_varcode_effects,
            output_phase_refined_effects=output_phase_refined_effects,
        )
        ExportOutputPlan.for_run(
            planned_dna_outputs,
            variants=variants,
            alignment_file=alignment_file,
            germline_variants=germline_variants,
            sv_variants=sv_variants,
            reference_filename=reference_filename,
            normal_bam=normal_bam,
            normal_cram_reference=normal_cram_reference,
            nc_orf_catalog=nc_orf_catalog,
            sample_ids=(effective_sample_id,),
        )

    if filter_thresholds is None:
        filter_thresholds = OrderedDict(DEFAULT_FILTER_THRESHOLDS)

    if filter_flags is None:
        filter_flags = list(DEFAULT_FILTER_FLAGS)

    if variants is None:
        variants = ()
    elif isinstance(variants, (str, os.PathLike)):
        variants = load_vcf(os.fspath(variants), parse_structural_variants=True)

    primary_nominations, primary_genome = nominate_variants(variants, genome=sv_genome)
    effective_sv_genome = primary_genome
    if sv_variants is not None:
        extra_sv_nominations, resolved_sv_genome = nominate_sv_inputs(
            sv_variants,
            genome=effective_sv_genome,
            sv_source_profile=sv_source_profile,
        )
    else:
        extra_sv_nominations, resolved_sv_genome = (), effective_sv_genome
    nominations = primary_nominations + extra_sv_nominations
    sv_effective_genome = (
        resolved_sv_genome if resolved_sv_genome is not None else effective_sv_genome
    )

    small_variants = tuple(
        n.local_variant
        for n in primary_nominations
        if n.from_literal and n.local_variant is not None
    )
    small_genome = next(
        (
            getattr(v, "genome", None)
            for v in small_variants
            if getattr(v, "genome", None) is not None
        ),
        None,
    )
    genome = small_genome if small_genome is not None else sv_effective_genome
    all_primary_variants = tuple(n.variant for n in primary_nominations)

    germline_context = matched_germline_context(
        germline_variants, all_primary_variants, genome,
        window_bp=germline_window_bp, overlap_policy=germline_overlap)
    # Varcode can annotate exact overlap. The RNA edit index requires one
    # origin per allele, and a variant cannot be phased against itself —
    # including across literal and structural representations (#1092).
    shared = set()
    if germline_context:
        for v in tuple(n.variant for n in nominations):
            if getattr(v, "is_structural", False):
                for normal in germline_context.variants_in_window(
                    v.contig, max(1, v.start - 1), v.start + 1
                ):
                    if same_biological_allele(v, normal):
                        shared.add(normal)
            else:
                for normal in germline_context.variants_in_window(v.contig, v.start, v.start):
                    if detect_germline_overlap(v, (normal,)):
                        shared.add(normal)
    germline_variants = tuple(
        v for v in (germline_context or ())
        if not getattr(v, "is_structural", False) and v not in shared
    )
    for variant in germline_variants:
        require_literal_variant(variant)
    known_variants = KnownVariants(somatic=small_variants, germline=germline_variants)

    dna_opts = DNAAnnotationOptions.coerce(dna_annotation_options).with_prepared_extra_orfs()
    if isinstance(variants, VariantCollection) and not extra_sv_nominations:
        all_dna_variants = variants
    else:
        base_variants = list(variants) if isinstance(variants, VariantCollection) else list(all_primary_variants)
        all_dna_variants = VariantCollection([*base_variants, *(n.variant for n in extra_sv_nominations)])

    need_complete_dna = (
        dna_annotation is not None
        or output_varcode_effects is not None
        or retain_varcode_effects
        or capture_dna_annotation
    )
    if dna_annotation is not None:
        if not isinstance(dna_annotation, DNAAnnotation):
            raise TypeError(
                f"dna_annotation must be a varcode.DNAAnnotation or None, got {type(dna_annotation).__name__}"
            )
        resolved_dna_annotation = dna_annotation
        if output_varcode_effects is not None:
            write_dna_annotation_archive(resolved_dna_annotation, output_varcode_effects)
    elif need_complete_dna:
        resolved_dna_annotation = annotate_input_dna_effects(
            all_dna_variants,
            options=dna_opts,
            germline=germline_context,
            stage="input",
            nc_orf_catalog=nc_orf_catalog,
            output_effects_json=output_varcode_effects,
        )
    else:
        resolved_dna_annotation = None

    precomputed_dna_effects = (
        resolved_dna_annotation.effects if resolved_dna_annotation is not None else None
    )
    phase_refined_annotation = None

    effective_reference_filename = resolve_cram_reference(
        alignment_file if isinstance(alignment_file, (str, os.PathLike)) else None,
        reference_filename=reference_filename,
        genome=genome,
        alignment_file=alignment_file if not isinstance(alignment_file, (str, os.PathLike)) else None,
    )
    if effective_reference_filename is None and isinstance(alignment_file, SampleGroup):
        for lib in alignment_file.libraries:
            if lib.path is not None:
                candidate = resolve_cram_reference(lib.path, genome=genome)
                if candidate is not None:
                    effective_reference_filename = candidate
                    break

    worker_alignment_spec = (
        resolve_worker_alignment_spec(alignment_file) if num_workers > 1 else None
    )

    with ExitStack() as stack:
        if isinstance(alignment_file, SampleGroup):
            open_kwargs = {"decompression_threads": decompression_threads}
            if effective_reference_filename is not None:
                open_kwargs["reference_filename"] = effective_reference_filename
            alignment_file = stack.enter_context(
                alignment_file.open_alignments(**open_kwargs)
            )
        elif isinstance(alignment_file, (str, os.PathLike)):
            alignment_file = open_alignment_file(
                os.fspath(alignment_file),
                threads=decompression_threads,
                reference_filename=effective_reference_filename,
                alignment_file_cls=AlignmentFile,
            )
            if hasattr(alignment_file, "__enter__") and hasattr(alignment_file, "__exit__"):
                alignment_file = stack.enter_context(alignment_file)
            elif hasattr(alignment_file, "close"):
                stack.callback(alignment_file.close)

        normal_alignment = None
        if normal_bam is not None or normal_cram_reference is not None:
            from .normal_rna import normal_rna_paths
            from .sample_manifest import validate_compatible_references

            tumors = (alignment_file.libraries if isinstance(alignment_file, PooledAlignmentFiles)
                      else (("tumor", alignment_file),))
            paths = normal_rna_paths(
                normal_bam, normal_cram_reference, sample_ids=[effective_sample_id],
                tumor_paths=[getattr(bam, "filename", None) for _, bam in tumors],
            )[effective_sample_id]
            reference = resolve_cram_reference(
                paths["normal_bam"], reference_filename=paths.get("normal_cram_reference"), genome=genome,
            )
            normal_alignment = stack.enter_context(open_alignment_file(
                paths["normal_bam"], threads=decompression_threads, reference_filename=reference,
            ))
            if not (normal_alignment.is_bam or normal_alignment.is_cram) or not normal_alignment.has_index():
                raise ValueError(f"--normal-bam requires an indexed BAM or CRAM: {paths['normal_bam']}")
            validate_compatible_references([*tumors, ("matched normal", normal_alignment)])

        input_read_collector = ReadCollector() if read_collector is None else read_collector
        if (
            input_read_collector.read_end_profile == "auto"
            and not isinstance(alignment_file, PooledAlignmentFiles)
        ):
            read_collector = input_read_collector.resolve_for_alignment(alignment_file)
        else:
            read_collector = input_read_collector

        if protein_sequence_creator is None:
            protein_sequence_creator = ProteinSequenceCreator()

        if source is not None:
            if not isinstance(source, str) or not source.strip():
                raise ValueError(f"source must be a nonempty string or None, got {source!r}")
            rna_source_name = source.strip()
        else:
            raw_bam_name = getattr(alignment_file, "filename", None)
            if isinstance(raw_bam_name, bytes):
                raw_bam_name = raw_bam_name.decode("utf-8", errors="replace")
            rna_source_name = str(raw_bam_name) if raw_bam_name else "rna"

        results = None
        refined_effects = {}
        post_pool_done = False
        pool_sv_payload = None
        resolved_nc_catalog = None
        resolved_nc_index = None
        nc_catalog_resolved = False
        if (
            num_workers > 1
            and len(small_variants) > 1
            and worker_alignment_spec is not None
        ):
            requested = min(num_workers, len(small_variants))
            workers = adaptive_worker_budget(requested)
            if workers < requested:
                detail = worker_budget_decision(requested).describe_reduction()
                logger.warning(
                    "Reducing RNA workers from %d to %d due to system strain (%s).",
                    requested,
                    workers,
                    detail,
                )
            contig_weights = alignment_contig_mapped_counts(alignment_file)
            batches = partition_variant_batches(
                small_variants,
                workers,
                contig_weights=contig_weights,
            )
            if len(batches) > 1 and workers > 1:
                defer_in_workers = (
                    precomputed_dna_effects is not None
                    or dna_opts.extra_orfs is not None
                    or dna_opts.annotator is not None
                )
                worker_precomputed_dna_effects = precomputed_dna_effects
                if (
                    worker_precomputed_dna_effects is None
                    and dna_opts.annotator is not None
                    and all(isinstance(v, (Variant, StructuralVariant)) for v in small_variants)
                ):
                    worker_precomputed_dna_effects = VariantCollection(small_variants).effects(
                        **dna_opts.to_effect_kwargs(germline=germline_context)
                    )
                precomputed_coding_transcript_ids = (
                    {
                        i: tuple(
                            dict.fromkeys(
                                t.id
                                for t in reference_coding_transcripts_for_variant(
                                    v,
                                    transcript_id_whitelist=transcript_id_whitelist,
                                    annotator=dna_opts.annotator,
                                    raise_on_error=dna_opts.raise_on_error,
                                    precomputed_effects=worker_precomputed_dna_effects,
                                )
                            )
                        )
                        for i, v in enumerate(small_variants)
                    }
                    if (worker_precomputed_dna_effects is not None or dna_opts.annotator is not None)
                    else None
                )
                # Resolve ncORF catalog once in the parent and forward only the
                # tiny subset of ORF records overlapping ``small_variants`` so
                # spawn workers never re-parse ~7,000 bundled JSON records each (#1100).
                if not is_nc_orf_catalog_disabled(nc_orf_catalog):
                    resolved_nc_catalog, resolved_nc_index = resolve_nc_orf_catalog(
                        nc_orf_catalog, genome=genome
                    )
                    nc_catalog_resolved = True
                    worker_nc_orf_catalog = subset_nc_orf_catalog_for_variants(
                        resolved_nc_catalog, resolved_nc_index, small_variants
                    )
                else:
                    worker_nc_orf_catalog = None
                worker_config = (
                    worker_alignment_spec,
                    effective_reference_filename,
                    genome,
                    transcript_id_whitelist,
                    read_collector,
                    protein_sequence_creator,
                    filter_thresholds,
                    filter_flags,
                    known_variants,
                    germline_context,
                    worker_nc_orf_catalog,
                    resolved_sample_id,
                    resolved_library_ids,
                    rna_source_name,
                    library_counts,
                    retain_rna_assessment,
                    dna_opts.raise_on_error,
                    defer_in_workers,
                    precomputed_coding_transcript_ids,
                )
                try:
                    # Verify picklability upfront before spawning worker processes.
                    pickle.dumps((worker_config, batches[0]))
                except (pickle.PicklingError, TypeError, AttributeError) as error:
                    logger.warning(
                        "Falling back to num_workers=1 because inputs are not picklable: %s",
                        error,
                    )
                else:
                    sv_candidate_count = sum(
                        1 for n in nominations if n.supports_junction_reconstruction
                    )
                    pool_workers = min(
                        workers,
                        max(len(batches), sv_candidate_count if sv_effective_genome == genome else 0),
                    )
                    mp_context = multiprocessing.get_context("spawn")
                    with ProcessPoolExecutor(
                        max_workers=pool_workers,
                        mp_context=mp_context,
                        initializer=_init_isovar_worker,
                        initargs=(worker_config,),
                    ) as pool:
                        ordered_pairs = []
                        for batch_pairs in run_adaptive_pool_tasks(
                            pool,
                            _worker_run_phase1_batch,
                            batches,
                            max_workers=pool_workers,
                            budget_fn=adaptive_worker_budget,
                        ):
                            ordered_pairs.extend(batch_pairs)
                        ordered_pairs.sort(key=lambda item: item[0])
                        results = []
                        for orig_idx, res in ordered_pairs:
                            parent_variant = small_variants[orig_idx]
                            rebind_unpickled_genome(res, genome)
                            res.variant = parent_variant
                            for protein in res.sorted_protein_sequences:
                                protein.known_variants = known_variants
                            loader = getattr(res, "_predicted_effect_loader", None)
                            if loader is not None:
                                loader.variant = parent_variant
                                loader.germline = germline_context
                            results.append(res)
                        if defer_in_workers:
                            completed_results = []
                            for res in results:
                                retained = None
                                if worker_precomputed_dna_effects is not None:
                                    effect = top_varcode_effect(
                                        variant=res.variant,
                                        transcript_id_whitelist=transcript_id_whitelist,
                                        germline=germline_context,
                                        extra_orfs=dna_opts.extra_orfs,
                                        annotator=dna_opts.annotator,
                                        raise_on_error=dna_opts.raise_on_error,
                                        precomputed_effects=worker_precomputed_dna_effects,
                                    )
                                    loader = None
                                    if retain_varcode_effects and precomputed_dna_effects is not None:
                                        retained = precomputed_dna_effects.effects_for_variant(res.variant)
                                else:
                                    loader = _LazyPredictedEffect(
                                        res.variant,
                                        transcript_id_whitelist,
                                        germline_context,
                                        extra_orfs=dna_opts.extra_orfs,
                                        annotator=dna_opts.annotator,
                                        raise_on_error=dna_opts.raise_on_error,
                                    )
                                    effect = None
                                    if res.read_evidence.alt_reads:
                                        effect = loader()
                                        loader = None
                                updated = res.clone_with_updates(
                                    predicted_effect=effect,
                                    _predicted_effect_loader=loader,
                                    varcode_effects=retained,
                                )
                                completed_results.append(
                                    apply_filters(
                                        updated,
                                        filter_thresholds=filter_thresholds,
                                        filter_flags=filter_flags,
                                    )
                                )
                            results = completed_results

                        # Reuse the same warm worker pool for germline collection
                        # and phasing effect refinement before shutting down (#922).
                        if results:
                            if germline_variants:
                                use_inpool_germline = (
                                    hasattr(read_collector, "supports_windowed_evidence_fetch")
                                    and read_collector.supports_windowed_evidence_fetch()
                                )
                                if use_inpool_germline:
                                    covered_by_result, fragments_by_result, needed_qnames = (
                                        discover_covered_germline_variants(
                                            results, germline_variants, alignment_file, read_collector
                                        )
                                    )
                                    if needed_qnames:
                                        unique_germline = sorted(
                                            needed_qnames,
                                            key=lambda v: (v.contig, v.start, v.ref, v.alt),
                                        )
                                        g_batches = partition_variant_batches(
                                            unique_germline,
                                            pool_workers,
                                            contig_weights=contig_weights,
                                        )
                                        g_tasks = [
                                            [(g_idx, v, needed_qnames[v]) for g_idx, v in g_batch]
                                            for g_batch in g_batches
                                        ]
                                        collected_germline = {}
                                        for g_res in run_adaptive_pool_tasks(
                                            pool,
                                            _worker_collect_germline_batch,
                                            g_tasks,
                                            max_workers=pool_workers,
                                            budget_fn=adaptive_worker_budget,
                                        ):
                                            for g_idx, ev in g_res:
                                                collected_germline[unique_germline[g_idx]] = ev
                                        results = [
                                            result.clone_with_updates(
                                                germline_read_evidence={
                                                    v: filter_read_evidence_by_fragments(
                                                        collected_germline[v], frags
                                                    )
                                                    for v in covered
                                                }
                                            )
                                            for result, covered, frags in zip(
                                                results, covered_by_result, fragments_by_result
                                            )
                                        ]
                                    else:
                                        results = [
                                            result.clone_with_updates(germline_read_evidence={})
                                            for result in results
                                        ]
                                else:
                                    results = [
                                        result.clone_with_updates(germline_read_evidence=evidence)
                                        for result, evidence in zip(results, germline_read_evidence(
                                            results, germline_variants, alignment_file, read_collector))]

                            results = annotate_phased_variants(
                                results,
                                min_shared_fragments_for_phasing,
                                phasing_error_rate=phasing_error_rate,
                                max_p_value_for_phasing=max_p_value_for_phasing,
                                phasing_error_rates=phasing_error_rates)

                            cluster_tasks, singleton_tasks = plan_phasing_refinement_tasks(
                                results, germline=germline_context
                            )
                            total_refine_tasks = len(cluster_tasks) + len(singleton_tasks)
                            result_idx_by_variant = {
                                result.variant: idx for idx, result in enumerate(results)
                            }
                            refined_by_idx = {}
                            if (
                                total_refine_tasks > 1
                                and dna_opts.extra_orfs is None
                                and dna_opts.annotator is None
                            ):
                                slim_cache = {}

                                def _slim(res):
                                    stub = slim_cache.get(res.variant)
                                    if stub is None:
                                        stub = PhasingTaskResult.from_result(res)
                                        slim_cache[res.variant] = stub
                                    return stub

                                refine_tasks = [
                                    (
                                        "cluster",
                                        [
                                            (result_idx_by_variant[r.variant], _slim(r))
                                            for r in task
                                        ],
                                        tuple(_slim(r) for r in context),
                                    )
                                    for task, context in cluster_tasks
                                ]
                                if singleton_tasks:
                                    n_chunks = min(pool_workers, len(singleton_tasks))
                                    chunks = [singleton_tasks[i::n_chunks] for i in range(n_chunks)]
                                    for chunk in chunks:
                                        chunk_indexed = [
                                            (result_idx_by_variant[res.variant], _slim(res))
                                            for res, _ in chunk
                                        ]
                                        chunk_variants = {stub.variant for _, stub in chunk_indexed}
                                        chunk_context_by_var = {}
                                        for _, ctx_items in chunk:
                                            for ctx_res in ctx_items:
                                                if ctx_res.variant not in chunk_variants:
                                                    chunk_context_by_var.setdefault(
                                                        ctx_res.variant, _slim(ctx_res)
                                                    )
                                        refine_tasks.append(
                                            (
                                                "singleton_batch",
                                                chunk_indexed,
                                                tuple(chunk_context_by_var.values()),
                                            )
                                        )
                                for task_res in run_adaptive_pool_tasks(
                                    pool,
                                    _worker_refine_phasing_task,
                                    refine_tasks,
                                    max_workers=pool_workers,
                                    budget_fn=adaptive_worker_budget,
                                ):
                                    for result_idx, effect in task_res:
                                        rebind_unpickled_genome(effect, genome)
                                        refined_by_idx[result_idx] = effect
                            elif total_refine_tasks > 0:
                                serial_refined = refine_predicted_effects_with_phasing(
                                    results,
                                    transcript_id_whitelist=transcript_id_whitelist,
                                    germline=germline_context,
                                    extra_orfs=dna_opts.extra_orfs,
                                    annotator=dna_opts.annotator,
                                    raise_on_error=dna_opts.raise_on_error)
                                for variant, effect in serial_refined.items():
                                    if variant in result_idx_by_variant:
                                        refined_by_idx[result_idx_by_variant[variant]] = effect
                            if refined_by_idx:
                                results = [
                                    apply_filters(
                                        result.clone_with_updates(
                                            predicted_effect=refined_by_idx[idx],
                                            dna_predicted_effect=result.original_dna_predicted_effect,
                                        ),
                                        filter_thresholds=filter_thresholds,
                                        filter_flags=filter_flags)
                                    if idx in refined_by_idx else result
                                    for idx, result in enumerate(results)
                                ]
                                refined_effects = {
                                    results[idx].variant: effect
                                    for idx, effect in refined_by_idx.items()
                                }
                            post_pool_done = True

                        # Reuse the same warm worker pool (and open BAM/CRAM handles)
                        # for SV nominations instead of spawning a second pool (#1069).
                        if sv_effective_genome == genome:
                            pooled_input = isinstance(alignment_file, PooledAlignmentFiles)
                            local_by_var_pool = {r.variant: r for r in results}
                            pool_junction_noms = tuple(
                                n
                                for n in nominations
                                if n.supports_junction_reconstruction
                                and (
                                    n.variant not in local_by_var_pool
                                    or (
                                        not local_by_var_pool[n.variant].sorted_protein_sequences
                                        and (not pooled_input or n.variant.is_deletion)
                                    )
                                )
                            )
                            if pool_junction_noms:
                                from .sv_integration import run_nomination_junctions

                                pool_local_for_junctions = {
                                    n.variant: local_by_var_pool[n.variant]
                                    for n in pool_junction_noms
                                    if n.variant in local_by_var_pool
                                }
                                pool_sv_results = run_nomination_junctions(
                                    pool_junction_noms,
                                    alignment_file,
                                    genome=sv_effective_genome,
                                    transcript_id_whitelist=transcript_id_whitelist,
                                    read_collector=read_collector,
                                    protein_sequence_creator=protein_sequence_creator,
                                    filter_thresholds=filter_thresholds,
                                    filter_flags=filter_flags,
                                    sample_id=effective_sample_id,
                                    source=rna_source_name,
                                    sv_options=sv_options,
                                    local_evidence={
                                        v: r.read_evidence for v, r in pool_local_for_junctions.items()
                                    },
                                    germline=germline_context,
                                    precomputed_effects=precomputed_dna_effects,
                                    dna_annotation_options=dna_opts,
                                    retain_varcode_effects=retain_varcode_effects,
                                    num_workers=pool_workers,
                                    alignment_spec=worker_alignment_spec,
                                    reference_filename=effective_reference_filename,
                                    executor=pool,
                                    executor_task_fn=_worker_reconstruct_sv_nomination,
                                )
                                pool_sv_payload = (pool_sv_results, pool_local_for_junctions)

        if results is None:
            if small_variants:
                if not nc_catalog_resolved:
                    resolved_nc_catalog, resolved_nc_index = resolve_nc_orf_catalog(
                        nc_orf_catalog, genome=genome)
                    nc_catalog_resolved = True
                ordered_pairs = _run_phase1_for_variants(
                    list(enumerate(small_variants)),
                    alignment_file,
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
                    dna_annotation_options=dna_opts,
                    precomputed_effects=precomputed_dna_effects,
                    retain_varcode_effects=retain_varcode_effects,
                )
                results = [res for _, res in ordered_pairs]
            else:
                if (
                    not nc_catalog_resolved
                    and not is_nc_orf_catalog_disabled(nc_orf_catalog)
                    and nc_orf_catalog not in ("bundled", True)
                ):
                    resolved_nc_catalog, resolved_nc_index = resolve_nc_orf_catalog(
                        nc_orf_catalog, genome=genome
                    )
                    nc_catalog_resolved = True
                results = []
        if results and not post_pool_done:
            if germline_variants:
                results = [
                    result.clone_with_updates(germline_read_evidence=evidence)
                    for result, evidence in zip(results, germline_read_evidence(
                        results, germline_variants, alignment_file, read_collector))]
            results = annotate_phased_variants(
                results,
                min_shared_fragments_for_phasing,
                phasing_error_rate=phasing_error_rate,
                max_p_value_for_phasing=max_p_value_for_phasing,
                phasing_error_rates=phasing_error_rates)
            refined_effects = refine_predicted_effects_with_phasing(
                results,
                transcript_id_whitelist=transcript_id_whitelist,
                germline=germline_context,
                extra_orfs=dna_opts.extra_orfs,
                annotator=dna_opts.annotator,
                raise_on_error=dna_opts.raise_on_error)
            if refined_effects:
                results = [
                    apply_filters(
                        result.clone_with_updates(
                            predicted_effect=refined_effects[result.variant],
                            dna_predicted_effect=result.original_dna_predicted_effect,
                        ),
                        filter_thresholds=filter_thresholds,
                        filter_flags=filter_flags)
                    if result.variant in refined_effects else result
                    for result in results
                ]
        nomination_info = {n.variant: n.vcf_info for n in nominations if n.vcf_info}
        if pool_sv_payload is not None:
            sv_results, local_for_junctions = pool_sv_payload
            has_sv_results = True
        else:
            pooled = isinstance(alignment_file, PooledAlignmentFiles)
            local_by_variant = {r.variant: r for r in results}
            junction_nominations = tuple(
                n
                for n in nominations
                if n.supports_junction_reconstruction
                and (
                    n.variant not in local_by_variant
                    or (
                        not local_by_variant[n.variant].sorted_protein_sequences
                        and (not pooled or n.variant.is_deletion)
                    )
                )
            )
            sv_results = []
            local_for_junctions = {}
            has_sv_results = bool(junction_nominations)
            if junction_nominations:
                from .sv_integration import run_nomination_junctions

                local_for_junctions = {
                    n.variant: local_by_variant[n.variant]
                    for n in junction_nominations
                    if n.variant in local_by_variant
                }
                sv_results = run_nomination_junctions(
                    junction_nominations,
                    alignment_file,
                    genome=sv_effective_genome,
                    transcript_id_whitelist=transcript_id_whitelist,
                    read_collector=read_collector,
                    protein_sequence_creator=protein_sequence_creator,
                    filter_thresholds=filter_thresholds,
                    filter_flags=filter_flags,
                    sample_id=effective_sample_id,
                    source=rna_source_name,
                    sv_options=sv_options,
                    local_evidence={v: r.read_evidence for v, r in local_for_junctions.items()},
                    germline=germline_context,
                    precomputed_effects=precomputed_dna_effects,
                    dna_annotation_options=dna_opts,
                    retain_varcode_effects=retain_varcode_effects,
                    num_workers=num_workers,
                    alignment_spec=worker_alignment_spec,
                    reference_filename=effective_reference_filename,
                )
        if has_sv_results:
            run_phasing_settings = dict(
                min_shared_fragments_for_phasing=min_shared_fragments_for_phasing,
                phasing_error_rate=phasing_error_rate,
                max_p_value_for_phasing=max_p_value_for_phasing,
                phasing_error_rates=phasing_error_rates,
            )
            updated_sv_results = []
            for r in sv_results:
                sv_raw = r.sv_rna_result
                if library_counts is not None and isinstance(sv_raw, dict):
                    sv_raw = dict(sv_raw)
                    sv_raw["library_counts"] = library_counts.to_dict()
                updated_sv_results.append(
                    r.clone_with_updates(
                        sample_id=resolved_sample_id if resolved_sample_id is not None else r.sample_id,
                        library_ids=resolved_library_ids if resolved_library_ids is not None else r.library_ids,
                        library_counts=library_counts,
                        sv_rna_result=sv_raw,
                        phasing_settings=(
                            r.phasing_settings
                            if r.phasing_settings is not None
                            else run_phasing_settings
                        ),
                    )
                )
            sv_results = updated_sv_results
            # Each nomination contributes one result. A successful junction
            # replaces its local attempt in place, never summing evidence.
            positions = {r.variant: i for i, r in enumerate(results) if r.variant in local_for_junctions}
            nomination_by_variant = {n.variant: n for n in nominations}
            nomination_by_key = {
                key: n for n in nominations if (key := n.allele_key) is not None
            }
            sv_resolver = (
                ContigResolver(
                    sv_effective_genome.contigs(),
                    reference_name=sv_effective_genome.reference_name,
                )
                if sv_effective_genome is not None
                else None
            )
            literal_sv_entries = []
            for result in sv_results:
                previous = local_for_junctions.get(result.variant)
                if previous is None:
                    result_idx = len(results)
                    results.append(result)
                    evidence_updated = True
                else:
                    result_idx = positions[result.variant]
                    if result.read_evidence is previous.read_evidence and not result.sorted_protein_sequences:
                        # No new evidence. Preserve the phased local assessment,
                        # including any noncanonical ORFs, and the junction audit.
                        result = previous.clone_with_updates(sv_rna_result=result.sv_rna_result)
                        evidence_updated = False
                    elif not (result.sv_rna_result or {}).get("budget_exceeded"):
                        result = result.clone_with_updates(
                            nc_orf_result=previous.nc_orf_result,
                            germline_read_evidence=previous.germline_read_evidence,
                        )
                        evidence_updated = result.read_evidence is not previous.read_evidence
                    else:
                        evidence_updated = False
                    results[result_idx] = result

                if evidence_updated and _has_literal_read_evidence(result.read_evidence):
                    nom = nomination_by_variant.get(result.variant)
                    if nom is None and (r_key := result.allele_key) is not None:
                        nom = nomination_by_key.get(r_key)
                    literal_var = _literal_variant_for_sv_result(
                        result, nom, sv_effective_genome, sv_resolver
                    )
                    if literal_var is not None:
                        literal_sv_entries.append((result_idx, literal_var))

            # Bring literal-assembled SV results (e.g. sequence-resolved <INS>
            # or bounded <DEL>) through the exact same known_variants, ncORF,
            # germline-evidence, phasing, and effect-refinement pipeline (#1092).
            if literal_sv_entries:
                germline_keys = {
                    key for g in germline_variants
                    if (key := variant_allele_key(g)) is not None
                }
                known_somatic_keys = {
                    key for v in known_variants.somatic
                    if (key := variant_allele_key(v)) is not None
                }
                extra_somatic = []
                for _idx, literal_var in literal_sv_entries:
                    l_key = variant_allele_key(literal_var)
                    if l_key is not None and (l_key in germline_keys or l_key in known_somatic_keys):
                        continue
                    if literal_var in known_variants.somatic or literal_var in germline_variants:
                        continue
                    extra_somatic.append(literal_var)
                    if l_key is not None:
                        known_somatic_keys.add(l_key)
                effective_known_variants = (
                    KnownVariants(
                        somatic=(*known_variants.somatic, *extra_somatic),
                        germline=known_variants.germline,
                    )
                    if extra_somatic
                    else known_variants
                )
                phaseable_indices = [
                    i for i, r in enumerate(results)
                    if not getattr(r.variant, "is_structural", False)
                    or _has_literal_read_evidence(r.read_evidence)
                ]
                rebind_indices = (
                    phaseable_indices
                    if effective_known_variants != known_variants
                    else [idx for idx, _ in literal_sv_entries]
                )
                for idx in rebind_indices:
                    res = results[idx]
                    if res.sorted_protein_sequences:
                        results[idx] = res.clone_with_updates(
                            sorted_protein_sequences=[
                                p.with_known_variants(effective_known_variants)
                                for p in res.sorted_protein_sequences
                            ]
                        )

                if not is_nc_orf_catalog_disabled(nc_orf_catalog):
                    if not nc_catalog_resolved:
                        resolved_nc_catalog, resolved_nc_index = resolve_nc_orf_catalog(
                            nc_orf_catalog,
                            genome=sv_effective_genome if sv_effective_genome is not None else genome,
                        )
                        nc_catalog_resolved = True
                    for idx, literal_var in literal_sv_entries:
                        res = results[idx]
                        nc_orf = _assess_nc_orf_for_run(
                            literal_var,
                            res.read_evidence,
                            resolved_nc_catalog,
                            resolved_nc_index,
                            protein_sequence_creator,
                            sample_id=effective_sample_id,
                            source=rna_source_name,
                            known_variants=effective_known_variants,
                            library_counts=library_counts,
                        )
                        results[idx] = res.clone_with_updates(nc_orf_result=nc_orf)

                if germline_variants:
                    literal_sv_results = [results[idx] for idx, _ in literal_sv_entries]
                    collected_sv_germline = germline_read_evidence(
                        literal_sv_results,
                        germline_variants,
                        alignment_file,
                        read_collector,
                    )
                    for (idx, _), evidence in zip(literal_sv_entries, collected_sv_germline):
                        results[idx] = results[idx].clone_with_updates(
                            germline_read_evidence=evidence
                        )

                phased_subset = annotate_phased_variants(
                    [results[i] for i in phaseable_indices],
                    min_shared_fragments_for_phasing,
                    phasing_error_rate=phasing_error_rate,
                    max_p_value_for_phasing=max_p_value_for_phasing,
                    phasing_error_rates=phasing_error_rates,
                )
                for idx, phased_res in zip(phaseable_indices, phased_subset):
                    results[idx] = phased_res

                sv_refined = refine_predicted_effects_with_phasing(
                    [results[i] for i in phaseable_indices],
                    transcript_id_whitelist=transcript_id_whitelist,
                    germline=germline_context,
                    extra_orfs=dna_opts.extra_orfs,
                    annotator=dna_opts.annotator,
                    raise_on_error=dna_opts.raise_on_error,
                )
                if sv_refined:
                    for idx in phaseable_indices:
                        res = results[idx]
                        if res.variant not in sv_refined:
                            continue
                        new_effect = sv_refined[res.variant]
                        results[idx] = _apply_filters_preserving_sv_budget(
                            res.clone_with_updates(
                                predicted_effect=new_effect,
                                dna_predicted_effect=res.original_dna_predicted_effect,
                            ),
                            filter_thresholds=filter_thresholds,
                            filter_flags=filter_flags,
                        )
                        refined_effects[res.variant] = new_effect
        if output_phase_refined_effects is not None or (
            capture_dna_annotation and refined_effects
        ):
            phase_refined_annotation = annotate_phase_refined_dna_effects(
                all_dna_variants,
                results,
                options=dna_opts,
                germline=germline_context,
                nc_orf_catalog=nc_orf_catalog,
                output_effects_json=output_phase_refined_effects,
            )
        if normal_alignment is not None:
            from .normal_rna import NormalRNAEvidence

            # Resolve auto read-end profiles against the matched normal BAM rather
            # than reusing the tumor-calibrated profile (#1062).
            normal_read_collector = (
                input_read_collector.resolve_for_alignment(normal_alignment)
                if input_read_collector.read_end_profile == "auto"
                else input_read_collector
            )
            normal_evidence = NormalRNAEvidence.collect_batch(
                results,
                normal_alignment,
                normal_read_collector,
                sv_options=sv_options,
                vcf_info_by_variant=nomination_info,
            )
            results = [
                result.clone_with_updates(normal_rna=normal_rna)
                for result, normal_rna in zip(results, normal_evidence)
            ]
        return results, resolved_dna_annotation, phase_refined_annotation
