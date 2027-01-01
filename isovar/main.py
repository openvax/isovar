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
    load_vcf,
)
from varcode import DEFAULT_GERMLINE_OVERLAP, DEFAULT_GERMLINE_WINDOW_BP, DEFAULT_ONLY_PASSING
from varcode.germline import detect_germline_overlap

from .alignment_open import (
    open_alignment_file,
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
    refine_predicted_effects_with_phasing,
    top_varcode_effect,
)
from .filtering import apply_filters
from .germline_evidence import (
    discover_covered_germline_variants,
    filter_read_evidence_by_fragments,
    germline_read_evidence,
)
from .known_variants import KnownVariants
from .logging import get_logger
from .ncorf_catalog import (
    assess_sv_breakpoint_nc_orfs,
    is_nc_orf_catalog_disabled,
    resolve_nc_orf_catalog,
    subset_nc_orf_catalog_for_variants,
)
from .nomination_runner import (
    LazyPredictedEffect,
    alignment_contig_mapped_counts as alignment_contig_mapped_counts,
    init_nomination_worker,
    partition_variant_batches as partition_variant_batches,
    precompute_shared_unmapped_tail_rescue,
    reconstruct_local_nominations,
    select_junction_nominations,
    unassessed_rna_result,
    worker_collect_germline_batch,
    worker_refine_phasing_task,
    worker_run_local_batch,
)
from .phasing import (
    annotate_phased_variants,
    validate_locus_error_rates,
    validate_phasing_rates,
)
from .protein_sequence_creator import ProteinSequenceCreator
from .read_collector import ReadCollector
from .variant_helpers import (
    rebind_unpickled_genome,
    require_literal_variant,
    same_biological_allele,
    variant_allele_key,
)
from .variant_nomination import (
    deduplicate_nominations,
    nominate_sv_inputs,
    nominate_variants,
    resolve_nomination_local_variants,
    rna_fetch_skip_reasons,
)
from .worker_budget import (
    adaptive_worker_budget as adaptive_worker_budget,
    resolve_decompression_threads,
    resolve_worker_decompression_threads,
    linux_worker_budget as linux_worker_budget,
    run_adaptive_pool_tasks,
    worker_budget_decision,
)

logger = get_logger(__name__)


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
        skip_non_coding_bam_fetch=False,
        gene_tpm=None,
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

    skip_non_coding_bam_fetch : bool, optional
        Leave small variants outside annotated coding blocks and enabled
        ncORFs unassessed. Skipped rows retain DNA annotation and report
        a reason in the rna_fetch_skip_reason field. Default False.

    gene_tpm : mapping of str to float, optional
        Skip RNA collection where every overlapping coding gene has explicit
        zero transcripts per million. Use gene IDs from the selected genome.
        Missing measurements and enabled ncORF overlaps retain collection.

    decompression_threads : int or {"auto"}
        Number of threads used by htslib to decompress BAM/CRAM files opened
        from a path and forwarded (CPU-bounded by
        ``available_cpus // pool_workers``) to multiprocessing workers (#1151).
        Pass ``"auto"`` to allocate spare CPU headroom per worker (capped at 4).

    num_workers : int
        Maximum worker processes used to parallelize independent per-variant
        read collection, assembly, and translation (default ``1``, serial).
        Cross-variant phasing, germline phasing, input ordering, fragment
        identities, and competing paths are preserved identically across worker
        counts. Workers open BAM/CRAM handles with CPU-bounded htslib
        decompression threads (``max(1, min(decompression_threads,
        available_cpus // pool_workers))``). On Linux the pool can be reduced to fit
        available memory (including cgroup v2 limits).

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
        skip_non_coding_bam_fetch=skip_non_coding_bam_fetch,
        gene_tpm=gene_tpm,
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
        skip_non_coding_bam_fetch=False,
        gene_tpm=None,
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
    sv_effective_genome = (
        resolved_sv_genome if resolved_sv_genome is not None else effective_sv_genome
    )
    combined_raw = primary_nominations + extra_sv_nominations
    local_genome = next(
        (
            getattr(n.local_variant, "genome", None)
            for n in combined_raw
            if n.local_variant is not None and getattr(n.local_variant, "genome", None) is not None
        ),
        None,
    )
    genome = local_genome if local_genome is not None else sv_effective_genome
    nominations = deduplicate_nominations(
        resolve_nomination_local_variants(combined_raw, genome)
    )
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

    germline_set = set(germline_variants)
    germline_keys = {
        key for g in germline_variants if (key := variant_allele_key(g)) is not None
    }
    known_somatic_variants = []
    seen_somatic_keys = set()
    for n in nominations:
        lv = n.local_variant
        if lv is None or lv in germline_set:
            continue
        lkey = variant_allele_key(lv)
        if lkey is not None and (lkey in germline_keys or lkey in seen_somatic_keys):
            continue
        if lkey is not None:
            seen_somatic_keys.add(lkey)
        known_somatic_variants.append(lv)
    known_variants = KnownVariants(somatic=known_somatic_variants, germline=germline_variants)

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

    main_decompression_threads = resolve_decompression_threads(decompression_threads)

    with ExitStack() as stack:
        if isinstance(alignment_file, SampleGroup):
            open_kwargs = {"decompression_threads": main_decompression_threads}
            if effective_reference_filename is not None:
                open_kwargs["reference_filename"] = effective_reference_filename
            alignment_file = stack.enter_context(
                alignment_file.open_alignments(**open_kwargs)
            )
        elif isinstance(alignment_file, (str, os.PathLike)):
            alignment_file = open_alignment_file(
                os.fspath(alignment_file),
                threads=main_decompression_threads,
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
                paths["normal_bam"], threads=main_decompression_threads, reference_filename=reference,
            ))
            if not (normal_alignment.is_bam or normal_alignment.is_cram) or not normal_alignment.has_index():
                raise ValueError(f"--normal-bam requires an indexed BAM or CRAM: {paths['normal_bam']}")
            validate_compatible_references([*tumors, ("matched normal", normal_alignment)])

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

        run_phasing_settings = dict(
            min_shared_fragments_for_phasing=min_shared_fragments_for_phasing,
            phasing_error_rate=phasing_error_rate,
            max_p_value_for_phasing=max_p_value_for_phasing,
            phasing_error_rates=phasing_error_rates,
        )
        resolved_nc_catalog = None
        resolved_nc_index = None
        nc_catalog_resolved = False
        if not isinstance(skip_non_coding_bam_fetch, bool):
            raise TypeError("skip_non_coding_bam_fetch must be a bool")
        skipped = {}
        original_literals = []
        if (skip_non_coding_bam_fetch or gene_tpm is not None) and any(n.from_literal for n in nominations):
            resolved_nc_catalog, resolved_nc_index = resolve_nc_orf_catalog(nc_orf_catalog, genome=genome)
            nc_catalog_resolved = True
            skip_reasons = rna_fetch_skip_reasons(
                (n.local_variant for n in nominations if n.from_literal and n.local_variant is not None),
                genome,
                skip_non_coding_bam_fetch=skip_non_coding_bam_fetch,
                gene_tpm=gene_tpm,
                nc_orf_index=resolved_nc_index,
            )
            # Remove skipped rows before rescue, worker partitioning, phasing
            # and matched-normal collection. Keep them in known DNA variants.
            active = []
            for n in nominations:
                reason = skip_reasons.get(n.local_variant) if n.from_literal else None
                if reason is None:
                    active.append(n)
                    continue
                skipped[n.variant] = unassessed_rna_result(
                    n.variant, reason, transcript_id_whitelist=transcript_id_whitelist,
                    germline_context=germline_context, dna_opts=dna_opts,
                    precomputed_dna_effects=precomputed_dna_effects,
                    retain_varcode_effects=retain_varcode_effects,
                    protein_sequence_creator=protein_sequence_creator,
                    sample_id=resolved_sample_id, library_ids=resolved_library_ids,
                    library_counts=library_counts, phasing_settings=run_phasing_settings,
                    filter_thresholds=filter_thresholds, filter_flags=filter_flags,
                )
            original_literals = [n.variant for n in nominations if n.from_literal]
            nominations = tuple(active)

        input_read_collector = ReadCollector() if read_collector is None else read_collector
        if (
            nominations and input_read_collector.read_end_profile == "auto"
            and not isinstance(alignment_file, PooledAlignmentFiles)
        ):
            read_collector = input_read_collector.resolve_for_alignment(alignment_file)
        else:
            read_collector = input_read_collector

        local_entries = [
            (idx, nomination)
            for idx, nomination in enumerate(nominations)
            if nomination.local_variant is not None
        ]
        sv_opts_dict = dict(sv_options or {})

        precomputed_literal_tails = {}
        if (
            sv_opts_dict.get("rescue_unmapped_tail", False)
            and len(local_entries) > 1
            and genome is not None
            and callable(getattr(genome, "contigs", None))
            and any(
                getattr(n.local_variant, "is_insertion", False) for _, n in local_entries
            )
        ):
            local_resolver = ContigResolver(
                genome.contigs(), reference_name=genome.reference_name
            )
            tail_reports, _ = precompute_shared_unmapped_tail_rescue(
                [n for _, n in local_entries],
                alignment_file,
                genome=genome,
                resolver=local_resolver,
                transcript_id_whitelist=transcript_id_whitelist,
                sv_options=sv_opts_dict,
                include_junction_targets=False,
            )
            for local_slot, (orig_idx, _) in enumerate(local_entries):
                if (local_slot, "literal") in tail_reports:
                    precomputed_literal_tails[orig_idx] = tail_reports[(local_slot, "literal")]

        results_by_idx = {}
        locus_activities_by_idx = {}
        refined_effects = {}
        sv_nc_catalog = None
        sv_nc_index = None
        sv_nc_catalog_resolved = False

        def _ensure_sv_nc_catalog():
            nonlocal sv_nc_catalog, sv_nc_index, sv_nc_catalog_resolved
            if sv_nc_catalog_resolved:
                return sv_nc_catalog, sv_nc_index
            sv_nc_catalog_resolved = True
            if is_nc_orf_catalog_disabled(nc_orf_catalog):
                return None, None
            if nc_catalog_resolved and sv_effective_genome == genome:
                sv_nc_catalog, sv_nc_index = resolved_nc_catalog, resolved_nc_index
            else:
                sv_nc_catalog, sv_nc_index = resolve_nc_orf_catalog(
                    nc_orf_catalog, genome=sv_effective_genome
                )
            return sv_nc_catalog, sv_nc_index

        def _merge_junction_results(junction_entries, sv_results):
            junction_nc_cat, junction_nc_idx = _ensure_sv_nc_catalog()
            for (orig_idx, nomination), raw_result in zip(junction_entries, sv_results):
                sv_raw = raw_result.sv_rna_result
                if library_counts is not None and isinstance(sv_raw, dict):
                    sv_raw = dict(sv_raw)
                    sv_raw["library_counts"] = library_counts.to_dict()
                result = raw_result.clone_with_updates(
                    sample_id=(
                        resolved_sample_id
                        if resolved_sample_id is not None
                        else raw_result.sample_id
                    ),
                    library_ids=(
                        resolved_library_ids
                        if resolved_library_ids is not None
                        else raw_result.library_ids
                    ),
                    library_counts=library_counts,
                    sv_rna_result=sv_raw,
                    phasing_settings=(
                        raw_result.phasing_settings
                        if raw_result.phasing_settings is not None
                        else run_phasing_settings
                    ),
                )
                previous = results_by_idx.get(orig_idx)
                if previous is None:
                    bp_nc_orf = assess_sv_breakpoint_nc_orfs(
                        result.variant,
                        result.read_evidence,
                        result.sv_rna_result,
                        junction_nc_cat,
                        junction_nc_idx,
                        sv_effective_genome,
                    )
                    if bp_nc_orf is not None:
                        result = result.clone_with_updates(nc_orf_result=bp_nc_orf)
                    results_by_idx[orig_idx] = result
                    continue
                if (
                    result.read_evidence is previous.read_evidence
                    and not result.sorted_protein_sequences
                    and not (result.sv_rna_result or {}).get("budget_exceeded")
                ):
                    if nomination.from_literal and nomination.local_variant is not None:
                        from .sv_integration import sv_rna_has_matching_literal_junction
                        from .variant_helpers import literal_indel_for_junction

                        edit = literal_indel_for_junction(nomination.local_variant)
                        if not sv_rna_has_matching_literal_junction(result.sv_rna_result, edit):
                            continue
                    merged = previous.clone_with_updates(sv_rna_result=result.sv_rna_result)
                    results_by_idx[orig_idx] = (
                        merged if nomination.from_literal else apply_filters(merged)
                    )
                elif not (result.sv_rna_result or {}).get("budget_exceeded"):
                    nc_orf_for_merged = previous.nc_orf_result
                    if nc_orf_for_merged is None:
                        nc_orf_for_merged = assess_sv_breakpoint_nc_orfs(
                            result.variant,
                            result.read_evidence,
                            result.sv_rna_result,
                            junction_nc_cat,
                            junction_nc_idx,
                            sv_effective_genome,
                        )
                    results_by_idx[orig_idx] = result.clone_with_updates(
                        nc_orf_result=nc_orf_for_merged,
                        germline_read_evidence=previous.germline_read_evidence,
                    )
                else:
                    results_by_idx[orig_idx] = result

        def _run_post_reconstruction(results, *, pool=None, pool_workers=1, contig_weights=None):
            if not results:
                return results
            phaseable = list(results)

            if germline_variants:
                use_inpool_germline = (
                    pool is not None
                    and hasattr(read_collector, "supports_windowed_evidence_fetch")
                    and read_collector.supports_windowed_evidence_fetch()
                )
                if use_inpool_germline:
                    covered_by_result, fragments_by_result, needed_qnames = (
                        discover_covered_germline_variants(
                            phaseable, germline_variants, alignment_file, read_collector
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
                            worker_collect_germline_batch,
                            g_tasks,
                            max_workers=pool_workers,
                            budget_fn=adaptive_worker_budget,
                        ):
                            for g_idx, ev in g_res:
                                collected_germline[unique_germline[g_idx]] = ev
                        phaseable = [
                            res.clone_with_updates(
                                germline_read_evidence={
                                    v: filter_read_evidence_by_fragments(
                                        collected_germline[v], frags
                                    )
                                    for v in covered
                                }
                            )
                            for res, covered, frags in zip(
                                phaseable, covered_by_result, fragments_by_result
                            )
                        ]
                    else:
                        phaseable = [
                            res.clone_with_updates(germline_read_evidence={})
                            for res in phaseable
                        ]
                else:
                    phaseable = [
                        res.clone_with_updates(germline_read_evidence=evidence)
                        for res, evidence in zip(
                            phaseable,
                            germline_read_evidence(
                                phaseable, germline_variants, alignment_file, read_collector
                            ),
                        )
                    ]

            phaseable = annotate_phased_variants(
                phaseable,
                min_shared_fragments_for_phasing,
                phasing_error_rate=phasing_error_rate,
                max_p_value_for_phasing=max_p_value_for_phasing,
                phasing_error_rates=phasing_error_rates,
            )

            refined_by_pos = {}
            if pool is not None:
                cluster_tasks, singleton_tasks = plan_phasing_refinement_tasks(
                    phaseable, germline=germline_context
                )
                total_refine_tasks = len(cluster_tasks) + len(singleton_tasks)
                pos_by_variant = {res.variant: pos for pos, res in enumerate(phaseable)}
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
                            [(pos_by_variant[r.variant], _slim(r)) for r in task],
                            tuple(_slim(r) for r in context),
                        )
                        for task, context in cluster_tasks
                    ]
                    if singleton_tasks:
                        n_chunks = min(pool_workers, len(singleton_tasks))
                        chunks = [singleton_tasks[i::n_chunks] for i in range(n_chunks)]
                        for chunk in chunks:
                            chunk_indexed = [
                                (pos_by_variant[res.variant], _slim(res))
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
                        worker_refine_phasing_task,
                        refine_tasks,
                        max_workers=pool_workers,
                        budget_fn=adaptive_worker_budget,
                    ):
                        for pos_idx, effect in task_res:
                            rebind_unpickled_genome(effect, genome)
                            refined_by_pos[pos_idx] = effect
                elif total_refine_tasks > 0:
                    serial_refined = refine_predicted_effects_with_phasing(
                        phaseable,
                        transcript_id_whitelist=transcript_id_whitelist,
                        germline=germline_context,
                        extra_orfs=dna_opts.extra_orfs,
                        annotator=dna_opts.annotator,
                        raise_on_error=dna_opts.raise_on_error,
                    )
                    for variant, effect in serial_refined.items():
                        if variant in pos_by_variant:
                            refined_by_pos[pos_by_variant[variant]] = effect
            else:
                serial_refined = refine_predicted_effects_with_phasing(
                    phaseable,
                    transcript_id_whitelist=transcript_id_whitelist,
                    germline=germline_context,
                    extra_orfs=dna_opts.extra_orfs,
                    annotator=dna_opts.annotator,
                    raise_on_error=dna_opts.raise_on_error,
                )
                for pos_idx, res in enumerate(phaseable):
                    if res.variant in serial_refined:
                        refined_by_pos[pos_idx] = serial_refined[res.variant]

            if refined_by_pos:
                phaseable = [
                    apply_filters(
                        res.clone_with_updates(
                            predicted_effect=refined_by_pos[pos_idx],
                            dna_predicted_effect=res.original_dna_predicted_effect,
                        ),
                        filter_thresholds=filter_thresholds,
                        filter_flags=filter_flags,
                    )
                    if pos_idx in refined_by_pos
                    else res
                    for pos_idx, res in enumerate(phaseable)
                ]
                for pos_idx, effect in refined_by_pos.items():
                    refined_effects[phaseable[pos_idx].variant] = effect

            return phaseable

        ran_in_pool = False
        results = []
        if (
            num_workers > 1
            and len(local_entries) > 1
            and worker_alignment_spec is not None
        ):
            requested = min(num_workers, len(local_entries))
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
            local_noms_only = [n for _, n in local_entries]
            raw_batches = partition_variant_batches(
                local_noms_only,
                workers,
                contig_weights=contig_weights,
            )
            nom_batches = [
                [(local_entries[slot][0], nom) for slot, nom in batch]
                for batch in raw_batches
            ]
            if len(nom_batches) > 1 and workers > 1:
                defer_in_workers = (
                    precomputed_dna_effects is not None
                    or dna_opts.extra_orfs is not None
                    or dna_opts.annotator is not None
                )
                worker_precomputed_dna_effects = precomputed_dna_effects
                if (
                    worker_precomputed_dna_effects is None
                    and dna_opts.annotator is not None
                    and all(
                        isinstance(n.local_variant, (Variant, StructuralVariant))
                        for _, n in local_entries
                    )
                ):
                    annot_vars = list(
                        dict.fromkeys(
                            [n.local_variant for _, n in local_entries]
                            + [
                                n.variant
                                for _, n in local_entries
                                if not n.from_literal
                                and isinstance(n.variant, (Variant, StructuralVariant))
                            ]
                        )
                    )
                    worker_precomputed_dna_effects = VariantCollection(annot_vars).effects(
                        **dna_opts.to_effect_kwargs(germline=germline_context)
                    )
                precomputed_coding_transcript_ids = (
                    {
                        orig_idx: tuple(
                            dict.fromkeys(
                                t.id
                                for t in reference_coding_transcripts_for_variant(
                                    n.local_variant,
                                    transcript_id_whitelist=transcript_id_whitelist,
                                    annotator=dna_opts.annotator,
                                    raise_on_error=dna_opts.raise_on_error,
                                    precomputed_effects=worker_precomputed_dna_effects,
                                )
                            )
                        )
                        for orig_idx, n in local_entries
                    }
                    if (worker_precomputed_dna_effects is not None or dna_opts.annotator is not None)
                    else None
                )
                if not is_nc_orf_catalog_disabled(nc_orf_catalog):
                    if not nc_catalog_resolved:
                        resolved_nc_catalog, resolved_nc_index = resolve_nc_orf_catalog(
                            nc_orf_catalog, genome=genome
                        )
                        nc_catalog_resolved = True
                    worker_nc_orf_catalog = subset_nc_orf_catalog_for_variants(
                        resolved_nc_catalog,
                        resolved_nc_index,
                        [n.local_variant for _, n in local_entries],
                    )
                else:
                    worker_nc_orf_catalog = None

                sv_candidate_count = sum(
                    1
                    for n in nominations
                    if n.structural_record is not None and n.supports_junction_reconstruction
                )
                pool_workers = min(
                    workers,
                    max(
                        len(nom_batches),
                        sv_candidate_count if sv_effective_genome == genome else 0,
                    ),
                )
                worker_decompression_threads = resolve_worker_decompression_threads(
                    decompression_threads, pool_workers
                )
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
                    sv_opts_dict,
                )
                batch_tasks = [
                    (
                        batch,
                        {
                            orig_idx: precomputed_literal_tails[orig_idx]
                            for orig_idx, _ in batch
                            if orig_idx in precomputed_literal_tails
                        },
                    )
                    for batch in nom_batches
                ]
                try:
                    pickle.dumps((worker_config, batch_tasks[0]))
                except (pickle.PicklingError, TypeError, AttributeError) as error:
                    logger.warning(
                        "Falling back to num_workers=1 because inputs are not picklable: %s",
                        error,
                    )
                else:
                    mp_context = multiprocessing.get_context("spawn")
                    with ProcessPoolExecutor(
                        max_workers=pool_workers,
                        mp_context=mp_context,
                        initializer=init_nomination_worker,
                        initargs=(worker_config, worker_decompression_threads),
                    ) as pool:
                        ordered_pairs = []
                        for batch_pairs in run_adaptive_pool_tasks(
                            pool,
                            worker_run_local_batch,
                            batch_tasks,
                            max_workers=pool_workers,
                            budget_fn=adaptive_worker_budget,
                        ):
                            ordered_pairs.extend(batch_pairs)
                        for orig_idx, res, activity in ordered_pairs:
                            nomination = nominations[orig_idx]
                            rebind_unpickled_genome(res, genome)
                            if res.variant == nomination.variant:
                                res.variant = nomination.variant
                            for protein in res.sorted_protein_sequences:
                                protein.known_variants = known_variants
                            loader = getattr(res, "_predicted_effect_loader", None)
                            if loader is not None:
                                loader.variant = res.variant
                                loader.germline = germline_context
                                if loader.literal_fallback is not None:
                                    loader.literal_fallback = nomination.local_variant
                            results_by_idx[orig_idx] = res
                            locus_activities_by_idx[orig_idx] = activity

                        if defer_in_workers:
                            from .sv_integration import top_sv_effect

                            for orig_idx, res in list(results_by_idx.items()):
                                nomination = nominations[orig_idx]
                                retained = None
                                if worker_precomputed_dna_effects is not None:
                                    if nomination.from_literal:
                                        effect = top_varcode_effect(
                                            variant=res.variant,
                                            transcript_id_whitelist=transcript_id_whitelist,
                                            germline=germline_context,
                                            extra_orfs=dna_opts.extra_orfs,
                                            annotator=dna_opts.annotator,
                                            raise_on_error=dna_opts.raise_on_error,
                                            precomputed_effects=worker_precomputed_dna_effects,
                                        )
                                    else:
                                        effect = top_sv_effect(
                                            res.variant,
                                            transcript_id_whitelist=transcript_id_whitelist,
                                            literal_fallback=nomination.local_variant,
                                            germline=germline_context,
                                            precomputed_effects=worker_precomputed_dna_effects,
                                            dna_annotation_options=dna_opts,
                                        )
                                    loader = None
                                    if retain_varcode_effects and precomputed_dna_effects is not None:
                                        retained = precomputed_dna_effects.effects_for_variant(
                                            res.variant
                                        )
                                else:
                                    loader = LazyPredictedEffect(
                                        res.variant,
                                        transcript_id_whitelist,
                                        germline_context,
                                        literal_fallback=(
                                            None if nomination.from_literal else nomination.local_variant
                                        ),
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
                                results_by_idx[orig_idx] = apply_filters(
                                    updated,
                                    filter_thresholds=filter_thresholds,
                                    filter_flags=filter_flags,
                                )

                        # Stage B: Junction fallback reusing the exact same warm worker pool (#1069).
                        junction_entries = select_junction_nominations(
                            nominations, results_by_idx, locus_activities_by_idx
                        )
                        if junction_entries:
                            from .sv_integration import run_nomination_junctions

                            junction_noms = tuple(n for _, n in junction_entries)
                            local_ev_map = {
                                n.variant: results_by_idx[orig_idx].read_evidence
                                for orig_idx, n in junction_entries
                                if orig_idx in results_by_idx
                            }
                            sv_results = run_nomination_junctions(
                                junction_noms,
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
                                local_evidence=local_ev_map,
                                germline=germline_context,
                                precomputed_effects=precomputed_dna_effects,
                                dna_annotation_options=dna_opts,
                                retain_varcode_effects=retain_varcode_effects,
                                num_workers=pool_workers,
                                decompression_threads=decompression_threads,
                                alignment_spec=worker_alignment_spec,
                                reference_filename=effective_reference_filename,
                                executor=pool if sv_effective_genome == genome else None,
                                skip_local=True,
                            )
                            _merge_junction_results(junction_entries, sv_results)

                        ordered_indices = [
                            i for i, n in enumerate(nominations) if n.from_literal
                        ] + [
                            i for i, n in enumerate(nominations) if not n.from_literal
                        ]
                        results = [results_by_idx[i] for i in ordered_indices]
                        results = _run_post_reconstruction(
                            results,
                            pool=pool,
                            pool_workers=pool_workers,
                            contig_weights=contig_weights,
                        )
                        ran_in_pool = True

        if not ran_in_pool:
            if local_entries:
                if not nc_catalog_resolved:
                    resolved_nc_catalog, resolved_nc_index = resolve_nc_orf_catalog(
                        nc_orf_catalog, genome=genome
                    )
                    nc_catalog_resolved = True
                ordered_pairs = reconstruct_local_nominations(
                    local_entries,
                    alignment_file,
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
                    dna_annotation_options=dna_opts,
                    precomputed_effects=precomputed_dna_effects,
                    retain_varcode_effects=retain_varcode_effects,
                    sv_options=sv_opts_dict,
                    precomputed_literal_tails=precomputed_literal_tails,
                )
                for orig_idx, res, activity in ordered_pairs:
                    results_by_idx[orig_idx] = res
                    locus_activities_by_idx[orig_idx] = activity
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

            junction_entries = select_junction_nominations(
                nominations, results_by_idx, locus_activities_by_idx
            )
            if junction_entries:
                from .sv_integration import run_nomination_junctions

                junction_noms = tuple(n for _, n in junction_entries)
                local_ev_map = {
                    n.variant: results_by_idx[orig_idx].read_evidence
                    for orig_idx, n in junction_entries
                    if orig_idx in results_by_idx
                }
                sv_results = run_nomination_junctions(
                    junction_noms,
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
                    local_evidence=local_ev_map,
                    germline=germline_context,
                    precomputed_effects=precomputed_dna_effects,
                    dna_annotation_options=dna_opts,
                    retain_varcode_effects=retain_varcode_effects,
                    num_workers=num_workers,
                    decompression_threads=decompression_threads,
                    alignment_spec=worker_alignment_spec,
                    reference_filename=effective_reference_filename,
                    skip_local=True,
                )
                _merge_junction_results(junction_entries, sv_results)

            ordered_indices = [
                i for i, n in enumerate(nominations) if n.from_literal
            ] + [
                i for i, n in enumerate(nominations) if not n.from_literal
            ]
            results = [results_by_idx[i] for i in ordered_indices]
            results = _run_post_reconstruction(results)

        nomination_info = {n.variant: n.vcf_info for n in nominations if n.vcf_info}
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
        if normal_alignment is not None and results:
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
        if skipped:
            if normal_alignment is not None:
                from .normal_rna import NormalRNAEvidence

                normal_source = os.path.basename(os.fsdecode(normal_alignment.filename))
                for row in skipped.values():
                    row.normal_rna = NormalRNAEvidence(normal_source, "unassessed")
            assessed = iter(results)
            results = [skipped[v] if v in skipped else next(assessed) for v in original_literals]
            results.extend(assessed)
        return results, resolved_dna_annotation, phase_refined_annotation
