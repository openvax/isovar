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
from pathlib import Path
import pickle
import sys

from pysam import AlignmentFile
from varcode import DNAAnnotation, GermlineContext, VariantCollection, load_vcf
from varcode import DEFAULT_GERMLINE_OVERLAP, DEFAULT_GERMLINE_WINDOW_BP, DEFAULT_ONLY_PASSING, DEFAULT_RAISE_ON_ERROR
from varcode.germline import detect_germline_overlap

from .alignment_open import open_alignment_file, resolve_cram_reference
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
)
from .effect_prediction import (
    refine_predicted_effects_with_phasing,
    top_varcode_effect,
)
from .filtering import apply_filters
from .germline_evidence import germline_read_evidence
from .isovar_result import IsovarResult
from .known_variants import KnownVariants
from .logging import get_logger
from .ncorf_catalog import assess_variant_nc_orfs, resolve_nc_orf_catalog
from .phasing import (
    annotate_phased_variants,
    validate_locus_error_rates,
    validate_phasing_rates,
)
from .protein_sequence_creator import ProteinSequenceCreator
from .read_collector import ReadCollector
from .variant_helpers import require_literal_variant
from .variant_nomination import nominate_sv_inputs, nominate_variants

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
    raise_on_error=DEFAULT_RAISE_ON_ERROR,
    precomputed_effects=None,
):
    """Keep legacy injected list-only creators authoritative about their output.

    Standard creators assemble once. A caller that replaces either old list
    hook still controls protein creation; no RNA assessment is invented for it.
    New subclasses customize ``assess_variant_reads`` and
    ``protein_sequences_from_assessment`` to retain the complete result.
    """
    standard_hooks = all(
        getattr(getattr(creator, name, None), "__func__", None) is getattr(ProteinSequenceCreator, name)
        for name in ("translate_variant_reads", "sorted_protein_sequences_for_variant"))
    if not standard_hooks:
        return None, creator.sorted_protein_sequences_for_variant(
            variant=variant, read_evidence=read_evidence,
            transcript_id_whitelist=transcript_id_whitelist)
    assess_fn = getattr(creator.assess_variant_reads, "__func__", None)
    if assess_fn is ProteinSequenceCreator.assess_variant_reads:
        assessment = creator.assess_variant_reads(
            variant,
            read_evidence.alt_reads,
            transcript_id_whitelist,
            raise_on_error=raise_on_error,
            precomputed_effects=precomputed_effects,
        )
    else:
        assessment = creator.assess_variant_reads(
            variant, read_evidence.alt_reads, transcript_id_whitelist
        )
    return assessment, creator.protein_sequences_from_assessment(assessment)


def linux_worker_budget(requested, *, proc=Path("/proc"), cgroup=Path("/sys/fs/cgroup")):
    """Bound spawned workers by available RAM and visible Linux memory limits.

    Each spawned interpreter can independently load the sequence dictionaries
    and ORF index. On GRCh38 the COLO829 serial run alone used over 4 GiB.
    Estimate 4 GiB per worker and reserve 1 GiB for the parent and results.
    This is a concurrency estimate, not an allocation limit.
    """
    available = []
    gib = 1024 ** 3
    try:
        for line in (proc / "meminfo").read_text().splitlines():
            if line.startswith("MemAvailable:"):
                available.append(int(line.split()[1]) * 1024)
                break
    except (OSError, ValueError, IndexError):
        pass

    # A container may see host-wide MemAvailable. Inspect both its own
    # cgroup and enclosing limits, including cgroup namespaces rooted at /.
    groups = [cgroup]
    try:
        for line in (proc / "self/cgroup").read_text().splitlines():
            if line.startswith("0::/") and ".." not in Path(line[3:]).parts:
                for part in Path(line[4:]).parts:
                    groups.append(groups[-1] / part)
    except OSError:
        pass
    for group in groups:
        try:
            limit = int((group / "memory.max").read_text())
        except (OSError, ValueError):  # "max" means no limit at this level.
            continue
        # Account for resident anonymous memory, without counting potentially
        # reclaimable file cache from earlier BAM reads against the pool.
        try:
            for line in (group / "memory.stat").read_text().splitlines():
                if line.startswith("anon "):
                    limit -= int(line.split()[1])
                    break
        except (OSError, ValueError, IndexError):
            pass
        available.append(limit)
    if not available:
        return requested
    return min(requested, max(1, (min(available) - gib) // (4 * gib)))


def _partition_indexed_variants(variants, num_workers):
    """Partition ``(index, variant)`` pairs into up to ``num_workers`` chunks.

    Keeps nearby same-contig variants together so windowed BAM fetches remain
    local while preserving original indices for exact order restoration (#89).
    """
    n = len(variants)
    k = min(num_workers, n)
    if k <= 1:
        return [list(enumerate(variants))]

    by_contig = OrderedDict()
    for idx, variant in enumerate(variants):
        by_contig.setdefault(getattr(variant, "contig", None), []).append((idx, variant))

    contig_groups = list(by_contig.values())
    if len(contig_groups) >= k:
        # Longest-processing-time greedy bin packing across contigs.
        contig_groups.sort(key=len, reverse=True)
        buckets = [[] for _ in range(k)]
        sizes = [0] * k
        for group in contig_groups:
            target = min(range(k), key=sizes.__getitem__)
            buckets[target].extend(group)
            sizes[target] += len(group)
        return [b for b in buckets if b]

    # Fewer contigs than workers: preserve contiguous runs within each contig.
    ordered_pairs = [pair for group in contig_groups for pair in group]
    chunk_size = (n + k - 1) // k
    return [
        ordered_pairs[start : start + chunk_size]
        for start in range(0, n, chunk_size)
        if ordered_pairs[start : start + chunk_size]
    ]


def _resolve_worker_alignment_spec(alignment_file):
    """Return a picklable path or SampleGroup for worker processes, or None."""
    from .sample_manifest import SampleGroup

    if isinstance(alignment_file, (str, os.PathLike)):
        return os.fspath(alignment_file)
    if isinstance(alignment_file, SampleGroup):
        if all(lib.path is not None for lib in alignment_file.libraries):
            return alignment_file
        return None
    raw_name = getattr(alignment_file, "filename", None)
    if isinstance(raw_name, bytes):
        raw_name = raw_name.decode("utf-8", errors="replace")
    if isinstance(raw_name, str) and raw_name and os.path.isfile(raw_name):
        return raw_name
    return None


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
        assessment, protein_sequences = _assess_and_select(
            protein_sequence_creator,
            variant,
            read_evidence,
            transcript_id_whitelist,
            raise_on_error=dna_opts.raise_on_error,
            precomputed_effects=precomputed_effects,
        )
        # Table consumers never use the full assembly, including unselected
        # translations and unmatched RNA. Release it before the next locus
        # and before returning results across worker process boundaries.
        if not retain_rna_assessment:
            assessment = None
        protein_sequences = [p.with_known_variants(known_variants) for p in protein_sequences]
        nc_orf_result = assess_variant_nc_orfs(
            variant,
            read_evidence,
            resolved_nc_catalog,
            resolved_nc_index,
            protein_sequence_creator,
            sample_id=effective_sample_id,
            source=rna_source_name,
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


def _phase1_worker_entrypoint(payload):
    """Top-level picklable worker for bounded parallel Phase-1 reconstruction (#89)."""
    from .sample_manifest import SampleGroup

    (
        indexed_variants,
        alignment_spec,
        reference_filename,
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
    ) = payload

    genome = indexed_variants[0][1].genome if indexed_variants else None
    resolved_nc_catalog, resolved_nc_index = resolve_nc_orf_catalog(
        nc_orf_catalog, genome=genome
    )
    with ExitStack() as stack:
        if isinstance(alignment_spec, SampleGroup):
            # Each worker uses 1 htslib decompression thread to avoid N*M oversubscription.
            open_kwargs = {"decompression_threads": 1}
            if reference_filename is not None:
                open_kwargs["reference_filename"] = reference_filename
            aln = stack.enter_context(alignment_spec.open_alignments(**open_kwargs))
        else:
            aln = stack.enter_context(
                open_alignment_file(
                    alignment_spec,
                    threads=1,
                    reference_filename=reference_filename,
                    alignment_file_cls=AlignmentFile,
                )
            )
        return _run_phase1_for_variants(
            indexed_variants,
            aln,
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
            dna_annotation_options=DNAAnnotationOptions(raise_on_error=raise_on_error),
            defer_dna_effects=defer_dna_effects,
        )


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
        :func:`isovar.sv_integration.reconstruct_sv_protein_sequences`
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
    # origin per allele, and a variant cannot be phased against itself.
    shared = set()
    if germline_context:
        for v in small_variants:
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
            Path(output_varcode_effects).write_text(resolved_dna_annotation.to_json())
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

    from .sample_manifest import PooledAlignmentFiles, SampleGroup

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
        _resolve_worker_alignment_spec(alignment_file) if num_workers > 1 else None
    )

    with ExitStack() as stack:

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
            open_kwargs = {"decompression_threads": decompression_threads}
            if effective_reference_filename is not None:
                open_kwargs["reference_filename"] = effective_reference_filename
            alignment_file = stack.enter_context(
                alignment_file.open_alignments(**open_kwargs)
            )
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

        if (
            library_counts is not None
            and resolved_sample_id is not None
            and library_counts.sample_id != resolved_sample_id
        ):
            raise ValueError(
                f"library_counts sample_id {library_counts.sample_id!r} disagrees with "
                f"sample_id {resolved_sample_id!r}"
            )

        normal_alignment = None
        if normal_bam is not None or normal_cram_reference is not None:
            from .normal_rna import normal_rna_paths
            from .sample_manifest import validate_compatible_references

            tumors = (alignment_file.libraries if isinstance(alignment_file, PooledAlignmentFiles)
                      else (("tumor", alignment_file),))
            sid = resolved_sample_id or "sample"
            paths = normal_rna_paths(
                normal_bam, normal_cram_reference, sample_ids=[sid],
                tumor_paths=[getattr(bam, "filename", None) for _, bam in tumors],
            )[sid]
            reference = resolve_cram_reference(
                paths["normal_bam"], reference_filename=paths.get("normal_cram_reference"), genome=genome,
            )
            normal_alignment = stack.enter_context(open_alignment_file(
                paths["normal_bam"], threads=decompression_threads, reference_filename=reference,
            ))
            if not (normal_alignment.is_bam or normal_alignment.is_cram) or not normal_alignment.has_index():
                raise ValueError(f"--normal-bam requires an indexed BAM or CRAM: {paths['normal_bam']}")
            validate_compatible_references([*tumors, ("matched normal", normal_alignment)])

        if read_collector is None:
            read_collector = ReadCollector()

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
        effective_sample_id = resolved_sample_id or "sample"

        results = None
        if (
            num_workers > 1
            and len(small_variants) > 1
            and worker_alignment_spec is not None
        ):
            requested = min(num_workers, len(small_variants))
            workers = linux_worker_budget(requested) if sys.platform == "linux" else requested
            if workers < requested:
                logger.warning(
                    "Reducing RNA workers from %d to %d for available Linux memory "
                    "(estimated 4 GiB per worker plus 1 GiB for the parent).", requested, workers)
            chunks = _partition_indexed_variants(small_variants, workers)
            if len(chunks) > 1:
                defer_in_workers = (
                    precomputed_dna_effects is not None
                    or dna_opts.extra_orfs is not None
                    or dna_opts.annotator is not None
                )
                payloads = [
                    (
                        chunk,
                        worker_alignment_spec,
                        effective_reference_filename,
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
                        dna_opts.raise_on_error,
                        defer_in_workers,
                    )
                    for chunk in chunks
                ]
                try:
                    # Verify picklability upfront before spawning worker processes.
                    pickle.dumps(payloads[0])
                except (pickle.PicklingError, TypeError, AttributeError) as error:
                    logger.warning(
                        "Falling back to num_workers=1 because inputs are not picklable: %s",
                        error,
                    )
                else:
                    ordered_pairs = []
                    mp_context = multiprocessing.get_context("spawn")
                    with ProcessPoolExecutor(
                        max_workers=len(chunks), mp_context=mp_context
                    ) as pool:
                        for chunk_pairs in pool.map(_phase1_worker_entrypoint, payloads):
                            ordered_pairs.extend(chunk_pairs)
                    ordered_pairs.sort(key=lambda item: item[0])
                    results = [res for _, res in ordered_pairs]
                    if defer_in_workers:
                        completed_results = []
                        for res in results:
                            retained = None
                            if precomputed_dna_effects is not None:
                                effect = top_varcode_effect(
                                    variant=res.variant,
                                    transcript_id_whitelist=transcript_id_whitelist,
                                    germline=germline_context,
                                    extra_orfs=dna_opts.extra_orfs,
                                    annotator=dna_opts.annotator,
                                    raise_on_error=dna_opts.raise_on_error,
                                    precomputed_effects=precomputed_dna_effects,
                                )
                                loader = None
                                if retain_varcode_effects:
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

        if results is None:
            resolved_nc_catalog, resolved_nc_index = resolve_nc_orf_catalog(
                nc_orf_catalog, genome=genome)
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
        refined_effects = {}
        if results:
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
        nomination_info = {n.variant: n.vcf_info for n in nominations if n.vcf_info}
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
                precomputed_effects=precomputed_dna_effects,
                dna_annotation_options=dna_opts,
                retain_varcode_effects=retain_varcode_effects,
            )
            if (
                resolved_sample_id is not None
                or resolved_library_ids is not None
                or library_counts is not None
            ):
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
                        )
                    )
                sv_results = updated_sv_results
            # Each nomination contributes one result. A successful junction
            # replaces its local attempt in place, never summing evidence.
            positions = {r.variant: i for i, r in enumerate(results) if r.variant in local_for_junctions}
            for result in sv_results:
                previous = local_for_junctions.get(result.variant)
                if previous is None:
                    results.append(result)
                    continue
                if result.read_evidence is previous.read_evidence and not result.sorted_protein_sequences:
                    # No new evidence. Preserve the phased local assessment,
                    # including any noncanonical ORFs, and the junction audit.
                    result = previous.clone_with_updates(sv_rna_result=result.sv_rna_result)
                elif not (result.sv_rna_result or {}).get("budget_exceeded"):
                    result = result.clone_with_updates(
                        nc_orf_result=previous.nc_orf_result,
                        germline_read_evidence=previous.germline_read_evidence,
                    )
                results[positions[result.variant]] = result
        if normal_alignment is not None:
            from .normal_rna import NormalRNAEvidence

            results = [
                result.clone_with_updates(
                    normal_rna=NormalRNAEvidence.collect(
                        result,
                        normal_alignment,
                        read_collector,
                        sv_options=sv_options,
                        vcf_info=nomination_info.get(result.variant),
                    )
                )
                for result in results
            ]
        return results, resolved_dna_annotation, phase_refined_annotation
