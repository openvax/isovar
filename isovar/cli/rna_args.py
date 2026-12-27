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

"""
Common command-line arguments for all Isovar commands which use RNA
"""

from argparse import Action, ArgumentTypeError
from contextlib import ExitStack, contextmanager

from ..default_parameters import (
    MIN_READ_MAPPING_QUALITY,
    USE_DUPLICATE_READS,
    USE_SECONDARY_ALIGNMENTS,
    USE_SOFT_CLIPPED_BASES,
    SOFT_CLIP_POLICIES,
    SOFT_CLIP_POLICY,
    USE_READS_WITHOUT_BASE_QUALITIES,
    MERGE_OVERLAPPING_FRAGMENTS,
    NUM_RNA_DECOMPRESSION_THREADS,
    INFER_READ_ENDS, TRIM_ADAPTERS, TRIM_POLY_A, READ_END_PROFILE, MATCH_MITOCHONDRION_BY_LENGTH,
    RNA_PATH_READ_COLLECTOR_DEFAULTS,
)

from .help import HelpArgumentParser
from .input_args import add_library_cache_arg
from .validation import CommandInputError, non_negative_int, positive_int, variant_collection_from_args


def read_end_profile_argument(filename):
    """Report explicit profile errors as argument errors, not tracebacks."""
    from ..read_end_inference import read_end_profiles_from_json

    try:
        return read_end_profiles_from_json(filename)
    except (OSError, ValueError, TypeError, AttributeError) as error:
        raise ArgumentTypeError(str(error)) from error


class BamPathAction(Action):
    """Record ``--bam`` once on single-library parsers, or repeatedly when enabled."""

    def __init__(self, option_strings, dest, allow_multiple=False, **kwargs):
        self.allow_multiple = bool(allow_multiple)
        super().__init__(option_strings, dest, **kwargs)

    def __call__(self, parser, namespace, values, option_string=None):
        if not self.allow_multiple:
            if getattr(namespace, self.dest, None) is not None:
                parser.error(f"Specify {option_string} once.")
            setattr(namespace, self.dest, values)
            return
        bams = list(getattr(namespace, "bams", None) or [])
        bams.append(values)
        setattr(namespace, "bams", bams)
        if getattr(namespace, self.dest, None) is None:
            setattr(namespace, self.dest, values)


class SingleNormalPath(Action):
    """Prevent argparse from silently keeping only the last control."""

    def __call__(self, parser, namespace, values, option_string=None):
        if getattr(namespace, self.dest, None) is not None:
            parser.error(f"Specify {option_string} once. Use {{sample_id}} for separate samples.")
        setattr(namespace, self.dest, values)


def add_normal_rna_args(parser):
    """Add the optional control arguments to workflows using run_isovar."""
    group = parser.add_argument_group("Matched-normal RNA")
    group.add_argument(
        "--normal-bam", action=SingleNormalPath, metavar="PATH",
        help="Indexed matched-normal RNA BAM/CRAM. Report separate small-variant "
             "counts without filtering tumor results. For separate samples use "
             "a path containing {sample_id}.",
    )
    group.add_argument(
        "--normal-cram-reference", action=SingleNormalPath, metavar="FASTA",
        help="Reference FASTA for --normal-bam only. May contain {sample_id}.",
    )


def normal_rna_kwargs_from_args(args):
    """Forward only explicitly supplied normal inputs."""
    if getattr(args, "normal_bam", None) is None:
        if getattr(args, "normal_cram_reference", None) is not None:
            raise CommandInputError("--normal-cram-reference requires --normal-bam")
        return {}
    inputs = {"normal_bam": args.normal_bam}
    if getattr(args, "normal_cram_reference", None) is not None:
        inputs["normal_cram_reference"] = args.normal_cram_reference
    return inputs


def enable_multi_bam_args(parser):
    """Allow repeatable ``--bam`` and ``--sample-manifest`` on a parser with ``add_rna_args``.

    Keeps single ``--bam`` invocations 100% compatible (``args.bam`` remains a
    ``str``) while requiring an explicit grouping policy whenever more than one
    alignment file is supplied.
    """
    for action in parser._actions:
        if "--bam" in action.option_strings:
            if not isinstance(action, BamPathAction):
                raise TypeError(
                    "enable_multi_bam_args expects '--bam' to use BamPathAction, "
                    f"got {type(action).__name__}"
                )
            action.allow_multiple = True
            action.required = False
            action.default = None
            break
    parser.set_defaults(bams=[])

    group = parser.add_argument_group("Multiple BAM/CRAM inputs")
    group.add_argument(
        "--sample-manifest",
        metavar="FILE",
        default=None,
        help="JSON, TSV, or CSV manifest declaring sample_id, library_id, path/bam, "
             "and optional reference. Separate samples are never pooled; libraries "
             "sharing a sample_id are pooled as technical libraries.",
    )
    group.add_argument(
        "--rna-multiple-samples",
        action="store_true",
        default=False,
        help="Treat repeated --bam inputs as separate biological samples or timepoints "
             "(never pooled).",
    )
    group.add_argument(
        "--rna-combine-alignment-files",
        action="store_true",
        default=False,
        help="Pool repeated --bam inputs as technical libraries belonging to one sample "
             "(validates reference compatibility and scopes read/fragment provenance).",
    )
    group.add_argument(
        "--pooled-sample-id",
        metavar="SAMPLE_ID",
        default=None,
        help="Sample identifier when using --rna-combine-alignment-files (default: 'sample').",
    )
    return group


def sample_manifest_from_args(args):
    """Build a :class:`SampleManifest` when multi-BAM or manifest options are used.

    Returns ``None`` for an ordinary single ``--bam`` invocation without
    manifest or multi-input flags so single-file callers keep identical output.
    """
    from ..sample_manifest import SampleManifest

    manifest_path = getattr(args, "sample_manifest", None)
    bams = list(getattr(args, "bams", None) or [])
    if not bams and getattr(args, "bam", None):
        bams = [args.bam]
    multiple_samples = bool(getattr(args, "rna_multiple_samples", False))
    combine_files = bool(getattr(args, "rna_combine_alignment_files", False))
    pooled_sample_id = getattr(args, "pooled_sample_id", None)

    if multiple_samples and combine_files:
        raise CommandInputError(
            "Cannot combine --rna-multiple-samples and --rna-combine-alignment-files"
        )
    if pooled_sample_id is not None and not combine_files:
        raise CommandInputError(
            "--pooled-sample-id requires --rna-combine-alignment-files"
        )
    if manifest_path is not None:
        if bams:
            raise CommandInputError("Provide either --bam or --sample-manifest, not both")
        if multiple_samples or combine_files:
            raise CommandInputError(
                "--sample-manifest already declares sample/library grouping; "
                "do not combine with --rna-multiple-samples or --rna-combine-alignment-files"
            )
        try:
            return SampleManifest.load(manifest_path)
        except (OSError, ValueError, TypeError) as error:
            raise CommandInputError(f"Invalid --sample-manifest {manifest_path}: {error}") from error

    if not bams:
        raise CommandInputError("Provide --bam or --sample-manifest")

    if len(bams) == 1 and not multiple_samples and not combine_files:
        return None

    if len(bams) > 1 and not multiple_samples and not combine_files:
        raise CommandInputError(
            "Multiple --bam files require an explicit grouping policy: pass "
            "--rna-multiple-samples (separate biological samples, never pooled), "
            "--rna-combine-alignment-files (technical libraries from one sample), "
            "or --sample-manifest."
        )

    try:
        if multiple_samples:
            return SampleManifest.from_separate_samples(bams)
        return SampleManifest.from_pooled_libraries(pooled_sample_id or "sample", bams)
    except (OSError, ValueError, TypeError) as error:
        raise CommandInputError(str(error)) from error


def add_rna_args(parser, *, include_fragment_merging=True, allow_multiple_bams=False):
    """
    Extends an ArgumentParser instance with the following commandline arguments:
        --bam
        --min-mapping-quality
        --use-duplicate-reads
        --drop-secondary-alignments
        --use-soft-clipped-bases
        --require-base-qualities
        --infer-read-ends
        --read-end-profile
        --trim-adapters
        --trim-poly-a
        --no-merge-overlapping-fragments
        --num-rna-decompression-threads
    """
    rna_group = parser.add_argument_group("RNA")
    rna_group.add_argument(
        "--bam",
        action=BamPathAction,
        allow_multiple=allow_multiple_bams,
        required=not allow_multiple_bams,
        default=None,
        help="BAM/CRAM file containing RNAseq reads")
    if allow_multiple_bams:
        parser.set_defaults(bams=[])

    rna_group.add_argument(
        "--cram-reference",
        default=None,
        metavar="FILE",
        help=(
            "Reference FASTA for decoding CRAM inputs when the CRAM header UR: "
            "or REF_PATH/REF_CACHE cannot be used (falls back to --genome-fasta "
            "or an installed genome FASTA when omitted)."))

    rna_group.add_argument(
        "--min-mapping-quality",
        type=non_negative_int,
        default=MIN_READ_MAPPING_QUALITY,
        help="Minimum MAPQ value to allow for a read (default %(default)s)")

    rna_group.add_argument(
        "--use-duplicate-reads",
        default=USE_DUPLICATE_READS,
        action="store_true",
        help=(
            "Include reads marked as duplicates (default %(default)s)."))

    rna_group.add_argument(
        "--drop-secondary-alignments",
        default=not USE_SECONDARY_ALIGNMENTS,
        action="store_true",
        help=(
            "Drop secondary alignments (default %(default)s)."))

    rna_group.add_argument(
        "--soft-clip-policy",
        choices=SOFT_CLIP_POLICIES,
        default=None,
        help=(
            "How to handle terminal soft-clipped bases: 'screened' strips adapters, poly-A/T, "
            "low-Q decay and singletons while rescuing complex variants, annotated splices, "
            "SA split reads and anchor-locked multi-fragment consensus; 'drop' discards all "
            "unscreened soft clips; 'keep' retains all terminal soft clips "
            "(default: %s)." % SOFT_CLIP_POLICY
        ),
    )

    rna_group.add_argument(
        "--use-soft-clipped-bases",
        default=USE_SOFT_CLIPPED_BASES,
        action="store_true",
        help=(
            "Include all raw soft-clipped bases at the ends of reads, shorthand for "
            "--soft-clip-policy keep (default %(default)s)."))

    rna_group.add_argument(
        "--require-base-qualities",
        dest="use_reads_without_base_qualities",
        default=USE_READS_WITHOUT_BASE_QUALITIES,
        action="store_false",
        help="Discard reads with missing QUAL instead of retaining sequence/alignment evidence with unknown base quality.")

    rna_group.add_argument(
        "--infer-read-ends", action="store_true", default=INFER_READ_ENDS,
        help="Annotate candidate adapter/poly-A/T ends without changing read sequence.")
    rna_group.add_argument(
        "--read-end-profile", type=read_end_profile_argument, default=READ_END_PROFILE,
        help="JSON adapter/kit profile, optionally keyed by read_groups; also enables end annotation.")
    rna_group.add_argument(
        "--infer-adapter-profile", action="store_true", default=False,
        help="Opt-in bounded adapter-profile inference from sampled reads when --read-end-profile "
             "is not supplied (validates on held-out reads; never auto-trims novel unvalidated motifs).")
    rna_group.add_argument(
        "--trim-adapters", action="store_true", default=TRIM_ADAPTERS,
        help="Trim eligible terminal adapters and withhold spanning inference across configured internal motifs (requires --read-end-profile or --infer-adapter-profile; raw BAM unchanged).")
    rna_group.add_argument(
        "--trim-poly-a", action="store_true", default=TRIM_POLY_A,
        help="Trim candidate poly-A/T tails from terminal soft clips; enables inference, preserves aligned bases.")
    rna_group.add_argument(
        "--match-mitochondrion-by-length", action="store_true", default=MATCH_MITOCHONDRION_BY_LENGTH,
        help="Under GRCh37, treat a BAM chrM/M of 16,569 bp as the rCRS (matching MT), as in GENCODE's GRCh37; "
             "by default mitochondrial contigs match by name alone.")

    if include_fragment_merging:
        rna_group.add_argument(
            "--no-merge-overlapping-fragments",
            dest="merge_overlapping_fragments",
            action="store_false",
            default=MERGE_OVERLAPPING_FRAGMENTS,
            help="Keep overlapping mates as separate reads (merge by default: %(default)s).")

    rna_group.add_argument(
        "--num-rna-decompression-threads",
        type=positive_int,
        help=(
            "Number of threads to use for decompression of BAM/CRAM files "
            "(default %(default)s)."),
        default=NUM_RNA_DECOMPRESSION_THREADS)

    return rna_group


def add_rna_path_args(parser):
    """Common antigen/viral path controls, preserving original mate identities."""
    group = add_rna_args(parser, include_fragment_merging=False)
    defaults = RNA_PATH_READ_COLLECTOR_DEFAULTS
    parser.set_defaults(min_mapping_quality=defaults["min_mapping_quality"],
                        drop_secondary_alignments=not defaults["use_secondary_alignments"],
                        use_soft_clipped_bases=defaults["use_soft_clipped_bases"],
                        use_reads_without_base_qualities=defaults["use_reads_without_base_qualities"],
                        _default_soft_clip_policy="drop")
    add_library_cache_arg(parser, group=group)
    return group


@contextmanager
def rna_path_context(args, *, reference_name=None):
    """Open one CLI input and optional reusable index under its effective policy."""
    from pysam import AlignmentFile

    from ..alignment_open import open_alignment_file

    collector = read_collector_from_args(args)
    ref_fasta = cram_reference_from_args(args)
    with ExitStack() as contexts:
        bam = contexts.enter_context(open_alignment_file(
            args.bam,
            reference_filename=ref_fasta,
            threads=args.num_rna_decompression_threads,
            alignment_file_cls=AlignmentFile))
        library = None
        if args.library_cache:
            from ..rna_library import prepare_rna_library

            prepare_kwargs = dict(
                read_collector=collector,
                reference_name=reference_name,
            )
            if ref_fasta is not None:
                prepare_kwargs["reference_filename"] = ref_fasta
            prepared = prepare_rna_library(args.bam, args.library_cache, **prepare_kwargs)
            library = contexts.enter_context(prepared.open(
                mitochondrion_by_length=collector.match_mitochondrion_by_length))
        yield bam, collector, library


def make_rna_reads_arg_parser(*, allow_multiple_bams=False, **kwargs):
    """
    Parameters
    ----------
    allow_multiple_bams : bool
        When True, register ``--bam`` as repeatable for multi-BAM workflows.
    **kwargs : dict
        Passed directly to HelpArgumentParser

    Creates HelpArgumentParser instance with all of the options
    needed to load a set of variants and their supporting RNA reads.
    """
    from varcode.cli.variant_args import add_variant_args

    parser = HelpArgumentParser(**kwargs)
    add_variant_args(parser)
    add_rna_args(parser, allow_multiple_bams=allow_multiple_bams)
    return parser


def cram_reference_from_args(args, *, genome=None, manifest=None):
    """Resolve an optional CRAM reference FASTA path from parsed CLI args."""
    from ..alignment_open import is_cram_path, resolve_cram_reference

    explicit = getattr(args, "cram_reference", None)
    genome_fasta = getattr(args, "genome_fasta", None) or getattr(args, "reference_fasta", None)
    candidates = []
    bams = getattr(args, "bams", None)
    if bams:
        candidates.extend(bams)
    bam_path = getattr(args, "bam", None)
    if isinstance(bam_path, (list, tuple)):
        candidates.extend(bam_path)
    elif bam_path:
        candidates.append(bam_path)
    if manifest is not None:
        for sample in manifest.samples:
            for lib in sample.libraries:
                if lib.path is not None:
                    candidates.append(lib.path)
    cram_path = next((p for p in candidates if is_cram_path(p)), None)
    effective_path = cram_path if cram_path is not None else (candidates[0] if candidates else None)
    return resolve_cram_reference(
        effective_path,
        reference_filename=explicit,
        genome_fasta=genome_fasta,
        genome=genome,
    )


def alignment_file_from_args(args, *, genome=None):
    """
    Use parsed arguments to open an indexed BAM/CRAM file of aligned RNA reads.

    Raises CommandInputError if it is missing, unreadable, SAM or unindexed.
    """
    from pysam import AlignmentFile

    from ..alignment_open import open_alignment_file

    ref_fasta = cram_reference_from_args(args, genome=genome)
    try:
        alignment_file = open_alignment_file(
            args.bam,
            threads=args.num_rna_decompression_threads,
            reference_filename=ref_fasta,
            alignment_file_cls=AlignmentFile)
    except (OSError, ValueError) as error:
        raise CommandInputError("Cannot open alignment file %s: %s" % (args.bam, error)) from error
    if not (alignment_file.is_bam or alignment_file.is_cram):
        alignment_file.close()
        raise CommandInputError(
            "%s is not BAM or CRAM; region queries need an indexed BAM/CRAM file" % args.bam)
    if not alignment_file.has_index():
        alignment_file.close()
        raise CommandInputError("%s has no index; create one with 'samtools index'" % args.bam)
    return alignment_file


def read_collector_from_args(args):
    """
    Use parsed arguments to create a ReadCollector object
    """
    try:
        return _read_collector_from_args(args)
    except (TypeError, ValueError) as error:
        raise CommandInputError(str(error)) from error


def _read_collector_from_args(args):
    from ..read_collector import ReadCollector

    read_end_profile = getattr(args, "read_end_profile", READ_END_PROFILE)
    infer_profile = bool(getattr(args, "infer_adapter_profile", False))
    if infer_profile:
        if read_end_profile is not None:
            raise ValueError("Cannot combine --infer-adapter-profile with explicit --read-end-profile")
        bam_path = getattr(args, "bam", None)
        if not bam_path:
            raise ValueError("--infer-adapter-profile requires a --bam input")
        from ..adapter_profile_inference import infer_adapter_profiles_from_alignment

        report = infer_adapter_profiles_from_alignment(bam_path)
        read_end_profile = report.read_end_profile

    soft_clip_policy = getattr(args, "soft_clip_policy", None)
    use_soft_clipped_bases = getattr(args, "use_soft_clipped_bases", None)
    if soft_clip_policy is None and use_soft_clipped_bases is False:
        # Unspecified CLI flags use the parser's default policy (screened for
        # general variant commands, drop for original-RNA path commands) unless
        # the user explicitly passed --use-soft-clipped-bases or --soft-clip-policy.
        default_policy = getattr(args, "_default_soft_clip_policy", None)
        if default_policy is not None:
            soft_clip_policy = default_policy
        else:
            use_soft_clipped_bases = None
    return ReadCollector(
        min_mapping_quality=args.min_mapping_quality,
        use_duplicate_reads=args.use_duplicate_reads,
        use_secondary_alignments=not args.drop_secondary_alignments,
        use_soft_clipped_bases=use_soft_clipped_bases,
        soft_clip_policy=soft_clip_policy,
        infer_read_ends=getattr(args, "infer_read_ends", INFER_READ_ENDS) or infer_profile,
        read_end_profile=read_end_profile,
        trim_adapters=getattr(args, "trim_adapters", TRIM_ADAPTERS),
        trim_poly_a=getattr(args, "trim_poly_a", TRIM_POLY_A),
        match_mitochondrion_by_length=getattr(
            args, "match_mitochondrion_by_length", MATCH_MITOCHONDRION_BY_LENGTH),
        use_reads_without_base_qualities=getattr(
            args, "use_reads_without_base_qualities", USE_READS_WITHOUT_BASE_QUALITIES),
        merge_overlapping_fragments=getattr(
            args, "merge_overlapping_fragments", MERGE_OVERLAPPING_FRAGMENTS))


def read_evidence_generator_from_args(args):
    """
    Creates a generator of (Variant, ReadEvidence) pairs from parsed
    arguments, closing the opened alignment file when iteration ends.
    """
    read_creator = read_collector_from_args(args)
    variants = variant_collection_from_args(args)
    samfile = alignment_file_from_args(args)
    try:
        generator = read_creator.read_evidence_generator(
            variants=variants,
            alignment_file=samfile)
    except Exception:
        if hasattr(samfile, "close"):
            samfile.close()
        raise

    def _stream():
        try:
            yield from generator
        finally:
            if hasattr(samfile, "close"):
                samfile.close()

    return _stream()


def allele_counts_dataframe_from_args(args):
    """
    Collect read and fragment counts for each variant and turn them into a
    DataFrame, with cell/UMI label counts when ``--cell-umi-labels`` is given.
    """
    from ..cell_evidence import ALLELES, CellUmiAlleles, warn_if_unlabelled
    from ..dataframe_helpers import attach_allele_base_quality_columns
    from ..rna_evidence import EvidenceSets
    from .base_quality_args import base_quality_policy_from_args

    policy = base_quality_policy_from_args(args)
    cell_labels = getattr(args, "cell_umi_labels", False)
    evidence = []
    with ExitStack() as stack:
        labels = None
        if cell_labels:
            alignment_file = stack.enter_context(alignment_file_from_args(args))
            labels = CellUmiAlleles(alignment_file, sample_id=args.sample_id, source=args.source or args.bam,
                                    read_collector=read_collector_from_args(args))
        quality = EvidenceSets([], policy)

        def pairs():
            # Keep only summaries as each variant streams past.
            for variant, read_evidence in read_evidence_generator_from_args(args):
                if labels is not None:
                    evidence.append(labels.evidence(variant, read_evidence, base_quality_policy=policy))
                elif policy is not None:
                    evidence.append(dict(alleles={allele: dict(base_quality=quality.quality_support(
                        getattr(read_evidence, allele + "_reads"), store_sets=False)) for allele in ALLELES}))
                yield variant, read_evidence
        from ..dataframe_helpers import allele_counts_dataframe

        df = allele_counts_dataframe(pairs())
    if cell_labels:
        warn_if_unlabelled(support for e in evidence for support in e["alleles"].values())
        for allele in ALLELES:
            for field in ("umis", "cells", "umis_complete", "cells_complete", "unlabeled_reads",
                          "unknown_library_reads"):
                column = ("%s_%s" if field.endswith("_complete") else "num_%s_%s") % (allele, field)
                df[column] = [e["alleles"][allele][field] for e in evidence]
        df["num_cells_with_ref_and_alt"] = [e["cells_with_ref_and_alt"] for e in evidence]
    return attach_allele_base_quality_columns(
        df, evidence, policy, include_cell_columns=bool(cell_labels)
    )


def allele_reads_dataframe_from_args(args):
    """
    Collect all allele reads for each variant and turn them into a DataFrame,
    preserving allele class (ref/alt/other), mate label, and secondary flag.
    """
    from ..dataframe_helpers import read_evidence_to_allele_reads_dataframe

    return read_evidence_to_allele_reads_dataframe(
        read_evidence_generator_from_args(args))


def variant_reads_dataframe_from_args(args):
    """
    Collect alt-supporting reads for each variant and turn them into a
    DataFrame with allele class, mate label, and secondary flag.
    """
    from ..dataframe_helpers import read_evidence_to_allele_reads_dataframe

    return read_evidence_to_allele_reads_dataframe(
        read_evidence_generator_from_args(args),
        allele_classes=("alt",))

