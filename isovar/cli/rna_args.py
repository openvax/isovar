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

from argparse import Action, ArgumentTypeError, BooleanOptionalAction
from contextlib import ExitStack, contextmanager
import logging
import os

from ..default_parameters import (
    MIN_READ_MAPPING_QUALITY,
    USE_DUPLICATE_READS,
    USE_SECONDARY_ALIGNMENTS,
    SOFT_CLIP_MODES,
    SOFT_CLIPS,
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
    """Parse ``--read-end-profile`` as ``"auto"`` or an explicit JSON profile path."""
    if filename == "auto":
        return "auto"
    from ..read_end_inference import read_end_profiles_from_json

    try:
        return read_end_profiles_from_json(filename)
    except (OSError, ValueError, TypeError, AttributeError) as error:
        raise ArgumentTypeError(str(error)) from error


def max_error_rate_argument(value):
    """Parse ``--max-error-rate`` as ``0.0`` (exact), ``"auto"`` (calibrated), or float in ``[0, 0.5)``."""
    from ..rna_consensus import parse_max_error_rate

    try:
        return parse_max_error_rate(value)
    except ValueError as error:
        raise ArgumentTypeError(str(error)) from error


def add_rna_consensus_args(parser):
    """Add unified RNA consensus tolerance and allele-phasing arguments."""
    parser.add_argument(
        "--max-error-rate",
        type=max_error_rate_argument,
        default=0.0,
        metavar="RATE",
        help="Alignment edit-rate tolerance for consensus polishing and support attribution: "
             "0.0 (default) keeps exact observed differences verbatim, 'auto' calibrates "
             "per-read-group tolerances from LibraryCalibration, or supply a float in (0, 0.5) "
             "(e.g. 0.05).",
    )
    parser.add_argument(
        "--min-allele-support",
        type=int,
        default=2,
        help="Minimum distinct fragments required to retain a segregating allele when "
             "--max-error-rate enables consensus polishing (default: %(default)s).",
    )
    parser.add_argument(
        "--min-allele-fraction",
        type=float,
        default=0.20,
        help="Minimum covering-fragment fraction required to treat an allele as segregating "
             "via the fraction gate (default: %(default)s).",
    )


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


def add_normal_rna_args(parser, *, group=None):
    """Add the optional control arguments to workflows using run_isovar."""
    target = group if group is not None else parser.add_argument_group("Matched-normal RNA")
    target.add_argument(
        "--normal-bam", action=SingleNormalPath, metavar="PATH",
        help="Indexed matched-normal RNA BAM/CRAM. Report separate small-variant "
             "counts without filtering tumor results. For separate samples use "
             "a path containing {sample_id}.",
    )
    target.add_argument(
        "--normal-cram-reference", action=SingleNormalPath, metavar="FASTA",
        help="Reference FASTA for --normal-bam only. May contain {sample_id}.",
    )
    return target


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


def add_multi_bam_args(parser, *, group=None):
    """Add manifest and multi-BAM grouping options to ``parser`` or ``group``."""
    target = group if group is not None else parser.add_argument_group("Multiple BAM/CRAM inputs")
    target.add_argument(
        "--sample-manifest",
        metavar="FILE",
        default=None,
        help="JSON, TSV, or CSV manifest declaring sample_id, library_id, path/bam, "
             "and optional reference. Separate samples are never pooled; libraries "
             "sharing a sample_id are pooled as technical libraries.",
    )
    target.add_argument(
        "--rna-multiple-samples",
        action="store_true",
        default=False,
        help="Treat repeated --bam inputs as separate biological samples or timepoints "
             "(never pooled).",
    )
    target.add_argument(
        "--rna-combine-alignment-files",
        action="store_true",
        default=False,
        help="Pool repeated --bam inputs as technical libraries belonging to one sample "
             "(validates reference compatibility and scopes read/fragment provenance).",
    )
    target.add_argument(
        "--pooled-sample-id",
        metavar="SAMPLE_ID",
        default=None,
        help="ID for --rna-combine-alignment-files. Must agree with --sample-id (default 'sample').",
    )
    return target


def enable_multi_bam_args(parser, *, group=None):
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
    return add_multi_bam_args(parser, group=group)


def alignment_sample_id(bam, sample_id=None):
    """Resolve one sample for the viral and antigen isoform workflows.

    Accept an omitted label only when all declared read groups agree.
    A caller may supply an analysis label distinct from the header sample.
    """
    groups = bam.header.to_dict().get("RG", [])
    labels = {group.get("SM") for group in groups}
    if sample_id is None:
        if len(labels) != 1 or not all(label and label.strip() for label in labels):
            raise CommandInputError("Provide --sample-id unless all BAM/CRAM read groups declare the same SM")
        return next(iter(labels))
    if not sample_id.strip():
        raise CommandInputError("--sample-id cannot be blank")
    labels.discard(None)
    if len(labels) == 1 and sample_id not in labels:
        logging.getLogger(__name__).warning(
            "Provided --sample-id %r differs from BAM @RG SM %r", sample_id, next(iter(labels)))
    return sample_id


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
    sample_id = getattr(args, "sample_id", None)
    if sample_id is not None and (multiple_samples or manifest_path is not None):
        raise CommandInputError(
            "--sample-id cannot override IDs from --rna-multiple-samples or --sample-manifest"
        )
    if pooled_sample_id is not None and not combine_files:
        raise CommandInputError(
            "--pooled-sample-id requires --rna-combine-alignment-files"
        )
    if pooled_sample_id is not None and sample_id is not None and pooled_sample_id != sample_id:
        raise CommandInputError("--sample-id conflicts with --pooled-sample-id")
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
        return SampleManifest.from_pooled_libraries(sample_id or pooled_sample_id or "sample", bams)
    except (OSError, ValueError, TypeError) as error:
        raise CommandInputError(str(error)) from error


def add_rna_input_args(
    parser,
    *,
    allow_multiple_bams=False,
    group=None,
):
    """Add ``--bam`` and ``--cram-reference`` RNA alignment input arguments."""
    target = group if group is not None else parser.add_argument_group("RNA inputs")
    target.add_argument(
        "--bam",
        action=BamPathAction,
        allow_multiple=allow_multiple_bams,
        required=not allow_multiple_bams,
        default=None,
        help="BAM/CRAM file containing RNAseq reads")
    if allow_multiple_bams:
        parser.set_defaults(bams=[])

    target.add_argument(
        "--cram-reference",
        default=None,
        metavar="FILE",
        help=(
            "Reference FASTA for decoding CRAM inputs when the CRAM header UR: "
            "or REF_PATH/REF_CACHE cannot be used (falls back to --genome-fasta "
            "or an installed genome FASTA when omitted)."))
    return target


def decompression_threads_argument(value):
    """Parse ``--num-rna-decompression-threads`` as a positive int or ``"auto"``."""
    if isinstance(value, str) and value.strip().lower() == "auto":
        return "auto"
    return positive_int(value)


def add_decompression_threads_arg(parser, *, group=None):
    """Add ``--num-rna-decompression-threads`` to ``group`` or ``parser``."""
    target = group if group is not None else parser
    target.add_argument(
        "--num-rna-decompression-threads",
        type=decompression_threads_argument,
        help=(
            "Number of htslib decompression threads for BAM/CRAM files "
            "(positive integer or 'auto'; per-worker threads are CPU-bounded "
            "when --num-workers > 1; default %(default)s)."),
        default=NUM_RNA_DECOMPRESSION_THREADS)
    return target


def add_rna_read_handling_args(
    parser,
    *,
    include_fragment_merging=True,
    default_soft_clips=SOFT_CLIPS,
    include_decompression_threads=True,
    group=None,
):
    """Add RNA read filtering, soft-clip, adapter/poly-A, and mate-merging arguments."""
    target = group if group is not None else parser.add_argument_group("RNA read handling")

    target.add_argument(
        "--min-mapping-quality",
        type=non_negative_int,
        default=MIN_READ_MAPPING_QUALITY,
        help="Minimum MAPQ value to allow for a read (default %(default)s)")

    target.add_argument(
        "--use-duplicate-reads",
        default=USE_DUPLICATE_READS,
        action="store_true",
        help=(
            "Include reads marked as duplicates (default %(default)s)."))

    target.add_argument(
        "--drop-secondary-alignments",
        default=not USE_SECONDARY_ALIGNMENTS,
        action="store_true",
        help=(
            "Drop secondary alignments (default %(default)s)."))

    target.add_argument(
        "--soft-clips",
        choices=SOFT_CLIP_MODES,
        default=default_soft_clips,
        help=(
            "How to handle terminal soft-clipped bases: 'auto' uses biological soft clips "
            "(large indels/complex variants, annotated splices, SV/exon-anchored clips, and "
            "anchor-locked multi-fragment consensus flanks) while dropping singleton junk and "
            "short (<6 bp) terminal overhangs; 'none' uses strictly aligned bases only; "
            "'raw' keeps terminal soft clips without consensus/length/low-Q gating "
            "(default: %(default)s)."
        ),
    )

    target.add_argument(
        "--require-base-qualities",
        dest="use_reads_without_base_qualities",
        default=USE_READS_WITHOUT_BASE_QUALITIES,
        action="store_false",
        help="Discard reads with missing QUAL instead of retaining sequence/alignment evidence with unknown base quality.")

    target.add_argument(
        "--infer-read-ends", action="store_true", default=INFER_READ_ENDS,
        help="Annotate candidate adapter/poly-A/T ends on ReadSequenceView without changing BAM records.")
    target.add_argument(
        "--read-end-profile", type=read_end_profile_argument, default=READ_END_PROFILE,
        help="JSON adapter/kit profile (optionally keyed by read_groups), or 'auto' for bounded "
             "held-out adapter inference from the alignment file; also enables end annotation.")
    target.add_argument(
        "--trim-adapters", action=BooleanOptionalAction, default=TRIM_ADAPTERS,
        help="Trim known adapters from terminal soft clips, plus configured kit/internal motifs when "
             "--read-end-profile is given (default: %(default)s; raw BAM unchanged).")
    target.add_argument(
        "--trim-poly-a", action=BooleanOptionalAction, default=TRIM_POLY_A,
        help="Trim poly-A/T tails from terminal soft clips (default: %(default)s; preserves aligned bases).")
    target.add_argument(
        "--match-mitochondrion-by-length", action="store_true", default=MATCH_MITOCHONDRION_BY_LENGTH,
        help="Under GRCh37, treat a BAM chrM/M of 16,569 bp as the rCRS (matching MT), as in GENCODE's GRCh37; "
             "by default mitochondrial contigs match by name alone.")

    if include_fragment_merging:
        target.add_argument(
            "--no-merge-overlapping-fragments",
            dest="merge_overlapping_fragments",
            action="store_false",
            default=MERGE_OVERLAPPING_FRAGMENTS,
            help="Keep overlapping mates as separate reads (merge by default: %(default)s).")

    if include_decompression_threads:
        add_decompression_threads_arg(parser, group=target)

    return target


def add_rna_args(
    parser,
    *,
    include_fragment_merging=True,
    allow_multiple_bams=False,
    default_soft_clips=SOFT_CLIPS,
    include_decompression_threads=True,
    group=None,
):
    """
    Extends an ArgumentParser instance with the following commandline arguments:
        --bam
        --cram-reference
        --min-mapping-quality
        --use-duplicate-reads
        --drop-secondary-alignments
        --soft-clips
        --require-base-qualities
        --infer-read-ends
        --read-end-profile
        --trim-adapters / --no-trim-adapters
        --trim-poly-a / --no-trim-poly-a
        --match-mitochondrion-by-length
        --no-merge-overlapping-fragments
        --num-rna-decompression-threads
    """
    rna_group = group if group is not None else parser.add_argument_group("RNA")
    add_rna_input_args(
        parser,
        allow_multiple_bams=allow_multiple_bams,
        group=rna_group,
    )
    add_rna_read_handling_args(
        parser,
        include_fragment_merging=include_fragment_merging,
        default_soft_clips=default_soft_clips,
        include_decompression_threads=include_decompression_threads,
        group=rna_group,
    )
    return rna_group


def add_rna_path_args(parser):
    """Common antigen/viral path controls, preserving original mate identities."""
    defaults = RNA_PATH_READ_COLLECTOR_DEFAULTS
    group = add_rna_args(
        parser,
        include_fragment_merging=False,
        default_soft_clips=defaults["soft_clips"],
    )
    parser.set_defaults(min_mapping_quality=defaults["min_mapping_quality"],
                        drop_secondary_alignments=not defaults["use_secondary_alignments"],
                        use_reads_without_base_qualities=defaults["use_reads_without_base_qualities"])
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
    from ..soft_clip_screening import resolve_soft_clips

    read_end_profile = getattr(args, "read_end_profile", READ_END_PROFILE)
    soft_clips = resolve_soft_clips(
        soft_clips=getattr(args, "soft_clips", None),
        default=SOFT_CLIPS,
    )
    collector = ReadCollector(
        min_mapping_quality=args.min_mapping_quality,
        use_duplicate_reads=args.use_duplicate_reads,
        use_secondary_alignments=not args.drop_secondary_alignments,
        soft_clips=soft_clips,
        infer_read_ends=getattr(args, "infer_read_ends", INFER_READ_ENDS),
        read_end_profile=read_end_profile,
        trim_adapters=getattr(args, "trim_adapters", TRIM_ADAPTERS),
        trim_poly_a=getattr(args, "trim_poly_a", TRIM_POLY_A),
        match_mitochondrion_by_length=getattr(
            args, "match_mitochondrion_by_length", MATCH_MITOCHONDRION_BY_LENGTH),
        use_reads_without_base_qualities=getattr(
            args, "use_reads_without_base_qualities", USE_READS_WITHOUT_BASE_QUALITIES),
        merge_overlapping_fragments=getattr(
            args, "merge_overlapping_fragments", MERGE_OVERLAPPING_FRAGMENTS))
    if read_end_profile == "auto":
        bam_path = getattr(args, "bam", None)
        if isinstance(bam_path, (str, os.PathLike)):
            collector = collector.resolve_for_alignment(
                bam_path,
                reference_filename=cram_reference_from_args(args),
            )
    return collector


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

