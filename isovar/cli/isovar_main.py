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
Run the complete pipeline: collect RNA reads overlapping each variant, assemble
and translate mutant protein sequences, and evaluate result filters.
"""

from ..default_parameters import DEFAULT_NUM_WORKERS
from .commands import run_dataframe_command
from .input_args import add_library_cache_arg, add_scratch_dir_arg
from .main_args import (
    dna_annotation_options_from_args,
    make_isovar_arg_parser,
    nc_orf_catalog_from_args,
    phasing_parameters_from_args,
    run_isovar_from_parsed_args,
)
from .output_args import add_output_args
from .rna_args import (
    cram_reference_from_args,
    enable_multi_bam_args,
    add_normal_rna_args,
    normal_rna_kwargs_from_args,
    read_collector_from_args,
    sample_manifest_from_args,
)


def isovar_results_dataframe_from_args(args):
    from ..dataframe_helpers import isovar_results_to_dataframe
    from ..sample_manifest import run_isovar_samples, sample_results_to_dataframe
    from .filter_args import filter_threshold_dict_from_args
    from .protein_sequence_args import protein_sequence_creator_from_args, sv_kwargs_from_args
    from .validation import (
        CommandInputError,
        check_outputs,
        germline_variants_from_args,
        protected_input_paths,
        variant_collection_from_args,
    )

    review = getattr(args, "sv_review", False)
    if review:
        from ..dataframe_helpers import sv_review_dataframe
    library_cpm = getattr(args, "library_cpm", None)
    if review and library_cpm is not None:
        raise CommandInputError("--sv-review reports direct junction counts and cannot use --library-cpm")
    library_cache = getattr(args, "library_cache", None)
    scratch_dir = getattr(args, "scratch_dir", None)
    manifest = sample_manifest_from_args(args)
    if getattr(args, "output", None) is not None or getattr(args, "output_effects_json", None) is not None:
        check_outputs(
            args,
            "output",
            "output_effects_json",
            output_attrs=("output", "output_effects_json"),
            extra_inputs=protected_input_paths(args, manifest=manifest),
            allow_stdout=True,
        )
    if manifest is not None:
        if library_cpm is not None:
            raise CommandInputError(
                "--library-cpm applies to a single declared --bam library; "
                "cross-sample normalization requires explicit per-sample denominators "
                "(see VariantLibraryCounts)."
            )
        if library_cache is not None:
            raise CommandInputError("--library-cache on 'isovar run' requires --library-cpm")
        if scratch_dir is not None:
            raise CommandInputError("--scratch-dir on 'isovar run' requires --library-cpm")
        variants = variant_collection_from_args(args, allow_structural=True)
        germline_variants = germline_variants_from_args(args, variants)
        dna_options, output_varcode_effects = dna_annotation_options_from_args(args, variants)
        sv_kwargs = sv_kwargs_from_args(args, variants)
        cram_ref = cram_reference_from_args(args)
        cram_kwargs = {"reference_filename": cram_ref} if cram_ref is not None else {}
        dna_kwargs = {}
        if (
            dna_options.extra_orfs is not None
            or dna_options.annotator is not None
            or dna_options.raise_on_error is not None
            or output_varcode_effects is not None
        ):
            dna_kwargs["dna_annotation_options"] = dna_options
        if output_varcode_effects is not None:
            dna_kwargs["output_varcode_effects"] = output_varcode_effects
        try:
            results_by_sample = run_isovar_samples(
                variants=variants,
                manifest=manifest,
                retain_rna_assessment=False,
                read_collector=read_collector_from_args(args),
                protein_sequence_creator=protein_sequence_creator_from_args(args),
                filter_thresholds=filter_threshold_dict_from_args(args),
                germline_variants=germline_variants,
                decompression_threads=args.num_rna_decompression_threads,
                num_workers=getattr(args, "num_workers", DEFAULT_NUM_WORKERS),
                nc_orf_catalog=nc_orf_catalog_from_args(args),
                **dna_kwargs,
                **cram_kwargs,
                **normal_rna_kwargs_from_args(args),
                **phasing_parameters_from_args(args, variants),
                **sv_kwargs,
            )
        except (OSError, ValueError) as error:
            raise CommandInputError(str(error)) from error
        if review:
            return sv_review_dataframe(r for group in results_by_sample.values() for r in group)
        return sample_results_to_dataframe(results_by_sample)

    if library_cpm is None:
        if library_cache is not None:
            raise CommandInputError("--library-cache on 'isovar run' requires --library-cpm")
        if scratch_dir is not None:
            raise CommandInputError("--scratch-dir on 'isovar run' requires --library-cpm")
        try:
            results = run_isovar_from_parsed_args(args, retain_rna_assessment=False)
            return sv_review_dataframe(results) if review else isovar_results_to_dataframe(results)
        except (OSError, ValueError) as error:
            raise CommandInputError(str(error)) from error

    from ..variant_library_counts import VariantLibraryCounts
    from .rna_args import alignment_file_from_args

    collector = read_collector_from_args(args)
    cram_ref = cram_reference_from_args(args)
    cpm_method = getattr(args, "library_cpm_method", "auto")
    with alignment_file_from_args(args) as bam:
        try:
            if library_cache is not None:
                from ..rna_library import prepare_rna_library

                prepare_kwargs = {"read_collector": collector}
                if cram_ref is not None:
                    prepare_kwargs["reference_filename"] = cram_ref
                prepared = prepare_rna_library(args.bam, library_cache, **prepare_kwargs)
                counts = VariantLibraryCounts.from_rna_library(prepared, collector, library_cpm)
            else:
                counts = VariantLibraryCounts.from_alignment_auto(
                    bam,
                    collector,
                    library_cpm,
                    method=cpm_method,
                    threads=getattr(args, "num_rna_decompression_threads", 1),
                    reference_filename=cram_ref,
                    scratch_dir=scratch_dir,
                )
            results = run_isovar_from_parsed_args(
                args, alignment_file=bam, read_collector=collector, retain_rna_assessment=False)
        except (ValueError, OSError) as error:
            raise CommandInputError(str(error)) from error
    return counts.add_to_dataframe(isovar_results_to_dataframe(results))


def make_parser(prog=None):
    parser = make_isovar_arg_parser(prog=prog, description=__doc__)
    parser.add_argument(
        "--sv-review", action="store_true",
        help="Report SV paths with an unresolved DNA effect and a directly supported coding change. "
        "Other SVs get a status row. Shared path counts are not additive.")
    enable_multi_bam_args(parser)
    add_normal_rna_args(parser)
    group = parser.add_argument_group("Library CPM")
    group.add_argument(
        "--library-cpm",
        metavar="SAMPLE_ID",
        help="Declare --bam a complete single-sample library and report allele "
        "reads and fragments per million whole-library reads and fragments.",
    )
    group.add_argument(
        "--library-cpm-method",
        choices=("auto", "flagstat", "exact"),
        default="auto",
        help="Denominator counting method for --library-cpm: 'auto' uses fast "
        "compiled htslib flagstat (N_total + N_aligned) on complete pure PE/SE "
        "libraries with automatic exact-scan fallback; 'flagstat' requires "
        "flagstat; 'exact' runs full per-read template deduplication "
        "(default: %(default)s).",
    )
    add_library_cache_arg(
        parser,
        group=group,
        help="Reusable original-RNA index directory for --library-cpm denominators",
    )
    add_scratch_dir_arg(
        parser,
        group=group,
        help="Existing directory for temporary disk partitions used by --library-cpm",
    )
    return add_output_args(
        parser,
        filename="isovar-results.csv",
        description="Output table with one row per variant")


def run(args=None, *, prog=None):
    run_dataframe_command(make_parser(prog), isovar_results_dataframe_from_args, args)
