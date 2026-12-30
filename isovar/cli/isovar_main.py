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
    add_live_export_args,
    dna_annotation_options_from_args,
    make_isovar_arg_parser,
    nc_orf_catalog_from_args,
    phasing_parameters_from_args,
    run_config_from_args,
    run_isovar_from_parsed_args,
)
from .output_args import add_output_args
from .rna_args import (
    cram_reference_from_args,
    normal_rna_kwargs_from_args,
    read_collector_from_args,
    sample_manifest_from_args,
)

RUN_USAGE = "%(prog)s --vcf FILE --bam FILE [options] [-o FILE]"
RUN_DESCRIPTION = (
    "Run the complete pipeline: collect RNA reads overlapping each variant,\n"
    "assemble and translate mutant protein sequences, and evaluate result filters.\n\n"
    "Focused exports: use 'isovar protein-hypotheses' (all translations/JSON),\n"
    "'isovar rna-candidates' (unified RNACandidateSet), 'isovar sv-audit'\n"
    "(SV cohorts), 'isovar isoforms' (targeted isoforms), or 'isovar viral-rna'\n"
    "(viral RNA). Run 'isovar --help' for all subcommands."
)


def _resolve_manifest_rna_candidate_paths(template, manifest):
    if template is None:
        return {}
    from .validation import CommandInputError

    if len(manifest.samples) > 1 and "{sample_id}" not in template:
        raise CommandInputError(
            "Multi-sample --output-rna-candidates requires '{sample_id}' in the path "
            "template so separate biological samples are never merged"
        )
    return {
        group.sample_id: template.replace("{sample_id}", group.sample_id)
        for group in manifest.samples
    }


def _default_group_source(group):
    import os

    if len(group.libraries) == 1:
        lib = group.libraries[0]
        if lib.path is not None:
            return os.fspath(lib.path)
        raw = getattr(lib.alignment_file, "filename", None)
        if isinstance(raw, bytes):
            raw = raw.decode("utf-8", errors="replace")
        return str(raw) if raw else "rna"
    return f"pooled:{group.sample_id}[{','.join(group.library_ids)}]"


def isovar_results_dataframe_from_args(args):
    from ..dataframe_helpers import isovar_results_to_dataframe
    from ..live_export import write_live_exports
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
    sample_id_arg = getattr(args, "sample_id", None)
    if library_cpm is True:
        if not sample_id_arg:
            raise CommandInputError("--library-cpm requires --sample-id or a sample ID after --library-cpm")
        library_cpm = sample_id_arg
    source_arg = getattr(args, "source", None)
    if library_cpm is not None and sample_id_arg is not None and sample_id_arg != library_cpm:
        raise CommandInputError(
            f"--sample-id {sample_id_arg!r} conflicts with --library-cpm {library_cpm!r}"
        )
    output_rna_candidates = getattr(args, "output_rna_candidates", None)
    library_cache = getattr(args, "library_cache", None)
    scratch_dir = getattr(args, "scratch_dir", None)
    cpm_method = getattr(args, "library_cpm_method", None)
    if library_cpm is None:
        for name, value in (("--library-cpm-method", cpm_method), ("--library-cache", library_cache),
                            ("--scratch-dir", scratch_dir)):
            if value is not None:
                raise CommandInputError(f"{name} on 'isovar run' requires --library-cpm")
    if library_cache is not None and cpm_method == "flagstat":
        raise CommandInputError("--library-cache uses exact counts and conflicts with --library-cpm-method flagstat")
    if scratch_dir is not None and (library_cache is not None or cpm_method == "flagstat"):
        raise CommandInputError("--scratch-dir applies only to an uncached exact scan or auto fallback")
    manifest = sample_manifest_from_args(args)
    if manifest is None:
        if sample_id_arg is None and library_cpm is not None:
            args.sample_id = library_cpm
        if output_rna_candidates is not None:
            output_rna_candidates = output_rna_candidates.replace("{sample_id}", sample_id_arg or library_cpm or "sample")
    manifest_rna_paths = (
        _resolve_manifest_rna_candidate_paths(output_rna_candidates, manifest)
        if manifest is not None
        else {}
    )
    rna_candidate_outputs = (
        tuple(manifest_rna_paths.values())
        if manifest is not None
        else ((output_rna_candidates,) if output_rna_candidates is not None else ())
    )
    if (
        getattr(args, "output", None) is not None
        or getattr(args, "output_effects_json", None) is not None
        or rna_candidate_outputs
    ):
        check_outputs(
            args,
            "output",
            "output_effects_json",
            *rna_candidate_outputs,
            output_attrs=("output", "output_effects_json", "output_rna_candidates"),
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
        run_config = run_config_from_args(args, variants) if output_rna_candidates is not None else None
        extra_scope = {"source": source_arg} if source_arg is not None else {}
        try:
            results_by_sample = run_isovar_samples(
                variants=variants,
                manifest=manifest,
                retain_rna_assessment=bool(output_rna_candidates),
                read_collector=read_collector_from_args(args),
                protein_sequence_creator=protein_sequence_creator_from_args(args),
                filter_thresholds=filter_threshold_dict_from_args(args),
                germline_variants=germline_variants,
                decompression_threads=args.num_rna_decompression_threads,
                num_workers=getattr(args, "num_workers", DEFAULT_NUM_WORKERS),
                nc_orf_catalog=nc_orf_catalog_from_args(args),
                **dna_kwargs,
                **cram_kwargs,
                **extra_scope,
                **normal_rna_kwargs_from_args(args),
                **phasing_parameters_from_args(args, variants),
                **sv_kwargs,
            )
            if output_rna_candidates is not None:
                groups_by_id = {g.sample_id: g for g in manifest.samples}
                for sid, sample_results in results_by_sample.items():
                    write_live_exports(
                        sample_results,
                        rna_candidates_path=manifest_rna_paths[sid],
                        write_rna_candidates_tsv=False,
                        sample_id=sid,
                        source=source_arg or _default_group_source(groups_by_id[sid]),
                        config=run_config,
                        library_ids=groups_by_id[sid].library_ids,
                    )
        except (OSError, ValueError) as error:
            raise CommandInputError(str(error)) from error
        if review:
            return sv_review_dataframe(r for group in results_by_sample.values() for r in group)
        return sample_results_to_dataframe(results_by_sample)

    if library_cpm is None:
        try:
            results = run_isovar_from_parsed_args(
                args, retain_rna_assessment=bool(output_rna_candidates)
            )
            if output_rna_candidates is not None:
                effective_sample = sample_id_arg or "sample"
                effective_source = source_arg or (args.bam if isinstance(args.bam, str) else "rna")
                variants_for_cfg = [r.variant for r in results]
                write_live_exports(
                    results,
                    rna_candidates_path=output_rna_candidates,
                    write_rna_candidates_tsv=False,
                    sample_id=effective_sample,
                    source=effective_source,
                    config=run_config_from_args(args, variants_for_cfg),
                )
            return sv_review_dataframe(results) if review else isovar_results_to_dataframe(results)
        except (OSError, ValueError) as error:
            raise CommandInputError(str(error)) from error

    from ..variant_library_counts import VariantLibraryCounts
    from .rna_args import alignment_file_from_args

    collector = read_collector_from_args(args)
    cram_ref = cram_reference_from_args(args)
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
                    method=cpm_method or "auto",
                    threads=getattr(args, "num_rna_decompression_threads", 1),
                    reference_filename=cram_ref,
                    scratch_dir=scratch_dir,
                )
            results = run_isovar_from_parsed_args(
                args,
                alignment_file=bam,
                read_collector=collector,
                retain_rna_assessment=bool(output_rna_candidates),
            )
            if output_rna_candidates is not None:
                effective_source = source_arg or (args.bam if isinstance(args.bam, str) else "rna")
                variants_for_cfg = [r.variant for r in results]
                write_live_exports(
                    results,
                    rna_candidates_path=output_rna_candidates,
                    write_rna_candidates_tsv=False,
                    sample_id=library_cpm,
                    source=effective_source,
                    config=run_config_from_args(args, variants_for_cfg),
                    library_counts=counts,
                )
        except (ValueError, OSError) as error:
            raise CommandInputError(str(error)) from error
    return counts.add_to_dataframe(isovar_results_to_dataframe(results))


def make_parser(prog=None):
    parser = make_isovar_arg_parser(
        prog=prog,
        usage=RUN_USAGE,
        description=RUN_DESCRIPTION,
        consolidated_layout=True,
        allow_multiple_bams=True,
        include_multi_bam=True,
        include_normal_rna=True,
        include_sv_review=True,
        include_sample_scope=True,
        include_logging=True,
    )
    group = parser.add_argument_group("Library CPM")
    group.add_argument(
        "--library-cpm",
        metavar="SAMPLE_ID",
        nargs="?",
        const=True,
        help="Declare --bam a complete library and report allele reads and fragments per million. "
        "Supply the sample ID here or with --sample-id.",
    )
    group.add_argument(
        "--library-cpm-method",
        choices=("auto", "flagstat", "exact"),
        help="Denominator counting method for --library-cpm: 'auto' uses fast "
        "compiled htslib flagstat (N_total + N_aligned) on complete pure PE/SE "
        "libraries with automatic exact-scan fallback; 'flagstat' requires "
        "flagstat; 'exact' runs full per-read template deduplication "
        "(default: auto). A library cache requires auto or exact.",
    )
    add_library_cache_arg(
        parser,
        group=group,
        help="Reusable original-RNA index directory for --library-cpm denominators",
    )
    add_scratch_dir_arg(
        parser,
        group=group,
        help="Existing temporary directory for uncached exact CPM scans or auto fallback",
    )
    outputs_group = parser.add_argument_group("Outputs")
    add_output_args(
        parser,
        filename="isovar-results.csv",
        description="Output table with one row per variant",
        output_group=outputs_group,
    )
    add_live_export_args(parser, group=outputs_group)
    return parser


def run(args=None, *, prog=None):
    run_dataframe_command(make_parser(prog), isovar_results_dataframe_from_args, args)
