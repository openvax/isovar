"""Publication-ready figures for one mutation, using the standard RNA pipeline."""

import sys
from collections.abc import Mapping
from dataclasses import asdict
from pathlib import Path
from urllib.parse import urlsplit

from ..default_parameters import (
    PLOT_ALL_PROTEINS,
    PLOT_COMPARE_ASSEMBLY,
    PLOT_DPI,
    PLOT_MAX_ROWS,
    PLOT_OUTPUT_DIRECTORY,
    PLOT_VIEW,
    PLOT_VIEWS,
)
from ..logging import configure_cli_logging
from .output_args import add_log_level_arg, add_output_dir_arg
from .rna_args import alignment_file_from_args, read_collector_from_args
from .translation_args import (
    add_protein_selection_args,
    make_translation_arg_parser,
    protein_sequence_creator_kwargs_from_args,
)
from .validation import (
    CommandInputError,
    check_outputs,
    dpi,
    input_error,
    positive_int,
    variant_collection_from_args,
)

# Lazily resolved on first use; kept as a module attribute for test monkeypatching.
save_variant_figures = None

def make_parser(prog=None):
    p = make_translation_arg_parser(
        prog=prog,
        description=(
            "Plot the protein context, read overlap and local transcript models around one mutation. "
            "Writes white-background SVG/PNG figures and evidence JSON into a new UTC-stamped directory."
        ),
    )
    p.add_argument("--variant-index", type=positive_int,
                   help="Select the 1-based position among loaded literal variants (default: require exactly one variant).")
    p.add_argument("--view", choices=PLOT_VIEWS, default=PLOT_VIEW,
                   help="Figure panels (default %(default)s).")
    p.add_argument("--compare-assembly", action="store_true", default=PLOT_COMPARE_ASSEMBLY,
                   help="Compare assembly on/off with the same collected reads and all other settings unchanged.")
    add_output_dir_arg(
        p,
        default=PLOT_OUTPUT_DIRECTORY,
        help="Parent of new UTC-stamped run directories (default %(default)s).",
    )
    p.add_argument("--max-rows", type=int, default=PLOT_MAX_ROWS,
                   help="Maximum displayed span/model rows; never limits analysis (default %(default)s).")
    p.add_argument("--dpi", type=dpi, default=PLOT_DPI, help="PNG resolution (default %(default)s); SVG is vector.")
    p.add_argument("--all-proteins", action="store_true", default=PLOT_ALL_PROTEINS,
                   help="Also write paginated protein/frame alternatives; removes only the protein result cap.")
    p.add_argument("--sample-label", help="Explicit sample/technology label for figures (default: BAM filename).")
    add_protein_selection_args(p)
    add_log_level_arg(p)
    return p


parser = make_parser()


def run(args=None, *, prog=None):
    command_parser = make_parser(prog)
    args = command_parser.parse_args(sys.argv[1:] if args is None else args)
    if args.max_rows < 2:
        command_parser.error("--max-rows must be >= 2")
    configure_cli_logging(args.log_level)
    try:
        check_outputs(args, directories=("output_dir",))
        collector = read_collector_from_args(args)
        variants = list(variant_collection_from_args(args))
        if args.variant_index is not None:
            if args.variant_index > len(variants):
                command_parser.error("--variant-index %d exceeds the %d loaded literal variants." %
                                     (args.variant_index, len(variants)))
            variant = variants[args.variant_index - 1]
        elif len(variants) == 1:
            variant = variants[0]
        else:
            command_parser.error("Select one mutation with --variant-index (1-based), --variant, or a single-record variant file.")
        alignment = alignment_file_from_args(args)
    except CommandInputError as error:
        input_error(command_parser, error)
    with alignment:
        evidence = collector.read_evidence_for_variant(variant, alignment)
    creator_kwargs = protein_sequence_creator_kwargs_from_args(args)
    if args.all_proteins:
        creator_kwargs["max_protein_sequences_per_variant"] = None
    from ..visualization import collect_visualization_data, timestamped_run_directory

    saver = save_variant_figures
    if saver is None:
        from ..visualization import save_variant_figures as saver

    data = collect_visualization_data(
        variant, evidence, creator_kwargs=creator_kwargs,
        compare_assembly=args.compare_assembly)
    label = args.sample_label or Path(urlsplit(args.bam).path).name
    data["provenance"] = dict(sample_label=label)
    data["inputs"] = dict(bam=args.bam, vcf=args.vcf, maf=args.maf, json_variants=args.json_variants,
                          variant_index=args.variant_index, loaded_variant_count=len(variants))
    data["collection_settings"] = dict(
        min_mapping_quality=collector.min_mapping_quality,
        use_duplicate_reads=collector.use_duplicate_reads,
        use_secondary_alignments=collector.use_secondary_alignments,
        use_soft_clipped_bases=collector.use_soft_clipped_bases,
        use_reads_without_base_qualities=collector.use_reads_without_base_qualities,
        merge_overlapping_fragments=collector.merge_overlapping_fragments,
        infer_read_ends=collector.infer_read_ends,
        trim_adapters=collector.trim_adapters,
        trim_poly_a=collector.trim_poly_a,
        read_end_profile=(
            {group: asdict(profile) for group, profile in collector.read_end_profile.items()}
            if isinstance(collector.read_end_profile, Mapping) else
            asdict(collector.read_end_profile) if collector.read_end_profile is not None else None))
    directory = saver(data, timestamped_run_directory(args.output_dir),
                      view=args.view, max_rows=args.max_rows, dpi=args.dpi)
    if args.all_proteins:
        from ..protein_comparison import save_protein_comparison
        save_protein_comparison([dict(source=args.bam, label=label, visualization=data)],
                                directory / "protein-alternatives", dpi=args.dpi)
    print(directory)
