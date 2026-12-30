"""
Export every protein hypothesis for each variant, with the nucleotide
translations behind it and scoped RNA evidence. The default TSV has one
row per translation. Request JSON for machine exchange. All proteins are kept unless
--max-protein-sequences-per-variant says otherwise.
"""

import json
from pathlib import Path
import sys

from ..default_parameters import ALL_PROTEIN_SEQUENCES, CELL_RECONSTRUCTION_MODES as MODES
from ..logging import configure_cli_logging, get_logger
from .base_quality_args import add_base_quality_args, base_quality_policy_from_args
from .filter_args import filter_threshold_dict_from_args
from .input_args import add_sample_id_arg, add_source_arg
from .main_args import make_isovar_arg_parser, run_isovar_from_parsed_args
from .output_args import add_log_level_arg, add_output_file_arg
from .rna_args import add_normal_rna_args, alignment_file_from_args, read_collector_from_args
from .validation import CommandInputError, check_outputs, input_error, protected_input_paths

logger = get_logger(__name__)

def make_parser(prog=None):
    p = make_isovar_arg_parser(prog=prog, description=__doc__)
    add_base_quality_args(p)
    add_normal_rna_args(p)
    p.set_defaults(max_protein_sequences_per_variant=ALL_PROTEIN_SEQUENCES)
    add_log_level_arg(p)
    group = p.add_argument_group("Protein hypothesis export")
    add_sample_id_arg(p, required=True, group=group)
    add_source_arg(
        p,
        help="Identity of the read set, which scopes read IDs with --sample-id (default: --bam)",
        group=group,
    )
    group.add_argument(
        "--cell-umi-labels", action="store_true",
        help="Also report cell barcode/UMI labels behind each allele and protein (single-cell data)")
    add_output_file_arg(
        p,
        default="isovar-protein-hypotheses.tsv",
        help="Use .tsv or .tsv.gz for a standalone table (default %(default)s). "
             "Use .json or .json.gz for machine-readable evidence plus the TSV.",
        group=group,
    )
    group.add_argument(
        "--compact", action="store_true",
        help="Omit read IDs, RNA candidate catalogs and per-fragment records. "
             "Preserve every protein, translation, rank and support count. Automatic for .tsv.")
    group.add_argument(
        "--cell-reconstruction", choices=MODES,
        help="Also reconstruct by this pool and attribute original reads to scoped cells (JSON)")
    group.add_argument("--cell-groups", metavar="JSON", help="Scoped cell ID to group-name mapping. Implies --cell-reconstruction group (JSON)")
    group.add_argument("--partial-read-support", action="store_true",
                       help="Also score partial-read support as fractional fragments across compatible hypotheses")
    group.add_argument("--include-reference-completion", action="store_true",
                       help="Attach separate, explicitly labelled reference-completion hypotheses alongside "
                            "RNA-derived protein hypotheses (JSON only; observed RNA support unchanged)")
    group.add_argument("--cell-max-edits", "--support-max-edits", type=int,
                       help="Edit tolerance for cell attribution/partial-read scoring (default: 1)")
    group.add_argument("--cell-min-overlap", "--support-min-overlap", type=int,
                       help="Minimum compared bases for cell attribution/partial-read scoring (default: 10)")
    return p


def run(args=None, *, prog=None):
    command = make_parser(prog)
    args = command.parse_args(sys.argv[1:] if args is None else args)
    configure_cli_logging(args.log_level)
    try:
        from ..cell_reconstruction import reconstruct_cell_groups
        from ..protein_hypotheses import (
            export_protein_hypotheses,
            protein_hypotheses_tsv_path,
            write_protein_hypotheses,
        )

        if args.cell_groups is not None and args.cell_reconstruction is None:
            args.cell_reconstruction = "group"
        tsv = protein_hypotheses_tsv_path(args.output)
        table_only = tsv == Path(args.output).expanduser()
        check_outputs(
            args,
            "output",
            None if table_only else tsv,
            "output_effects_json",
            output_attrs=("output", "output_effects_json"),
            extra_inputs=protected_input_paths(args),
        )
        quality_policy = base_quality_policy_from_args(args)
        if table_only and (args.cell_reconstruction or args.include_reference_completion or quality_policy):
            raise ValueError("--cell-reconstruction, --include-reference-completion and --min-base-quality "
                             "require JSON output (--output FILE.json or FILE.json.gz)")
        if args.compact and args.cell_reconstruction:
            raise ValueError("--cell-reconstruction requires full read identities. Omit --compact.")
        if (not args.cell_reconstruction and not args.partial_read_support
                and (args.cell_max_edits is not None or args.cell_min_overlap is not None)):
            raise ValueError("Cell attribution options require --cell-reconstruction or --partial-read-support")
        max_edits = 1 if args.cell_max_edits is None else args.cell_max_edits
        min_overlap = 10 if args.cell_min_overlap is None else args.cell_min_overlap
        if bool(args.cell_groups) != (args.cell_reconstruction == "group"):
            raise ValueError("--cell-groups is required exactly with --cell-reconstruction group")
        groups = None
        if args.cell_groups:
            with open(args.cell_groups) as handle:
                groups = json.load(handle)
        results = run_isovar_from_parsed_args(args, retain_rna_assessment=not (table_only or args.compact))
        collector = read_collector_from_args(args)
        with alignment_file_from_args(args) as alignment_file:
            from ..sample_manifest import PooledAlignmentFiles

            if isinstance(alignment_file, PooledAlignmentFiles):
                alignment_header = {
                    lib_id: af.header.to_dict() for lib_id, af in alignment_file.libraries
                }
                default_source = alignment_file.filename
            else:
                alignment_header = alignment_file.header.to_dict()
                default_source = args.bam if isinstance(args.bam, str) else ",".join(args.bam)
            source_label = args.source or default_source
            export = export_protein_hypotheses(
                results, sample_id=args.sample_id, source=source_label,
                alignment_header=alignment_header,
                cell_umi_alignment_file=alignment_file if args.cell_umi_labels else None,
                read_collector=collector, base_quality_policy=quality_policy,
                partial_read_support=args.partial_read_support, support_max_edits=max_edits,
                support_min_overlap=min_overlap, filter_thresholds=filter_threshold_dict_from_args(args),
                include_reference_completion=args.include_reference_completion,
                compact=table_only or args.compact)
            if args.cell_reconstruction:
                export["cell_reconstruction"] = reconstruct_cell_groups(
                    results, alignment_file, sample_id=args.sample_id, source=source_label,
                    mode=args.cell_reconstruction, cell_groups=groups,
                    max_edits=max_edits, min_overlap=min_overlap,
                    read_collector=collector, base_quality_policy=quality_policy,
                    partial_read_support=args.partial_read_support)
        written = write_protein_hypotheses(export, args.output)
        logger.info("Wrote %s", " and ".join(map(str, written.values())))
    except (CommandInputError, ValueError, OSError) as error:
        input_error(command, error)
