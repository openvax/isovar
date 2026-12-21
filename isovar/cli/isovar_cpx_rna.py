"""Assemble RNA across CPX intervals and compare paths with annotated transcripts."""

from .commands import run_dataframe_command
from .output_args import add_output_args
from .protein_sequence_args import add_sv_search_limits, sv_kwargs_from_args
from .rna_args import alignment_file_from_args, make_rna_reads_arg_parser, read_collector_from_args
from .validation import CommandInputError, positive_int, variant_collection_from_args


def make_parser(prog="isovar cpx-rna"):
    parser = make_rna_reads_arg_parser(prog=prog, description=__doc__)
    group = add_sv_search_limits(parser.add_argument_group("Complex SV reconstruction"))
    group.add_argument("--max-paths", type=positive_int, help="Maximum retained RNA paths per span")
    group.add_argument("--min-anchor-bases", type=positive_int, help="Minimum placed bases at each observed anchor")
    group.add_argument("--min-overlap", type=positive_int, help="Minimum exact extension overlap")
    parser.add_argument("--proteins", action="store_true",
                        help="Show each partial translation and its reference on a separate row. "
                             "Keep one row for paths without a candidate. Fragment counts belong to the path.")
    return add_output_args(parser, filename="cpx-rna.tsv", description="Observed paths or unresolved status per CPX")


def cpx_transcript_ids(calls):
    """Yield IDs lazily so runs without RNA paths never open a FASTA."""
    from varcode.errors import InvalidContigError

    for variant in calls:
        try:
            for tx in variant.transcripts:
                yield tx.id
        except InvalidContigError:
            # Reconstruction reports the unresolved contig on its own row.
            continue


def cpx_dataframe(args):
    import pandas as pd

    from ..cpx_rna import cpx_path_rows, reconstruct_cpx_rna
    from ..sv_integration import extract_vcf_record_ids

    variants = variant_collection_from_args(args, allow_structural=True)
    ids = extract_vcf_record_ids(variants)
    calls = [v for v in variants if getattr(v, "sv_type", None) == "CPX"]
    if not calls:
        raise CommandInputError("No complex SV records found in input")
    options = sv_kwargs_from_args(args).get("sv_options", {})
    if len(calls) > 1:
        options["prefetch_transcript_ids"] = cpx_transcript_ids(calls)
    for name in ("max_paths", "min_anchor_bases", "min_overlap"):
        if getattr(args, name) is not None:
            options[name] = getattr(args, name)
    rows = []
    collector = read_collector_from_args(args)
    with alignment_file_from_args(args) as bam:
        for v in calls:
            result = reconstruct_cpx_rna(bam, v, record_id=ids.get(v), read_collector=collector, **options)
            rows.extend(cpx_path_rows(v, ids.get(v, ""), result, proteins=args.proteins))
    return pd.DataFrame(rows)


def run(args=None, *, prog=None):
    run_dataframe_command(make_parser(prog), cpx_dataframe, args, prog)
