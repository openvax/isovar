"""Combine source-specific Isovar exports into a visual antigen evidence audit."""

from pathlib import Path

from .help import HelpArgumentParser
from .input_args import add_sample_id_arg
from .output_args import add_hidden_alias, add_log_level_arg, add_output_file_arg
from ..logging import configure_cli_logging
from .commands import parser_for_program
from .validation import CommandInputError, check_outputs, input_error


parser = HelpArgumentParser(description=__doc__)
add_sample_id_arg(
    parser,
    required=True,
    help="Report sample/group; inputs must match unless explicitly mapped with --input-sample-id",
)
add_output_file_arg(parser, required=True, type=Path, help="Output PDF file")
parser.add_argument("--output-json", dest="summary_json", type=Path, metavar="FILE",
                    help="Full source-separated summary JSON file (default: --output with .json)")
add_hidden_alias(parser, "--summary-json", dest="summary_json", type=Path)
parser.add_argument("--small-variant-tsv", type=Path, action="append", default=[],
                    help="Per-call TSV from isovar evidence-report; repeat per source")
parser.add_argument("--input-sample-id", nargs=2, action="append", default=[], metavar=("INPUT", "SAMPLE"),
                    help="Expected sample ID inside one supplied export; repeat to group sources without pooling their counts")
parser.add_argument("--sv-result", type=Path, action="append", default=[],
                    help="Versioned isovar sv-rna JSON; repeat per nominated event")
parser.add_argument("--sv-callset-result", type=Path, action="append", default=[],
                    help="Versioned isovar.sv_callset_support.v1 JSON; repeat per complete SV call set")
parser.add_argument("--fusion-result", type=Path, action="append", default=[],
                    help="Versioned isovar fusion JSON; repeat per supplied transcript")
parser.add_argument("--viral-result", type=Path, action="append", default=[],
                    help="Versioned isovar viral JSON; repeat per RNA panel/run")
parser.add_argument("--isoforms-result", type=Path, action="append", default=[],
                    help="Versioned isovar isoforms JSON; repeat per target panel/run")
add_log_level_arg(parser)


def run(args=None, *, prog=None):
    command = parser_for_program(parser, prog)
    parsed = command.parse_args(args)
    configure_cli_logging(parsed.log_level)
    if parsed.output.suffix.lower() != ".pdf":
        command.error("--output must end in .pdf")
    summary_json = parsed.summary_json or parsed.output.with_suffix(".json")
    try:
        for path in (parsed.output, summary_json):
            path.parent.mkdir(parents=True, exist_ok=True)
        check_outputs(parsed, "output", summary_json)
        mappings = {}
        for path, sample in parsed.input_sample_id:
            key = Path(path).resolve()
            if key in mappings:
                raise ValueError("Duplicate input sample mapping: " + path)
            mappings[key] = sample
        from ..antigen_report import compose
        from ..json_files import write_json

        inventory = compose(
            parsed.sample_id, small_variants=parsed.small_variant_tsv,
            sv=parsed.sv_result, sv_callsets=parsed.sv_callset_result, fusion=parsed.fusion_result,
            viral=parsed.viral_result, isoforms=parsed.isoforms_result, input_sample_ids=mappings)
        from ..antigen_evidence_pdf import write_antigen_report
        write_antigen_report(parsed.output, inventory)
        write_json(summary_json, inventory, sort_keys=True)
    except (CommandInputError, OSError, ValueError, KeyError, TypeError) as error:
        input_error(command, error)
    print(parsed.output)
    print(summary_json)
