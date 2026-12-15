"""Convert Isovar RNA results into the canonical ``isovar.rna_candidates.v1`` format.

Accepts one or more recorded Isovar RNA JSON/JSON.gz files from any of the six
target families (small variants, ncORFs, structural variants, fusions, viral
sequences, antigen isoforms) or existing ``isovar.rna_candidates.v1`` exports,
and writes one validated unified exchange JSON/JSON.gz (plus optional TSV and
protein FASTA).
"""

from pathlib import Path

from ..logging import configure_cli_logging, get_logger
from .help import HelpArgumentParser
from .input_args import add_input_arg
from .output_args import add_log_level_arg, add_output_file_arg
from .validation import check_output_path, input_error

logger = get_logger(__name__)


def make_parser(prog="isovar rna-candidates"):
    parser = HelpArgumentParser(prog=prog, description=__doc__)
    add_input_arg(
        parser,
        action="append",
        required=True,
        help="Recorded Isovar RNA JSON/JSON.gz result; repeat to merge results from the same sample/source",
    )
    add_output_file_arg(
        parser,
        required=True,
        help="Unified isovar.rna_candidates.v1 JSON or JSON.gz output path",
    )
    parser.add_argument(
        "--no-tsv",
        action="store_true",
        default=False,
        help="Skip writing the companion flat .tsv summary beside the JSON output",
    )
    parser.add_argument(
        "--output-fasta",
        dest="fasta",
        metavar="FILE",
        help="Also write all unified candidate amino-acid sequences as FASTA",
    )
    add_log_level_arg(parser)
    return parser


def run(args=None, *, prog=None):
    parser = make_parser(prog or "isovar rna-candidates")
    options = parser.parse_args(args)
    configure_cli_logging(options.log_level)
    try:
        from ..rna_candidates import (
            load_rna_candidates,
            rna_candidates_tsv_path,
            write_rna_candidates,
        )

        inputs = {Path(path).resolve() for path in options.input}
        out_path = Path(options.output).resolve()
        outputs = [out_path]
        if not options.no_tsv:
            outputs.append(rna_candidates_tsv_path(out_path).resolve())
        if options.fasta:
            outputs.append(Path(options.fasta).resolve())
        if len(set(outputs)) != len(outputs) or inputs.intersection(outputs):
            raise ValueError("Output paths must be distinct from each other and the input paths")
        for output in outputs:
            check_output_path(output)

        combined = None
        for path in options.input:
            loaded = load_rna_candidates(path)
            combined = loaded if combined is None else combined.merge(loaded)
        if combined is None:
            raise ValueError("At least one input is required")

        written = write_rna_candidates(combined, options.output, write_tsv=not options.no_tsv)
        if options.fasta:
            fasta_path = Path(options.fasta).expanduser()
            fasta_path.parent.mkdir(parents=True, exist_ok=True)
            with fasta_path.open("w") as handle:
                for cand in combined:
                    handle.write(
                        f">{cand.candidate_id} kind={cand.kind} completeness={cand.completeness} "
                        f"fragments={cand.rna_support.fragments}\n"
                    )
                    seq = cand.amino_acids
                    handle.write("\n".join(seq[i : i + 80] for i in range(0, len(seq), 80)) + "\n")
        logger.info("Wrote %s", ", ".join(str(p) for p in written.values()))
    except (ValueError, TypeError, OSError) as error:
        input_error(parser, error)
