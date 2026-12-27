"""Export paired mutant and patient-background coding windows from original RNA."""

import gzip
import json
from pathlib import Path

from ..default_parameters import ALL_PROTEIN_SEQUENCES, PATIENT_BACKGROUND_BASELINES as BASELINES
from ..logging import configure_cli_logging, get_logger
from .filter_args import filter_threshold_dict_from_args
from .input_args import add_sample_id_arg, add_source_arg
from .main_args import make_isovar_arg_parser, run_isovar_from_parsed_args
from .output_args import add_log_level_arg, add_output_file_arg
from .rna_args import read_collector_from_args
from .validation import check_outputs, input_error

logger = get_logger(__name__)


def make_parser(prog=None):
    p = make_isovar_arg_parser(prog=prog, description=__doc__)
    p.set_defaults(max_protein_sequences_per_variant=ALL_PROTEIN_SEQUENCES)
    add_log_level_arg(p)
    add_sample_id_arg(p, required=True)
    add_source_arg(p, help='Original RNA read-set identity; defaults to --bam')
    p.add_argument('--baseline', choices=BASELINES, default='focal',
                   help='Somatic edits to revert; germline and unexplained edits are retained '
                        '(default: %(default)s)')
    add_output_file_arg(p, required=True, help='Paired-window JSON or JSON.gz output file')
    return p


def run(args=None, *, prog=None):
    command = make_parser(prog)
    options = command.parse_args(args)
    configure_cli_logging(options.log_level)
    try:
        from ..patient_background import export_patient_background_pairs

        output = Path(options.output).expanduser()
        check_outputs(options, output, output_attrs=("output",), allow_missing_parent=True)
        result = export_patient_background_pairs(
            run_isovar_from_parsed_args(options), sample_id=options.sample_id,
            source=options.source or options.bam, baseline=options.baseline,
            read_collector=read_collector_from_args(options),
            filter_thresholds=filter_threshold_dict_from_args(options))
        output.parent.mkdir(parents=True, exist_ok=True)
        with (gzip.open if output.suffix == '.gz' else open)(output, 'wt') as handle:
            json.dump(result, handle, sort_keys=True, indent=2)
            handle.write('\n')
        logger.info('Wrote %s', output)
    except (OSError, ValueError) as error:
        input_error(command, error)
