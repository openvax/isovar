"""Reconstruct original ALT/REF RNA paths before assessing supplied CDS models."""

from pathlib import Path

from ..logging import configure_cli_logging, get_logger
from .help import HelpArgumentParser
from .input_args import (
    add_genome_fasta_arg,
    add_input_arg,
    add_library_cache_arg,
    add_scratch_dir_arg,
    add_source_arg,
)
from .output_args import add_force_arg, add_log_level_arg, add_output_file_arg
from .rna_args import add_rna_args, rna_path_context
from .validation import check_outputs, input_error

logger = get_logger(__name__)


def make_parser(prog='isovar variant-rna-paths'):
    parser = HelpArgumentParser(prog=prog, description=__doc__)
    add_rna_args(parser, default_soft_clips="none")
    parser.set_defaults(min_mapping_quality=0)
    add_input_arg(parser, required=True, help='Explicit literal variant, assembly and versioned models JSON')
    add_source_arg(parser, required=True, help='Original RNA library identity; keep cultures/libraries separate')
    add_output_file_arg(parser, required=True, help='New JSON or JSON.gz output file')
    add_force_arg(parser, help='Overwrite an existing --output file')
    add_library_cache_arg(parser)
    add_scratch_dir_arg(parser, help='Existing directory for temporary disk indexes')
    add_genome_fasta_arg(
        parser,
        help='Fallback FASTA for decoding CRAM when --cram-reference is omitted',
    )
    for name, default, purpose in [
        ("max-discovery-reads", 10000, "Maximum reads for path discovery, before recounting support"),
        ("max-seed-segments", 10000, "Maximum original seed segments per allele"),
        ("max-paths", 256, "Maximum paths retained per allele"),
        ("min-overlap", 30, "Minimum exact extension overlap in bases"),
        ("min-anchor-bases", 12, "Minimum coding anchor length in bases"),
        ("flank", 1000, "Search radius around the locus in bases"),
    ]:
        parser.add_argument("--" + name, type=int, default=default, help=purpose + " (default %(default)s)")
    add_log_level_arg(parser)
    return parser


def run(args=None, *, prog=None):
    parser = make_parser(prog or 'isovar variant-rna-paths')
    options = parser.parse_args(args)
    configure_cli_logging(options.log_level)
    try:
        from ..contig_resolution import variant_reference_name
        from ..json_files import read_json
        from ..sv_rna_audit import write_json
        from ..variant_rna_paths import reconstruct_variant_rna_paths, variant_rna_path_input_from_dict

        output = Path(options.output).expanduser()
        check_outputs(options, output, output_attrs=("output",), allow_missing_parent=True)
        if output.exists() and not options.force:
            raise ValueError('Output exists; choose a new result path')
        supplied = variant_rna_path_input_from_dict(read_json(options.input))
        parameters = {name: getattr(options, name) for name in
                      ('max_discovery_reads', 'max_seed_segments', 'max_paths', 'min_overlap', 'min_anchor_bases', 'flank')}
        reference = variant_reference_name(supplied['variant'])
        with rna_path_context(options, reference_name=reference) as (bam, collector, library):
            result = reconstruct_variant_rna_paths(bam, **supplied, **parameters, source=options.source,
                read_collector=collector, library_index=library, scratch_dir=options.scratch_dir)
        output.parent.mkdir(parents=True, exist_ok=True)
        write_json(output, result)
        logger.info("Wrote %s", output)
    except (OSError, ValueError, TypeError) as error:
        input_error(parser, error)
