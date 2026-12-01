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

from .commands import run_dataframe_command
from .input_args import add_library_cache_arg, add_scratch_dir_arg
from .main_args import run_isovar_from_parsed_args, make_isovar_arg_parser
from .output_args import add_output_args


def isovar_results_dataframe_from_args(args):
    from ..dataframe_helpers import isovar_results_to_dataframe
    from .validation import CommandInputError

    library_cpm = getattr(args, "library_cpm", None)
    library_cache = getattr(args, "library_cache", None)
    scratch_dir = getattr(args, "scratch_dir", None)
    if library_cpm is None:
        if library_cache is not None:
            raise CommandInputError("--library-cache on 'isovar run' requires --library-cpm")
        if scratch_dir is not None:
            raise CommandInputError("--scratch-dir on 'isovar run' requires --library-cpm")
        return isovar_results_to_dataframe(run_isovar_from_parsed_args(args))

    from ..variant_library_counts import VariantLibraryCounts
    from .rna_args import alignment_file_from_args, read_collector_from_args

    collector = read_collector_from_args(args)
    with alignment_file_from_args(args) as bam:
        try:
            if library_cache is not None:
                from ..rna_library import prepare_rna_library

                prepared = prepare_rna_library(args.bam, library_cache, read_collector=collector)
                counts = VariantLibraryCounts.from_rna_library(prepared, collector, library_cpm)
            else:
                counts = VariantLibraryCounts.from_alignment(
                    bam, collector, library_cpm, scratch_dir=scratch_dir
                )
        except (ValueError, OSError) as error:
            raise CommandInputError(str(error)) from error
        results = run_isovar_from_parsed_args(args, alignment_file=bam, read_collector=collector)
    return counts.add_to_dataframe(isovar_results_to_dataframe(results))


def make_parser(prog=None):
    parser = make_isovar_arg_parser(prog=prog, description=__doc__)
    group = parser.add_argument_group("Library CPM")
    group.add_argument(
        "--library-cpm",
        metavar="SAMPLE_ID",
        help="Declare --bam a complete single-sample library and report allele "
        "reads and fragments per million eligible reads and fragments.",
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
