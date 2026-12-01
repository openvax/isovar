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
from .main_args import run_isovar_from_parsed_args, make_isovar_arg_parser
from .output_args import add_output_args


def isovar_results_dataframe_from_args(args):
    from ..dataframe_helpers import isovar_results_to_dataframe

    if getattr(args, "library_cpm", None) is None:
        return isovar_results_to_dataframe(run_isovar_from_parsed_args(args))

    from ..variant_library_counts import VariantLibraryCounts
    from .rna_args import alignment_file_from_args, read_collector_from_args
    from .validation import CommandInputError

    collector = read_collector_from_args(args)
    with alignment_file_from_args(args) as bam:
        try:
            counts = VariantLibraryCounts.from_alignment(bam, collector, args.library_cpm)
        except ValueError as error:
            raise CommandInputError(str(error)) from error
        results = run_isovar_from_parsed_args(args, alignment_file=bam, read_collector=collector)
    return counts.add_to_dataframe(isovar_results_to_dataframe(results))


def make_parser(prog=None):
    parser = make_isovar_arg_parser(prog=prog, description=__doc__)
    parser.add_argument("--library-cpm", metavar="SAMPLE_ID",
                        help="Declare --bam a complete single-sample library and report allele "
                             "reads and fragments per million eligible reads and fragments.")
    return add_output_args(
        parser,
        filename="isovar-results.csv",
        description="Output table with one row per variant")


def run(args=None, *, prog=None):
    run_dataframe_command(make_parser(prog), isovar_results_dataframe_from_args, args)
