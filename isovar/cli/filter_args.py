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
Common command-line arguments for filtering Isovar results
"""

from collections import OrderedDict

from ..default_parameters import DEFAULT_FILTER_THRESHOLDS
from .validation import fraction, non_negative_float, non_negative_int

def add_filter_args(parser, *, group=None, group_title="Filtering"):
    """
    Extends an ArgumentParser instance with commandline arguments related
    to filtering variants and/or their associated protein sequences.
    """
    filter_group = (
        group
        if group is not None
        else parser.add_argument_group(
            group_title,
            "Filters set the filter:* columns and passes_all_filters; they never remove rows.",
        )
    )
    filter_group.add_argument(
        "--min-alt-rna-reads",
        type=non_negative_int,
        default=DEFAULT_FILTER_THRESHOLDS["min_num_alt_reads"],
        help=(
            "Minimum number of individual RNA reads supporting the variant allele "
            "(each mate in a read pair counts as one read; default %(default)s)."
        ))

    filter_group.add_argument(
        "--min-alt-rna-fragments",
        type=non_negative_int,
        default=DEFAULT_FILTER_THRESHOLDS["min_num_alt_fragments"],
        help=(
            "Minimum number of RNA fragments (unique read-name templates) supporting "
            "the variant allele (equals --min-alt-rna-reads for single-end data; "
            "default %(default)s)."))

    filter_group.add_argument(
        "--min-alt-rna-fraction",
        type=fraction,
        default=DEFAULT_FILTER_THRESHOLDS["min_fraction_alt_fragments"],
        help=(
            "Minimum fraction of covering RNA fragments (and of RNA reads unless "
            "--min-alt-rna-read-fraction is set) supporting the variant allele "
            "(default %(default)s)."))

    filter_group.add_argument(
        "--min-alt-rna-read-fraction",
        type=fraction,
        default=None,
        help=(
            "Minimum fraction of covering individual RNA reads supporting the "
            "variant allele (default: same as --min-alt-rna-fraction)."))

    filter_group.add_argument(
        "--min-ratio-alt-to-other-fragments",
        type=non_negative_float,
        default=DEFAULT_FILTER_THRESHOLDS["min_ratio_alt_to_other_fragments"],
        help=(
            "Minimum ratio of variant-supporting RNA fragments to other "
            "non-reference-allele fragments at multi-allelic loci "
            "(default %(default)s)."))
    return filter_group


def filter_threshold_dict_from_args(args):
    """
    Apply CLI overrides to a fresh copy of the Python API's default filters.
    Names use the {min|max}_{Isovar property} convention.

    Returns OrderedDict
    """
    d = OrderedDict(DEFAULT_FILTER_THRESHOLDS)
    read_fraction = getattr(args, "min_alt_rna_read_fraction", None)
    d["min_ratio_alt_to_other_fragments"] = args.min_ratio_alt_to_other_fragments
    d["min_fraction_alt_fragments"] = args.min_alt_rna_fraction
    d["min_fraction_alt_reads"] = (
        args.min_alt_rna_fraction if read_fraction is None else read_fraction
    )
    d["min_num_alt_fragments"] = args.min_alt_rna_fragments
    d["min_num_alt_reads"] = args.min_alt_rna_reads
    return d
