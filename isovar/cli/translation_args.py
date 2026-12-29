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
Common command-line arguments for all Isovar commands which translate
cDNA into protein sequences.
"""

from ..default_parameters import (
    PROTEIN_SEQUENCE_DEFAULTS,
    MIN_TRANSCRIPT_PREFIX_LENGTH,
    MAX_REFERENCE_TRANSCRIPT_MISMATCHES,
    COUNT_MISMATCHES_AFTER_VARIANT,
    PROTEIN_SEQUENCE_PREFERENCE,
    PROTEIN_CONTEXT_PEPTIDE_LENGTH,
    PROTEIN_SEQUENCE_LENGTH,
    MIN_PROTEIN_SEQUENCE_SUPPORT_FRACTION,
)
from .validation import fraction, non_negative_int, positive_int
from .variant_sequences_args import make_variant_sequences_arg_parser

def add_translation_args(parser, *, group=None):
    translation_group = (
        group
        if group is not None
        else parser.add_argument_group("Translation from cDNA to protein sequence")
    )

    translation_group.add_argument(
        "--protein-sequence-length",
        default=None,
        type=positive_int,
        help="Requested translated context length; default is 2 * protein-context-peptide-length - 1 "
             "(%s with the default peptide length)." % PROTEIN_SEQUENCE_LENGTH)

    translation_group.add_argument(
        "--protein-sequence-preference", choices=("balanced", "support", "context"),
        default=PROTEIN_SEQUENCE_PREFERENCE,
        help="Balance vaccine context within an RNA support budget, prioritize support, "
             "or prioritize context (default %(default)s).")
    translation_group.add_argument(
        "--protein-context-peptide-length", type=positive_int, default=None,
        help="Peptide size for counting mutation-containing windows (default %s)."
             % PROTEIN_CONTEXT_PEPTIDE_LENGTH)

    translation_group.add_argument(
        "--max-reference-transcript-mismatches",
        type=non_negative_int,
        default=MAX_REFERENCE_TRANSCRIPT_MISMATCHES,
        help=(
            "Maximum number of mismatches between the variant sequence and a"
            " reference sequence before a candidate reading frame is ignored"
            " (default %(default)s)."))

    translation_group.add_argument(
        "--count-mismatches-after-variant",
        action="store_true",
        default=COUNT_MISMATCHES_AFTER_VARIANT,
        help="Count mismatches after the variant locus toward "
             "--max-reference-transcript-mismatches.")

    translation_group.add_argument(
        "--min-transcript-prefix-length",
        type=non_negative_int,
        default=MIN_TRANSCRIPT_PREFIX_LENGTH,
        help=(
            "Number of nucleotides before the variant we try to match against "
            "a reference transcript. Values greater than zero exclude variants "
            "near the start codon of transcripts without 5' UTRs (default %(default)s)."))

    return translation_group


def add_protein_selection_args(parser):
    """Options used only when ranking protein sequences, not individual translations."""
    parser.add_argument(
        "--min-protein-sequence-support-fraction", type=fraction,
        default=MIN_PROTEIN_SEQUENCE_SUPPORT_FRACTION,
        help="Balanced: fraction of best candidate's compatible read-name support (default %(default)s, not per-base depth). "
             "Use --min-variant-sequence-coverage for the independent absolute per-base floor.")


def reconstruction_kwargs_from_args(args):
    """Return explicit ProteinSequenceCreator keywords, preserving zero and False."""
    options = {}
    for name in PROTEIN_SEQUENCE_DEFAULTS:
        dest = "max_reference_transcript_mismatches" if name == "max_transcript_mismatches" else name
        value = getattr(args, dest, None)
        if value is not None:
            options[name] = value
    return options


def protein_sequence_creator_kwargs_from_args(args):
    """Adapt full or partial namespaces, including the legacy vaccine size."""
    options = reconstruction_kwargs_from_args(args)
    vaccine_length = getattr(args, "vaccine_peptide_length", None)
    if vaccine_length is not None:
        options.setdefault("protein_context_peptide_length", vaccine_length)
    return options


def make_translation_arg_parser(**kwargs):
    """
    Parameters
    ----------
    **kwargs : dict
        Passed directly to argparse.ArgumentParser

    Creates argparse.ArgumentParser instance with all of the options
    needed to translate each distinct cDNA sequence determined from
    variants & RNAseq, including those from ``variant_sequences_args``.
    """
    parser = make_variant_sequences_arg_parser(**kwargs)
    add_translation_args(parser)
    return parser
