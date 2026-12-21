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


"""CLI argument helpers for grouping and selecting candidate protein sequences."""

from ..default_parameters import (
    MAX_PROTEIN_SEQUENCES_PER_VARIANT, SV_MAX_SCANNED_RECORDS, SV_MAX_READ_GROUPS,
    SV_MAX_QUERY_BASES, SV_TIMEOUT_SECONDS,
)

from .rna_args import alignment_file_from_args, read_collector_from_args
from .validation import (
    non_negative_int,
    positive_int,
    variant_collection_from_args,
)
from .translation_args import (
    add_protein_selection_args,
    make_translation_arg_parser,
    protein_sequence_creator_kwargs_from_args,
)


def add_protein_sequence_args(parser):
    """
    Extends an ArgumentParser instance with the following args:
        --max-protein-sequences-per-variant
        --min-protein-sequence-support-fraction
    """
    protein_sequence_group = parser.add_argument_group(
        "Protein sequences (grouping equivalent translations)")
    protein_sequence_group.add_argument(
        "--max-protein-sequences-per-variant",
        type=non_negative_int,
        default=MAX_PROTEIN_SEQUENCES_PER_VARIANT,
        help="Maximum protein sequences per variant; 0 keeps all (default %(default)s).")
    add_protein_selection_args(protein_sequence_group)
    return protein_sequence_group


def protein_sequence_creator_from_args(args):
    """
    Create ProteinSequenceCreator instance from parsed commandline arguments
    """
    from ..protein_sequence_creator import ProteinSequenceCreator

    return ProteinSequenceCreator(
        **protein_sequence_creator_kwargs_from_args(args),
        max_protein_sequences_per_variant=args.max_protein_sequences_per_variant)


def add_sv_args(parser):
    """Add optional structural-variant reconstruction arguments.

    Structural variants are supplied through the standard repeatable ``--vcf``
    option alongside small variants and partitioned automatically.
    """
    sv_group = parser.add_argument_group("Structural variants")
    sv_group.add_argument(
        "--include-sv-exploratory-orfs",
        action="store_true",
        default=False,
        help="Also emit exploratory ATG ORFs from SV RNA paths alongside annotated CDS frame transfers.")
    return add_sv_search_limits(sv_group)


def add_sv_search_limits(sv_group):
    """Share acquisition limits across SV and complex-span searches."""
    for option, description, default in (
        ("max-scanned-records", "indexed alignment records scanned", SV_MAX_SCANNED_RECORDS),
        ("max-read-groups", "sequenced segments built, grouping alternative placements", SV_MAX_READ_GROUPS),
        ("max-query-bases", "query bases in built alignment groups", SV_MAX_QUERY_BASES),
        ("timeout-seconds", "seconds of indexed RNA search (cooperative deadline)", SV_TIMEOUT_SECONDS),
    ):
        sv_group.add_argument(
            "--sv-" + option, type=positive_int,
            help=f"Maximum {description} per SV across orientations (default {default}). "
                 "Exhausted events are marked unassessed.")
    return sv_group


def sv_kwargs_from_args(args, variants=None):
    """Build optional SV reconstruction keyword overrides from parsed args."""
    options = {}
    for key in ("max_scanned_records", "max_read_groups", "max_query_bases", "timeout_seconds"):
        value = getattr(args, "sv_" + key, None)
        if value is not None:
            options[key] = value
    if getattr(args, "include_sv_exploratory_orfs", False):
        options["include_exploratory_orfs"] = True
    return dict(sv_options=options) if options else {}


def make_protein_sequences_arg_parser(**kwargs):
    """
    Parameters
    ----------
    **kwargs : dict
        Passed directly to argparse.ArgumentParser

    Creates argparse.ArgumentParser instance with all of the options
    needed to determine protein sequences from variants & RNAseq, including
    those from ``translation_args``.
    """
    parser = make_translation_arg_parser(**kwargs)
    add_protein_sequence_args(parser)
    add_sv_args(parser)
    return parser


def protein_sequences_generator_from_args(args):
    """
    Uses parsed commandline arguments to load variants and aligned
    reads and uses them to generate sequence (Variant, list of ProteinSequence)
    pairs, automatically partitioning structural variants into SV-RNA
    reconstruction alongside small variants.
    """
    protein_sequence_creator = protein_sequence_creator_from_args(args)
    variants = variant_collection_from_args(args, allow_structural=True)
    from ..variant_helpers import reconstruction_inputs

    local, sv_variants = reconstruction_inputs(variants)
    # The integrated generator handles both local and junction assembly.
    junctions = set(sv_variants)
    small_variants = tuple(v for v in local if v not in junctions)
    read_collector = read_collector_from_args(args)

    if not sv_variants:
        def _generate_small():
            with alignment_file_from_args(args) as alignment_file:
                read_evidence_gen = read_collector.read_evidence_generator(
                    variants=small_variants,
                    alignment_file=alignment_file,
                )
                yield from protein_sequence_creator.protein_sequences_from_read_evidence_generator(
                    read_evidence_gen
                )

        return _generate_small()

    from ..sv_integration import (
        extract_vcf_record_ids,
        extract_vcf_record_info,
        sv_protein_sequences_generator,
    )

    sv_kwargs = sv_kwargs_from_args(args, variants)
    sv_record_ids = extract_vcf_record_ids(variants)
    sv_record_info = extract_vcf_record_info(variants)
    sv_genome = next(
        (getattr(v, "genome", None) for v in variants if getattr(v, "genome", None) is not None),
        None,
    )

    def _generate():
        with alignment_file_from_args(args) as alignment_file:
            if small_variants:
                read_evidence_gen = read_collector.read_evidence_generator(
                    variants=small_variants,
                    alignment_file=alignment_file,
                )
                yield from protein_sequence_creator.protein_sequences_from_read_evidence_generator(
                    read_evidence_gen
                )
            yield from sv_protein_sequences_generator(
                sv_variants,
                alignment_file,
                genome=sv_genome,
                read_collector=read_collector,
                protein_sequence_creator=protein_sequence_creator,
                source=getattr(args, "bam", "rna") or "rna",
                sv_options=sv_kwargs.get("sv_options"),
                record_ids=sv_record_ids or None,
                record_info=sv_record_info or None,
            )

    return _generate()


def protein_sequences_dataframe_from_args(args):
    """
    Use parsed commandline arguments to load variants, aligned RNA reads,
    create protein sequences for each variant and generate a DataFrame
    for them all.
    """
    from ..dataframe_helpers import protein_sequences_generator_to_dataframe

    protein_sequences_generator = protein_sequences_generator_from_args(args)
    return protein_sequences_generator_to_dataframe(protein_sequences_generator)
