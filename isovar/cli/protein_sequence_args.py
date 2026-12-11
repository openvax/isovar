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

from ..default_parameters import MAX_PROTEIN_SEQUENCES_PER_VARIANT

from .rna_args import alignment_file_from_args, read_collector_from_args, read_evidence_generator_from_args
from .validation import (
    CommandInputError,
    non_negative_int,
    sv_genome_from_args,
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
    """Add optional structural-variant reconstruction arguments (``--sv-vcf``)."""
    sv_group = parser.add_argument_group("Structural variants")
    sv_group.add_argument(
        "--sv-vcf",
        action="append",
        default=None,
        metavar="VCF",
        help="Optional SV VCF (e.g. Manta somaticSV.vcf.gz) to reconstruct from the same "
             "--bam via SV-RNA assembly and emit in the unified output (may be repeated).")
    sv_group.add_argument(
        "--sv-source-profile",
        choices=("standard", "colo829_paulin_paz_v2", "hcc1395_svscope_2026"),
        default="standard",
        help="SV VCF interpretation profile passed to read_sv_source (default: %(default)s).")
    sv_group.add_argument(
        "--include-sv-exploratory-orfs",
        action="store_true",
        default=False,
        help="Also emit exploratory ATG ORFs from SV RNA paths alongside annotated CDS frame transfers.")
    return sv_group


def sv_kwargs_from_args(args, variants):
    """Build keyword arguments for SV reconstruction when ``--sv-vcf`` is supplied."""
    sv_vcfs = getattr(args, "sv_vcf", None)
    if not sv_vcfs:
        return {}
    sv_genome = sv_genome_from_args(args, variants)
    if sv_genome is None:
        raise CommandInputError(
            "--sv-vcf requires a reference genome (pass --genome or supply small variants with --vcf)"
        )
    sv_options = {}
    if getattr(args, "include_sv_exploratory_orfs", False):
        sv_options["include_exploratory_orfs"] = True
    return dict(
        sv_variants=list(sv_vcfs),
        sv_source_profile=getattr(args, "sv_source_profile", "standard"),
        sv_genome=sv_genome,
        sv_options=sv_options or None,
    )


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
    pairs, optionally including SV-RNA translations when ``--sv-vcf`` is given.
    """
    sv_vcfs = getattr(args, "sv_vcf", None)
    protein_sequence_creator = protein_sequence_creator_from_args(args)
    if not sv_vcfs:
        read_evidence_generator = read_evidence_generator_from_args(args)
        return protein_sequence_creator.protein_sequences_from_read_evidence_generator(
            read_evidence_generator
        )

    from ..sv_integration import sv_protein_sequences_generator

    variants = variant_collection_from_args(args)
    sv_kwargs = sv_kwargs_from_args(args, variants)
    read_collector = read_collector_from_args(args)

    def _generate():
        with alignment_file_from_args(args) as alignment_file:
            if len(variants):
                read_evidence_gen = read_collector.read_evidence_generator(
                    variants=variants,
                    alignment_file=alignment_file,
                )
                yield from protein_sequence_creator.protein_sequences_from_read_evidence_generator(
                    read_evidence_gen
                )
            yield from sv_protein_sequences_generator(
                sv_kwargs["sv_variants"],
                alignment_file,
                genome=sv_kwargs["sv_genome"],
                sv_source_profile=sv_kwargs["sv_source_profile"],
                read_collector=read_collector,
                protein_sequence_creator=protein_sequence_creator,
                source=getattr(args, "bam", "rna") or "rna",
                sv_options=sv_kwargs["sv_options"],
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
