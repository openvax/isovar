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


def add_protein_sequence_args(parser, *, group=None):
    """
    Extends an ArgumentParser instance with the following args:
        --max-protein-sequences-per-variant
        --min-protein-sequence-support-fraction
    """
    protein_sequence_group = (
        group
        if group is not None
        else parser.add_argument_group("Protein sequences (grouping equivalent translations)")
    )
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

    return ProteinSequenceCreator(**protein_sequence_creator_kwargs_from_args(args))


def add_sv_args(parser, *, group=None, include_sv_review=False):
    """Add optional structural-variant reconstruction arguments.

    Structural variants are supplied through the standard repeatable ``--vcf``
    option alongside small variants and partitioned automatically.
    """
    sv_group = group if group is not None else parser.add_argument_group("Structural variants")
    if include_sv_review:
        sv_group.add_argument(
            "--sv-review",
            action="store_true",
            help="Report SV paths with an unresolved DNA effect and a directly supported coding change. "
                 "Other SVs get a status row. Shared path counts are not additive.",
        )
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
    from ..nomination_runner import (
        rescue_local_insertion_reads,
        should_attempt_indel_junction_fallback,
        should_attempt_local_insertion_rescue,
    )
    from ..variant_nomination import nominate_variants

    nominations, resolved_genome = nominate_variants(variants)
    read_collector = read_collector_from_args(args)
    sv_kwargs = sv_kwargs_from_args(args, variants)
    sv_options = sv_kwargs.get("sv_options") or {}
    rescue_oea = bool(sv_options.get("rescue_unmapped_oea", True))
    rescue_tail = bool(sv_options.get("rescue_unmapped_tail", False))

    local_nominations = tuple(n for n in nominations if n.local_variant is not None)
    junction_only = tuple(
        n for n in nominations if n.local_variant is None and n.supports_junction_reconstruction
    )

    def _generate():
        with alignment_file_from_args(args) as alignment_file:
            fallback_nominations = []
            fallback_local_evidence = {}
            if local_nominations:
                local_variants = [n.local_variant for n in local_nominations]
                for nomination, (_lv, read_evidence, activity) in zip(
                    local_nominations,
                    read_collector.read_evidence_and_activity_generator(
                        variants=local_variants,
                        alignment_file=alignment_file,
                    ),
                ):
                    local_variant = nomination.local_variant
                    assert local_variant is not None
                    proteins = protein_sequence_creator.sorted_protein_sequences_for_variant(
                        variant=local_variant,
                        read_evidence=read_evidence,
                    )
                    if (
                        not proteins
                        and (rescue_oea or rescue_tail)
                        and should_attempt_local_insertion_rescue(nomination, activity)
                    ):
                        updated_ev, _ = rescue_local_insertion_reads(
                            nomination,
                            local_variant,
                            read_evidence,
                            alignment_file,
                            genome=resolved_genome,
                            read_collector=read_collector,
                            rescue_unmapped_oea=rescue_oea,
                            rescue_unmapped_tail=rescue_tail,
                        )
                        if updated_ev is not read_evidence:
                            read_evidence = updated_ev
                            proteins = protein_sequence_creator.sorted_protein_sequences_for_variant(
                                variant=local_variant,
                                read_evidence=read_evidence,
                            )
                    if proteins:
                        yield nomination.variant, proteins
                    elif should_attempt_indel_junction_fallback(nomination, None, activity):
                        materialized = nomination.ensure_junction_geometry()
                        if materialized is not None and materialized.supports_junction_reconstruction:
                            fallback_nominations.append(materialized)
                            fallback_local_evidence[materialized.variant] = read_evidence
                        else:
                            yield nomination.variant, []
                    else:
                        yield nomination.variant, []

            all_junction = tuple(fallback_nominations) + junction_only
            if all_junction:
                from ..nomination_runner import iter_junction_reconstructions

                for (
                    nomination,
                    variant,
                    _read_evidence,
                    protein_sequences,
                    _summary,
                    _creator,
                ) in iter_junction_reconstructions(
                    all_junction,
                    alignment_file,
                    genome=resolved_genome,
                    read_collector=read_collector,
                    protein_sequence_creator=protein_sequence_creator,
                    source=getattr(args, "bam", "rna") or "rna",
                    sv_options=sv_kwargs.get("sv_options"),
                    local_evidence=fallback_local_evidence,
                    skip_local=True,
                ):
                    yield (nomination.variant if nomination.from_literal else variant), protein_sequences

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
