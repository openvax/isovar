# Copyright (c) 2019. Mount Sinai School of Medicine
#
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
IsovarResult is a collection of all information gathered about a variant
and any protein sequences which were successfully translated for it.
"""

from collections import OrderedDict
from itertools import chain

from functools import cached_property

from varcode import as_literal_variant
from varcode.effects import Failure
from varcode.errors import InvalidContigError

from .common import safediv
from .alignment_score import alignment_score
from .default_parameters import SV_BREAKPOINT_WINDOW
from .effect_prediction import effect_outcomes, effect_protein_comparisons, has_mutant_protein_sequence
from .protein_differences import (
    format_protein_differences,
    summarize_protein_differences,
)
from .protein_sequence_helpers import distinct_reading_frame_protein_sequences
from .read_identity import count_reads, fragment_ids
from .variant_helpers import (
    interbase_range_affected_by_variant_on_transcript,
    same_biological_allele,
    variant_allele_key,
)
from .variant_initiation import INITIATION_COLUMNS, initiation_columns, protein_initiation


def _equivalent_indel_placements(reference, mutant):
    """How far a length-changing edit can slide without changing ``mutant``.

    A deletion of ``k`` residues at ``x`` is equivalent at every ``x`` where
    ``reference[:x] == mutant[:x]`` and ``reference[x + k:] == mutant[x:]``;
    insertions likewise. Equal-length changes and frameshifts don't slide.
    """
    if reference is None or len(reference) == len(mutant):
        return 0
    shorter = min(len(reference), len(mutant))
    prefix = next((i for i in range(shorter) if reference[i] != mutant[i]), shorter)
    suffix = next((i for i in range(shorter) if reference[-1 - i] != mutant[-1 - i]), shorter)
    return max(0, prefix + suffix - shorter)


def _positional_mismatches(protein, sequence, start):
    """Residues of ``protein`` that differ from ``sequence`` placed at ``start``."""
    return sum(start + i < 0 or start + i >= len(sequence) or sequence[start + i] != aa
               for i, aa in enumerate(protein))


class IsovarResult:
    """
    This object represents all information gathered about a variant,
    which includes the AlleleReads supporting any allele at this variant's
    locus and any protein sequences generated from an alt-allele cDNA
    assembly.
    """

    # Results pickled before 1.38.0 lack this field; they have none.
    germline_read_evidence = {}
    phasing_settings = None
    # Older results were not assessed for unframed RNA, ncORFs, or SVs.
    rna_assessment = None
    rna_fetch_skip_reason = None
    nc_orf_result = None
    sv_rna_result = None
    sample_id = None
    library_ids = None
    library_counts = None
    normal_rna = None
    dna_predicted_effect = None
    varcode_effects = None

    # Varcode effect properties exported with a "predicted_effect_" prefix.
    _PREDICTED_EFFECT_FIELDS = (
        "gene_name",
        "gene_id",
        "transcript_id",
        "transcript_name",
        "modifies_protein_sequence",
        "original_protein_sequence",
        "aa_mutation_start_offset",
        "aa_mutation_end_offset",
        "mutant_protein_sequence",
    )

    # Record column names paired with fields of the top ProteinSequence.
    _PROTEIN_SEQUENCE_FIELDS = (
        ("protein_sequence", "amino_acids"),
        ("protein_sequence_ends_with_stop_codon", "ends_with_stop_codon"),
        ("protein_sequence_gene_names", "gene_names"),
        ("protein_sequence_gene_ids", "gene_ids"),
        ("protein_sequence_transcript_names", "transcript_names"),
        ("protein_sequence_transcript_ids", "transcript_ids"),
    )

    # Logical column order for numeric and boolean summary properties in
    # to_record() / record_columns(), replacing alphabetical dir(cls) ordering.
    RECORD_PROPERTY_NAMES = (
        # Locus read and fragment counts
        "num_total_reads",
        "num_alt_reads",
        "num_ref_reads",
        "num_other_reads",
        "num_total_fragments",
        "num_alt_fragments",
        "num_ref_fragments",
        "num_other_fragments",
        # Locus allele fractions
        "fraction_alt_reads",
        "fraction_ref_reads",
        "fraction_other_reads",
        "fraction_alt_fragments",
        "fraction_ref_fragments",
        "fraction_other_fragments",
        # Locus allele ratios
        "ratio_alt_to_other_reads",
        "ratio_other_to_alt_reads",
        "ratio_ref_to_other_reads",
        "ratio_other_to_ref_reads",
        "ratio_alt_to_other_fragments",
        "ratio_other_to_alt_fragments",
        "ratio_ref_to_other_fragments",
        "ratio_other_to_ref_fragments",
        # Overlapping annotation counts
        "num_overlapping_genes",
        "num_overlapping_coding_genes",
        "num_overlapping_transcripts",
        "num_overlapping_coding_transcripts",
        # Reconstructed protein support and counts
        "num_protein_sequences",
        "num_reads_supporting_top_protein_sequence",
        "num_fragments_supporting_top_protein_sequence",
        "num_translations_from_top_protein_sequence",
        "num_cdna_sequences_from_top_protein_sequence",
        "num_genes_from_top_protein_sequence",
        "num_genes_from_protein_sequences",
        "num_transcripts_from_top_protein_sequence",
        "num_transcripts_from_protein_sequences",
        # Mutation, mismatch, edit and phasing counts
        "num_mutant_amino_acids_in_protein_sequence",
        "num_amino_acid_mismatches_from_predicted_effect",
        "num_amino_acid_mismatches_from_reference",
        "num_cdna_mismatches_in_top_protein_sequence",
        "num_cdna_mismatches_before_variant_in_top_protein_sequence",
        "num_cdna_mismatches_after_variant_in_top_protein_sequence",
        "num_co_somatic_variants_in_top_protein_sequence",
        "num_germline_variants_in_top_protein_sequence",
        "num_unexplained_edits_in_top_protein_sequence",
        "num_phased_variants_from_reads",
        "num_phased_variants_in_protein_sequence",
        # Boolean presence flags
        "has_protein_changing_predicted_effect",
        "has_reference_protein_sequence_from_predicted_effect",
        "has_mutant_protein_sequence_from_predicted_effect",
        "has_mutant_protein_sequence_from_rna",
        "has_rna_resolved_protein_change",
    )

    def __init__(
            self,
            variant,
            read_evidence,
            predicted_effect,
            sorted_protein_sequences=None,
            filter_values=None,
            phased_variants_in_supporting_reads=None,
            phased_variants_in_protein_sequence=None,
            phase_group_from_supporting_reads=None,
            phase_group_from_protein_sequence=None,
            protein_sequence_settings=None,
            germline_read_evidence=None,
            phasing_settings=None,
            rna_assessment=None,
            nc_orf_result=None,
            sv_rna_result=None,
            sample_id=None,
            library_ids=None,
            library_counts=None,
            _predicted_effect_loader=None,
            normal_rna=None,
            dna_predicted_effect=None,
            varcode_effects=None,
            rna_fetch_skip_reason=None):
        """
        Parameters
        ----------
        variant : varcode.Variant
            Somatic mutation.

        read_evidence : ReadEvidence
            Reads grouped by allele at the locus of this variant.

        predicted_effect : varcode effect
            Top predicted impact on protein sequence from DNA.

        sorted_protein_sequences : list of ProteinSequence
            Protein sequences sorted by degree of support.

        filter_values : OrderedDict
            Dictionary from names of filters to whether this IsovarResult
            passed that filter.

        phased_variants_in_supporting_reads : set of varcode.Variant
            Other somatic variants which directly share enough alt-read support
            with the variant associated with this IsovarResult.

        phased_variants_in_protein_sequence : set of varcode.Variant
            Other somatic variants which directly share enough protein-
            sequence-supporting reads with the variant associated with this
            IsovarResult.

        phase_group_from_supporting_reads : PhaseGroup or None
            Explicit phasing component inferred from all RNA reads supporting
            this variant. This group may contain variants which are only
            transitively connected through other variants. Read-only groups do
            not necessarily carry assembled cDNA or transcript metadata.

        phase_group_from_protein_sequence : PhaseGroup or None
            Explicit phasing component inferred from reads used to construct the
            top protein sequence for this variant. This group may contain
            variants which are only transitively connected through other
            variants. When available, this group also carries directly observed
            cDNA, protein, and transcript metadata from the assembled protein
            sequences in the group.

        protein_sequence_settings : dict or None
            ``ProteinSequenceCreator.settings()`` of the creator that produced
            `sorted_protein_sequences`, recorded by `run_isovar`. None when
            unknown, as for a result built by hand.

        rna_fetch_skip_reason : str or None
            Reason RNA was left unassessed. Empty read lists on skipped rows
            do not measure coverage.

        rna_assessment : VariantReadAssessment or None
            Observed ALT RNA, including unframed paths and explicit frame states.
            None means not assessed, including results from older versions.

        phasing_settings : dict or None
            Error calibration and thresholds used for phase annotation. Retained
            when cloning/pickling so downstream read-phasing adapters inherit them.

        germline_read_evidence : dict or None
            For each matched germline variant
            (``run_isovar(germline_variants=...)``) that this variant's alt
            reads cover, its ReadEvidence from the fragments carrying this
            variant's alt allele, for telling cis from trans.
        """
        self.rna_assessment = rna_assessment
        self.rna_fetch_skip_reason = rna_fetch_skip_reason
        self.nc_orf_result = nc_orf_result
        self.sv_rna_result = sv_rna_result
        self.sample_id = sample_id
        if library_ids is not None:
            if isinstance(library_ids, (str, bytes)):
                raise ValueError(
                    f"library_ids must be a sequence of strings, not a single string: {library_ids!r}"
                )
            self.library_ids = tuple(library_ids)
        else:
            self.library_ids = None
        self.library_counts = library_counts
        self.normal_rna = normal_rna
        self.dna_predicted_effect = dna_predicted_effect
        self.varcode_effects = varcode_effects
        self.phasing_settings = phasing_settings
        self.variant = variant
        self.read_evidence = read_evidence
        self._predicted_effect = predicted_effect
        self._predicted_effect_loader = _predicted_effect_loader

        if sorted_protein_sequences is None:
            sorted_protein_sequences = []

        self.sorted_protein_sequences = sorted_protein_sequences

        if filter_values is None:
            self.filter_values = OrderedDict()
        elif hasattr(filter_values, "_rebind"):
            self.filter_values = filter_values._rebind(self)
        else:
            self.filter_values = filter_values

        if phased_variants_in_supporting_reads is None:
            self.phased_variants_in_supporting_reads = set()
        else:
            self.phased_variants_in_supporting_reads = \
                phased_variants_in_supporting_reads

        if phased_variants_in_protein_sequence is None:
            self.phased_variants_in_protein_sequence = set()
        else:
            self.phased_variants_in_protein_sequence = \
                phased_variants_in_protein_sequence

        self.phase_group_from_supporting_reads = phase_group_from_supporting_reads
        self.phase_group_from_protein_sequence = phase_group_from_protein_sequence
        self.protein_sequence_settings = protein_sequence_settings
        self.germline_read_evidence = {} if germline_read_evidence is None else germline_read_evidence

    @property
    def _has_deferred_predicted_effect(self):
        return getattr(self, "_predicted_effect_loader", None) is not None

    @property
    def predicted_effect(self):
        """Top predicted impact on protein sequence from DNA (resolved lazily if deferred)."""
        loader = getattr(self, "_predicted_effect_loader", None)
        if loader is not None:
            effect = loader()
            self._predicted_effect = effect
            self._predicted_effect_loader = None
            return effect
        if "_predicted_effect" in self.__dict__:
            return self.__dict__["_predicted_effect"]
        return self.__dict__.get("predicted_effect")

    @predicted_effect.setter
    def predicted_effect(self, value):
        self._predicted_effect = value
        self._predicted_effect_loader = None
        self.__dict__.pop("predicted_effect", None)

    @property
    def original_dna_predicted_effect(self):
        """Top Varcode effect selected from DNA before any RNA-phase refinement."""
        if self.dna_predicted_effect is not None:
            return self.dna_predicted_effect
        return self.predicted_effect

    @property
    def predicted_effect_stage(self):
        """Whether ``predicted_effect`` is from DNA (``'dna'``) or RNA phasing (``'rna_phase_refined'``)."""
        if self.dna_predicted_effect is not None:
            return "rna_phase_refined"
        if self._predicted_effect is not None or self._has_deferred_predicted_effect:
            return "dna"
        return None

    @property
    def allele_key(self):
        """Representation-independent canonical allele key for ``self.variant``, or ``None``."""
        return variant_allele_key(self.variant)

    @property
    def fields(self):
        """
        List of field names used to construct an IsovarResult instance.
        """
        return [
            "variant",
            "predicted_effect",
            "read_evidence",
            "sorted_protein_sequences",
            "filter_values",
            "phased_variants_in_supporting_reads",
            "phased_variants_in_protein_sequence",
            "phase_group_from_supporting_reads",
            "phase_group_from_protein_sequence",
            "protein_sequence_settings",
            "germline_read_evidence",
            "phasing_settings",
            "rna_assessment",
            "rna_fetch_skip_reason",
            "nc_orf_result",
            "sv_rna_result",
            "sample_id",
            "library_ids",
            "library_counts",
            "normal_rna",
            "dna_predicted_effect",
            "varcode_effects",
        ]

    @property
    def nc_orf_protein_candidates(self):
        """Return amino-acid-changing ncORF protein candidates from ``nc_orf_result``."""
        if not self.nc_orf_result:
            return ()
        inner = self.nc_orf_result.get("result")
        if not inner:
            return ()
        return tuple(
            cand
            for cand in inner.get("protein_candidates", ())
            if cand.get("focal_amino_acid_change")
            or cand.get("annotation_comparison", {}).get("status") == "amino_acid_divergent"
        )

    def reference_completion_hypotheses(
        self,
        *,
        include_already_complete=True,
        terminal_anchor_bases=3,
    ):
        """Return explicit, separate reference-completion hypotheses for this result.

        Never modifies ``sorted_protein_sequences`` or observed RNA support.
        """
        from .reference_completion import reference_completion_hypotheses

        return reference_completion_hypotheses(
            self,
            include_already_complete=include_already_complete,
            terminal_anchor_bases=terminal_anchor_bases,
        )

    def __str__(self):
        field_strings = ["%s=%s" % (k, v) for (k, v) in self.to_dict().items()]
        return "%s(%s)" % (
            self.__class__.__name__,
            ", ".join(field_strings)
        )

    def __eq__(self, other):
        for field_name in self.fields:
            my_value = getattr(self, field_name)
            other_value = getattr(other, field_name)
            if my_value is None and other_value is not None:
                return False
            elif other_value is None and my_value is not None:
                return False
            elif my_value != other_value:
                return False
        return True

    def __repr__(self):
        return str(self)

    def to_dict(self):
        """
        Dictionary representation of fields used to construct this IsovarResult

        Returns dict
        """
        optional_omit_when_none = {"normal_rna", "dna_predicted_effect", "varcode_effects", "rna_fetch_skip_reason"}
        return OrderedDict([
            (k, getattr(self, k))
            for k in self.fields
            if k not in optional_omit_when_none or getattr(self, k) is not None
        ])

    def clone_with_updates(self, **kwargs):
        """
        Create a copy of this IsovarResult object including any new
        parameters in `kwargs`.

        Returns IsovarResult
        """
        for field_name in self.fields:
            if field_name not in kwargs:
                if field_name == "predicted_effect" and self._has_deferred_predicted_effect:
                    kwargs["predicted_effect"] = None
                    kwargs["_predicted_effect_loader"] = self._predicted_effect_loader
                else:
                    kwargs[field_name] = getattr(self, field_name)
        return IsovarResult(**kwargs)

    def clone(self):
        """
        Make a copy of this IsovarResult without updating any fields.

        Returns IsovarResult
        """
        return self.clone_with_updates()

    def to_record(self):
        """
        Create an OrderedDict of essential information from
        this IsovarResult to be used for building a DataFrame across
        variants.

        Returns OrderedDict
        """
        d = OrderedDict([
            ("variant", self.variant.short_description),
            ("chr", self.variant.original_contig),
            ("pos", self.variant.original_start),
            ("ref", self.variant.original_ref),
            ("alt", self.variant.original_alt),
        ])
        # A retained scaffold can have RNA observations even if the
        # annotation dataset has no such contig. Keep zero for a successful
        # lookup with no overlaps, and missing values for a failed lookup.
        overlap_counts = ("num_overlapping_genes", "num_overlapping_coding_genes",
                          "num_overlapping_transcripts", "num_overlapping_coding_transcripts")
        annotation_status = "available"
        try:
            # Serialize each pair from the same ordered genes. The public
            # overlapping_gene_ids() set has no positional correspondence.
            genes = self.overlapping_genes(only_coding=False)
            coding = [g for g in genes if g.is_protein_coding]
            overlaps = dict(
                overlapping_gene_names=";".join(g.name for g in genes),
                overlapping_gene_ids=";".join(g.id for g in genes),
                overlapping_coding_gene_names=";".join(g.name for g in coding),
                overlapping_coding_gene_ids=";".join(g.id for g in coding),
            )
            counts = {key: getattr(self, key) for key in overlap_counts}
        except InvalidContigError:
            if self.sv_rna_result is None and not isinstance(self.predicted_effect, Failure):
                raise
            annotation_status = "unavailable_contig"
            overlaps = dict.fromkeys(("overlapping_gene_names", "overlapping_gene_ids",
                                      "overlapping_coding_gene_names", "overlapping_coding_gene_ids"))
            counts = dict.fromkeys(overlap_counts)
        d.update(overlaps)
        for key in self.record_property_names():
            d[key] = counts[key] if key in counts else getattr(self, key)

        ########################################################################
        # predicted protein changes without looking at RNA reads
        ########################################################################
        effect = self.predicted_effect

        d["predicted_effect"] = getattr(effect, "short_description", None)
        d["predicted_effect_class"] = type(effect).__name__ if effect is not None else None
        d["predicted_effect_modifies_protein_sequence"] = \
            self.predicted_effect_modifies_protein_sequence

        for field_name in self._PREDICTED_EFFECT_FIELDS:
            # store effect fields with prefix 'predicted_effect_' and use
            # getattr in case the field is not available for all effects
            d["predicted_effect_%s" % field_name] = getattr(
                effect,
                field_name,
                None)

        interval = self.predicted_mutant_protein_interval
        d["predicted_mutant_protein_start_idx"] = interval[0] if interval is not None else None
        d["predicted_mutant_protein_end_idx"] = interval[1] if interval is not None else None

        ########################################################################
        # get the top protein sequence, if one exists
        ########################################################################
        protein_sequence = self.top_protein_sequence

        for (name, protein_sequence_field) in self._PROTEIN_SEQUENCE_FIELDS:
            value = getattr(protein_sequence, protein_sequence_field, None)
            if isinstance(value, (list, set, tuple)):
                value = ";".join(value)
            d[name] = value
        d["protein_sequence_mutation_start_idx"] = \
            self.protein_sequence_mutation_start_idx
        d["protein_sequence_mutation_end_idx"] = \
            self.protein_sequence_mutation_end_idx
        d["num_mutant_amino_acids_in_protein_sequence"] = \
            self.num_mutant_amino_acids_in_protein_sequence

        d["trimmed_predicted_mutant_protein_sequence"] = self.trimmed_predicted_mutant_protein_sequence
        d["trimmed_reference_protein_sequence"] = self.trimmed_reference_protein_sequence
        d["protein_sequence_contains_mutation"] = self.protein_sequence_contains_mutation
        d["protein_sequence_contains_deletion"] = self.protein_sequence_contains_deletion
        d["protein_sequence_matches_predicted_mutation_effect"] = \
            self.protein_sequence_matches_predicted_mutation_effect
        diff_summary = self.top_protein_differences
        d["top_protein_difference_causes"] = (
            ";".join(diff_summary["causes_present"]) if diff_summary is not None else None
        )
        d["top_protein_difference_interactions"] = (
            ";".join(diff_summary["interactions_present"]) if diff_summary is not None else None
        )
        d["top_protein_differences"] = (
            format_protein_differences(diff_summary) if diff_summary is not None else None
        )
        d.update(initiation_columns(protein_initiation(self.top_protein_sequence)))

        ########################################################################
        # filters
        ########################################################################
        if self.rna_fetch_skip_reason is not None:
            d["rna_fetch_skip_reason"] = self.rna_fetch_skip_reason
        if self.normal_rna is not None:
            d.update(self.normal_rna.to_record())
        if self.sv_rna_result is not None:
            d["sv_event_id"] = self.sv_rna_result.get("event_id")
            d["sv_annotation_status"] = annotation_status
            d["sv_rna_budget_exceeded"] = self.sv_rna_result.get("budget_exceeded")
            d["sv_rna_coding_status"] = self.rna_resolved_coding_status
        for filter_name, filter_value in self.filter_values.items():
            d["filter:%s" % filter_name] = filter_value
        d["passes_all_filters"] = self.passes_all_filters
        return d

    @classmethod
    def record_property_names(cls):
        """Return numeric and boolean record property names in logical order.

        Any additional ``num_``, ``fraction_``, ``ratio_`` or ``has_`` properties
        defined on subclasses are appended deterministically so none are omitted.
        """
        ordered = [name for name in cls.RECORD_PROPERTY_NAMES if hasattr(cls, name)]
        seen = set(ordered)
        names = dir(cls)
        extra_numeric = [
            key for key in names
            if key not in seen and key.startswith(("num_", "fraction_", "ratio_"))
        ]
        extra_flags = [
            key for key in names
            if key not in seen and key.startswith("has_")
        ]
        return ordered + extra_numeric + extra_flags

    @classmethod
    def record_columns(cls):
        """Columns of ``to_record`` other than per-filter ``filter:`` columns."""
        columns = (
            ["variant", "chr", "pos", "ref", "alt",
             "overlapping_gene_names", "overlapping_gene_ids",
             "overlapping_coding_gene_names", "overlapping_coding_gene_ids"]
            + cls.record_property_names()
            + ["predicted_effect", "predicted_effect_class",
               "predicted_effect_modifies_protein_sequence"]
            + ["predicted_effect_" + name for name in cls._PREDICTED_EFFECT_FIELDS]
            + ["predicted_mutant_protein_start_idx", "predicted_mutant_protein_end_idx"]
            + [name for name, _ in cls._PROTEIN_SEQUENCE_FIELDS]
            + ["protein_sequence_mutation_start_idx", "protein_sequence_mutation_end_idx",
               "num_mutant_amino_acids_in_protein_sequence",
               "trimmed_predicted_mutant_protein_sequence", "trimmed_reference_protein_sequence",
               "protein_sequence_contains_mutation", "protein_sequence_contains_deletion",
               "protein_sequence_matches_predicted_mutation_effect",
               "top_protein_difference_causes", "top_protein_difference_interactions",
               "top_protein_differences", *INITIATION_COLUMNS, "passes_all_filters"])
        # A repeated key keeps its first position, as in to_record's dictionary.
        return list(dict.fromkeys(columns))

    @cached_property
    def passes_all_filters(self):
        """
        Does this IsovarResult have True for all the filter values in
        self.filter_values?
        """
        if len(self.filter_values) == 0:
            return True
        all_pass = getattr(self.filter_values, "all_pass", None)
        if all_pass is not None:
            return all_pass()
        return all(list(self.filter_values.values()))

    @cached_property
    def top_gene_name(self):
        """
        If there is a single best gene name associated with this IsovarResult's
        mutation, then return that gene name. Otherwise return all overlapping
        gene names.

        Returns
        -------
        str
        """
        if self.top_protein_sequence is not None:
            return self.top_protein_sequence.gene_name

        # if no protein sequence was determined from the RNA,
        # see if the top predicted effect is associated with a gene
        gene_name = getattr(self.predicted_effect, "gene_name", None)
        if gene_name:
            return gene_name
        else:
            # if nothing about the gene can be guessed from the predicted
            # effect, then use all overlapping gene names
            return ";".join(
                self.overlapping_gene_names(only_coding=False))

    @cached_property
    def top_protein_sequence(self):
        """
        If any protein sequences were assembled for this variant then
        return the first according to the configured protein selection
        policy. By default this balances mutation-containing peptide
        context with compatible RNA support; it is not necessarily the
        candidate with the highest read-name count.

        Returns ProteinSequence or None
        """
        if len(self.sorted_protein_sequences) > 0:
            return self.sorted_protein_sequences[0]
        else:
            return None

    @cached_property
    def distinct_reading_frame_protein_sequences(self):
        """Top-ranked protein sequence per distinct coding reading frame.

        For ordinary single-frame loci this contains at most
        ``[self.top_protein_sequence]``. For multi-reading-frame coding loci
        (such as ``CDKN2A`` ``p16INK4a`` / ``p14ARF``), returns the
        highest-ranked mutant representative for each distinct expressed coding
        reading frame in ``self.sorted_protein_sequences``.

        Returns list of ProteinSequence
        """
        return distinct_reading_frame_protein_sequences(self.sorted_protein_sequences)

    @cached_property
    def protein_sequence_mutation_start_idx(self):
        """
        Interbase start coordinate for mutated amino acids in top protein
        sequence.

        Returns
        -------
        int or None
        """
        if self.has_mutant_protein_sequence_from_rna:
            return self.top_protein_sequence.mutation_start_idx
        else:
            return None

    @cached_property
    def protein_sequence_mutation_end_idx(self):
        """
        Interbase end coordinate for mutated amino acids in top protein
        sequence.

        Returns
        -------
        int or None
        """
        if self.has_mutant_protein_sequence_from_rna:
            return self.top_protein_sequence.mutation_end_idx
        else:
            return None

    @cached_property
    def predicted_mutant_protein_interval(self) -> tuple[int, int] | None:
        """Return the interval shared by all predicted mutant products, if known.

        Coordinates are zero-based and end-exclusive in the full mutant
        protein. Every retained outcome must supply the same sequence and
        interval. Equal offsets at a deletion describe a known junction.
        """
        common = None
        for effect, _, mutant in effect_protein_comparisons(self.predicted_effect):
            start = getattr(effect, "aa_mutation_start_offset", None)
            end = getattr(effect, "aa_mutation_end_offset", None)
            if mutant is None or start is None or end is None or not 0 <= start <= end <= len(mutant):
                return None
            candidate = (mutant, start, end)
            if common is not None and common != candidate:
                return None
            common = candidate
        return None if common is None else common[1:]

    @cached_property
    def predicted_effect_modifies_protein_sequence(self):
        """
        Does the selected comparison change its baseline protein sequence?

        This is the selected effect's own flag, not an aggregate over its
        alternatives. ``None`` means unresolved; candidate availability and
        RNA agreement are reported separately.

        Returns bool or None
        """
        if self.predicted_effect is None:
            return None
        return self.predicted_effect.modifies_protein_sequence

    @cached_property
    def has_protein_changing_predicted_effect(self) -> bool | None:
        """Whether any retained comparison predicts a protein change.

        True requires a changed candidate. Otherwise an unresolved candidate
        gives None; False requires every terminal comparison to be unchanged.
        This aggregate is used by the default filter, while
        ``predicted_effect_modifies_protein_sequence`` describes the selected
        comparison only. RNA support and sequence agreement remain separate.
        """
        statuses = [getattr(effect, "modifies_protein_sequence", None)
                    for effect in effect_outcomes(self.predicted_effect)]
        if True in statuses:
            return True
        return None if not statuses or None in statuses else False

    @cached_property
    def num_cdna_mismatches_in_top_protein_sequence(self):
        """
        How many nucleotide positions aside from the variant location don't
        match the reference transcript sequence in the cDNA sequence used
        to translate the top protein sequence. When multiple cDNA sequences
        were used then take the min across them.

        Returns int
        """
        if self.top_protein_sequence is None:
            return None
        return self.top_protein_sequence.num_mismatches

    @cached_property
    def num_cdna_mismatches_before_variant_in_top_protein_sequence(self):
        """
        How many nucleotide positions before the variant location don't
        match the reference transcript sequence in the cDNA sequence used
        to translate the top protein sequence. When multiple cDNA sequences
        were used then take the min across them.

        Returns int
        """
        if self.top_protein_sequence is None:
            return None
        return self.top_protein_sequence.num_mismatches_before_variant

    @cached_property
    def num_cdna_mismatches_after_variant_in_top_protein_sequence(self):
        """
        How many nucleotide positions after the variant location don't
        match the reference transcript sequence in the cDNA sequence used
        to translate the top protein sequence. When multiple cDNA sequences
        were used then take the min across them.

        Returns int
        """
        if self.top_protein_sequence is None:
            return None
        return self.top_protein_sequence.num_mismatches_after_variant

    @cached_property
    def num_reads_supporting_top_protein_sequence(self):
        """
        How many reads support the assembled protein sequence?

        Returns int
        """
        if self.top_protein_sequence is None:
            return 0
        return self.top_protein_sequence.num_supporting_reads

    @cached_property
    def num_fragments_supporting_top_protein_sequence(self):
        """
        How many fragments (read-group-scoped read names) support the
        assembled protein sequence?

        Returns int
        """
        if self.top_protein_sequence is None:
            return 0
        return self.top_protein_sequence.num_supporting_fragments

    @cached_property
    def num_translations_from_top_protein_sequence(self):
        """
        How many distinct translations were used to create the top
        protein sequence? These can arise either from different cDNA sequences
        or different reading frames.

        Returns int
        """
        if self.top_protein_sequence is None:
            return 0
        return len(self.top_protein_sequence.translations)

    @cached_property
    def num_cdna_sequences_from_top_protein_sequence(self):
        """
        How many distinct cDNA sequences were used to create the top
        protein sequence?

        Returns int
        """
        if self.top_protein_sequence is None:
            return 0
        return self.top_protein_sequence.num_cdna_sequences

    def _literal_variant_for_offset(self, variant):
        """Return a literal ``Variant`` for cDNA offset calculations, or ``None``."""
        if not getattr(variant, "is_structural", False):
            return variant
        if same_biological_allele(variant, self.variant) and self.top_protein_sequence is not None:
            for translation in getattr(self.top_protein_sequence, "translations", ()):
                context = getattr(translation, "reference_context", None)
                candidate = getattr(context, "variant", None)
                if candidate is not None and not getattr(candidate, "is_structural", False):
                    return candidate
        try:
            return as_literal_variant(variant, max_ref_bases=SV_BREAKPOINT_WINDOW)
        except Exception:
            return None

    def _genomic_variant_aa_offset(self, effect):
        """Return ``self.variant``'s 0-based coding codon index on ``effect.transcript``.

        Varcode shifts ``effect.aa_mutation_start_offset`` 3' past unchanged
        amino acids in homopolymer frameshifts and repeat indels (e.g.
        ``MT-ND5 p.N30fs``), whereas ``ProteinSequence.mutation_start_idx`` is
        anchored at the left-aligned genomic cDNA edit codon.
        """
        transcript = getattr(effect, "transcript", None)
        if transcript is None or not getattr(transcript, "complete", False):
            return None
        cds_start = getattr(transcript, "first_start_codon_spliced_offset", None)
        if cds_start is None:
            return None
        literal_self = self._literal_variant_for_offset(self.variant)
        if literal_self is None:
            return None
        try:
            ref_cdna_start, _ = interbase_range_affected_by_variant_on_transcript(
                literal_self, transcript)
        except Exception:
            return None
        if ref_cdna_start < cds_start:
            return None
        return (ref_cdna_start - cds_start) // 3

    def _haplotype_variant_aa_offsets(self, effect):
        """Return ``(ref_aa_offset, mut_aa_offset, upstream_frame_shift)`` for ``self.variant``.

        For a joint multi-variant haplotype effect (``len(effect.variants) > 1``),
        ``effect.aa_mutation_start_offset`` marks the first mutated residue of the
        joint span, whereas ``self.top_protein_sequence.mutation_start_idx`` is
        anchored to ``self.variant``. Compute ``self.variant``'s own residue index
        in both the reference and mutated transcripts so multi-codon haplotypes
        and frameshift-rescuing pairs align accurately.
        """
        haplotype_variants = getattr(effect, "variants", None)
        if not haplotype_variants or len(haplotype_variants) <= 1:
            return None
        transcript = getattr(effect, "transcript", None)
        if transcript is None or not getattr(transcript, "complete", False):
            return None
        cds_start = getattr(transcript, "first_start_codon_spliced_offset", None)
        if cds_start is None:
            return None
        literal_self = self._literal_variant_for_offset(self.variant)
        if literal_self is None:
            return None
        try:
            ref_cdna_start, _ = interbase_range_affected_by_variant_on_transcript(
                literal_self, transcript)
        except Exception:
            return None
        if ref_cdna_start < cds_start:
            return None
        upstream_delta = 0
        seen_partner_keys = set()
        for partner in haplotype_variants:
            if same_biological_allele(partner, self.variant):
                continue
            partner_key = variant_allele_key(partner)
            if partner_key is not None:
                if partner_key in seen_partner_keys:
                    continue
                seen_partner_keys.add(partner_key)
            literal_partner = self._literal_variant_for_offset(partner)
            if literal_partner is None:
                return None
            try:
                _, partner_end = interbase_range_affected_by_variant_on_transcript(
                    literal_partner, transcript)
            except Exception:
                return None
            if partner_end <= ref_cdna_start:
                upstream_delta += len(literal_partner.alt) - len(literal_partner.ref)
        mut_cdna_start = ref_cdna_start + upstream_delta
        if mut_cdna_start < cds_start:
            return None
        return (
            (ref_cdna_start - cds_start) // 3,
            (mut_cdna_start - cds_start) // 3,
            upstream_delta % 3 != 0,
        )

    @cached_property
    def _trimmed_predicted_protein_pairs(self):
        """Candidate-specific mutant/reference windows, retaining unknowns.

        An in-frame indel in a repeat has several equivalent placements, and
        Varcode's (3'-shifted, as in HGVS) need not be the one marked in the
        RNA protein. Windows are cut at the equivalent placement that best
        matches the RNA protein, preferring Varcode's on ties.
        """
        p = self.top_protein_sequence
        haplotype_offsets = (
            self._haplotype_variant_aa_offsets(self.predicted_effect)
            if p is not None else None
        )
        pairs = []
        for e, reference_sequence, mutant_sequence in effect_protein_comparisons(
                self.predicted_effect):
            mutant = reference = None
            offset = getattr(e, "aa_mutation_start_offset", None)
            if p is not None and (offset is not None or haplotype_offsets is not None):
                if haplotype_offsets is not None:
                    ref_offset, mut_offset, shifted_frame = haplotype_offsets
                    mut_start = mut_offset - p.mutation_start_idx
                    ref_start = ref_offset - p.mutation_start_idx
                    genomic_start = None
                else:
                    mut_start = ref_start = offset - p.mutation_start_idx
                    shifted_frame = False
                    genomic_offset = self._genomic_variant_aa_offset(e)
                    genomic_start = (
                        genomic_offset - p.mutation_start_idx
                        if genomic_offset is not None and genomic_offset != offset
                        else None
                    )
                n = len(p.amino_acids)
                if mutant_sequence is not None and getattr(e, "aa_alt", None) is not None:
                    slide = _equivalent_indel_placements(reference_sequence, mutant_sequence)
                    if shifted_frame:
                        slide = max(slide, 1)
                    candidates = list(range(mut_start - slide, mut_start + slide + 1))
                    if genomic_start is not None and genomic_start not in candidates:
                        candidates.append(genomic_start)
                    mut_start = min(
                        candidates,
                        key=lambda s: (_positional_mismatches(p.amino_acids, mutant_sequence, s),
                                       abs(s - mut_start), s))
                    mutant = mutant_sequence[max(mut_start, 0):mut_start + n]
                if reference_sequence is not None:
                    ref_anchor = ref_start if haplotype_offsets is not None else mut_start
                    reference = reference_sequence[max(ref_anchor, 0):ref_anchor + n]
            pairs.append((mutant, reference))
        return tuple(pairs)

    @cached_property
    def trimmed_predicted_mutant_protein_sequence(self):
        """The trimmed protein if every outcome agrees; otherwise None.

        Matching uses all candidate windows even when this scalar is absent.
        """
        sequences = {mutant for mutant, _ in self._trimmed_predicted_protein_pairs}
        return sequences.pop() if len(sequences) == 1 else None

    @property
    def sv_rna_within_budget(self):
        """
        Whether SV RNA reconstruction completed within its resource budget.

        Returns ``True`` unless ``sv_rna_result`` reports a ``budget_exceeded``
        reason.

        Returns bool
        """
        return not bool((self.sv_rna_result or {}).get("budget_exceeded"))

    @property
    def rna_resolved_coding_candidates(self):
        """Return complete, directly supported, CDS-anchored SV coding paths that change protein.

        Evaluated symmetrically across reciprocal breakend mates without
        triggering deferred DNA ``predicted_effect`` computation.

        Returns tuple of RNACandidate
        """
        if not self.sv_rna_result or not self.sv_rna_result.get("views"):
            return ()
        from .rna_candidates import rna_resolved_sv_coding_candidates

        return rna_resolved_sv_coding_candidates(self)

    @property
    def rna_resolved_coding_status(self):
        """Return RNA-resolved coding status for a junction SV result, or ``None``.

        One of ``"rna_confirmed_protein_change"``,
        ``"no_confirmed_coding_change"``, ``"unassessed"`` (on budget stop), or
        ``None`` for non-SV and literal-assembled variants.

        Returns str or None
        """
        if not self.sv_rna_result:
            return None
        from .rna_candidates import rna_resolved_sv_coding_status

        return rna_resolved_sv_coding_status(self)

    @property
    def has_rna_resolved_protein_change(self):
        """Whether RNA junction assembly confirmed a complete, directly supported coding change.

        Requires a single placed direct adjacency join (never regional
        retained-intron or exploratory ORFs), an exact collinear CDS anchor,
        a stop codon, configured read/fragment support, and a Varcode
        ``MutantTranscript`` comparison confirming protein modification across
        every anchor transcript.

        Returns bool
        """
        return bool(self.rna_resolved_coding_candidates)

    @cached_property
    def has_mutant_protein_sequence_from_rna(self):
        """
        Does this IsovarResult have an associated protein sequence
        determined from RNA reads?

        Returns bool
        """
        return self.top_protein_sequence is not None

    @cached_property
    def has_reference_protein_sequence_from_predicted_effect(self):
        """
        Does the variant for this IsovarResult affect a protein
        whose reference sequence can be determined?

        Returns bool
        """
        if self.predicted_effect is None:
            return False
        return self.predicted_effect.original_protein_sequence is not None

    @cached_property
    def has_mutant_protein_sequence_from_predicted_effect(self):
        """
        Does at least one predicted outcome have a mutant protein sequence?

        Returns bool
        """
        return has_mutant_protein_sequence(self.predicted_effect)

    @cached_property
    def trimmed_reference_protein_sequence(self):
        """
        Trim reference proteins at each candidate's mutation offset. Return
        the window only when all outcomes agree and none is unresolved.

        Returns str or None
        """
        sequences = {reference for _, reference in self._trimmed_predicted_protein_pairs}
        return sequences.pop() if len(sequences) == 1 else None

    @cached_property
    def _predicted_protein_mismatch_counts(self):
        p = self.top_protein_sequence
        return tuple(
            alignment_score(p.amino_acids, mutant)
            if p is not None and mutant is not None else None
            for mutant, _ in self._trimmed_predicted_protein_pairs)

    @cached_property
    def num_amino_acid_mismatches_from_predicted_effect(self):
        """
        Compute the minimum mismatches across known candidate proteins
        predicted by Varcode and the top-ranked sequence translated
        from assembled RNA reads by Isovar. We're not allowing any
        insertions or deletions in the middle of the sequences but do
        allow a shorter sequence to start anywhere within a longer one.

        Unresolved candidates are not scored. A nonzero value does not rule
        out a match to one of them; use protein_sequence_matches_predicted_mutation_effect.

        Returns int or None
        """
        counts = [n for n in self._predicted_protein_mismatch_counts if n is not None]
        return min(counts) if counts else None

    @cached_property
    def protein_sequence_matches_predicted_mutation_effect(self):
        """
        Does the top protein sequence translated from RNA reads
        match any predicted protein change determined by Varcode?

        True means compatibility with at least one candidate, not proof of
        its mechanism. False requires every candidate to be comparable and
        nonmatching; unresolved candidates give None if no known one matches.

        Returns bool or None
        """
        counts = self._predicted_protein_mismatch_counts
        if 0 in counts:
            return True
        if not counts or None in counts:
            return None
        return False


    @cached_property
    def num_amino_acid_mismatches_from_reference(self):
        """
        Compute the number of mismatches between the original protein sequence
        and the top-ranked sequence translated from assembled RNA reads by
        Isovar. We're not allowing any insertions or deletions in the middle of
        the sequences but do allow a shorter sequence to start anywhere
        within a longer one.

        Returns int
        """
        original_sequence = self.trimmed_reference_protein_sequence
        if original_sequence is None:
            return None

        protein_sequence_object = self.top_protein_sequence
        if protein_sequence_object is None:
            return None
        assembled_protein_sequence = protein_sequence_object.amino_acids

        return alignment_score(
            assembled_protein_sequence,
            original_sequence)

    @cached_property
    def protein_sequence_contains_mutation(self):
        """
        Does the protein sequence assembled from RNA contain a mutation?

        Returns bool
        """
        if self.top_protein_sequence is None:
            return None
        return self.top_protein_sequence.contains_mutation

    @cached_property
    def protein_sequence_contains_deletion(self):
        """
        Does the protein sequence assembled from RNA span both sides of a
        deletion mutation?

        Returns bool
        """
        if self.top_protein_sequence is None:
            return None
        return self.top_protein_sequence.contains_deletion

    def _top_protein_source_variants(self, category):
        if self.top_protein_sequence is None:
            return set()
        edits = self.top_protein_sequence._transcript_assembly_edits_by_category()[category]
        return {edit.source_variant for edit in edits
                if edit.source_variant is not None
                and not same_biological_allele(edit.source_variant, self.variant)}

    @property
    def co_somatic_variants_in_top_protein_sequence(self):
        """
        Other input somatic variants whose edits are in the assembled cDNA
        of the top protein sequence, and so phased with this variant on
        the same RNA.

        Returns set of varcode.Variant
        """
        return self._top_protein_source_variants("known_somatic")

    @property
    def germline_variants_in_top_protein_sequence(self):
        """
        Matched germline variants (``run_isovar(germline_variants=...)``)
        whose edits are in the assembled cDNA of the top protein sequence.

        Returns set of varcode.Variant
        """
        return self._top_protein_source_variants("known_germline")

    @property
    def num_co_somatic_variants_in_top_protein_sequence(self):
        """
        Number of other input somatic variants in the top protein's cDNA.

        Returns int or None
        """
        if self.top_protein_sequence is None:
            return None
        return len(self.co_somatic_variants_in_top_protein_sequence)

    @property
    def num_germline_variants_in_top_protein_sequence(self):
        """
        Number of matched germline variants in the top protein's cDNA.

        Returns int or None
        """
        if self.top_protein_sequence is None:
            return None
        return len(self.germline_variants_in_top_protein_sequence)

    @property
    def num_unexplained_edits_in_top_protein_sequence(self):
        """
        Differences between the top protein's cDNA and a reference transcript
        that are neither this variant nor any supplied somatic or germline
        variant: the most on any one transcript.

        Returns int or None
        """
        if self.top_protein_sequence is None:
            return None
        per_transcript = {}
        for edit in self.top_protein_sequence.unexplained_transcript_edits:
            per_transcript.setdefault(edit.transcript_id, set()).add(
                (edit.cdna_start, edit.cdna_end, edit.alt_bases))
        return max((len(edits) for edits in per_transcript.values()), default=0)

    @cached_property
    def top_protein_differences(self):
        """Unified per-interval provenance of differences from reference on ``top_protein_sequence``.

        Returns
        -------
        ProteinDifferenceSummary or None
            ``None`` when no protein sequence was assembled.
        """
        protein = self.top_protein_sequence
        if protein is None:
            return None
        from .protein_hypotheses import translation_edit_records_and_descriptions
        from .protein_reference_comparison import reference_comparison

        summaries = []
        known_variants = getattr(protein, "known_variants", None)
        for translation in getattr(protein, "translations", ()):
            context = getattr(translation, "reference_context", None)
            if (
                context is None
                or not getattr(context, "transcripts", None)
                or not hasattr(translation, "variant_orf")
                or not hasattr(context, "sequence_at_variant_locus")
            ):
                continue
            edits, descriptions = translation_edit_records_and_descriptions(
                translation, known_variants
            )
            comparison = reference_comparison(
                translation, edits, variant_descriptions=descriptions
            )
            summaries.append(comparison["difference_summary"])
        if not summaries:
            return summarize_protein_differences([], provenance_status="partial")
        first = summaries[0]
        if all(other == first for other in summaries[1:]):
            return first
        shared = [
            d for d in first["differences"]
            if all(d in other["differences"] for other in summaries[1:])
        ]
        return summarize_protein_differences(shared, provenance_status="partial")

    @cached_property
    def num_mutant_amino_acids_in_protein_sequence(self):
        """
        Number of amino acids modified by mutation in the top protein sequence
        from RNA.

        Returns
        -------
        int or None
        """
        if self.top_protein_sequence is None:
            return None
        return self.top_protein_sequence.num_mutant_amino_acids

    @cached_property
    def protein_sequence_matches_reference(self):
        """
        Does the top protein sequence translated from RNA reads
        match the reference protein sequence?

        Returns bool
        """
        n_mismatches = self.num_amino_acid_mismatches_from_reference
        if n_mismatches is None:
            return None
        return n_mismatches == 0

    @cached_property
    def protein_sequence_different_from_reference(self):
        """
        Does the top protein sequence translated from RNA reads
        differ from the reference?

        Returns bool
        """
        if self.protein_sequence_matches_reference is None:
            return None
        return not self.protein_sequence_matches_reference

    @cached_property
    def num_protein_sequences(self):
        """
        Number of distinct protein sequences which were translated from
        assembled RNA reads.

        Returns int
        """
        return len(self.sorted_protein_sequences)

    def transcripts_from_protein_sequences(self, max_num_protein_sequences=None):
        """
        Ensembl transcript IDs of all transcripts which support the reading
        frame used by protein sequences in this IsovarResult.

        Parameters
        ----------
        max_num_protein_sequences : int or None
            If supplied then only consider the top protein sequences up to
            this number.

        Returns list of pyensembl.Transcript
        """
        transcript_set = set([])
        for p in self.sorted_protein_sequences[:max_num_protein_sequences]:
            transcript_set.update(p.transcripts)
        # Transcripts at one locus are tied; sorting by coordinates + ID keeps
        # canonical Transcript and non-comparable ORF views in a stable order.
        return sorted(
            transcript_set,
            key=lambda t: (
                getattr(t, "contig", ""),
                getattr(t, "start", 0),
                getattr(t, "end", 0),
                getattr(t, "strand", ""),
                getattr(t, "id", ""),
                getattr(t, "orf_id", None) or "",
            ),
        )

    def transcript_ids_from_protein_sequences(self, max_num_protein_sequences=None):
        """
        Ensembl transcripts IDs which support the reading frame used by protein
        sequences in this IsovarResult.

        Parameters
        ----------
        max_num_protein_sequences : int or None
            If supplied then only consider the top protein sequences up to
            this number.

        Returns list of str
        """
        return sorted({t.id for t in self.transcripts_from_protein_sequences(
            max_num_protein_sequences=max_num_protein_sequences)})

    @cached_property
    def num_transcripts_from_protein_sequences(self):
        """
        Number of transcripts used by any translated protein sequence
        associated with this IsovarResult.

        Returns int
        """
        return len(self.transcript_ids_from_protein_sequences(
            max_num_protein_sequences=None))

    @cached_property
    def num_transcripts_from_top_protein_sequence(self):
        """
        Number of transcripts used by the top protein sequence.

        Returns int
        """
        return len(self.transcript_ids_from_protein_sequences(
            max_num_protein_sequences=1))

    def genes_from_protein_sequences(self, max_num_protein_sequences=None):
        """
        Ensembl genes which support the reading frame used by protein
        sequences in this IsovarResult.

        Parameters
        ----------
        max_num_protein_sequences : int or None
            If supplied then only consider the top protein sequences up to
            this number.

        Returns list of pyensembl.Gene
        """
        transcripts = self.transcripts_from_protein_sequences(
            max_num_protein_sequences=max_num_protein_sequences)
        genes = [t.gene for t in transcripts]
        return sorted(genes)

    def gene_ids_from_protein_sequences(self, max_num_protein_sequences=None):
        """
        Ensembl genes IDs which support the reading frame used by protein
        sequences in this IsovarResult.

        Parameters
        ----------
        max_num_protein_sequences : int or None
            If supplied then only consider the top protein sequences up to
            this number.

        Returns list of str
        """
        return sorted({
            g.id
            for g
            in
            self.genes_from_protein_sequences(
                max_num_protein_sequences=max_num_protein_sequences)
        })

    @cached_property
    def num_genes_from_protein_sequences(self):
        """
        Number of genes used by any translated protein sequence associated
        with this IsovarResult.

        Returns int
        """
        return len(self.gene_ids_from_protein_sequences(
            max_num_protein_sequences=None))

    @cached_property
    def num_genes_from_top_protein_sequence(self):
        """
        Number of genes used by the top protein sequence.

        Returns int
        """
        return len(self.gene_ids_from_protein_sequences(
            max_num_protein_sequences=1))

    def overlapping_transcripts(self, only_coding=True):
        """
        Transcripts which this variant overlaps.

        Parameters
        ----------
        only_coding : bool
            Only return transcripts which are annotated as coding for a
            protein (default=True)

        Returns set of pyensembl.Transcript objects
        """
        return {
            t
            for t in self.variant.transcripts
            if not only_coding or t.is_protein_coding
        }

    def overlapping_transcript_ids(self, only_coding=True):
        """
        Transcript IDs which this variant overlaps.

        Parameters
        ----------
        only_coding : bool
            Only return transcripts which are annotated as coding for a
            protein (default=True)
        Returns set of str
        """
        return {
            t.id
            for t in self.variant.transcripts
            if not only_coding or t.is_protein_coding
        }

    @cached_property
    def num_overlapping_transcripts(self):
        """
        Number of transcripts overlapped by the variant

        Returns int
        """
        return len(self.overlapping_transcript_ids(only_coding=False))

    @cached_property
    def num_overlapping_coding_transcripts(self):
        """
        Number of coding transcripts overlapped by the variant

        Returns int
        """
        return len(self.overlapping_transcript_ids(only_coding=True))

    def overlapping_genes(self, only_coding=True):
        """
        Genes which this variant overlaps.

        Parameters
        ----------
        only_coding : bool
            Only return genes which are annotated as coding for a
            protein (default=True)

        Returns list of pyensembl.Gene objects
        """
        return sorted({
            g
            for g in self.variant.genes
            if not only_coding or g.is_protein_coding
        })

    def overlapping_gene_names(self, only_coding=True):
        """
        Names of genes which this variant overlaps.

        Parameters
        ----------
        only_coding : bool
           Only return genes which are annotated as coding for a
           protein (default=True)

        Returns list of str
        """
        return [
            g.name for g in self.overlapping_genes(only_coding=only_coding)
        ]

    def overlapping_gene_ids(self, only_coding=True):
        """
        Gene IDs which this variant overlaps.

        Parameters
        ----------
        only_coding : bool
            Only return genes which are annotated as coding for a
            protein (default=True)

        Returns set of str
        """
        return {
            g.id
            for g in self.variant.genes
            if not only_coding or g.is_protein_coding
        }

    @cached_property
    def num_overlapping_genes(self):
        """
        Number of genes overlapped by the variant

        Returns int
        """
        return len(self.overlapping_gene_ids(only_coding=False))

    @cached_property
    def num_overlapping_coding_genes(self):
        """
        Number of coding genes overlapped by the variant

        Returns int
        """
        return len(self.overlapping_gene_ids(only_coding=True))

    @cached_property
    def ref_reads(self):
        """
        AlleleRead objects at this locus which support the reference allele
        """
        return self.read_evidence.ref_reads

    @cached_property
    def alt_reads(self):
        """
        AlleleRead objects at this locus which support the mutant allele
        """
        return self.read_evidence.alt_reads

    @cached_property
    def other_reads(self):
        """
        AlleleRead objects at this locus which support some allele other than
        either the reference or alternate.
        """
        return self.read_evidence.other_reads

    @cached_property
    def ref_read_names(self):
        """
        Names of reference reads at this locus.
        """
        return {r.name for r in self.ref_reads}

    @cached_property
    def alt_read_names(self):
        """
        Names of alt reads at this locus.
        """
        return {r.name for r in self.alt_reads}

    @cached_property
    def ref_and_alt_read_names(self):
        """
        Names of reads which support either the ref or alt alleles.
        """
        return self.ref_read_names.union(self.alt_read_names)

    @cached_property
    def other_read_names(self):
        """
        Names of other (non-alt, non-ref) reads at this locus.
        """
        return {r.name for r in self.other_reads}

    @cached_property
    def all_read_names(self):
        """
        Names of all reads at this locus.
        """
        return self.ref_read_names.union(self.alt_read_names).union(self.other_read_names)

    @cached_property
    def num_total_reads(self):
        """
        Total number of reads at this locus, regardless of allele.
        """
        return count_reads(chain(self.ref_reads, self.alt_reads, self.other_reads))

    @cached_property
    def num_total_fragments(self):
        """
        Total distinct fragments at this locus, scoped by SAM read group.
        """
        return len(fragment_ids(chain(self.ref_reads, self.alt_reads, self.other_reads)))

    @cached_property
    def num_ref_reads(self):
        """
        Number of reads which support the reference allele.
        """
        return count_reads(self.ref_reads)

    @cached_property
    def num_ref_fragments(self):
        """
        Number of distinct fragments which support the reference allele.
        """
        return len(fragment_ids(self.ref_reads))

    @cached_property
    def num_alt_reads(self):
        """
        Number of reads which support the alt allele.
        """
        return count_reads(self.alt_reads)

    @cached_property
    def num_alt_fragments(self):
        """
        Number of distinct fragments which support the alt allele.
        """
        return len(fragment_ids(self.alt_reads))

    @cached_property
    def num_other_reads(self):
        """
        Number of reads which support neither the reference nor alt alleles.
        """
        return count_reads(self.other_reads)

    @cached_property
    def num_other_fragments(self):
        """
        Number of distinct fragments which support neither the reference nor
        alt alleles.
        """
        return len(fragment_ids(self.other_reads))

    @cached_property
    def fraction_ref_reads(self):
        """
        Allelic fraction of the reference allele among all reads at this site.
        """
        return safediv(self.num_ref_reads, self.num_total_reads)

    @cached_property
    def fraction_ref_fragments(self):
        """
        Allelic fraction of the reference allele among all fragments at this site.
        """
        return safediv(self.num_ref_fragments, self.num_total_fragments)

    @cached_property
    def fraction_alt_reads(self):
        """
        Allelic fraction of the variant allele among all reads at this site.
        """
        return safediv(self.num_alt_reads, self.num_total_reads)

    @cached_property
    def fraction_alt_fragments(self):
        """
        Allelic fraction of the variant allele among all fragments at this site.
        """
        return safediv(self.num_alt_fragments, self.num_total_fragments)

    @cached_property
    def fraction_other_reads(self):
        """
        Allelic fraction of the "other" (non-ref, non-alt) alleles among all
        reads at this site.
        """
        return safediv(self.num_other_reads, self.num_total_reads)

    @cached_property
    def fraction_other_fragments(self):
        """
        Allelic fraction of the "other" (non-ref, non-alt) alleles among all
        fragments at this site.
        """
        return safediv(self.num_other_fragments, self.num_total_fragments)

    @cached_property
    def ratio_other_to_ref_reads(self):
        """
        Ratio of the number of reads which support alleles which are neither
        ref/alt to the number of ref reads.
        """
        return safediv(self.num_other_reads, self.num_ref_reads)

    @cached_property
    def ratio_other_to_ref_fragments(self):
        """
        Ratio of the number of fragments which support alleles which are neither
        ref/alt to the number of ref fragments.
        """
        return safediv(self.num_other_fragments, self.num_ref_fragments)

    @cached_property
    def ratio_other_to_alt_reads(self):
        """
        Ratio of the number of reads which support alleles which are neither
        ref/alt to the number of alt reads.
        """
        return safediv(self.num_other_reads, self.num_alt_reads)

    @cached_property
    def ratio_other_to_alt_fragments(self):
        """
        Ratio of the number of fragments which support alleles which are neither
        ref/alt to the number of alt fragments.
        """
        return safediv(self.num_other_fragments, self.num_alt_fragments)

    @cached_property
    def ratio_ref_to_other_reads(self):
        """
        Ratio of the number of reference reads to non-ref/non-alt reads
        """
        return safediv(self.num_ref_reads, self.num_other_reads)

    @cached_property
    def ratio_ref_to_other_fragments(self):
        """
        Ratio of the number of reference fragments to non-ref/non-alt fragments
        """
        return safediv(self.num_ref_fragments, self.num_other_fragments)

    @cached_property
    def ratio_alt_to_other_reads(self):
        """
        Ratio of alt allele reads to non-ref/non-alt reads
        """
        return safediv(self.num_alt_reads, self.num_other_reads)

    @cached_property
    def ratio_alt_to_other_fragments(self):
        """
        Ratio of the number of fragments which support the alt allele
        to the number of non-alt/non-ref allele fragments.
        """
        return safediv(self.num_alt_fragments, self.num_other_fragments)


    @cached_property
    def num_phased_variants_from_reads(self):
        """
        Number of variants explicitly phased with the variant in this
        IsovarResult by shared RNA fragments.

        Returns int
        """
        return len(self.phased_variants_in_supporting_reads)

    @cached_property
    def num_phased_variants_in_protein_sequence(self):
        """
        Number of variants explicitly phased with the variant in this
        IsovarResult by shared RNA fragments which were used to create
        the top protein sequences for this variant and whatever it
        gets phased with.

        Returns int
        """
        return len(self.phased_variants_in_protein_sequence)

    @cached_property
    def alt_reads_per_million(self):
        """Alt-supporting reads per million library reads (``N_total`` for flagstat), or None."""
        counts = self.library_counts
        if counts is None:
            return None
        return counts.normalize_counts(reads=self.num_alt_reads)["reads_per_million"]

    @cached_property
    def alt_fragments_per_million(self):
        """Alt-supporting fragments per million library fragments (``N_total`` for flagstat), or None."""
        counts = self.library_counts
        if counts is None:
            return None
        return counts.normalize_counts(fragments=self.num_alt_fragments)["fragments_per_million"]

    @cached_property
    def alt_aligned_reads_per_million(self):
        """Alt-supporting reads per million aligned library reads (``N_aligned``), or None."""
        counts = self.library_counts
        if counts is None:
            return None
        return counts.normalize_counts(reads=self.num_alt_reads)["aligned_reads_per_million"]

    @cached_property
    def alt_aligned_fragments_per_million(self):
        """Alt-supporting fragments per million aligned library fragments (``N_aligned``), or None."""
        counts = self.library_counts
        if counts is None:
            return None
        return counts.normalize_counts(
            fragments=self.num_alt_fragments
        )["aligned_fragments_per_million"]

    @cached_property
    def reads_per_million(self):
        """Alias for :attr:`alt_reads_per_million` for uniform target-level access."""
        return self.alt_reads_per_million

    @cached_property
    def fragments_per_million(self):
        """Alias for :attr:`alt_fragments_per_million` for uniform target-level access."""
        return self.alt_fragments_per_million

    @cached_property
    def aligned_reads_per_million(self):
        """Alias for :attr:`alt_aligned_reads_per_million` for uniform target-level access."""
        return self.alt_aligned_reads_per_million

    @cached_property
    def aligned_fragments_per_million(self):
        """Alias for :attr:`alt_aligned_fragments_per_million` for uniform target-level access."""
        return self.alt_aligned_fragments_per_million

    @cached_property
    def top_protein_reads_per_million(self):
        """Top-protein supporting reads per million library reads, or None."""
        counts = self.library_counts
        if counts is None:
            return None
        return counts.normalize_counts(
            reads=self.num_reads_supporting_top_protein_sequence
        )["reads_per_million"]

    @cached_property
    def top_protein_fragments_per_million(self):
        """Top-protein supporting fragments per million library fragments, or None."""
        counts = self.library_counts
        if counts is None:
            return None
        return counts.normalize_counts(
            fragments=self.num_fragments_supporting_top_protein_sequence
        )["fragments_per_million"]

    @cached_property
    def top_protein_aligned_reads_per_million(self):
        """Top-protein supporting reads per million aligned library reads, or None."""
        counts = self.library_counts
        if counts is None:
            return None
        return counts.normalize_counts(
            reads=self.num_reads_supporting_top_protein_sequence
        )["aligned_reads_per_million"]

    @cached_property
    def top_protein_aligned_fragments_per_million(self):
        """Top-protein supporting fragments per million aligned library fragments, or None."""
        counts = self.library_counts
        if counts is None:
            return None
        return counts.normalize_counts(
            fragments=self.num_fragments_supporting_top_protein_sequence
        )["aligned_fragments_per_million"]

    @cached_property
    def library_normalized_support(self):
        """Summary dict of alt and top-protein RPM/FPM rates plus denominator provenance, or None."""
        counts = self.library_counts
        if counts is None:
            return None
        return {
            "alt": counts.normalize_counts(
                reads=self.num_alt_reads, fragments=self.num_alt_fragments
            ),
            "top_protein": counts.normalize_counts(
                reads=self.num_reads_supporting_top_protein_sequence,
                fragments=self.num_fragments_supporting_top_protein_sequence,
            ),
            "library_counts": counts.to_dict(),
        }
