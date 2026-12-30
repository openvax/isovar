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
ProteinSequence is a representation of a translated coding sequence,
associated with its supporting (and non-supporting but overlapping) RNA reads.
"""

from .common import normalize_base0_range_indices
from .transcript_edit_helpers import (
    categorize_transcript_assembly_edits_from_translation,
    transcript_assembly_edit_sort_key,
)
from .translation_key import TranslationKey
from .logging import get_logger
from .value_object import ValueObject

logger = get_logger(__name__)


class ProteinSequence(TranslationKey):
    """
    Translated amino acid sequence aggregated across possibly multiple
    VariantSequence and ReferenceContext objects (e.g. imagine two distinct
    sequences which contain synonymous codons).

    This is the final result of the isovar variant->expressed peptide pipeline.
    """
    __slots__ = [
        # list of all the Translation objects which support this distinct
        # amino acid sequence
        "translations",
        # KnownVariants used to attribute assembled edits, or None
        "known_variants",
        # private slots derived from translations, not part of value identity
        "_supporting_reads_cache",
        "_num_supporting_fragments_cache",
        "_num_supporting_reads_cache",
    ]

    def __init__(
            self,
            amino_acids,
            contains_mutation,
            mutation_start_idx,
            mutation_end_idx,
            ends_with_stop_codon,
            frameshift,
            translations,
            known_variants=None):
        """
        Parameters
        ----------
        amino_acids : str
            Amino acid sequence

        contains_mutation : bool
            Does the amino acid sequence contain a mutation?

        mutation_start_idx : int
            Start of half-open interval for variant amino acids
            in the translated sequence

        mutation_end_idx : int
            End of half-open interval for variant amino acids
            in the translated sequence

        ends_with_stop_codon : bool
            Did the amino acid sequence end due to a stop codon or did we
            just run out of sequence context around the variant?

        frameshift : bool
            Was the variant a frameshift relative to the reference sequence?

        translations : list of Translation
            Translation objects corresponding to each coding sequence + reading
            frame used to determine this ProteinSequence

        known_variants : KnownVariants or None
            Supplied somatic and germline variants used to attribute edits in
            the assembled cDNA. Without them only the translation's own
            variant is a known edit.
        """
        mutation_start_idx, mutation_end_idx = \
            normalize_base0_range_indices(
                mutation_start_idx,
                mutation_end_idx,
                len(amino_acids))
        # get ValueObject to initialize all of the fields specified in the
        # __slots__ field of both this object and TranslationKey
        ValueObject.__init__(
            self,
            amino_acids=amino_acids,
            contains_mutation=contains_mutation,
            mutation_start_idx=mutation_start_idx,
            mutation_end_idx=mutation_end_idx,
            ends_with_stop_codon=ends_with_stop_codon,
            frameshift=frameshift,
            translations=translations,
            known_variants=known_variants)
        self._supporting_reads_cache = None
        self._num_supporting_fragments_cache = None
        self._num_supporting_reads_cache = None

    @classmethod
    def from_translations(cls, translations, known_variants=None):
        """
        Create ProteinSequence from list of Translation objects.
        Fields inherited from TranslationKey (e.g. frameshift,
        ends_with_stop_codon, &c) are inferred from the translation objects
        which must all have the same values for these fields.

        Parameters
        ----------
        translations : list of Translation
            Equivalent translations which might have different cDNA sequences
            but agree in their amino acid sequences.

        known_variants : KnownVariants or None
            Supplied variants used to attribute assembled edits.

        Returns
        -------
        ProteinSequence
        """
        if len(translations) == 0:
            raise ValueError(
                "Cannot create ProteinSequence without at least one Translation")

        # fill in fields inherited from TranslationKey by taking value
        # from first Translation object and then check to make sure
        # other translations are consistent with this
        first_translation = translations[0]

        kwargs = {"translations": translations, "known_variants": known_variants}
        for field_name in TranslationKey.__slots__:
            field_value = getattr(first_translation, field_name)
            kwargs[field_name] = field_value
            # check other translations to make sure they have the same value
            # for this field
            for other_translation in translations[1:]:
                other_translation_field_value = getattr(other_translation, field_name)
                if other_translation_field_value != field_value:
                    raise ValueError(
                        "All translations must have same value %s=%s but got %s" % (
                            field_name,
                            field_value,
                            other_translation_field_value))
        return ProteinSequence(**kwargs)

    def __len__(self):
        return len(self.amino_acids)

    def with_known_variants(self, known_variants):
        """
        This protein sequence, with its assembled edits attributed to the
        supplied somatic and germline variants.

        Returns ProteinSequence
        """
        return ProteinSequence.from_translations(self.translations, known_variants=known_variants)

    def _unique_translation_read_collections(self):
        """Return distinct ``translation.reads`` collections deduplicated by identity."""
        collections = []
        seen_ids = set()
        for translation in self.translations:
            # Keep dense masks compressed until their turn in the union.
            # Materializing every alternative at once recreates the memory
            # spike avoided by the shared support index.
            seq = getattr(translation, "untrimmed_variant_sequence", None)
            reads = getattr(seq, "read_support", None)
            if reads is None:
                reads = translation.reads
            rid = id(reads)
            if rid not in seen_ids:
                seen_ids.add(rid)
                collections.append(reads)
        return collections

    def _supporting_reads_frozen(self):
        cached = getattr(self, "_supporting_reads_cache", None)
        if cached is not None:
            return cached
        collections = self._unique_translation_read_collections()
        if not collections:
            cached = frozenset()
        elif len(collections) == 1 and isinstance(collections[0], frozenset):
            cached = collections[0]
        else:
            read_set = set()
            for reads in collections:
                read_set.update(reads)
            cached = frozenset(read_set)
        self._supporting_reads_cache = cached
        return cached

    @property
    def supporting_reads(self):
        """
        Reads used to create cDNA coding sequence for any Translation
        associated with this ProteinSequence.

        Returns set of AlleleRead
        """
        return set(self._supporting_reads_frozen())

    @property
    def read_names_supporting_protein_sequence(self):
        """
        Names of reads used to create cDNA coding sequence for any Translation
        associated with this ProteinSequence.

        Returns set of str
        """
        return {r.name for r in self._supporting_reads_frozen()}

    def _ensure_support_counts(self):
        """Compute both fragment and segment support counts in a single pass."""
        if (
            getattr(self, "_num_supporting_fragments_cache", None) is not None
            and getattr(self, "_num_supporting_reads_cache", None) is not None
        ):
            return
        cached_reads = getattr(self, "_supporting_reads_cache", None)
        if cached_reads is not None:
            collections = (cached_reads,)
        else:
            collections = self._unique_translation_read_collections()
        if collections:
            first_col = collections[0]
            summary = getattr(first_col, "identity_summary", None)
            if summary is not None and not summary.has_legacy:
                first_pool = first_col.pool
                if all(
                    getattr(col, "pool", None) is first_pool
                    and getattr(col, "identity_summary", None) is not None
                    for col in collections
                ):
                    combined_mask = 0
                    for col in collections:
                        combined_mask |= col.mask
                    num_reads, num_frags = summary.counts_for_mask(combined_mask)
                    self._num_supporting_reads_cache = num_reads
                    self._num_supporting_fragments_cache = num_frags
                    return
        identities = set()
        legacy_reads = None
        for reads in collections:
            for read in reads:
                try:
                    alignments = read.source_alignments
                except AttributeError:
                    alignments = ()
                if alignments:
                    for key, _ in alignments:
                        identities.add(key)
                else:
                    if legacy_reads is None:
                        legacy_reads = set()
                    legacy_reads.add(read)
        if legacy_reads is None:
            self._num_supporting_reads_cache = len(identities)
            self._num_supporting_fragments_cache = len({key[:2] for key in identities})
        else:
            legacy_read_count = sum(
                getattr(read, "source_read_count", 1) for read in legacy_reads
            )
            self._num_supporting_reads_cache = len(identities) + legacy_read_count
            fids = {key[:2] for key in identities}
            for read in legacy_reads:
                fids.add(getattr(read, "name", read))
            self._num_supporting_fragments_cache = len(fids)

    @property
    def num_supporting_fragments(self):
        """
        Number of distinct fragments (scoped by SAM read group) used to
        construct the cDNA sequences translated into this protein.

        Returns int
        """
        cached = getattr(self, "_num_supporting_fragments_cache", None)
        if cached is not None:
            return cached
        self._ensure_support_counts()
        return self._num_supporting_fragments_cache

    @property
    def num_supporting_reads(self):
        """
        Number of reads used to construct the cDNA sequences from
        which this protein sequence was translated.

        Returns int
        """
        cached = getattr(self, "_num_supporting_reads_cache", None)
        if cached is not None:
            return cached
        self._ensure_support_counts()
        return self._num_supporting_reads_cache

    @property
    def num_mismatches_before_variant(self):
        """
        Since a ProteinSequence may arise from multiple equivalent translations,
        take the minimum mismatch score from all the translations.

        Returns int
        """
        return min(t.num_mismatches_before_variant for t in self.translations)

    @property
    def num_mismatches_after_variant(self):
        """
        Since a ProteinSequence may arise from multiple equivalent translations,
        take the minimum mismatch score from all the translations.

        Returns int
        """
        return min(t.num_mismatches_after_variant for t in self.translations)

    @property
    def num_mismatches(self):
        """
        Add up the mismatches before and after the variant across all
        translations used to create this ProteinSequence.

        Returns int
        """
        return self.num_mismatches_before_variant + self.num_mismatches_after_variant

    @property
    def transcripts(self):
        """
        Ensembl transcripts which support the reading frame used by
        Translation objects in this ProteinSequence.

        Returns list of pyensembl.Transcript
        """
        transcript_set = set([])
        for translation in self.translations:
            transcript_set.update(translation.reference_context.transcripts)
        # Transcripts at one locus are tied; sorting by ID first keeps them
        # in a stable order (sorted() is stable), not set iteration order.
        return sorted(sorted(transcript_set, key=lambda t: t.id))

    @property
    def transcript_names(self):
        """
        Ensembl transcript names which support the reading frame used by
        Translation objects used in this ProteinSequence.

        Returns list of str
        """
        return [
            t.name
            for t
            in self.transcripts
        ]

    @property
    def transcript_ids(self):
        """
        Ensembl transcript IDs of all transcripts which support the reading
        frame used by Translation objects associated with this
        ProteinSequence.

        Returns list of str
        """
        return [
            transcript.id
            for transcript in self.transcripts
        ]

    def _transcript_assembly_edits_by_category(self):
        categorized_edits = {
            "known_somatic": set(),
            "known_germline": set(),
            "unexplained": set(),
        }
        for translation in self.translations:
            if (
                getattr(translation, "is_sv_translation", False)
                or getattr(translation, "variant_orf", None) is None
            ):
                continue
            for transcript in getattr(translation.reference_context, "transcripts", ()) or ():
                translation_edits = (
                    categorize_transcript_assembly_edits_from_translation(
                        translation,
                        transcript,
                        self.known_variants,
                    )
                )
                for category, edits in translation_edits.items():
                    categorized_edits[category].update(edits)
        return {
            category: tuple(sorted(
                edits,
                key=transcript_assembly_edit_sort_key,
            ))
            for category, edits in categorized_edits.items()
        }

    @property
    def known_somatic_transcript_edits(self):
        """
        Transcript-relative edits from known somatic variants observed in the
        supporting assemblies for this protein sequence.
        """
        return self._transcript_assembly_edits_by_category()["known_somatic"]

    @property
    def known_germline_transcript_edits(self):
        """
        Transcript-relative edits from known germline variants observed in the
        supporting assemblies for this protein sequence.
        """
        return self._transcript_assembly_edits_by_category()["known_germline"]

    @property
    def unexplained_transcript_edits(self):
        """
        Transcript-relative edits observed in the supporting assemblies which
        are not yet matched to a known input variant.
        """
        return self._transcript_assembly_edits_by_category()["unexplained"]

    @property
    def genes(self):
        """
        Ensembl genes which support the reading frame used by Translation
        objects associated with this ProteinSequence.

        Returns list of pyensembl.Gene
        """
        transcripts = self.transcripts
        genes = {t.gene for t in transcripts}
        return sorted(genes)

    @property
    def gene_names(self):
        """
        Non-empty Ensembl gene names which support the reading frame used by
        Translation objects used in this ProteinSequence, deduplicated in order.

        Returns list of str
        """
        return list(
            dict.fromkeys(
                name
                for g in self.genes
                if (name := (g.name or "").strip())
            )
        )

    @property
    def gene_name(self):
        """
        Return gene name if only one gene is being used to determine the
        reading from to translate this ProteinSequence, or in the very
        unlikely case that multiple genes are being used, concatenate their
        names with a semi-colon separator.

        Returns str
        """
        return ";".join(self.gene_names)

    @property
    def gene_ids(self):
        """
        Ensembl genes IDs which support the reading frame used by
        Translation objects used in this ProteinSequence.

        Returns list of str
        """
        return [g.id for g in self.genes]

    @property
    def cdna_sequences(self):
        """
        Distinct cDNA sequences used to create this protein sequence.

        Returns set of str
        """
        return {t.cdna_sequence for t in self.translations}

    @property
    def num_cdna_sequences(self):
        """
        Number of distinct cDNA sequences used to translate this protein
        sequence.

        Returns int
        """
        return len(self.cdna_sequences)

    def ascending_sort_key(self):
        """
        Support-first sort key, used directly by the "support" preference and
        as a tie-break by the others. Sorts lexicographically by:
            - number of unique supporting fragments
            - number of unique supporting reads (either 1 or 2 per fragment)
            - minimum mismatch versus a supporting reference transcript before variant
            - minimum mismatch versus a supporting reference transcript after variant
            - all else being equal, prefer longer sequences
        """
        return (
            self.num_supporting_fragments,
            self.num_supporting_reads,
            -self.num_mismatches_before_variant,
            -self.num_mismatches_after_variant,
            len(self.amino_acids),
        )

    @property
    def num_mutant_amino_acids(self):
        """
        Number of mutant amino acids contained in this sequence.

        Returns
        -------
        int
        """
        return self.mutation_end_idx - self.mutation_start_idx

    @property
    def contains_deletion(self):
        """
        Returns True if this protein sequence contains the residues before
        and after a deletion.

        Returns
        -------
        bool
        """
        #
        # Deletions are represented by a mutation interval with the same start/end
        # but to have some sequence before and after the start/end have to be greater
        # than 0 and less than the length of the sequence
        # Example:
        #
        #    -0-1-2-3-4-5-6-7
        #    -S-I-I-N-F-E-K-L
        #
        #    ^ start/end = 0, only see residue after
        #    ----^ start/end = 2, deletion occured between two 'I' residues
        #    ----------------^ start/end = 8, only see residue before
        #
        return (
            self.contains_mutation and
            (self.num_mutant_amino_acids == 0) and
            (0 < self.mutation_start_idx < len(self))
        )

    @property
    def mutant_amino_acids(self):
        """
        Amino acid substring which contains only mutated residues.

        Returns
        -------
        str
        """
        return self.amino_acids[self.mutation_start_idx:self.mutation_end_idx]

    def subsequence(self, start_idx, end_idx):
        """
        Create a ProteinSequence object covering a subsequence of this
        object's `amino_acids` string.

        Parameters
        ----------
        start_idx : int or None
            Base 0 (inclusive) start index of subsequence

        end_idx : int or None
            Base 0 (exclusive) end index of subsequence

        Returns
        -------
        ProteinSequence
        """
        old_length = len(self)

        start_idx, end_idx = normalize_base0_range_indices(
            start_idx=start_idx,
            end_idx=end_idx,
            sequence_length=old_length)

        amino_acids = self.amino_acids[start_idx:end_idx]

        new_length = len(amino_acids)

        # if we lose amino acids from the end of the sequence then it
        # can't end with a stop codon anymore
        ends_with_stop_codon = (
            self.ends_with_stop_codon and
            end_idx == old_length
        )

        # When the mutation interval overlaps with the subsequence
        # we need to subtract off the new start index and clip the end
        # index. If the mutation is to the left of the new subsequence
        # then the start/end will be be clipped to 0. If the mutation is
        # to the right of the new subsequence then the start/end will both
        # be clipped to the subsequence length
        mutation_start_idx = \
            min(new_length, max(0, self.mutation_start_idx - start_idx))
        mutation_end_idx = \
            min(new_length, max(0, self.mutation_end_idx - start_idx))

        # number of mutant amino acids in the new subsequence
        num_mutant_aa = mutation_end_idx - mutation_start_idx
        # a deletion is considered a mutant sequence if the amino acids to
        # the left and right of it are both present
        deletion = (num_mutant_aa == 0) and (0 < mutation_start_idx < new_length)
        contains_mutation = self.contains_mutation and (
            (num_mutant_aa > 0) or deletion
        )
        # if the right side of the sequence came from a frameshift then
        # we still consider this a frameshift as long as some mutant
        # amino acids are present
        frameshift = self.frameshift and contains_mutation
        return ProteinSequence(
            amino_acids=amino_acids,
            contains_mutation=contains_mutation,
            mutation_start_idx=mutation_start_idx,
            mutation_end_idx=mutation_end_idx,
            ends_with_stop_codon=ends_with_stop_codon,
            frameshift=frameshift,
            translations=self.translations,
            known_variants=self.known_variants)


# Private cache slots are derived from translations, not part of value identity.
ProteinSequence._fields = tuple(
    f for f in ProteinSequence._fields if not f.startswith("_")
)
