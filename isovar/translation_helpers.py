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
Helper functions used for translating a variant's cDNA sequence
into a particular reading frame.
"""


def find_mutant_amino_acid_interval(
        cdna_sequence,
        cdna_first_codon_offset,
        cdna_variant_start_offset,
        cdna_variant_end_offset,
        n_ref,
        n_amino_acids):
    """
    Parameters
    ----------
    cdna_sequence : str
        cDNA sequence found in RNAseq data

    cdna_first_codon_offset : int
        Offset into cDNA sequence to first complete codon, lets us skip
        past UTR region and incomplete codons.

    cdna_variant_start_offset : int
        Interbase start offset into cDNA sequence for selecting mutant
        nucleotides.

    cdna_variant_end_offset : int
        Interbase end offset into cDNA sequence for selecting mutant
        nucleotides.

    n_ref : int
        Number of reference nucleotides

    n_amino_acids : int
        Number of translated amino acids

    Returns
    -------
    tuple with three fields:
        1) Start offset for interval of mutant amino acids in translated sequence
        2) End offset for interval of mutant amino acids in translated sequence
        3) Boolean flag indicating whether the variant was a frameshift.
    """
    if not (0 <= cdna_variant_start_offset <= cdna_variant_end_offset <= len(cdna_sequence)):
        raise ValueError(
            f"Invalid variant cDNA interval "
            f"[{cdna_variant_start_offset}, {cdna_variant_end_offset}) "
            f"for sequence of length {len(cdna_sequence)}"
        )
    if cdna_first_codon_offset < 0:
        raise ValueError(
            f"cdna_first_codon_offset must be nonnegative, got {cdna_first_codon_offset}"
        )

    n_alt = cdna_variant_end_offset - cdna_variant_start_offset
    frameshift = abs(n_ref - n_alt) % 3 != 0

    if cdna_variant_start_offset >= cdna_first_codon_offset:
        # rounding down since a change in the middle of a codon should count
        # toward the variant codons
        n_coding_nucleotides_before_variant = (
            cdna_variant_start_offset - cdna_first_codon_offset
        )
        variant_aa_interval_start = n_coding_nucleotides_before_variant // 3
        frame_of_variant_nucleotides = n_coding_nucleotides_before_variant % 3
        n_observed_alt = n_alt
    else:
        # Variant starts before the first complete translated codon (e.g. inside
        # an incomplete split 5' exon-boundary codon, #1020). Only bases at or
        # after cdna_first_codon_offset enter the translated in-frame codons;
        # a non-frameshift edit ending at or before cdna_first_codon_offset has
        # zero observed mutant residues in this local translation.
        variant_aa_interval_start = 0
        frame_of_variant_nucleotides = 0
        n_observed_alt = max(0, cdna_variant_end_offset - cdna_first_codon_offset)

    if frameshift:
        # if mutation is a frame shift then every amino acid from the
        # first affected codon to the stop is considered mutant
        # (including any leading residues which happen to match the reference).
        variant_aa_interval_end = max(variant_aa_interval_start, n_amino_acids)
    else:
        # Count codons from the start of the first affected codon, not from
        # the first alternate base. Substitutions can cross codon boundaries
        # too (ATG|AAA -> ATT|CCA changes two amino acids for GAA -> TCC).
        # This also handles in-frame delins without overcounting a codon.
        # For pure deletions, a codon-aligned junction has zero width; an
        # off-boundary junction joins partial codons into one affected codon.
        n_affected_codons = (frame_of_variant_nucleotides + n_observed_alt + 2) // 3
        variant_aa_interval_end = variant_aa_interval_start + n_affected_codons
    return variant_aa_interval_start, variant_aa_interval_end, frameshift


def starts_at_annotated_start_codon(translation):
    """Return whether ``translation`` begins at the transcript's annotated start codon.

    Parameters
    ----------
    translation : Translation
        Observed RNA translation paired with its reference reading-frame context.

    Returns
    -------
    bool
        ``True`` when the aligned RNA prefix reaches or precedes the annotated
        start codon in ``translation.reference_context``.
    """
    context = translation.reference_context
    orf = translation.variant_orf
    matched_from = (
        len(context.sequence_before_variant_locus)
        - len(orf.reference_cdna_sequence_before_variant)
    )
    return bool(
        context.contains_start_codon
        and matched_from <= context.offset_to_first_complete_codon
    )


def translation_protein_completeness(translation):
    """Classify start/stop boundary completeness of an observed RNA translation.

    Returns a string matching :class:`varcode.ProteinCompleteness` values:
    ``"start_to_stop"``, ``"partial_end"``, ``"partial_start"``,
    ``"partial_both"``, or ``"unknown"`` when the translation is empty.

    Parameters
    ----------
    translation : Translation
        Observed local RNA translation.

    Returns
    -------
    str
        Explicit completeness label for downstream ``MutantTranscript.evidence``.
    """
    if not getattr(translation, "amino_acids", ""):
        return "unknown"
    context = getattr(translation, "reference_context", None)
    orf = getattr(translation, "variant_orf", None)
    if (
        context is None
        or orf is None
        or not hasattr(context, "sequence_before_variant_locus")
        or not hasattr(context, "contains_start_codon")
        or not hasattr(context, "offset_to_first_complete_codon")
        or not hasattr(orf, "reference_cdna_sequence_before_variant")
    ):
        return "unknown"
    has_start = starts_at_annotated_start_codon(translation)
    has_stop = bool(getattr(translation, "ends_with_stop_codon", False))
    if has_start and has_stop:
        return "start_to_stop"
    if has_start:
        return "partial_end"
    if has_stop:
        return "partial_start"
    return "partial_both"
