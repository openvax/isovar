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
Since multiple variant sequences can translate to the same amino acid sequence,
this module aggregates equivalent Translation objects into a single
ProteinSequence.
"""

from numbers import Integral, Real

from .common import groupby
from .default_parameters import (
    MIN_PROTEIN_SEQUENCE_SUPPORT_FRACTION,
    PROTEIN_CONTEXT_PEPTIDE_LENGTH,
    PROTEIN_SEQUENCE_PREFERENCE,
)
from .logging import get_logger
from .protein_sequence import ProteinSequence
from .translation_key import TranslationKey
from .variant_initiation import initiation_rank, protein_initiation

logger = get_logger(__name__)


def validate_protein_sequence_preference(preference, peptide_length, min_support_fraction):
    if preference not in ("balanced", "support", "context"):
        raise ValueError("protein_sequence_preference must be balanced, support or context")
    if isinstance(peptide_length, bool) or not isinstance(peptide_length, Integral) or peptide_length < 1:
        raise ValueError("protein_context_peptide_length must be a positive integer")
    if (isinstance(min_support_fraction, bool) or not isinstance(min_support_fraction, Real)
            or not 0 <= min_support_fraction <= 1):
        raise ValueError("min_protein_sequence_support_fraction must be finite and between 0 and 1")


def mutant_peptide_window_count(protein_sequence, peptide_length):
    """Number of full windows overlapping the edit, not the number of epitopes.

    A zero-width deletion junction must be strictly inside a window. Windows
    touching only its boundary contain no novel adjacency. Distinct start
    positions are counted even if repeated sequence makes their strings equal.
    """
    if isinstance(peptide_length, bool) or not isinstance(peptide_length, Integral) or peptide_length < 1:
        raise ValueError("peptide_length must be a positive integer")
    if not protein_sequence.contains_mutation:
        return 0
    start, end = protein_sequence.mutation_start_idx, protein_sequence.mutation_end_idx
    first_start = max(0, start - peptide_length + 1)
    last_start = min(len(protein_sequence.amino_acids) - peptide_length,
                     (end if start < end else start) - 1)
    return max(0, last_start - first_start + 1)


def _num_reference_transcripts(protein_sequence):
    """Count distinct reference transcripts backing a ProteinSequence safely."""
    transcript_ids = set()
    for translation in getattr(protein_sequence, "translations", ()) or ():
        context = getattr(translation, "reference_context", None)
        if context is None:
            continue
        for transcript in getattr(context, "transcripts", ()) or ():
            transcript_ids.add(getattr(transcript, "id", transcript))
    return len(transcript_ids)


def protein_reading_frame_keys(protein_sequence):
    """Return distinct ``(strand, reference_codon_phase, translation_table)`` keys.

    All annotated transcripts translating a variant in the same coding reading
    frame share the same reference CDS codon phase
    ``(len(sequence_before_variant_locus) - offset_to_first_complete_codon) % 3``
    on that strand, independent of upstream UTR/exon length, context-ladder
    window size, or noisy upstream RNA indels.

    Returns an empty ``frozenset`` when translations lack reference-context
    metadata. For annotated SVs the oriented adjacency view replaces strand
    and phase is measured at the observed departure from the coding model.
    """
    keys = set()
    for translation in getattr(protein_sequence, "translations", ()) or ():
        explicit_keys = getattr(translation, "reading_frame_keys", None)
        if explicit_keys is not None:
            keys.update(explicit_keys)
            continue
        if getattr(translation, "is_sv_translation", False):
            continue
        context = getattr(translation, "reference_context", None)
        if context is None:
            continue
        seq_before = getattr(context, "sequence_before_variant_locus", None)
        codon_offset = getattr(context, "offset_to_first_complete_codon", None)
        if seq_before is None or codon_offset is None:
            continue
        strand = getattr(context, "strand", None)
        table = getattr(context, "translation_table", 1)
        keys.add((strand, (len(seq_before) - codon_offset) % 3, table))
    return frozenset(keys)


def distinct_reading_frame_protein_sequences(protein_sequences):
    """Return the highest-ranked protein sequence per distinct coding reading frame.

    Preserves input rank order. For single-frame loci (and candidates lacking
    annotated reading-frame metadata such as synthetic stubs), returns at most ``[protein_sequences[0]]``. For multi-reading-frame
    loci (such as ``CDKN2A`` ``p16INK4a`` / ``p14ARF``), returns the top-ranked
    mutant representative for each distinct expressed coding reading frame.
    """
    protein_sequences = list(protein_sequences)
    if not protein_sequences:
        return []
    first = protein_sequences[0]
    first_keys = protein_reading_frame_keys(first)
    if any(getattr(t, "is_sv_translation", False) for t in getattr(first, "translations", ()) or ()):
        # A single SV protein can represent several frames. An exploratory
        # leader has no annotated frame and must not suppress annotated ones.
        selected = [first]
        seen_frames = set(first_keys)
        for protein in protein_sequences[1:]:
            keys = protein_reading_frame_keys(protein)
            if protein.contains_mutation and keys - seen_frames:
                seen_frames.update(keys)
                selected.append(protein)
        return selected
    if len(first_keys) != 1 or not first.contains_mutation:
        return [first]
    seen_frames = set(first_keys)
    selected = [first]
    for protein in protein_sequences[1:]:
        if not protein.contains_mutation:
            continue
        keys = protein_reading_frame_keys(protein)
        if len(keys) != 1:
            continue
        (frame_key,) = keys
        if frame_key not in seen_frames:
            seen_frames.add(frame_key)
            selected.append(protein)
    return selected


def _sort_single_pool(protein_sequences, preference, peptide_length, min_support_fraction):
    if preference == "support":
        return sorted(
            protein_sequences,
            key=lambda p: (
                p.ascending_sort_key(),
                _num_reference_transcripts(p),
                initiation_rank(protein_initiation(p)),
                p.amino_acids, p.mutation_start_idx, p.mutation_end_idx,
                p.ends_with_stop_codon, p.frameshift,
            ),
            reverse=True,
        )
    best_support = max((p.num_supporting_fragments for p in protein_sequences if p.contains_mutation), default=0)

    def key(p):
        # Compare the reported ratio directly: multiplying e.g. .14 * 50
        # rounds above 7 and would incorrectly reject exactly 7/50 support.
        within_budget = (best_support == 0
                         or p.num_supporting_fragments / best_support >= min_support_fraction)
        return (
            p.contains_mutation,
            within_budget if preference == "balanced" else True,
            mutant_peptide_window_count(p, peptide_length),
            # If no full window is available, retain useful partial context
            # within the same budget; never pretend it is a complete peptide.
            min(len(p.amino_acids), peptide_length),
            p.ascending_sort_key(),
            # Prefer broader annotated transcript consensus on exact context/support
            # ties before falling back to deterministic lexicographic content order.
            _num_reference_transcripts(p),
            initiation_rank(protein_initiation(p)),
            # Deterministic content ties, independent of input/hash order.
            p.amino_acids, p.mutation_start_idx, p.mutation_end_idx,
            p.ends_with_stop_codon, p.frameshift,
        )

    return sorted(protein_sequences, key=key, reverse=True)


def sort_protein_sequences(protein_sequences, preference=PROTEIN_SEQUENCE_PREFERENCE,
                           peptide_length=PROTEIN_CONTEXT_PEPTIDE_LENGTH,
                           min_support_fraction=MIN_PROTEIN_SEQUENCE_SUPPORT_FRACTION):
    """
    Sort candidates without dropping reads or changing their support counts.

    Support ranks by fragments, reads, mismatches and then length.
    Balanced maximizes useful peptide windows within a relative compatible
    read-name support budget. Context ignores that relative budget. Neither
    mode treats the budget as a calibrated confidence or expression estimate.

    Concordant mammalian AUG scores break ties after transcript consensus.

    At multi-reading-frame coding loci (e.g. ``CDKN2A`` ``p16INK4a`` /
    ``p14ARF``), each distinct expressed mutant reading frame selects its best
    representative within its own support budget, and those distinct-frame
    representatives are ranked ahead of redundant shorter context-ladder
    substrings and secondary same-frame hypotheses. Single-frame loci are
    ranked identically to a single flat pool.
    """
    validate_protein_sequence_preference(preference, peptide_length, min_support_fraction)
    protein_sequences = list(protein_sequences)
    if len(protein_sequences) <= 1:
        return protein_sequences

    frame_groups = {}
    for protein in protein_sequences:
        if not protein.contains_mutation:
            continue
        keys = protein_reading_frame_keys(protein)
        if len(keys) == 1:
            (frame_key,) = keys
            frame_groups.setdefault(frame_key, []).append(protein)

    if len(frame_groups) < 2:
        return _sort_single_pool(
            protein_sequences,
            preference=preference,
            peptide_length=peptide_length,
            min_support_fraction=min_support_fraction,
        )

    representatives = [
        _sort_single_pool(
            group,
            preference=preference,
            peptide_length=peptide_length,
            min_support_fraction=min_support_fraction,
        )[0]
        for group in frame_groups.values()
    ]
    representatives = _sort_single_pool(
        representatives,
        preference=preference,
        peptide_length=peptide_length,
        min_support_fraction=min_support_fraction,
    )
    rep_ids = {id(p) for p in representatives}
    remaining = _sort_single_pool(
        [p for p in protein_sequences if id(p) not in rep_ids],
        preference=preference,
        peptide_length=peptide_length,
        min_support_fraction=min_support_fraction,
    )
    return representatives + remaining


def limit_protein_sequences(protein_sequences, max_protein_sequences):
    """Keep top-ranked proteins up to ``max_protein_sequences`` while preserving distinct reading frames.

    Parameters
    ----------
    protein_sequences : iterable of ProteinSequence
        Ranked candidate protein sequences (local, SV, or mixed).
    max_protein_sequences : int or None
        Maximum candidates to retain. ``None``, ``0``, or a negative integer
        keeps all candidates. Distinct expressed reading-frame leaders from
        :func:`distinct_reading_frame_protein_sequences` are always reserved
        before filling any remaining slots in rank order.

    Returns
    -------
    list of ProteinSequence
        Filtered candidates in their original rank order.
    """
    ranked = list(protein_sequences)
    if not max_protein_sequences or max_protein_sequences < 0 or len(ranked) <= max_protein_sequences:
        return ranked
    keep = {id(p) for p in distinct_reading_frame_protein_sequences(ranked)}
    for protein in ranked:
        if len(keep) >= max_protein_sequences:
            break
        keep.add(id(protein))
    return [protein for protein in ranked if id(protein) in keep]


def group_equivalent_translations(translations):
    """
    Convert a list of ``Translation`` or ``SVTranslation`` objects into a
    (potentially smaller) list of ``ProteinSequence`` objects by grouping
    equivalent :class:`TranslationKey` tuples.

    Parameters
    ----------
    translations : iterable of TranslationKey
        Local ``Translation`` and/or ``SVTranslation`` instances.

    Returns
    -------
    list of ProteinSequence
    """
    protein_sequences = []
    translation_groups = groupby(
        translations,
        key_fn=TranslationKey.as_translation_key)
    for equivalent_translations in translation_groups.values():
        protein_sequences.append(ProteinSequence.from_translations(equivalent_translations))
    return protein_sequences


def covered_protein_groups(keys):
    """
    Group proteins whose sequence another protein contains at the same mutation.

    Nothing is joined or summed: this only records which shorter contexts are
    exact windows of a longer one with the same reading frames.

    Parameters
    ----------
    keys : list of tuple
        One ``(frame_contexts, frameshift, mutation_start, sequence)`` per
        protein, in rank order. ``frame_contexts`` is the set of
        ``(strand, variant codon phase, transcript ID)`` behind the protein;
        ``sequence`` ends with ``*`` after a stop codon.

    Returns
    -------
    list of (int, list of int)
        The 0-based index of each representative, a protein no other covers
        (ties go to the better rank), with the indices of every protein it
        covers, itself included. A protein covered by several representatives
        is listed under each.
    """
    def covers(a, b):
        contexts_a, frameshift_a, start_a, sequence_a = a
        contexts_b, frameshift_b, start_b, sequence_b = b
        left = start_a - start_b
        return (contexts_a == contexts_b and frameshift_a == frameshift_b and left >= 0
                and sequence_a[left:left + len(sequence_b)] == sequence_b)

    representatives = [i for i, key in enumerate(keys) if not any(
        j != i and covers(other, key) and (not covers(key, other) or j < i)
        for j, other in enumerate(keys))]
    return [(i, [j for j, key in enumerate(keys) if covers(keys[i], key)]) for i in representatives]
