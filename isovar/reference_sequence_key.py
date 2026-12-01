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

"""Sequence key identifying distinct reference transcript contexts around a variant locus."""

from dataclasses import asdict, dataclass

from .dna import reverse_complement_dna
from .logging import get_logger
from .value_object import ValueObject
from .variant_helpers import (
    NoExonicReferenceBases,
    interbase_range_affected_by_variant_on_transcript,
    variant_matches_reference_sequence,
)

logger = get_logger(__name__)


@dataclass(frozen=True)
class ExcludedReferenceContext:
    """Structured diagnostic explaining why a transcript produced no reference context.

    Preserves the original variant coordinates and reference provenance so callers
    can distinguish reference/allele mismatches from intronic or splice-junction
    edits that require an explicitly reconstructed RNA path.
    """

    transcript_id: str
    transcript_name: str
    strand: str
    reason: str
    detail: str
    variant_contig: str
    variant_start: int
    variant_end: int
    variant_ref: str
    variant_alt: str
    reference_name: str | None = None
    exonic_overlap_bases: int | None = None
    variant_ref_length: int | None = None
    observed_transcript_ref: str | None = None
    expected_ref_on_transcript: str | None = None

    def to_dict(self) -> dict:
        """Return a JSON-serializable dictionary representation."""
        return asdict(self)


def _reference_name_for(variant, transcript) -> str | None:
    genome = getattr(variant, "genome", None) or getattr(transcript, "genome", None)
    return getattr(genome, "reference_name", None) if genome is not None else None


def make_reference_context_exclusion(
    variant,
    transcript,
    *,
    reason: str,
    detail: str,
    exonic_overlap_bases: int | None = None,
    variant_ref_length: int | None = None,
    observed_transcript_ref: str | None = None,
    expected_ref_on_transcript: str | None = None,
) -> ExcludedReferenceContext:
    """Build a diagnostic for a variant excluded from a transcript context."""
    variant_end = getattr(variant, "end", variant.start + max(len(variant.ref) - 1, 0))
    return ExcludedReferenceContext(
        transcript_id=getattr(transcript, "id", getattr(transcript, "transcript_id", "")),
        transcript_name=getattr(transcript, "name", ""),
        strand=transcript.strand,
        reason=reason,
        detail=detail,
        variant_contig=str(variant.contig),
        variant_start=int(variant.start),
        variant_end=int(variant_end),
        variant_ref=str(variant.ref),
        variant_alt=str(variant.alt),
        reference_name=_reference_name_for(variant, transcript),
        exonic_overlap_bases=exonic_overlap_bases,
        variant_ref_length=variant_ref_length,
        observed_transcript_ref=observed_transcript_ref,
        expected_ref_on_transcript=expected_ref_on_transcript,
    )


def _classify_reference_mismatch(variant, transcript, full_transcript_sequence):
    """Distinguish a splice-junction-spanning edit from a true reference mismatch."""
    ref_len = len(variant.ref)
    if ref_len == 0:
        return "reference_sequence_mismatch", 0, "", ""

    exonic_pairs = []
    for idx, dna_pos in enumerate(range(variant.start, variant.start + ref_len)):
        try:
            offset = transcript.spliced_offset(dna_pos)
        except ValueError:
            continue
        exonic_pairs.append((idx, offset))

    exonic_count = len(exonic_pairs)
    expected_full = (
        reverse_complement_dna(variant.ref)
        if transcript.strand == "-"
        else variant.ref
    )

    if 0 < exonic_count < ref_len:
        # Verify whether every exonic base of the variant agrees with the
        # transcript sequence before classifying as a splice-junction span.
        exonic_dna_ref = "".join(variant.ref[idx] for idx, _ in exonic_pairs)
        expected_exonic = (
            reverse_complement_dna(exonic_dna_ref)
            if transcript.strand == "-"
            else exonic_dna_ref
        )
        observed_exonic = "".join(
            full_transcript_sequence[offset]
            for _, offset in sorted(exonic_pairs, key=lambda pair: pair[1])
        )
        if observed_exonic == expected_exonic:
            return "spans_splice_junction", exonic_count, observed_exonic, expected_full
        return "reference_sequence_mismatch", exonic_count, observed_exonic, expected_full

    offsets = [offset for _, offset in exonic_pairs]
    observed = (
        full_transcript_sequence[min(offsets):max(offsets) + 1]
        if offsets
        else ""
    )
    return "reference_sequence_mismatch", exonic_count, observed, expected_full


class ReferenceSequenceKey(ValueObject):
    """
    Used to identify and group the distinct sequences occurring on a set of
    transcripts overlapping a variant locus.
    """
    __slots__ = [
        "strand",
        "sequence_before_variant_locus",
        "sequence_at_variant_locus",
        "sequence_after_variant_locus",
    ]

    def __init__(
            self,
            strand,
            sequence_before_variant_locus,
            sequence_at_variant_locus,
            sequence_after_variant_locus):
        if strand not in {'+', '-'}:
            raise ValueError("Invalid strand: '%s'" % strand)
        self.strand = strand
        self.sequence_before_variant_locus = sequence_before_variant_locus
        self.sequence_at_variant_locus = sequence_at_variant_locus
        self.sequence_after_variant_locus = sequence_after_variant_locus

    @classmethod
    def from_variant_and_transcript_with_reason(
            cls, variant, transcript, context_size):
        """Extract a ReferenceSequenceKey or a structured ExcludedReferenceContext.

        Parameters
        ----------
        variant : varcode.Variant
        transcript : pyensembl.Transcript
        context_size : int

        Returns
        -------
        tuple of (ReferenceSequenceKey or None, ExcludedReferenceContext or None)
            Exactly one element is non-None.
        """
        full_transcript_sequence = transcript.sequence

        if full_transcript_sequence is None:
            logger.warning(
                "Expected transcript %s (overlapping %s) to have sequence",
                transcript.name,
                variant)
            return None, make_reference_context_exclusion(
                variant,
                transcript,
                reason="missing_transcript_sequence",
                detail="Transcript %s has no cDNA sequence" % transcript.name,
                variant_ref_length=len(variant.ref),
            )

        # get the interbase range of offsets which capture all reference
        # bases modified by the variant
        try:
            variant_start_offset, variant_end_offset = interbase_range_affected_by_variant_on_transcript(
                variant=variant,
                transcript=transcript)
        except NoExonicReferenceBases as error:
            logger.debug(
                "Skipping transcript %s for variant %s: no exonic reference bases",
                transcript.name,
                variant)
            return None, make_reference_context_exclusion(
                variant,
                transcript,
                reason="no_exonic_reference_bases",
                detail=str(error),
                exonic_overlap_bases=0,
                variant_ref_length=len(variant.ref),
            )

        reference_cdna_at_variant = full_transcript_sequence[
            variant_start_offset:variant_end_offset]

        if not variant_matches_reference_sequence(
                variant=variant,
                strand=transcript.strand,
                ref_seq_on_transcript=reference_cdna_at_variant):
            reason, exonic_bases, observed_ref, expected_ref = _classify_reference_mismatch(
                variant, transcript, full_transcript_sequence
            )
            if reason == "spans_splice_junction":
                detail = (
                    "Variant %s spans an exon/intron splice boundary on transcript %s "
                    "(%d/%d reference bases are exonic); an explicitly reconstructed RNA path "
                    "is required rather than clipping to exons"
                    % (variant, transcript.name, exonic_bases, len(variant.ref))
                )
            else:
                detail = (
                    "Variant %s reference allele (%s on transcript strand) does not match "
                    "transcript %s sequence (%s)"
                    % (variant, expected_ref, transcript.name, observed_ref)
                )
            logger.warning("%s", detail)
            return None, make_reference_context_exclusion(
                variant,
                transcript,
                reason=reason,
                detail=detail,
                exonic_overlap_bases=exonic_bases,
                variant_ref_length=len(variant.ref),
                observed_transcript_ref=observed_ref,
                expected_ref_on_transcript=expected_ref,
            )

        if len(full_transcript_sequence) < 6:
            # need at least 6 nucleotides for a start and stop codon
            logger.warning(
                "Sequence of %s (overlapping %s) too short: %d",
                transcript,
                variant,
                len(full_transcript_sequence))
            return None, make_reference_context_exclusion(
                variant,
                transcript,
                reason="transcript_sequence_too_short",
                detail="Transcript %s sequence length %d is below 6 nt"
                % (transcript.name, len(full_transcript_sequence)),
                exonic_overlap_bases=len(variant.ref),
                variant_ref_length=len(variant.ref),
            )

        logger.debug(
            "Interbase offset range on %s for variant %s = %d:%d",
            transcript.name,
            variant,
            variant_start_offset,
            variant_end_offset)

        reference_cdna_before_variant = full_transcript_sequence[
            max(0, variant_start_offset - context_size):
            variant_start_offset]

        reference_cdna_after_variant = full_transcript_sequence[
            variant_end_offset:
            variant_end_offset + context_size]

        return ReferenceSequenceKey(
            strand=transcript.strand,
            sequence_before_variant_locus=reference_cdna_before_variant,
            sequence_at_variant_locus=reference_cdna_at_variant,
            sequence_after_variant_locus=reference_cdna_after_variant), None

    @classmethod
    def from_variant_and_transcript(
            cls, variant, transcript, context_size):
        """
        Extracts the reference sequence around a variant locus on a particular
        transcript.

        Parameters
        ----------
        variant : varcode.Variant

        transcript : pyensembl.Transcript

        context_size : int

        Returns SequenceKey object.

        Can also return None if Transcript lacks sufficiently long sequence
        """
        key, _ = cls.from_variant_and_transcript_with_reason(
            variant=variant,
            transcript=transcript,
            context_size=context_size)
        return key
