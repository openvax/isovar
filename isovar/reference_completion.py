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

"""Explicit, opt-in reference-completion hypotheses alongside RNA-derived sequences (#66).

An assembled RNA translation often covers only a local coding window around a
variant rather than the complete transcript from start codon to stop codon.
This module constructs separate, explicitly labelled
:class:`ReferenceCompletionHypothesis` objects by extending compatible RNA
termini with reference transcript sequence while:

- preserving the original RNA-derived ``Translation`` / ``ProteinSequence``
  untouched,
- keeping observed RNA and assumed reference intervals explicit in both cDNA
  and amino-acid coordinates,
- preserving every compatible transcript/frame alternative and read-source
  identity,
- never increasing observed RNA read or fragment support, and
- recording explicit :class:`ReferenceCompletionExclusion` entries whenever a
  transcript has an incompatible terminal mapping, frame mismatch, or missing
  sequence annotation.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from typing import Any

from .genetic_code import translate_cdna
from .protein_sequence import ProteinSequence
from .read_identity import count_reads, fragment_ids, source_read_ids
from .translation import Translation
from .translation_helpers import (
    find_mutant_amino_acid_interval,
    starts_at_annotated_start_codon,
)
from .variant_helpers import interbase_range_affected_by_variant_on_transcript


@dataclass(frozen=True)
class ReferenceCompletionExclusion:
    """Record explaining why a transcript/translation was not reference-completed."""

    transcript_id: str
    reason: str
    detail: str = ""
    observed_amino_acids: str = ""

    def to_dict(self) -> dict[str, Any]:
        return {
            "transcript_id": self.transcript_id,
            "reason": self.reason,
            "detail": self.detail,
            "observed_amino_acids": self.observed_amino_acids,
        }


@dataclass(frozen=True)
class ReferenceCompletionHypothesis:
    """Explicitly labelled coding hypothesis combining observed RNA and assumed reference.

    Downstream callers can distinguish inferred reference continuations from
    pure RNA-observed sequences via ``is_reference_completed``,
    ``evidence_origin``, ``assumed_five_prime_cdna_interval``, and
    ``assumed_three_prime_cdna_interval``.
    """

    transcript_id: str
    transcript_name: str
    gene_id: str
    gene_name: str
    amino_acids: str
    observed_amino_acids: str
    cdna_sequence: str
    observed_cdna_sequence: str
    observed_cdna_interval: tuple[int, int]
    assumed_five_prime_cdna_interval: tuple[int, int] | None
    assumed_three_prime_cdna_interval: tuple[int, int] | None
    observed_aa_interval: tuple[int, int]
    assumed_five_prime_aa_interval: tuple[int, int] | None
    assumed_three_prime_aa_interval: tuple[int, int] | None
    five_prime_junction_aa_index: int | None
    mutation_aa_interval: tuple[int, int]
    five_prime_status: str
    three_prime_status: str
    starts_with_annotated_start_codon: bool
    ends_with_stop_codon: bool
    protein_completeness: str
    frameshift: bool
    contains_mutation: bool
    is_reference_completed: bool
    observed_supporting_reads: int
    observed_supporting_fragments: int
    source_read_ids: tuple[Any, ...]
    source_read_names: tuple[str, ...]
    translation: Translation | None = None

    def __post_init__(self) -> None:
        n_aa = len(self.amino_acids)
        n_cdna = len(self.cdna_sequence)
        for name, interval, limit in (
            ("observed_cdna_interval", self.observed_cdna_interval, n_cdna),
            ("assumed_five_prime_cdna_interval", self.assumed_five_prime_cdna_interval, n_cdna),
            ("assumed_three_prime_cdna_interval", self.assumed_three_prime_cdna_interval, n_cdna),
            ("observed_aa_interval", self.observed_aa_interval, n_aa),
            ("assumed_five_prime_aa_interval", self.assumed_five_prime_aa_interval, n_aa),
            ("assumed_three_prime_aa_interval", self.assumed_three_prime_aa_interval, n_aa),
            ("mutation_aa_interval", self.mutation_aa_interval, n_aa),
        ):
            if interval is None:
                continue
            start, end = interval
            if not (0 <= start <= end <= limit):
                raise ValueError(
                    f"ReferenceCompletionHypothesis.{name} {(start, end)!r} "
                    f"violates 0 <= start <= end <= {limit}"
                )

    @property
    def evidence_origin(self) -> str:
        """Explicit provenance label separating inferred continuations from observed RNA."""
        return (
            "reference_completed_hypothesis"
            if self.is_reference_completed
            else "observed_rna_complete"
        )

    def to_dict(self) -> dict[str, Any]:
        """JSON-ready representation with explicit observed vs. assumed intervals."""
        return {
            "evidence_origin": self.evidence_origin,
            "reference_completion": self.is_reference_completed,
            "transcript_id": self.transcript_id,
            "transcript_name": self.transcript_name,
            "gene_id": self.gene_id,
            "gene_name": self.gene_name,
            "amino_acids": self.amino_acids,
            "observed_amino_acids": self.observed_amino_acids,
            "cdna_sequence": self.cdna_sequence,
            "observed_cdna_sequence": self.observed_cdna_sequence,
            "observed_cdna_interval": list(self.observed_cdna_interval),
            "assumed_five_prime_cdna_interval": (
                list(self.assumed_five_prime_cdna_interval)
                if self.assumed_five_prime_cdna_interval is not None
                else None
            ),
            "assumed_three_prime_cdna_interval": (
                list(self.assumed_three_prime_cdna_interval)
                if self.assumed_three_prime_cdna_interval is not None
                else None
            ),
            "observed_aa_interval": list(self.observed_aa_interval),
            "assumed_five_prime_aa_interval": (
                list(self.assumed_five_prime_aa_interval)
                if self.assumed_five_prime_aa_interval is not None
                else None
            ),
            "assumed_three_prime_aa_interval": (
                list(self.assumed_three_prime_aa_interval)
                if self.assumed_three_prime_aa_interval is not None
                else None
            ),
            "five_prime_junction_aa_index": self.five_prime_junction_aa_index,
            "mutation_aa_interval": list(self.mutation_aa_interval),
            "five_prime_status": self.five_prime_status,
            "three_prime_status": self.three_prime_status,
            "starts_with_annotated_start_codon": self.starts_with_annotated_start_codon,
            "ends_with_stop_codon": self.ends_with_stop_codon,
            "protein_completeness": self.protein_completeness,
            "frameshift": self.frameshift,
            "contains_mutation": self.contains_mutation,
            "observed_supporting_reads": self.observed_supporting_reads,
            "observed_supporting_fragments": self.observed_supporting_fragments,
            "source_read_names": list(self.source_read_names),
        }


@dataclass(frozen=True)
class ReferenceCompletionReport:
    """All reference-completion hypotheses and explicit exclusions for a target."""

    hypotheses: tuple[ReferenceCompletionHypothesis, ...]
    exclusions: tuple[ReferenceCompletionExclusion, ...]

    def __bool__(self) -> bool:
        return bool(self.hypotheses)

    def __len__(self) -> int:
        return len(self.hypotheses)

    def __iter__(self):
        return iter(self.hypotheses)

    def to_dict(self) -> dict[str, Any]:
        return {
            "hypotheses": [h.to_dict() for h in self.hypotheses],
            "exclusions": [e.to_dict() for e in self.exclusions],
        }


def _completeness_label(starts_with_start: bool, ends_with_stop: bool) -> str:
    if starts_with_start and ends_with_stop:
        return "complete"
    if starts_with_start:
        return "partial_3p"
    if ends_with_stop:
        return "partial_5p"
    return "partial_both"


def _source_provenance(translation: Translation) -> tuple[int, int, tuple[Any, ...], tuple[str, ...]]:
    reads = tuple(translation.reads)
    n_reads = count_reads(reads)
    n_fragments = len(fragment_ids(reads))
    seg_ids = sorted(
        {key for r in reads for key in source_read_ids(r)},
        key=lambda item: repr(item),
    )
    read_names = tuple(sorted({str(getattr(r, "name", "")) for r in reads if getattr(r, "name", None)}))
    return n_reads, n_fragments, tuple(seg_ids), read_names


def _complete_translation_on_transcript(
    translation: Translation,
    transcript: Any,
    *,
    terminal_anchor_bases: int = 3,
    include_already_complete: bool = True,
) -> tuple[ReferenceCompletionHypothesis | None, ReferenceCompletionExclusion | None]:
    tx_id = str(getattr(transcript, "id", "") or "")
    tx_name = str(getattr(transcript, "name", "") or "")
    gene_id = str(getattr(transcript, "gene_id", "") or "")
    gene_name = str(getattr(transcript, "gene_name", "") or "")
    obs_aa = str(translation.amino_acids)

    tx_seq = getattr(transcript, "sequence", None)
    if not tx_seq:
        return None, ReferenceCompletionExclusion(
            transcript_id=tx_id,
            reason="missing_transcript_sequence",
            detail="Reference transcript has no cDNA sequence",
            observed_amino_acids=obs_aa,
        )
    tx_seq = str(tx_seq).upper()

    variant = translation.reference_context.variant
    orf = translation.variant_orf
    obs_cdna = str(orf.cdna_sequence).upper()
    var_start_in_obs = int(orf.variant_cdna_interval_start)
    var_end_in_obs = int(orf.variant_cdna_interval_end)
    obs_prefix = obs_cdna[:var_start_in_obs]
    obs_suffix = obs_cdna[var_end_in_obs:]
    ref_prefix = str(orf.reference_cdna_sequence_before_variant).upper()
    ref_suffix = str(orf.reference_cdna_sequence_after_variant).upper()

    try:
        ref_var_start, ref_var_end = interbase_range_affected_by_variant_on_transcript(
            variant, transcript
        )
    except Exception as error:
        return None, ReferenceCompletionExclusion(
            transcript_id=tx_id,
            reason="variant_not_on_transcript",
            detail=str(error),
            observed_amino_acids=obs_aa,
        )

    # ------------------------------------------------------------------
    # 1. 5' terminal anchor validation and optional reference completion
    # ------------------------------------------------------------------
    obs_5p_anchor = ref_var_start - len(ref_prefix)
    if obs_5p_anchor < 0 or obs_5p_anchor > len(tx_seq):
        return None, ReferenceCompletionExclusion(
            transcript_id=tx_id,
            reason="incompatible_5p_terminal",
            detail=(
                f"Observed 5' anchor {obs_5p_anchor} lies outside transcript "
                f"{tx_id} (length {len(tx_seq)})"
            ),
            observed_amino_acids=obs_aa,
        )

    expected_ref_prefix = tx_seq[obs_5p_anchor:ref_var_start]
    if ref_prefix and expected_ref_prefix != ref_prefix:
        return None, ReferenceCompletionExclusion(
            transcript_id=tx_id,
            reason="incompatible_5p_terminal",
            detail=f"Reference prefix disagrees with transcript {tx_id} sequence",
            observed_amino_acids=obs_aa,
        )

    start_offsets = getattr(transcript, "start_codon_spliced_offsets", None)
    cds_start = min(start_offsets) if start_offsets else None
    already_at_start = bool(starts_at_annotated_start_codon(translation))

    assumed_5p_cdna = ""
    if already_at_start or (cds_start is not None and obs_5p_anchor <= cds_start):
        five_prime_status = "observed_complete"
        starts_with_start = cds_start is not None
    elif cds_start is None:
        five_prime_status = "reference_partial_5p"
        starts_with_start = False
    else:
        # Observed RNA starts downstream of the annotated start codon.
        # Verify 5' terminal bases agree at the attachment boundary and reading frame matches.
        if obs_prefix and expected_ref_prefix and terminal_anchor_bases > 0:
            check_len = min(terminal_anchor_bases, len(obs_prefix), len(expected_ref_prefix))
            if obs_prefix[:check_len] != expected_ref_prefix[:check_len]:
                return None, ReferenceCompletionExclusion(
                    transcript_id=tx_id,
                    reason="incompatible_5p_terminal",
                    detail=(
                        f"Observed 5' terminal bases {obs_prefix[:check_len]!r} disagree "
                        f"with transcript {tx_id} reference {expected_ref_prefix[:check_len]!r}"
                    ),
                    observed_amino_acids=obs_aa,
                )
        candidate_5p = tx_seq[cds_start:obs_5p_anchor]
        if (len(candidate_5p) + int(orf.offset_to_first_complete_codon)) % 3 != 0:
            return None, ReferenceCompletionExclusion(
                transcript_id=tx_id,
                reason="incompatible_5p_reading_frame",
                detail=(
                    f"Prepending {len(candidate_5p)} nt from annotated start codon "
                    f"shifts reading frame (offset_to_first_complete_codon="
                    f"{orf.offset_to_first_complete_codon})"
                ),
                observed_amino_acids=obs_aa,
            )
        # Ensure the assumed 5' reference coding span itself does not terminate prematurely.
        upstream_codons_len = (len(candidate_5p) // 3) * 3
        if upstream_codons_len > 0:
            try:
                _, upstream_stopped = translate_cdna(
                    candidate_5p[:upstream_codons_len],
                    first_codon_is_start=True,
                    translation_table=translation.reference_context.translation_table,
                )
            except KeyError as error:
                return None, ReferenceCompletionExclusion(
                    transcript_id=tx_id,
                    reason="ambiguous_reference_sequence",
                    detail=f"Upstream reference CDS on {tx_id} contains non-ACGT bases ({error})",
                    observed_amino_acids=obs_aa,
                )
            if upstream_stopped:
                return None, ReferenceCompletionExclusion(
                    transcript_id=tx_id,
                    reason="premature_stop_in_5p_reference",
                    detail=f"Upstream reference CDS on {tx_id} contains an in-frame stop codon",
                    observed_amino_acids=obs_aa,
                )
        assumed_5p_cdna = candidate_5p
        five_prime_status = "reference_completed"
        starts_with_start = True

    # ------------------------------------------------------------------
    # 2. 3' terminal anchor validation and optional reference completion
    # ------------------------------------------------------------------
    raw_3p_tail = ""
    if translation.ends_with_stop_codon:
        three_prime_status = "observed_complete"
    else:
        if ref_suffix:
            ref_suffix_end = ref_var_end + len(ref_suffix)
            if ref_suffix_end > len(tx_seq) or tx_seq[ref_var_end:ref_suffix_end] != ref_suffix:
                return None, ReferenceCompletionExclusion(
                    transcript_id=tx_id,
                    reason="incompatible_3p_terminal",
                    detail=f"Reference suffix disagrees with transcript {tx_id} sequence",
                    observed_amino_acids=obs_aa,
                )
        obs_3p_anchor = ref_var_end + len(obs_suffix)
        if obs_3p_anchor < ref_var_end or obs_3p_anchor > len(tx_seq):
            return None, ReferenceCompletionExclusion(
                transcript_id=tx_id,
                reason="incompatible_3p_terminal",
                detail=(
                    f"Observed 3' anchor {obs_3p_anchor} lies outside transcript "
                    f"{tx_id} (length {len(tx_seq)})"
                ),
                observed_amino_acids=obs_aa,
            )
        expected_obs_suffix = tx_seq[ref_var_end:obs_3p_anchor]
        if obs_suffix and expected_obs_suffix and terminal_anchor_bases > 0:
            check_len = min(terminal_anchor_bases, len(obs_suffix), len(expected_obs_suffix))
            if obs_suffix[-check_len:] != expected_obs_suffix[-check_len:]:
                return None, ReferenceCompletionExclusion(
                    transcript_id=tx_id,
                    reason="incompatible_3p_terminal",
                    detail=(
                        f"Observed 3' terminal bases {obs_suffix[-check_len:]!r} disagree "
                        f"with transcript {tx_id} reference {expected_obs_suffix[-check_len:]!r}"
                    ),
                    observed_amino_acids=obs_aa,
                )
        if obs_3p_anchor == len(tx_seq):
            three_prime_status = "transcript_end_reached"
        else:
            raw_3p_tail = tx_seq[obs_3p_anchor:]
            three_prime_status = "reference_completed"

    # ------------------------------------------------------------------
    # 3. Assemble completed cDNA, translate, and compute exact intervals
    # ------------------------------------------------------------------
    coding_start_offset = 0 if assumed_5p_cdna else int(orf.offset_to_first_complete_codon)
    full_candidate_cdna = assumed_5p_cdna + obs_cdna + raw_3p_tail
    # When observed RNA already spans the annotated start codon, keep its
    # observed translation semantics so non-AUG starts (e.g. CUG -> L) are
    # not silently rewritten to 'M'.
    translate_first_as_start = (
        starts_with_start if assumed_5p_cdna else (starts_with_start and obs_aa.startswith("M"))
    )
    try:
        completed_aa, ends_with_stop = translate_cdna(
            full_candidate_cdna[coding_start_offset:],
            first_codon_is_start=translate_first_as_start,
            translation_table=translation.reference_context.translation_table,
        )
    except KeyError as error:
        return None, ReferenceCompletionExclusion(
            transcript_id=tx_id,
            reason="ambiguous_reference_sequence",
            detail=f"Reference-completed cDNA on {tx_id} contains non-ACGT bases ({error})",
            observed_amino_acids=obs_aa,
        )
    coding_nt_len = 3 * len(completed_aa) + (3 if ends_with_stop else 0)
    coding_end_offset = coding_start_offset + coding_nt_len

    obs_cdna_start = len(assumed_5p_cdna)
    obs_cdna_end = obs_cdna_start + len(obs_cdna)
    used_3p_len = max(0, coding_end_offset - obs_cdna_end)
    used_3p_cdna = raw_3p_tail[:used_3p_len]
    final_cdna = assumed_5p_cdna + obs_cdna + used_3p_cdna

    if three_prime_status == "reference_completed" and used_3p_len == 0:
        three_prime_status = (
            "observed_complete" if ends_with_stop else "transcript_end_reached"
        )

    is_reference_completed = bool(assumed_5p_cdna) or bool(used_3p_cdna)
    if not is_reference_completed and not include_already_complete:
        return None, ReferenceCompletionExclusion(
            transcript_id=tx_id,
            reason="no_reference_completion_needed",
            detail="Observed RNA already spans the available coding extent",
            observed_amino_acids=obs_aa,
        )

    assumed_5p_cdna_interval = (0, obs_cdna_start) if assumed_5p_cdna else None
    assumed_3p_cdna_interval = (
        (obs_cdna_end, obs_cdna_end + used_3p_len) if used_3p_cdna else None
    )

    if assumed_5p_cdna:
        raw_obs_aa_start = (len(assumed_5p_cdna) + int(orf.offset_to_first_complete_codon)) // 3
        assumed_5p_aa_end = min(len(completed_aa), len(assumed_5p_cdna) // 3)
        five_prime_junction_aa = (
            assumed_5p_aa_end
            if (len(assumed_5p_cdna) % 3) != 0 and assumed_5p_aa_end < len(completed_aa)
            else None
        )
        assumed_5p_aa_interval = (0, assumed_5p_aa_end) if assumed_5p_aa_end > 0 else None
        obs_aa_start = min(len(completed_aa), raw_obs_aa_start)
    else:
        obs_aa_start = 0
        five_prime_junction_aa = None
        assumed_5p_aa_interval = None

    obs_cdna_codons_end = max(obs_aa_start, (obs_cdna_end - coding_start_offset) // 3)
    obs_aa_end = min(len(completed_aa), max(obs_aa_start + len(obs_aa), obs_cdna_codons_end))
    assumed_3p_aa_interval = (
        (obs_aa_end, len(completed_aa)) if obs_aa_end < len(completed_aa) else None
    )

    full_var_start = obs_cdna_start + int(orf.variant_cdna_interval_start)
    full_var_end = obs_cdna_start + int(orf.variant_cdna_interval_end)
    raw_mut_start, raw_mut_end, completed_frameshift = find_mutant_amino_acid_interval(
        cdna_sequence=final_cdna,
        cdna_first_codon_offset=coding_start_offset,
        cdna_variant_start_offset=full_var_start,
        cdna_variant_end_offset=full_var_end,
        n_ref=len(translation.reference_context.sequence_at_variant_locus),
        n_amino_acids=len(completed_aa),
    )
    mut_start_aa = min(len(completed_aa), raw_mut_start)
    mut_end_aa = min(len(completed_aa), max(mut_start_aa, raw_mut_end))
    if mut_end_aa == mut_start_aa:
        completed_contains_mutation = (0 < mut_start_aa < len(completed_aa))
    else:
        completed_contains_mutation = len(completed_aa) > mut_start_aa

    n_reads, n_fragments, seg_ids, read_names = _source_provenance(translation)
    hypothesis = ReferenceCompletionHypothesis(
        transcript_id=tx_id,
        transcript_name=tx_name,
        gene_id=gene_id,
        gene_name=gene_name,
        amino_acids=completed_aa,
        observed_amino_acids=obs_aa,
        cdna_sequence=final_cdna,
        observed_cdna_sequence=obs_cdna,
        observed_cdna_interval=(obs_cdna_start, obs_cdna_end),
        assumed_five_prime_cdna_interval=assumed_5p_cdna_interval,
        assumed_three_prime_cdna_interval=assumed_3p_cdna_interval,
        observed_aa_interval=(obs_aa_start, obs_aa_end),
        assumed_five_prime_aa_interval=assumed_5p_aa_interval,
        assumed_three_prime_aa_interval=assumed_3p_aa_interval,
        five_prime_junction_aa_index=five_prime_junction_aa,
        mutation_aa_interval=(mut_start_aa, mut_end_aa),
        five_prime_status=five_prime_status,
        three_prime_status=three_prime_status,
        starts_with_annotated_start_codon=starts_with_start,
        ends_with_stop_codon=ends_with_stop,
        protein_completeness=_completeness_label(starts_with_start, ends_with_stop),
        frameshift=bool(completed_frameshift),
        contains_mutation=completed_contains_mutation,
        is_reference_completed=is_reference_completed,
        observed_supporting_reads=n_reads,
        observed_supporting_fragments=n_fragments,
        source_read_ids=seg_ids,
        source_read_names=read_names,
        translation=translation,
    )
    return hypothesis, None


def _extract_translations(target: Any) -> list[Translation]:
    if isinstance(target, Translation):
        return [target]
    if isinstance(target, ProteinSequence):
        return list(target.translations)
    if hasattr(target, "sorted_protein_sequences"):
        out: list[Translation] = []
        for protein in target.sorted_protein_sequences or ():
            out.extend(getattr(protein, "translations", ()) or ())
        return out
    if isinstance(target, Iterable) and not isinstance(target, (str, bytes)):
        out = []
        for item in target:
            out.extend(_extract_translations(item))
        return out
    raise TypeError(
        "reference_completion_hypotheses expects a Translation, ProteinSequence, "
        f"IsovarResult, or iterable thereof; got {type(target).__name__}"
    )


def reference_completion_hypotheses(
    target: Any,
    *,
    include_already_complete: bool = True,
    terminal_anchor_bases: int = 3,
) -> ReferenceCompletionReport:
    """Build explicit reference-completion hypotheses alongside RNA-derived translations.

    Parameters
    ----------
    target : Translation, ProteinSequence, IsovarResult, or iterable
        Observed RNA coding translation(s) to evaluate for reference completion.
        The input objects and their observed RNA support are never modified.
    include_already_complete : bool, optional
        If ``True`` (default), retain translations whose RNA ends are already
        complete with ``is_reference_completed=False`` and empty assumed
        intervals. If ``False``, emit only hypotheses that actually append
        assumed 5' or 3' reference sequence (recording already-complete
        transcripts in ``exclusions``).
    terminal_anchor_bases : int, optional
        Number of observed terminal bases that must agree with the reference
        transcript at an attachment boundary before extending that end
        (default ``3``; set ``0`` to disable terminal-base checking).

    Returns
    -------
    ReferenceCompletionReport
        Contains ``hypotheses`` (all compatible transcript/frame alternatives)
        and ``exclusions`` (explicit reasons when a transcript could not be
        completed or no translations/transcripts were available).
    """
    if terminal_anchor_bases < 0:
        raise ValueError("terminal_anchor_bases must be >= 0")

    translations = _extract_translations(target)
    if not translations:
        return ReferenceCompletionReport(
            hypotheses=(),
            exclusions=(
                ReferenceCompletionExclusion(
                    transcript_id="",
                    reason="no_observed_translations",
                    detail="No RNA-derived translations available for reference completion",
                ),
            ),
        )

    hypotheses: list[ReferenceCompletionHypothesis] = []
    exclusions: list[ReferenceCompletionExclusion] = []
    seen_keys: set[
        tuple[str, str, str, tuple[int, int], tuple[int, int], tuple[str, ...]]
    ] = set()

    for translation in translations:
        transcripts = tuple(getattr(translation.reference_context, "transcripts", ()) or ())
        if not transcripts:
            exclusions.append(
                ReferenceCompletionExclusion(
                    transcript_id="",
                    reason="no_reference_transcripts",
                    detail="ReferenceContext carries no reference transcripts",
                    observed_amino_acids=str(translation.amino_acids),
                )
            )
            continue
        for transcript in transcripts:
            hyp, excl = _complete_translation_on_transcript(
                translation,
                transcript,
                terminal_anchor_bases=terminal_anchor_bases,
                include_already_complete=include_already_complete,
            )
            if excl is not None:
                exclusions.append(excl)
            if hyp is not None:
                dedup_key = (
                    hyp.transcript_id,
                    hyp.cdna_sequence,
                    hyp.amino_acids,
                    hyp.observed_cdna_interval,
                    hyp.mutation_aa_interval,
                    hyp.source_read_ids,
                )
                if dedup_key not in seen_keys:
                    seen_keys.add(dedup_key)
                    hypotheses.append(hyp)

    return ReferenceCompletionReport(
        hypotheses=tuple(hypotheses),
        exclusions=tuple(exclusions),
    )
