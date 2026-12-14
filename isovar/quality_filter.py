"""Opt-in focal-allele quality filtering and reported-Phred weighting (#8).

Strictly separate from :class:`isovar.base_quality.BaseQualityPolicy`, which
only assesses reported qualities without changing reconstruction.
`QualityFilter` lets callers opt into focal-allele filtering and reported-Phred
weighting and run a before/after sequence comparison while preserving:

- raw integer read and fragment counts alongside filtered counts;
- explicit handling of missing/unknown QUAL (default ``unknown_quality="keep"``,
  never treated as Q0);
- deletion-anchor semantics (default ``deletion_anchors="keep"`` so flanking
  anchor Phred scores are never treated as a posterior for missing bases);
- explicit metadata stating that reported Phred weights are not calibrated
  cross-platform error probabilities.
"""

from __future__ import annotations

from dataclasses import dataclass
from numbers import Integral
from typing import Any, Iterable, Literal, NamedTuple

from .base_quality import BaseQualityPolicy
from .protein_hypotheses import literal_variant_record, variant_event_id
from .protein_sequence_creator import ProteinSequenceCreator
from .read_evidence import ReadEvidence
from .read_identity import count_reads, fragment_ids

SCHEMA = "isovar.quality_filter_comparison.v1"

UnknownQualityAction = Literal["keep", "drop"]
DeletionAnchorAction = Literal["keep", "filter"]
WeightMode = Literal["phred", "none"]

_UNKNOWN_ACTIONS = frozenset(("keep", "drop"))
_DELETION_ACTIONS = frozenset(("keep", "filter"))
_WEIGHT_MODES = frozenset(("phred", "none"))

DEFAULT_CALIBRATION_LIMITS = (
    "Reported Phred scores are caller-supplied quality declarations, not calibrated "
    "cross-platform sequence correctness probabilities. Illumina, ONT, and PacBio "
    "basecallers differ in Q-score calibration and homopolymer/indel behavior; "
    "missing QUAL is unknown (not Q0), and deletion flanking-anchor qualities do "
    "not measure deletion confidence."
)


class QualityDecision(NamedTuple):
    """Per-observation filtering and weighting decision under a `QualityFilter`."""

    decision: Literal["retain", "filter_low_quality", "filter_unknown_quality"]
    reason: str
    is_deletion_anchor_only: bool
    minimum_reported_quality: int | None
    reported_weight: float | None


@dataclass(frozen=True)
class QualityFilter:
    """Opt-in focal-allele quality filter and reported-Phred weighting policy.

    Parameters
    ----------
    min_base_quality : int
        Minimum reported Phred score (0..254, inclusive) for focal-allele bases.
        Not a universal cross-platform cutoff.
    unknown_quality : {'keep', 'drop'}
        How to handle missing/unknown focal-allele quality (missing ``QUAL``,
        BAM sentinel 255, or missing provenance). Default ``'keep'`` so missing
        QUAL is never silently conflated with Q0.
    deletion_anchors : {'keep', 'filter'}
        How to handle empty-allele observations (deletions or reference support
        at insertions) whose footprints only have ``flanking_anchors``. Default
        ``'keep'`` so anchor qualities are not treated as deletion confidence.
    weight_mode : {'phred', 'none'}
        When ``'phred'``, computes ``1 - 10**(-min_Q/10)`` for known non-empty
        allele bases and ``None`` for unknown qualities or deletion anchors.
        Explicitly uncalibrated (``calibrated_probability=False``).
    calibration_label : str, optional
        Optional label naming the platform/library or empirical control set.
    calibration_limits : str, optional
        Statement of calibration scope and limitations.
    """

    min_base_quality: int
    unknown_quality: UnknownQualityAction = "keep"
    deletion_anchors: DeletionAnchorAction = "keep"
    weight_mode: WeightMode = "phred"
    calibration_label: str | None = None
    calibration_limits: str = DEFAULT_CALIBRATION_LIMITS

    def __post_init__(self):
        if (
            isinstance(self.min_base_quality, bool)
            or not isinstance(self.min_base_quality, Integral)
            or not 0 <= self.min_base_quality < 255
        ):
            raise ValueError("min_base_quality must be an integer from 0 to 254")
        if self.unknown_quality not in _UNKNOWN_ACTIONS:
            raise ValueError(
                f"unknown_quality must be one of {sorted(_UNKNOWN_ACTIONS)}, "
                f"got {self.unknown_quality!r}"
            )
        if self.deletion_anchors not in _DELETION_ACTIONS:
            raise ValueError(
                f"deletion_anchors must be one of {sorted(_DELETION_ACTIONS)}, "
                f"got {self.deletion_anchors!r}"
            )
        if self.weight_mode not in _WEIGHT_MODES:
            raise ValueError(
                f"weight_mode must be one of {sorted(_WEIGHT_MODES)}, got {self.weight_mode!r}"
            )

    def base_quality_policy(self) -> BaseQualityPolicy:
        """Return the underlying assessment-only :class:`BaseQualityPolicy`."""
        return BaseQualityPolicy(int(self.min_base_quality))

    def description(self) -> dict[str, Any]:
        """JSON-ready metadata distinguishing filtering from reported assessments."""
        return dict(
            min_base_quality=int(self.min_base_quality),
            scope="focal_allele",
            unknown_quality=self.unknown_quality,
            deletion_anchors=self.deletion_anchors,
            weight_mode=self.weight_mode,
            reconstruction_filtered=True,
            calibrated_probability=False,
            calibration_label=self.calibration_label,
            calibration_limits=self.calibration_limits,
        )

    def _weight_for(self, min_q: int | None, *, is_anchor_only: bool) -> float | None:
        if self.weight_mode == "none" or min_q is None or is_anchor_only:
            return None
        return round(1.0 - (10.0 ** (-float(min_q) / 10.0)), 6)

    def evaluate(self, read: Any) -> QualityDecision:
        """Evaluate one AlleleRead using its original ``AlleleQualityFootprint``s.

        Never mutates ``read`` or its footprints. Merged overlapping mates are
        evaluated across matching-allele source footprints: any known failure
        fails unless exempted by ``deletion_anchors == "keep"``.
        """
        footprints = tuple(getattr(read, "source_allele_qualities", ()))
        assessments = self.base_quality_policy().assess(read)
        matching_footprints = [fp for fp in footprints if fp.allele == read.allele]
        is_anchor_only = bool(matching_footprints) and all(
            fp.role == "flanking_anchors" for fp in matching_footprints
        )

        known_mins = [
            int(a.minimum_reported_quality)
            for a in assessments
            if a.reason != "source_allele_disagrees"
            and isinstance(a.minimum_reported_quality, Integral)
            and not isinstance(a.minimum_reported_quality, bool)
        ]
        min_q = min(known_mins) if known_mins else None

        relevant = [a for a in assessments if a.reason != "source_allele_disagrees"]
        has_failed = any(a.status == "failed" for a in relevant)
        has_passed = any(a.status == "passed" for a in relevant)

        if is_anchor_only and self.deletion_anchors == "keep":
            return QualityDecision(
                decision="retain",
                reason="deletion_anchor_kept_unfiltered",
                is_deletion_anchor_only=True,
                minimum_reported_quality=min_q,
                reported_weight=None,
            )

        if has_failed:
            return QualityDecision(
                decision="filter_low_quality",
                reason="below_min_base_quality",
                is_deletion_anchor_only=is_anchor_only,
                minimum_reported_quality=min_q,
                reported_weight=self._weight_for(min_q, is_anchor_only=is_anchor_only),
            )

        if has_passed:
            return QualityDecision(
                decision="retain",
                reason="reported_quality_meets_threshold",
                is_deletion_anchor_only=is_anchor_only,
                minimum_reported_quality=min_q,
                reported_weight=self._weight_for(min_q, is_anchor_only=is_anchor_only),
            )

        if self.unknown_quality == "drop":
            return QualityDecision(
                decision="filter_unknown_quality",
                reason="unknown_quality_dropped",
                is_deletion_anchor_only=is_anchor_only,
                minimum_reported_quality=min_q,
                reported_weight=None,
            )
        return QualityDecision(
            decision="retain",
            reason="unknown_quality_retained",
            is_deletion_anchor_only=is_anchor_only,
            minimum_reported_quality=min_q,
            reported_weight=None,
        )


def _count_reads_and_fragments(reads: Iterable[Any]) -> dict[str, int]:
    read_list = list(reads)
    return dict(reads=count_reads(read_list), fragments=len(fragment_ids(read_list)))


@dataclass(frozen=True)
class FilteredEvidence:
    """Filtered ReadEvidence paired with untouched raw counts and removed-read audits."""

    quality_filter: QualityFilter
    raw_read_evidence: ReadEvidence
    filtered_read_evidence: ReadEvidence
    removed_low_quality: dict[str, tuple[Any, ...]]
    removed_unknown_quality: dict[str, tuple[Any, ...]]
    effective_weight_summary: dict[str, dict[str, Any]]

    def count_summary(self) -> dict[str, Any]:
        """Return JSON-ready raw, filtered, removed, and weighted counts per allele."""
        alleles = ("ref", "alt", "other")
        return dict(
            raw={a: _count_reads_and_fragments(getattr(self.raw_read_evidence, a + "_reads")) for a in alleles},
            filtered={
                a: _count_reads_and_fragments(getattr(self.filtered_read_evidence, a + "_reads"))
                for a in alleles
            },
            removed_low_quality={
                a: _count_reads_and_fragments(self.removed_low_quality[a]) for a in alleles
            },
            removed_unknown_quality={
                a: _count_reads_and_fragments(self.removed_unknown_quality[a]) for a in alleles
            },
            effective_weights=self.effective_weight_summary,
        )


def filter_read_evidence(
    read_evidence: ReadEvidence,
    quality_filter: QualityFilter,
) -> FilteredEvidence:
    """Filter a :class:`ReadEvidence` under an explicit :class:`QualityFilter`.

    Original ``ReadEvidence``, footprints, and raw counts are never mutated.
    """
    retained: dict[str, list[Any]] = {}
    removed_low: dict[str, tuple[Any, ...]] = {}
    removed_unknown: dict[str, tuple[Any, ...]] = {}
    weight_summary: dict[str, dict[str, Any]] = {}

    for allele in ("ref", "alt", "other"):
        reads = list(getattr(read_evidence, allele + "_reads"))
        kept: list[Any] = []
        low: list[Any] = []
        unk: list[Any] = []
        weighted_count = 0
        weight_sum = 0.0
        unweighted_count = 0
        for read in reads:
            decision = quality_filter.evaluate(read)
            if decision.decision == "retain":
                kept.append(read)
                if decision.reported_weight is not None:
                    weighted_count += 1
                    weight_sum += decision.reported_weight
                else:
                    unweighted_count += 1
            elif decision.decision == "filter_low_quality":
                low.append(read)
            else:
                unk.append(read)
        retained[allele] = kept
        removed_low[allele] = tuple(low)
        removed_unknown[allele] = tuple(unk)
        weight_summary[allele] = dict(
            weighted_retained_reads=weighted_count,
            reported_phred_weight_sum=round(weight_sum, 6) if weighted_count else 0.0,
            unweighted_unknown_or_anchor_reads=unweighted_count,
            calibrated_probability=False,
        )

    filtered = ReadEvidence(
        trimmed_base1_start=read_evidence.trimmed_base1_start,
        trimmed_ref=read_evidence.trimmed_ref,
        trimmed_alt=read_evidence.trimmed_alt,
        ref_reads=retained["ref"],
        alt_reads=retained["alt"],
        other_reads=retained["other"],
    )
    return FilteredEvidence(
        quality_filter=quality_filter,
        raw_read_evidence=read_evidence,
        filtered_read_evidence=filtered,
        removed_low_quality=removed_low,
        removed_unknown_quality=removed_unknown,
        effective_weight_summary=weight_summary,
    )


def _protein_snapshot(proteins: Iterable[Any]) -> list[dict[str, Any]]:
    rows = []
    for p in proteins:
        rows.append(
            dict(
                amino_acids=p.amino_acids,
                mutant_amino_acids=p.mutant_amino_acids,
                mutation_start_idx=p.mutation_start_idx,
                mutation_end_idx=p.mutation_end_idx,
                ends_with_stop_codon=bool(p.ends_with_stop_codon),
                num_supporting_reads=count_reads(p.supporting_reads),
                num_supporting_fragments=len(fragment_ids(p.supporting_reads)),
            )
        )
    return rows


def compare_quality_filter(
    isovar_results: Iterable[Any],
    quality_filter: QualityFilter,
    *,
    protein_sequence_creator: ProteinSequenceCreator | None = None,
    transcript_id_whitelist: set[str] | None = None,
) -> dict[str, Any]:
    """Compare complete reconstructed sequences and evidence before vs. after a `QualityFilter`.

    Parameters
    ----------
    isovar_results : iterable of IsovarResult
        Unfiltered Isovar results (from ``run_isovar``).
    quality_filter : QualityFilter
        Opt-in focal-allele quality filter and weighting policy.
    protein_sequence_creator : ProteinSequenceCreator, optional
        Creator for filtered reconstruction. Defaults to each result's recorded
        ``protein_sequence_settings``.
    transcript_id_whitelist : set of str, optional
        Optional transcript whitelist matching the original run.

    Returns
    -------
    dict
        Versioned JSON-ready before/after comparison (``isovar.quality_filter_comparison.v1``)
        preserving raw integer counts, filtered counts, removed-read audits,
        reported-Phred weights, and complete before/after protein sequences.
    """
    events = []
    for result in isovar_results:
        variant = result.variant
        filtered_bundle = filter_read_evidence(result.read_evidence, quality_filter)
        if protein_sequence_creator is not None:
            creator = protein_sequence_creator
        elif result.protein_sequence_settings is not None:
            creator = ProteinSequenceCreator(**dict(result.protein_sequence_settings))
        else:
            creator = ProteinSequenceCreator()

        before_proteins = list(result.sorted_protein_sequences)
        after_proteins = list(
            creator.sorted_protein_sequences_for_variant(
                variant,
                filtered_bundle.filtered_read_evidence,
                transcript_id_whitelist=transcript_id_whitelist,
            )
        )
        known_variants = next(
            (p.known_variants for p in before_proteins if p.known_variants is not None),
            None,
        )
        if known_variants is not None:
            after_proteins = [p.with_known_variants(known_variants) for p in after_proteins]

        before_snap = _protein_snapshot(before_proteins)
        after_snap = _protein_snapshot(after_proteins)
        before_seqs = [row["amino_acids"] for row in before_snap]
        after_seqs = [row["amino_acids"] for row in after_snap]
        before_top = before_seqs[0] if before_seqs else None
        after_top = after_seqs[0] if after_seqs else None

        counts = filtered_bundle.count_summary()
        events.append(
            dict(
                event_id=variant_event_id(variant),
                variant=literal_variant_record(variant),
                counts=counts,
                before_protein_sequences=before_snap,
                after_protein_sequences=after_snap,
                sequence_set_changed=(before_seqs != after_seqs),
                top_protein_changed=(before_top != after_top),
                lost_all_proteins=(bool(before_seqs) and not after_seqs),
                had_phasing=bool(getattr(result, "phasing", None)),
            )
        )

    return dict(
        schema=SCHEMA,
        quality_filter=quality_filter.description(),
        events=events,
    )
