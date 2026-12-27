"""Matched-normal genotypes and reference confidence, without absence inference.

This layer assesses already retrieved VCF records. Acquisition, specimen
assignment and caller-product selection are explicit source-manifest decisions.
"""

from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from math import isfinite
from typing import Literal, TypedDict

from pysam import VariantRecord
from varcode import Variant

from .contig_resolution import reference_contig_key, variant_reference_name


NormalState = Literal["alternate_observed", "conflicting_calls", "confidently_reference",
                      "other_allele_observed", "uncalled", "variant_only_absence", "unavailable"]
NormalRecordKind = Literal["reference_block", "per_site_reference", "literal_site", "symbolic_variant"]

NON_REF_PLACEHOLDER_ALLELES = frozenset({"<NON_REF>", "<*>"})
_DNA_BASES = frozenset("ACGT")


def is_literal_dna_allele(allele: str) -> bool:
    """Return True if ``allele`` is a nonempty literal ACGT sequence (case-insensitive)."""
    return bool(allele) and set(allele.upper()) <= _DNA_BASES


def record_declares_info_end(record: VariantRecord) -> bool:
    """Return True when the VCF record explicitly declares ``INFO/END >= POS``.

    ``htslib``/``pysam`` omits ``END`` from ``record.info`` even when present on
    the VCF line (storing it only in ``record.stop``), so a 1-bp gVCF reference
    block with ``END=POS`` requires checking the serialized ``INFO`` column as
    well.
    """
    if "END" in record.info:
        end_val = record.info["END"]
        if isinstance(end_val, int) and not isinstance(end_val, bool) and end_val >= record.pos:
            return True
    try:
        fields = str(record).split("\t")
    except Exception:
        return False
    if len(fields) < 8 or fields[7] in ("", "."):
        return False
    for token in fields[7].split(";"):
        if token.startswith("END="):
            try:
                return int(token[4:]) >= record.pos
            except ValueError:
                return False
    return False


@dataclass(frozen=True)
class NormalEvidencePolicy:
    """Declared genotype gates; thresholds are analysis policy, not biological facts.

    Reference blocks require MIN_DP, because block DP can be an average. The
    chosen quality field is explicit: callers may use GQ or calibrated GQX.
    Unfiltered records (FILTER='.') are not accepted as PASS by default.
    """

    minimum_genotype_quality: int = 20
    minimum_depth: int = 5
    genotype_quality_field: str = "GQ"
    indel_depth_field: str = "DP"
    allow_unfiltered: bool = False

    def __post_init__(self) -> None:
        for value in (self.minimum_genotype_quality, self.minimum_depth):
            if type(value) is not int or value < 0:
                raise ValueError("Normal confidence thresholds must be nonnegative integers")
        if type(self.allow_unfiltered) is not bool:
            raise ValueError("allow_unfiltered must be a boolean")
        if self.genotype_quality_field not in ("GQ", "GQX"):
            raise ValueError("Normal genotype quality field must be GQ or GQX")
        if self.indel_depth_field not in ("DP", "DPI"):
            raise ValueError("Normal indel depth field must be DP or DPI")


class NormalRecordEvidence(TypedDict):
    """Original record provenance and the conclusion permitted by its genotype."""

    contig: str
    record_id: str | None
    record_quality: float | None
    start: int
    end: int
    reference: str
    alternates: list[str]
    genotype: list[int | None]
    phased: bool
    phase_set: int | str | None
    allele_depths: list[int | None] | None
    filters: list[str]
    sample_filter: list[str]
    quality_field: str
    genotype_quality: float | None
    depth_field: str
    depth: int | None
    record_kind: NormalRecordKind
    rejection_reasons: list[str]
    called_alternate_indexes: list[int]
    called_placeholder_indexes: list[int]
    target_allele_called: bool
    accepted: bool
    reference_interval: list[int] | None


def literal_allele_key(contig: str, start: int, reference: str, alternate: str, *,
                       reference_name: str | None = None) -> tuple[str, int, str, str]:
    """Normalize reference-aware spelling and trim; do not left-align or lift over."""
    value = Variant(
        reference_contig_key(contig, reference_name=reference_name),
        start,
        reference.upper(),
        alternate.upper(),
        normalize_contig_names=False,
    )
    return value.contig, value.start, value.ref, value.alt


def classify_normal_record(record: VariantRecord, alts_upper: Sequence[str]) -> NormalRecordKind:
    """Classify one normal VCF/gVCF record without eagerly formatting ``INFO/END``.

    Standard VCF 4.2/4.3 gVCF reference blocks encode ``ALT`` as ``.``
    (empty ``alts_upper``) or placeholder symbols (``<NON_REF>`` / ``<*>``).
    Both classify as ``"reference_block"`` whenever the record spans multiple
    bases, declares ``MIN_DP`` in ``FORMAT``, or explicitly declares ``INFO/END``.
    """
    is_ref_only_alt = all(alt in NON_REF_PLACEHOLDER_ALLELES for alt in alts_upper)
    if is_ref_only_alt:
        ref = record.ref or ""
        is_multi_base_span = record.stop > record.start + len(ref)
        if is_multi_base_span or "MIN_DP" in record.format or record_declares_info_end(record):
            return "reference_block"
        return "per_site_reference"
    if any(
        alt.startswith("<") and alt.endswith(">") and alt not in NON_REF_PLACEHOLDER_ALLELES
        for alt in alts_upper
    ):
        return "symbolic_variant"
    return "literal_site"


def assess_normal_record(record: VariantRecord, sample_id: str, target: Variant | None,
                         policy: NormalEvidencePolicy) -> NormalRecordEvidence:
    """Assess one normal sample's exact genotype and retain every rejection reason.

    Parameters
    ----------
    record : pysam.VariantRecord
        A record on the source contig already resolved to the target's context.
    sample_id : str
        Exact VCF column name from the reviewed source descriptor.
    target : varcode.Variant or None
        Focal literal allele, or None to assess a standalone background record.
        Reference build equivalence is a caller obligation. Without a target,
        no focal REF comparison or target-allele match is asserted.
    policy : NormalEvidencePolicy
        Required filter, quality and depth gates.

    Returns
    -------
    NormalRecordEvidence
        Genotype-indexed ALT evidence and an optional zero-based half-open
        confidently reference interval. Missing or partial genotypes never
        establish reference. All ALT entries are retained, but only called
        allele indexes can supply background variants.
    """
    if sample_id not in record.samples:
        raise ValueError(f"Normal VCF sample column is missing: {sample_id}")
    reference = record.ref
    if not reference:
        raise ValueError("Normal VCF record requires a nonempty REF allele")
    ref_upper = reference.upper()
    sample = record.samples[sample_id]
    raw_gt = sample.get("GT")
    genotype: list[int | None] = list(raw_gt) if raw_gt else []
    alternates = list(record.alts or ())
    alts_upper = [alt.upper() for alt in alternates]
    filters = [str(value) for value in record.filter]
    raw_filter = sample.get("FT")
    sample_filter: list[str] = (
        [raw_filter] if isinstance(raw_filter, str) else (list(raw_filter) if raw_filter else [])
    )
    raw_quality = sample.get(policy.genotype_quality_field)
    quality = float(raw_quality) if isinstance(raw_quality, (int, float)) and isfinite(raw_quality) else None

    record_kind = classify_normal_record(record, alts_upper)
    is_reference_block = record_kind == "reference_block"
    is_multi_base_span = record.stop > record.start + len(reference)

    is_literal_indel = any(
        is_literal_dna_allele(ref_upper)
        and is_literal_dna_allele(alt_upper)
        and len(alt_upper) != len(ref_upper)
        for alt_upper in alts_upper
    )
    depth_field = "MIN_DP" if is_reference_block else policy.indel_depth_field if is_literal_indel else "DP"
    raw_depth = sample.get(depth_field)
    depth = raw_depth if isinstance(raw_depth, int) and not isinstance(raw_depth, bool) else None
    reasons = []
    if not genotype or any(index is None for index in genotype):
        reasons.append("missing_or_partial_genotype")
    if any(index is not None and not 0 <= index <= len(alternates) for index in genotype):
        reasons.append("invalid_genotype_allele_index")
    if set(filters) - {"PASS"} or (not filters and not policy.allow_unfiltered):
        reasons.append("record_not_pass")
    if any(value not in (None, ".", "PASS") for value in sample_filter):
        reasons.append("sample_filter_failed")
    if quality is None or quality < policy.minimum_genotype_quality:
        reasons.append("genotype_quality_unavailable_or_low")
    if depth is None or depth < policy.minimum_depth:
        reasons.append("minimum_depth_unavailable_or_low")
    if is_reference_block and depth is not None:
        raw_block_dp = sample.get("DP")
        if (
            isinstance(raw_block_dp, int)
            and not isinstance(raw_block_dp, bool)
            and depth > raw_block_dp
        ):
            reasons.append("inconsistent_block_depth")
    indexes: list[int] = sorted({index for index in genotype if index is not None and 0 < index <= len(alternates)})
    placeholder_indexes: list[int] = [
        index for index in indexes if alts_upper[index - 1] in NON_REF_PLACEHOLDER_ALLELES
    ]
    if placeholder_indexes:
        reasons.append("called_non_ref_placeholder_allele")
    target_called = False
    if target is not None:
        target_start = target.original_start - 1
        target_ref_upper = target.original_ref.upper()
        left = max(record.start, target_start)
        right = min(record.start + len(reference), target_start + len(target_ref_upper))
        if right > left and ref_upper[left - record.start:right - record.start] != target_ref_upper[
                left - target_start:right - target_start]:
            reasons.append("reference_allele_mismatch")
        assembly = variant_reference_name(target)
        key = literal_allele_key(target.contig, target.start, target.ref, target.alt, reference_name=assembly)
        target_called = any(
            is_literal_dna_allele(ref_upper)
            and is_literal_dna_allele(alts_upper[index - 1])
            and literal_allele_key(
                target.contig, record.pos, ref_upper, alts_upper[index - 1], reference_name=assembly
            ) == key
            for index in indexes
        )
    all_reference = bool(genotype) and all(index == 0 for index in genotype)
    base_confidence_record = all(
        alt_upper in NON_REF_PLACEHOLDER_ALLELES
        or (is_literal_dna_allele(ref_upper) and is_literal_dna_allele(alt_upper))
        for alt_upper in alts_upper
    )
    # A 0/0 structural-variant genotype does not establish base-level reference
    # confidence over its END interval. Only non-variant block symbols qualify.
    if is_multi_base_span and any(alt_upper not in NON_REF_PLACEHOLDER_ALLELES for alt_upper in alts_upper):
        base_confidence_record = False
    return dict(contig=record.contig, record_id=record.id,
        record_quality=record.qual if record.qual is not None and isfinite(record.qual) else None,
        start=record.start, end=record.stop,
        reference=reference, alternates=alternates, genotype=genotype, phased=sample.phased,
        phase_set=sample.get("PS"), allele_depths=list(sample["AD"]) if sample.get("AD") is not None else None,
        filters=filters, sample_filter=sample_filter, quality_field=policy.genotype_quality_field,
        genotype_quality=quality, depth_field=depth_field, depth=depth, record_kind=record_kind,
        rejection_reasons=reasons, called_alternate_indexes=indexes,
        called_placeholder_indexes=placeholder_indexes, target_allele_called=target_called,
        accepted=not reasons,
        reference_interval=[record.start, record.stop]
            if all_reference and not reasons and base_confidence_record else None)


def interval_is_covered(interval: tuple[int, int], pieces: Iterable[tuple[int, int]]) -> bool:
    """Require every base of one half-open interval, allowing adjacent blocks."""
    start, end = interval
    if not 0 <= start < end:
        raise ValueError("Normal query interval must be nonempty and nonnegative")
    covered_until = start
    for left, right in sorted(pieces):
        if left > covered_until:
            break
        covered_until = max(covered_until, right)
        if covered_until >= end:
            return True
    return False


def normal_source_state(records: list[NormalRecordEvidence], interval: tuple[int, int], *,
                        reference_confidence: bool) -> NormalState:
    """Summarize one caller product; retain disagreement instead of vote counting."""
    alternate = any(row["accepted"] and row["target_allele_called"] for row in records)
    reference = interval_is_covered(interval, ((row["reference_interval"][0], row["reference_interval"][1]) for row in records
                                               if row["reference_interval"] is not None))
    other_alternate = any(row["accepted"] and row["called_alternate_indexes"] for row in records)
    if other_alternate and reference:
        return "conflicting_calls"
    if alternate:
        return "alternate_observed"
    if reference:
        return "confidently_reference"
    if other_alternate:
        return "other_allele_observed"
    return "uncalled" if records or reference_confidence else "variant_only_absence"


def reconcile_normal_states(states: Iterable[NormalState]) -> NormalState:
    """Reconcile caller products without treating processing copies as replication.

    Positive ALT or reference calls can coexist with missing evidence elsewhere;
    both kinds of positive call together remain conflicting. Per-source outcomes
    must accompany this summary so unavailable territory is never erased.
    """
    values = set(states)
    if "conflicting_calls" in values or ("confidently_reference" in values and
                                         values.intersection(("alternate_observed", "other_allele_observed"))):
        return "conflicting_calls"
    for state in ("alternate_observed", "confidently_reference", "other_allele_observed",
                  "uncalled", "variant_only_absence"):
        if state in values:
            return state
    return "unavailable"
