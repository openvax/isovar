"""Unified RNA candidate model across all six Isovar target families.

Every RNA reconstruction modality in Isovar — canonical small variants,
noncanonical ORFs (ncORFs/uORFs), structural variants, fusions, viral
sequences, and cancer-testis / antigen isoforms — maps into one typed
:class:`RNACandidate` record inside an :class:`RNACandidateSet`.

Biological invariants preserved across every adapter:

- No silent reference-filling of RNA gaps or missing starts/stops.
- Every coding nucleotide sequence is validated against its amino-acid
  translation, stop status, start status, and genetic code table.
- ``target_intervals`` use uniform 0-based, half-open amino-acid semantics:
  mutation spans for variants/ncORFs, split-codon or inter-codon junction
  boundaries for SVs/fusions (excluding termination-only junctions), and
  full-protein intervals ``((0, len(amino_acids)),)`` for foreign viral and
  antigen-isoform targets.
- Partial, ambiguous, limited, and unresolved outcomes stay explicit rather
  than being silently dropped or ranked away.
- Read/fragment/UMI/cell counts retain their sample/source evidence scope.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from copy import deepcopy
import csv
from dataclasses import dataclass, field, replace
from hashlib import sha256
import math
from numbers import Real
from pathlib import Path
from typing import Any

from .dna import reverse_complement_dna
from .genetic_code import standard_genetic_code
from .isovar_result import IsovarResult
from .json_files import json_stem, read_json, write_json
from .protein_hypotheses import export_protein_hypotheses
from .rna_evidence import canonical_json, evidence_set, rna_support
from .rna_validation import (
    extract_coding_sequence,
    index_unique_rows,
    junction_target_intervals,
    validate_evidence_scope,
    validate_interval,
    validate_json_rows,
    validate_rna_evidence_set,
    validate_rna_support_counts,
    validate_translation,
)
from .sv_rna_orf_export import export_sv_rna_orfs
from .sv_rna_result import sv_path_rows
from .transcript_path_evidence import (
    link_fusion_to_nominations,
    merge_transcript_path_records,
)
from .variant_initiation import INITIATION_COLUMNS, consensus_initiation, initiation_columns
from .variant_library_counts import VariantLibraryCounts
from .variant_rna_orfs import variant_orf_translation_table

CANDIDATE_KINDS: tuple[str, ...] = (
    "variant",
    "ncorf",
    "sv",
    "fusion",
    "viral",
    "antigen_isoform",
)

_COMPLETENESS_VALUES = frozenset(("complete", "partial", "unknown"))
_SUPPORT_CORE_KEYS = frozenset(("reads", "fragments", "umis", "cells", "evidence_set_id", "scope"))
_ALLELE_SUPPORT_EXTRA_BUCKETS: tuple[tuple[str, str], ...] = (
    ("total", "overlapping"),
    ("alt", "alt"),
    ("ref", "ref"),
    ("other", "other"),
)


def locus_allele_support_counts(allele_support: Any) -> dict[str, int]:
    """Extract locus-level read and fragment counts from an event ``allele_support`` mapping.

    Maps ``total``, ``alt``, ``ref``, and ``other`` buckets into the flat
    ``RNASupport.extra`` keys ``overlapping_reads``, ``overlapping_fragments``,
    ``alt_reads``, ``alt_fragments``, ``ref_reads``, ``ref_fragments``,
    ``other_reads``, and ``other_fragments`` (#967).

    Parameters
    ----------
    allele_support : Mapping[str, Any] or None
        Locus-level ``allele_support`` payload from ``protein_hypotheses.v2``.

    Returns
    -------
    dict[str, int]
        Flat locus-level read and fragment counts suitable for ``RNASupport.extra``.
    """
    if allele_support is None:
        return {}
    if not isinstance(allele_support, Mapping):
        raise ValueError("protein_hypotheses allele_support must be a JSON object")
    counts: dict[str, int] = {}
    for source_key, prefix in _ALLELE_SUPPORT_EXTRA_BUCKETS:
        bucket = allele_support.get(source_key)
        if bucket is None:
            continue
        if not isinstance(bucket, Mapping):
            raise ValueError(
                f"protein_hypotheses allele_support.{source_key} must be a JSON object"
            )
        reads = bucket.get("reads")
        fragments = bucket.get("fragments")
        for unit, value in (("reads", reads), ("fragments", fragments)):
            if value is not None and (type(value) is not int or value < 0):
                raise ValueError(
                    f"protein_hypotheses allele_support.{source_key}.{unit} "
                    "must be a nonnegative integer"
                )
        if reads is not None and fragments is not None:
            if fragments > reads or bool(fragments) != bool(reads):
                raise ValueError(
                    f"protein_hypotheses allele_support.{source_key} "
                    "read and fragment counts disagree"
                )
        if reads is not None:
            counts[f"{prefix}_reads"] = reads
        if fragments is not None:
            counts[f"{prefix}_fragments"] = fragments
    return counts


def completeness_flags(
    starts_at_reference_start: bool | None,
    ends_with_stop_codon: bool,
) -> tuple[str, bool]:
    """Derive coupled ``(completeness, partial)`` flags from start and stop status."""
    if starts_at_reference_start is True and ends_with_stop_codon is True:
        return "complete", False
    if starts_at_reference_start is False or ends_with_stop_codon is False:
        return "partial", True
    return "unknown", True


def validate_string_tuple(
    value: Any,
    field_name: str,
    *,
    require_json_array: bool = False,
) -> tuple[str, ...]:
    """Validate a sequence (or JSON array) of nonempty strings without splitting scalars (#1002)."""
    if require_json_array:
        if not isinstance(value, list):
            raise ValueError(
                f"{field_name} must be a JSON array of nonempty strings, "
                f"got {type(value).__name__}"
            )
        items = value
    else:
        if isinstance(value, (str, bytes, bytearray, Mapping)) or not isinstance(value, Iterable):
            raise ValueError(
                f"{field_name} must be a sequence of nonempty strings, "
                f"got {type(value).__name__}"
            )
        items = list(value)
    for item in items:
        if not isinstance(item, str) or not item.strip():
            raise ValueError(
                f"{field_name} must contain only nonempty strings, got {item!r}"
            )
    return tuple(items)


def candidate_translation_kwargs(
    kind: str,
    *,
    starts_at_reference_start: bool | None,
    origin: Mapping[str, Any],
) -> dict[str, Any]:
    """Return shared ``validate_translation`` options for live construction and JSON replay (#991, #1003)."""
    sv_mode = origin.get("sv_mode")
    is_exploratory = kind == "sv" and sv_mode == "exploratory_orf"
    if is_exploratory:
        start = True
    elif origin.get("initiator_coerced") is False:
        start = False
    else:
        start = bool(starts_at_reference_start)
    kwargs: dict[str, Any] = {
        "start": start,
        "require_atg": is_exploratory,
        "allow_trailing_partial_codon": (kind == "viral"),
    }
    if kind == "viral":
        raw_recoded = origin.get("applied_recoded")
        if isinstance(raw_recoded, Mapping) and raw_recoded:
            kwargs["recoded"] = {int(k): str(v) for k, v in raw_recoded.items()}
        start_codon = origin.get("start_codon")
        if start and isinstance(start_codon, str) and start_codon:
            kwargs["start_codon"] = start_codon
    return kwargs


def _nonempty_str_tuple(values: Iterable[Any], *, sort: bool = True) -> tuple[str, ...]:
    cleaned = [v for v in values if isinstance(v, str) and v]
    if sort:
        return tuple(sorted(set(cleaned)))
    return tuple(dict.fromkeys(cleaned))


@dataclass(frozen=True)
class RNASupport:
    """Source-qualified RNA read, fragment, UMI, and cell support."""

    reads: int | None = None
    fragments: int | None = None
    umis: int | None = None
    cells: int | None = None
    evidence_set_id: str | None = None
    scope: str | None = None
    extra: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        for name in ("reads", "fragments", "umis", "cells"):
            value = getattr(self, name)
            if value is not None and (type(value) is not int or value < 0):
                raise ValueError(f"RNASupport.{name} must be a nonnegative int or None")
        if self.reads is not None and self.fragments is not None:
            if self.fragments > self.reads or bool(self.fragments) != bool(self.reads):
                raise ValueError("RNASupport reads and fragments disagree")
        if self.evidence_set_id is not None and (
            not isinstance(self.evidence_set_id, str) or not self.evidence_set_id
        ):
            raise ValueError("RNASupport.evidence_set_id must be a nonempty string or None")
        if self.scope is not None and (not isinstance(self.scope, str) or not self.scope):
            raise ValueError("RNASupport.scope must be a nonempty string or None")
        object.__setattr__(self, "extra", deepcopy(dict(self.extra)))

    def to_dict(self) -> dict[str, Any]:
        payload: dict[str, Any] = {
            "reads": self.reads,
            "fragments": self.fragments,
            "umis": self.umis,
            "cells": self.cells,
            "evidence_set_id": self.evidence_set_id,
            "scope": self.scope,
        }
        if self.extra:
            payload["extra"] = deepcopy(self.extra)
        return payload

    @classmethod
    def from_dict(cls, data: Mapping[str, Any] | None) -> RNASupport:
        if data is None:
            return cls()
        if not isinstance(data, Mapping):
            raise ValueError("RNASupport payload must be a JSON object")
        extra = dict(data.get("extra") or {})
        for key, value in data.items():
            if key not in _SUPPORT_CORE_KEYS and key != "extra":
                extra[key] = value
        return cls(
            reads=data.get("reads"),
            fragments=data.get("fragments"),
            umis=data.get("umis"),
            cells=data.get("cells"),
            evidence_set_id=data.get("evidence_set_id"),
            scope=data.get("scope"),
            extra=extra,
        )


@dataclass(frozen=True)
class RNACandidate:
    """Unified, translation-verified RNA candidate across all six Isovar families."""

    candidate_id: str
    kind: str
    amino_acids: str
    nucleotide_sequence: str
    target_intervals: tuple[tuple[int, int], ...]
    ends_with_stop_codon: bool
    starts_at_reference_start: bool | None
    completeness: str
    partial: bool
    ambiguous: bool
    rna_support: RNASupport
    coding_support: dict[str, Any] = field(default_factory=dict)
    gene_ids: tuple[str, ...] = ()
    gene_names: tuple[str, ...] = ()
    transcript_ids: tuple[str, ...] = ()
    orf_id: str | None = None
    species: str | None = None
    counterfactual_protein: str | None = None
    reference_protein: str | None = None
    translation_table: int = 1
    reasons: tuple[str, ...] = ()
    origin: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not isinstance(self.candidate_id, str) or not self.candidate_id.strip():
            raise ValueError("RNACandidate.candidate_id must be a nonempty string")
        if self.kind not in CANDIDATE_KINDS:
            raise ValueError(
                f"Unknown RNACandidate.kind {self.kind!r}; expected one of {CANDIDATE_KINDS}"
            )
        if not isinstance(self.amino_acids, str) or not self.amino_acids:
            raise ValueError("RNACandidate.amino_acids must be a nonempty string")
        if not isinstance(self.nucleotide_sequence, str) or not self.nucleotide_sequence:
            raise ValueError("RNACandidate.nucleotide_sequence must be a nonempty string")
        if type(self.ends_with_stop_codon) is not bool:
            raise ValueError("RNACandidate.ends_with_stop_codon must be a bool")
        if (
            self.starts_at_reference_start is not None
            and type(self.starts_at_reference_start) is not bool
        ):
            raise ValueError("RNACandidate.starts_at_reference_start must be a bool or None")
        if self.completeness not in _COMPLETENESS_VALUES:
            raise ValueError(
                f"Unknown RNACandidate.completeness {self.completeness!r}"
            )
        if type(self.partial) is not bool or type(self.ambiguous) is not bool:
            raise ValueError("RNACandidate.partial and ambiguous must be booleans")
        expected_completeness, expected_partial = completeness_flags(
            self.starts_at_reference_start, self.ends_with_stop_codon
        )
        if (self.completeness, self.partial) != (expected_completeness, expected_partial):
            raise ValueError(
                f"RNACandidate completeness={self.completeness!r} and partial={self.partial!r} "
                f"disagree with starts_at_reference_start={self.starts_at_reference_start!r}, "
                f"ends_with_stop_codon={self.ends_with_stop_codon!r} "
                f"(expected completeness={expected_completeness!r}, partial={expected_partial!r})"
            )
        if not isinstance(self.rna_support, RNASupport):
            raise TypeError("RNACandidate.rna_support must be an RNASupport instance")
        if type(self.translation_table) is not int or self.translation_table < 1:
            raise ValueError("RNACandidate.translation_table must be a positive integer")
        if not isinstance(self.coding_support, Mapping):
            raise ValueError("RNACandidate.coding_support must be a mapping")
        if not isinstance(self.origin, Mapping):
            raise ValueError("RNACandidate.origin must be a mapping")
        origin_copy = deepcopy(dict(self.origin))
        validate_translation(
            self.nucleotide_sequence,
            self.amino_acids,
            self.ends_with_stop_codon,
            table=self.translation_table,
            **candidate_translation_kwargs(
                self.kind,
                starts_at_reference_start=self.starts_at_reference_start,
                origin=origin_copy,
            ),
        )
        intervals = tuple(
            validate_interval(pair, len(self.amino_acids), name="target_interval", allow_empty=True)
            for pair in self.target_intervals
        )
        object.__setattr__(self, "target_intervals", intervals)
        object.__setattr__(self, "coding_support", deepcopy(dict(self.coding_support)))
        object.__setattr__(
            self, "gene_ids", validate_string_tuple(self.gene_ids, "RNACandidate.gene_ids")
        )
        object.__setattr__(
            self, "gene_names", validate_string_tuple(self.gene_names, "RNACandidate.gene_names")
        )
        object.__setattr__(
            self,
            "transcript_ids",
            validate_string_tuple(self.transcript_ids, "RNACandidate.transcript_ids"),
        )
        object.__setattr__(
            self, "reasons", validate_string_tuple(self.reasons, "RNACandidate.reasons")
        )
        object.__setattr__(self, "origin", origin_copy)

    def to_dict(self) -> dict[str, Any]:
        return {
            "candidate_id": self.candidate_id,
            "kind": self.kind,
            "amino_acids": self.amino_acids,
            "nucleotide_sequence": self.nucleotide_sequence,
            "target_intervals": [list(pair) for pair in self.target_intervals],
            "ends_with_stop_codon": self.ends_with_stop_codon,
            "starts_at_reference_start": self.starts_at_reference_start,
            "completeness": self.completeness,
            "partial": self.partial,
            "ambiguous": self.ambiguous,
            "rna_support": self.rna_support.to_dict(),
            "coding_support": deepcopy(self.coding_support),
            "gene_ids": list(self.gene_ids),
            "gene_names": list(self.gene_names),
            "transcript_ids": list(self.transcript_ids),
            "orf_id": self.orf_id,
            "species": self.species,
            "counterfactual_protein": self.counterfactual_protein,
            "reference_protein": self.reference_protein,
            "translation_table": self.translation_table,
            "reasons": list(self.reasons),
            "origin": deepcopy(self.origin),
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> RNACandidate:
        if not isinstance(data, Mapping):
            raise ValueError("RNACandidate payload must be a JSON object")
        raw_origin = data.get("origin")
        if raw_origin is None:
            origin: dict[str, Any] = {}
        elif isinstance(raw_origin, Mapping):
            origin = dict(raw_origin)
        else:
            raise ValueError("RNACandidate.origin must be a JSON object")
        raw_coding_support = data.get("coding_support")
        if raw_coding_support is None:
            coding_support: dict[str, Any] = {}
        elif isinstance(raw_coding_support, Mapping):
            coding_support = dict(raw_coding_support)
        else:
            raise ValueError("RNACandidate.coding_support must be a JSON object")
        raw_intervals = data.get("target_intervals", [])
        if not isinstance(raw_intervals, list):
            raise ValueError("RNACandidate.target_intervals must be a JSON array")
        return cls(
            candidate_id=data["candidate_id"],
            kind=data["kind"],
            amino_acids=data["amino_acids"],
            nucleotide_sequence=data["nucleotide_sequence"],
            target_intervals=tuple(raw_intervals),
            ends_with_stop_codon=data["ends_with_stop_codon"],
            starts_at_reference_start=data.get("starts_at_reference_start"),
            completeness=data["completeness"],
            partial=data["partial"],
            ambiguous=data["ambiguous"],
            rna_support=RNASupport.from_dict(data.get("rna_support")),
            coding_support=coding_support,
            gene_ids=validate_string_tuple(
                data["gene_ids"] if "gene_ids" in data else [],
                "RNACandidate.gene_ids",
                require_json_array=True,
            ),
            gene_names=validate_string_tuple(
                data["gene_names"] if "gene_names" in data else [],
                "RNACandidate.gene_names",
                require_json_array=True,
            ),
            transcript_ids=validate_string_tuple(
                data["transcript_ids"] if "transcript_ids" in data else [],
                "RNACandidate.transcript_ids",
                require_json_array=True,
            ),
            orf_id=data.get("orf_id"),
            species=data.get("species"),
            counterfactual_protein=data.get("counterfactual_protein"),
            reference_protein=data.get("reference_protein"),
            translation_table=data.get("translation_table", 1),
            reasons=validate_string_tuple(
                data["reasons"] if "reasons" in data else [],
                "RNACandidate.reasons",
                require_json_array=True,
            ),
            origin=origin,
        )


def merge_candidate_metadata(
    left: Mapping[str, Any],
    right: Mapping[str, Any],
    *,
    left_reference: str | None = None,
    right_reference: str | None = None,
) -> dict[str, Any]:
    """Deterministically merge provenance metadata from two candidate sets.

    Retains every distinct reference constraint (`declared_builds`,
    `ensembl_releases`, `model_reference_contexts`) and family-specific
    provenance regardless of merge order, while rejecting conflicting
    single-valued declarations.
    """
    merged: dict[str, Any] = {}
    handled: set[str] = set()

    if "declared_builds" in left or "declared_builds" in right:
        handled.add("declared_builds")
        builds: set[str] = set()
        for src in (left.get("declared_builds"), right.get("declared_builds")):
            for item in src or ():
                if isinstance(item, str) and item:
                    builds.add(item)
        for ref_name in (left_reference, right_reference):
            if isinstance(ref_name, str) and ref_name:
                builds.add(ref_name)
        if builds:
            merged["declared_builds"] = sorted(builds)

    if "ensembl_releases" in left or "ensembl_releases" in right:
        handled.add("ensembl_releases")
        releases = sorted(
            {
                str(r)
                for src in (left.get("ensembl_releases"), right.get("ensembl_releases"))
                for r in (src or ())
                if r
            }
        )
        if releases:
            merged["ensembl_releases"] = releases

    if "model_reference_contexts" in left or "model_reference_contexts" in right:
        handled.add("model_reference_contexts")
        by_key: dict[str, dict[str, Any]] = {}
        for src in (left.get("model_reference_contexts"), right.get("model_reference_contexts")):
            for ctx in src or ():
                if isinstance(ctx, Mapping):
                    by_key[canonical_json(ctx)] = deepcopy(dict(ctx))
        if by_key:
            merged["model_reference_contexts"] = [by_key[k] for k in sorted(by_key)]

    if "selected_contigs" in left or "selected_contigs" in right:
        handled.add("selected_contigs")
        contigs = sorted(
            {
                c
                for src in (left.get("selected_contigs"), right.get("selected_contigs"))
                for c in (src or ())
                if isinstance(c, str) and c
            }
        )
        merged["selected_contigs"] = contigs

    if "library_counts" in left or "library_counts" in right:
        handled.add("library_counts")
        lc_left = left.get("library_counts")
        lc_right = right.get("library_counts")
        if lc_left is not None and lc_right is not None and lc_left != lc_right:
            raise ValueError("Conflicting library_counts in RNACandidateSet.merge")
        if lc_left is not None or lc_right is not None:
            merged["library_counts"] = deepcopy(lc_left if lc_left is not None else lc_right)

    if "isovar_version" in left or "isovar_version" in right:
        handled.add("isovar_version")
        lv = left.get("isovar_version")
        rv = right.get("isovar_version")
        if lv and rv and lv != rv:
            raise ValueError(
                f"Conflicting isovar_version in RNACandidateSet.merge: {lv!r} vs {rv!r}"
            )
        merged["isovar_version"] = lv or rv

    for singular, plural in (
        ("event_id", "event_ids"),
        ("status", "statuses"),
        ("assembly_state", "assembly_states"),
    ):
        if any(k in left or k in right for k in (singular, plural)):
            handled.update((singular, plural))
            values: set[str] = set()
            for mapping in (left, right):
                single = mapping.get(singular)
                if isinstance(single, str) and single:
                    values.add(single)
                many = mapping.get(plural)
                if isinstance(many, (list, tuple, set)):
                    for item in many:
                        if isinstance(item, str) and item:
                            values.add(item)
            if len(values) == 1:
                merged[singular] = next(iter(values))
            elif len(values) > 1:
                merged[plural] = sorted(values)
            elif singular in left or singular in right:
                merged[singular] = None

    if "quantification_attached" in left or "quantification_attached" in right:
        handled.add("quantification_attached")
        ql = left.get("quantification_attached")
        qr = right.get("quantification_attached")
        if ql is None:
            merged["quantification_attached"] = qr
        elif qr is None:
            merged["quantification_attached"] = ql
        elif ql == qr:
            merged["quantification_attached"] = ql
        else:
            merged["quantification_attached"] = "partial"

    for key in sorted((set(left) | set(right)) - handled):
        in_left = key in left and left[key] is not None
        in_right = key in right and right[key] is not None
        if in_left and in_right:
            if left[key] != right[key]:
                raise ValueError(
                    f"Conflicting metadata field {key!r} in RNACandidateSet.merge: "
                    f"{left[key]!r} vs {right[key]!r}"
                )
            merged[key] = deepcopy(left[key])
        elif in_left:
            merged[key] = deepcopy(left[key])
        elif in_right:
            merged[key] = deepcopy(right[key])
        else:
            merged[key] = None

    return merged


def recorded_scopes_for_results(results: Sequence[IsovarResult]) -> tuple[set[str], set[str]]:
    """Collect all recorded ``sample_id`` and ``source`` scopes across live ``IsovarResult`` objects."""
    recorded_samples: set[str] = set()
    recorded_sources: set[str] = set()
    for item in results:
        item_sample = getattr(item, "sample_id", None)
        if item_sample is not None:
            recorded_samples.add(item_sample)
        item_counts = getattr(item, "library_counts", None)
        if isinstance(item_counts, VariantLibraryCounts):
            recorded_samples.add(item_counts.sample_id)
        sv_res = getattr(item, "sv_rna_result", None)
        if isinstance(sv_res, Mapping):
            if "views" in sv_res and "schema" not in sv_res:
                for view in sv_res.get("views") or ():
                    if isinstance(view, Mapping):
                        if view.get("sample_id"):
                            recorded_samples.add(view["sample_id"])
                        if view.get("source"):
                            recorded_sources.add(view["source"])
            else:
                if sv_res.get("sample_id"):
                    recorded_samples.add(sv_res["sample_id"])
                if sv_res.get("source"):
                    recorded_sources.add(sv_res["source"])
        nc_res = getattr(item, "nc_orf_result", None)
        if isinstance(nc_res, Mapping):
            nc_payload = (
                nc_res.get("result")
                if "schema" not in nc_res and isinstance(nc_res.get("result"), Mapping)
                else nc_res
            )
            if isinstance(nc_payload, Mapping) and "schema" in nc_payload:
                if nc_payload.get("sample_id"):
                    recorded_samples.add(nc_payload["sample_id"])
                if nc_payload.get("source"):
                    recorded_sources.add(nc_payload["source"])
    return recorded_samples, recorded_sources


def validate_candidate_set_library_counts(
    sample_id: str,
    candidates: Sequence[RNACandidate],
    metadata: Mapping[str, Any],
) -> None:
    """Validate ``metadata["library_counts"]`` sample identity, denominators, and saved RPM/FPM rates (#1009).

    Parameters
    ----------
    sample_id : str
        Expected sample scope of the :class:`RNACandidateSet`.
    candidates : sequence of RNACandidate
        Candidates whose saved per-million rates in ``rna_support.extra`` must
        agree with the stored library denominators.
    metadata : mapping
        Candidate-set metadata dictionary. No-op when ``"library_counts"`` is absent.

    Raises
    ------
    ValueError
        If ``metadata["library_counts"]`` is malformed, disagrees with
        ``sample_id``, has internally contradictory basis/denominators, or
        disagrees with any candidate's saved primary or aligned per-million rates.
    """
    if "library_counts" not in metadata:
        return
    raw_counts = metadata["library_counts"]
    counts = VariantLibraryCounts.from_dict(raw_counts)
    if counts.sample_id != sample_id:
        raise ValueError(
            f"metadata['library_counts'].sample_id {counts.sample_id!r} disagrees with "
            f"RNACandidateSet.sample_id {sample_id!r}"
        )
    if (
        counts.denominator_basis == "total"
        and counts.total_reads is not None
        and counts.reads != counts.total_reads
    ):
        raise ValueError(
            f"metadata['library_counts'].reads ({counts.reads}) disagrees with "
            f"total_reads ({counts.total_reads}) for denominator_basis='total'"
        )
    if (
        counts.denominator_basis == "total"
        and counts.total_fragments is not None
        and counts.fragments != counts.total_fragments
    ):
        raise ValueError(
            f"metadata['library_counts'].fragments ({counts.fragments}) disagrees with "
            f"total_fragments ({counts.total_fragments}) for denominator_basis='total'"
        )
    if (
        counts.denominator_basis == "aligned"
        and counts.aligned_reads is not None
        and counts.reads != counts.aligned_reads
    ):
        raise ValueError(
            f"metadata['library_counts'].reads ({counts.reads}) disagrees with "
            f"aligned_reads ({counts.aligned_reads}) for denominator_basis='aligned'"
        )
    if (
        counts.denominator_basis == "aligned"
        and counts.aligned_fragments is not None
        and counts.fragments != counts.aligned_fragments
    ):
        raise ValueError(
            f"metadata['library_counts'].fragments ({counts.fragments}) disagrees with "
            f"aligned_fragments ({counts.aligned_fragments}) for denominator_basis='aligned'"
        )

    for cand in candidates:
        expected_rates = counts.normalize_counts(
            reads=cand.rna_support.reads,
            fragments=cand.rna_support.fragments,
        )
        for rate_field, expected in expected_rates.items():
            if rate_field not in cand.rna_support.extra:
                continue
            actual = cand.rna_support.extra[rate_field]
            if expected is None:
                if actual is not None:
                    raise ValueError(
                        f"RNACandidate {cand.candidate_id!r} rna_support.extra[{rate_field!r}]="
                        f"{actual!r} is inconsistent with metadata['library_counts'] (expected None)"
                    )
                continue
            if (
                isinstance(actual, bool)
                or not isinstance(actual, Real)
                or not math.isfinite(float(actual))
                or not math.isclose(float(actual), expected, rel_tol=1e-6, abs_tol=1e-9)
            ):
                raise ValueError(
                    f"RNACandidate {cand.candidate_id!r} rna_support.extra[{rate_field!r}]="
                    f"{actual!r} disagrees with metadata['library_counts'] expected {expected!r}"
                )


@dataclass(frozen=True)
class RNACandidateSet:
    """Source-scoped collection of unified :class:`RNACandidate` records.

    ``sv_path_rows`` holds junctions once per oriented event and path.
    Match both ``event_id`` and ``path_id`` from a candidate's ``origin``.
    A path can have multiple junctions or no protein candidates.
    """

    candidates: tuple[RNACandidate, ...]
    sample_id: str
    source: str
    reference_name: str | None = None
    species: str | None = None
    evidence_sets: dict[str, dict[str, Any]] = field(default_factory=dict)
    unresolved: tuple[dict[str, Any], ...] = ()
    limitations: tuple[str, ...] = ()
    metadata: dict[str, Any] = field(default_factory=dict)
    sv_path_rows: tuple[dict[str, Any], ...] = ()
    transcript_paths: tuple[dict[str, Any], ...] = ()

    def __post_init__(self) -> None:
        validate_evidence_scope(self.sample_id, self.source)
        candidates = tuple(self.candidates)
        evidence_sets = deepcopy(dict(self.evidence_sets))
        for eid, payload in evidence_sets.items():
            validate_rna_evidence_set(eid, payload, self.sample_id, self.source)
        seen: set[str] = set()
        for candidate in candidates:
            if not isinstance(candidate, RNACandidate):
                raise TypeError("RNACandidateSet.candidates must contain RNACandidate objects")
            if candidate.candidate_id in seen:
                raise ValueError(f"Duplicate RNACandidate.candidate_id: {candidate.candidate_id!r}")
            seen.add(candidate.candidate_id)
            eid = candidate.rna_support.evidence_set_id
            if eid is not None:
                if eid not in evidence_sets:
                    raise ValueError(
                        f"RNACandidate {candidate.candidate_id!r} references missing "
                        f"RNA evidence set {eid!r}"
                    )
                ev = evidence_sets[eid]
                if (
                    candidate.rna_support.reads is not None
                    and candidate.rna_support.reads != ev["reads"]
                ) or (
                    candidate.rna_support.fragments is not None
                    and candidate.rna_support.fragments != ev["fragments"]
                ):
                    raise ValueError(
                        f"RNACandidate {candidate.candidate_id!r} support disagrees "
                        f"with evidence set {eid!r}"
                    )
        # A path ID hashes sequence and placement, so reciprocal views may share it.
        junctions = {}
        for row in self.sv_path_rows:
            event, path = row.get("event_id"), row.get("path_id")
            start, end = row.get("query_start"), row.get("query_end")
            if (row.get("row_type") != "junction"
                    or not all(isinstance(x, str) and x for x in (event, path))
                    or type(start) is not int or type(end) is not int or not 0 <= start <= end):
                raise ValueError("Invalid SV junction row in sv_path_rows")
            key = (event, path, start, end)
            if key in junctions and junctions[key] != row:
                raise ValueError(f"Conflicting SV junction evidence for {key!r}")
            junctions[key] = row
        object.__setattr__(self, "sv_path_rows", tuple(deepcopy(dict(r)) for r in junctions.values()))
        object.__setattr__(
            self,
            "transcript_paths",
            merge_transcript_path_records((), self.transcript_paths),
        )
        object.__setattr__(self, "candidates", candidates)
        object.__setattr__(self, "evidence_sets", evidence_sets)
        object.__setattr__(self, "unresolved", tuple(deepcopy(dict(u)) for u in self.unresolved))
        limitations = validate_string_tuple(self.limitations, "RNACandidateSet.limitations")
        object.__setattr__(self, "limitations", tuple(dict.fromkeys(limitations)))
        metadata_copy = deepcopy(dict(self.metadata))
        validate_candidate_set_library_counts(self.sample_id, candidates, metadata_copy)
        run_settings = metadata_copy.get("run_settings")
        if isinstance(run_settings, Mapping):
            phasing_meta = run_settings.get("phasing")
            if isinstance(phasing_meta, Mapping) and "locus_error_rates_calibration" in phasing_meta:
                from .live_export import validate_phasing_calibration_record

                validate_phasing_calibration_record(phasing_meta["locus_error_rates_calibration"])
        object.__setattr__(self, "metadata", metadata_copy)

    def __len__(self) -> int:
        return len(self.candidates)

    def __iter__(self):
        return iter(self.candidates)

    def __getitem__(self, index):
        return self.candidates[index]

    @property
    def kinds(self) -> tuple[str, ...]:
        return tuple(dict.fromkeys(c.kind for c in self.candidates))

    def by_kind(self, kind: str) -> tuple[RNACandidate, ...]:
        if kind not in CANDIDATE_KINDS:
            raise ValueError(f"Unknown candidate kind {kind!r}; expected one of {CANDIDATE_KINDS}")
        return tuple(c for c in self.candidates if c.kind == kind)

    @classmethod
    def merge_all(cls, candidate_sets: Sequence[RNACandidateSet]) -> RNACandidateSet:
        """Combine one or more same-scope candidate sets in a single ``O(N)`` pass (#1062)."""
        items = list(candidate_sets)
        if not items:
            raise ValueError("RNACandidateSet.merge_all requires at least one RNACandidateSet")
        for item in items:
            if not isinstance(item, RNACandidateSet):
                raise TypeError("RNACandidateSet.merge_all expects RNACandidateSet objects")
        if len(items) == 1:
            return items[0]

        first = items[0]
        sample_id = first.sample_id
        source = first.source
        reference_name = first.reference_name
        species = first.species
        merged_evidence: dict[str, dict[str, Any]] = {}
        merged_candidates: list[RNACandidate] = []
        by_id: dict[str, RNACandidate] = {}
        merged_unresolved: list[dict[str, Any]] = []
        seen_unresolved: set[str] = set()
        merged_limitations: list[str] = []
        merged_sv_path_rows: list[dict[str, Any]] = []
        merged_transcript_paths: tuple[dict[str, Any], ...] = ()
        merged_metadata: dict[str, Any] = deepcopy(dict(first.metadata))
        acc_reference = first.reference_name

        for idx, item in enumerate(items):
            if item.sample_id != sample_id or item.source != source:
                raise ValueError(
                    "Cannot merge RNACandidateSet from different sample_id/source scopes "
                    f"({sample_id!r}/{source!r} vs {item.sample_id!r}/{item.source!r})"
                )
            if reference_name and item.reference_name and reference_name != item.reference_name:
                raise ValueError(
                    f"Conflicting reference_name in RNACandidateSet.merge: "
                    f"{reference_name!r} vs {item.reference_name!r}"
                )
            if reference_name is None:
                reference_name = item.reference_name
            if species and item.species and species != item.species:
                raise ValueError(
                    f"Conflicting species in RNACandidateSet.merge: "
                    f"{species!r} vs {item.species!r}"
                )
            if species is None:
                species = item.species

            for eid, payload in item.evidence_sets.items():
                if eid in merged_evidence and merged_evidence[eid] != payload:
                    raise ValueError(f"Conflicting RNA evidence set {eid!r}")
                merged_evidence[eid] = deepcopy(payload)

            for candidate in item.candidates:
                existing = by_id.get(candidate.candidate_id)
                if existing is not None:
                    if existing.to_dict() != candidate.to_dict():
                        raise ValueError(
                            f"Conflicting RNACandidate with duplicate id {candidate.candidate_id!r}"
                        )
                    continue
                by_id[candidate.candidate_id] = candidate
                merged_candidates.append(candidate)

            for row in item.unresolved:
                row_key = canonical_json(row)
                if row_key not in seen_unresolved:
                    seen_unresolved.add(row_key)
                    merged_unresolved.append(row)

            merged_limitations.extend(item.limitations)
            merged_sv_path_rows.extend(item.sv_path_rows)
            if item.transcript_paths:
                merged_transcript_paths = merge_transcript_path_records(
                    merged_transcript_paths, item.transcript_paths
                )
            if idx > 0:
                merged_metadata = merge_candidate_metadata(
                    merged_metadata,
                    item.metadata,
                    left_reference=acc_reference,
                    right_reference=item.reference_name,
                )
                acc_reference = acc_reference or item.reference_name

        return cls(
            candidates=tuple(merged_candidates),
            sample_id=sample_id,
            source=source,
            reference_name=reference_name,
            species=species,
            evidence_sets=merged_evidence,
            unresolved=tuple(merged_unresolved),
            limitations=tuple(merged_limitations),
            metadata=merged_metadata,
            sv_path_rows=tuple(merged_sv_path_rows),
            transcript_paths=merged_transcript_paths,
        )

    def merge(self, other: RNACandidateSet) -> RNACandidateSet:
        """Combine two candidate sets from the same sample/source without dropping provenance."""
        if not isinstance(other, RNACandidateSet):
            raise TypeError("RNACandidateSet.merge expects an RNACandidateSet")
        return RNACandidateSet.merge_all((self, other))

    def with_library_counts(self, library_counts: VariantLibraryCounts) -> RNACandidateSet:
        """Return a copy annotated with whole-library RPM/FPM rates on every candidate.

        Attaches ``reads_per_million``, ``fragments_per_million``,
        ``aligned_reads_per_million``, and ``aligned_fragments_per_million`` to
        each candidate's ``rna_support.extra`` and stores denominator provenance
        under ``metadata["library_counts"]``.
        """
        if not isinstance(library_counts, VariantLibraryCounts):
            raise TypeError("library_counts must be a VariantLibraryCounts instance")
        if library_counts.sample_id != self.sample_id:
            raise ValueError(
                f"library_counts sample_id {library_counts.sample_id!r} disagrees with "
                f"RNACandidateSet sample_id {self.sample_id!r}"
            )
        updated_candidates = []
        for cand in self.candidates:
            rates = library_counts.normalize_counts(
                reads=cand.rna_support.reads,
                fragments=cand.rna_support.fragments,
            )
            new_extra = {**cand.rna_support.extra, **rates}
            new_support = replace(cand.rna_support, extra=new_extra)
            updated_candidates.append(replace(cand, rna_support=new_support))
        return replace(
            self, candidates=tuple(updated_candidates),
            metadata={**self.metadata, "library_counts": library_counts.to_dict()},
        )

    def to_dict(self) -> dict[str, Any]:
        from . import __version__

        return {
            "isovar_version": __version__,
            "sample_id": self.sample_id,
            "source": self.source,
            "evidence_scope": [self.sample_id, self.source],
            "interval_convention": "zero_based_half_open",
            "reference_name": self.reference_name,
            "species": self.species,
            "candidates": [c.to_dict() for c in self.candidates],
            "unresolved": [deepcopy(u) for u in self.unresolved],
            "evidence_sets": {k: deepcopy(self.evidence_sets[k]) for k in sorted(self.evidence_sets)},
            "limitations": list(self.limitations),
            "metadata": deepcopy(self.metadata),
            **({"sv_path_rows": deepcopy(list(self.sv_path_rows))} if self.sv_path_rows else {}),
            **(
                {"transcript_paths": deepcopy(list(self.transcript_paths))}
                if self.transcript_paths
                else {}
            ),
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> RNACandidateSet:
        if not isinstance(data, Mapping) or "schema" in data:
            raise ValueError("Expected an RNACandidateSet JSON object")
        if data.get("interval_convention") != "zero_based_half_open":
            raise ValueError("Unsupported Isovar interval convention")
        sample_id, source = validate_evidence_scope(data.get("sample_id"), data.get("source"))
        if data.get("evidence_scope") != [sample_id, source]:
            raise ValueError("Isovar evidence_scope does not match sample_id and source")
        evidence_sets = data.get("evidence_sets")
        if not isinstance(evidence_sets, Mapping):
            raise ValueError("RNACandidateSet evidence_sets must be a JSON object")
        raw_candidates = validate_json_rows(data.get("candidates"), "RNA candidates")
        candidates = tuple(RNACandidate.from_dict(row) for row in raw_candidates)
        unresolved = tuple(
            dict(row) for row in validate_json_rows(data.get("unresolved", []), "Unresolved outcomes")
        )
        return cls(
            candidates=candidates,
            sample_id=sample_id,
            source=source,
            reference_name=data.get("reference_name"),
            species=data.get("species"),
            evidence_sets=dict(evidence_sets),
            unresolved=unresolved,
            limitations=validate_string_tuple(
                data["limitations"] if "limitations" in data else [],
                "RNACandidateSet.limitations",
                require_json_array=True,
            ),
            metadata=dict(data.get("metadata") or {}),
            sv_path_rows=tuple(dict(r) for r in validate_json_rows(data.get("sv_path_rows", []), "sv_path_rows")),
            transcript_paths=tuple(
                dict(r) for r in validate_json_rows(data.get("transcript_paths", []), "transcript_paths")
            ),
        )

    def to_proteome(self, *, reference):
        """Adapt this unified candidate set into an ``orfdata.Proteome``."""
        from .rna_proteome import from_rna_result

        return from_rna_result(self, reference=reference)


def _from_protein_hypotheses(result: Mapping[str, Any]) -> RNACandidateSet:
    if result.get("interval_convention") != "zero_based_half_open":
        raise ValueError("Unsupported Isovar interval convention")
    sample_id, source = validate_evidence_scope(result.get("sample_id"), result.get("source"))
    if result.get("evidence_scope") != [sample_id, source]:
        raise ValueError("Isovar evidence scope does not match sample_id and source")
    evidence_sets = result.get("evidence_sets")
    if not isinstance(evidence_sets, Mapping):
        raise ValueError("protein_hypotheses export requires evidence_sets")
    for eid, payload in evidence_sets.items():
        validate_rna_evidence_set(eid, payload, sample_id, source)

    events = validate_json_rows(result.get("events"), "protein_hypotheses events")
    candidates: list[RNACandidate] = []
    unresolved: list[dict[str, Any]] = []
    builds: set[str] = set()
    species_set: set[str] = set()
    ensembl_releases: set[str] = set()
    for ann in result.get("annotation") or ():
        if isinstance(ann, Mapping):
            if ann.get("reference_name"):
                builds.add(ann["reference_name"])
            if ann.get("species"):
                species_set.add(ann["species"])
            if ann.get("ensembl_release"):
                ensembl_releases.add(str(ann["ensembl_release"]))

    for event in events:
        variant = event.get("variant") or {}
        if variant.get("reference_name"):
            builds.add(variant["reference_name"])
        # The matched normal describes this locus, never tumor protein support.
        control = {"normal_rna": event["normal_rna"]} if "normal_rna" in event else {}
        locus_counts = locus_allele_support_counts(event.get("allele_support"))
        hyps = validate_json_rows(event.get("protein_hypotheses"), "protein_hypotheses")
        skipped = event.get("rna_fetch_skip_reason")
        if skipped is not None and (
            skipped not in ("non_coding", "zero_expression") or hyps or any(locus_counts.values())
        ):
            raise ValueError("Expected a known rna_fetch_skip_reason and no RNA support or hypotheses")
        if not hyps:
            unresolved.append({
                "kind": "variant",
                "event_id": event["event_id"],
                "variant": deepcopy(variant),
                "reason": "rna_fetch_skipped" if skipped else "no_reconstructed_protein_hypotheses",
                **({"rna_fetch_skip_reason": skipped} if skipped else {}),
                **control,
                "allele_support": None if skipped else deepcopy(event.get("allele_support")),
                "filters": deepcopy(event.get("filters")),
                **(
                    {"reference_prediction": deepcopy(event["reference_prediction"])}
                    if event.get("reference_prediction") is not None
                    else {}
                ),
                **(
                    {"phased_variants": deepcopy(event["phased_variants"])}
                    if event.get("phased_variants") is not None
                    else {}
                ),
                **(
                    {"protein_sequence_limit": event["protein_sequence_limit"]}
                    if "protein_sequence_limit" in event
                    else {}
                ),
                **(
                    {"protein_hypotheses_complete": event["protein_hypotheses_complete"]}
                    if "protein_hypotheses_complete" in event
                    else {}
                ),
            })
            continue
        filters = event.get("filters") or {}
        passes_all = filters.get("passes_all_filters", True)
        for row in hyps:
            translations = validate_json_rows(row.get("translations"), "translations")
            if not translations:
                raise ValueError("protein_hypotheses entry requires at least one translation")
            aa = row["amino_acids"]
            stop = row["ends_with_stop_codon"]
            coding_dnas: list[str] = []
            tables: list[int] = []
            for tr in translations:
                table = tr["reference_context"]["translation_table"]
                dna = extract_coding_sequence(tr["nucleotide_sequence"], tr["translated_interval"])
                # Legacy protein_hypotheses translates codon 0 without initiator coercion.
                validate_translation(dna, aa, stop, table=table, start=False)
                coding_dnas.append(dna)
                tables.append(table)
            primary_tr = translations[0]
            ref_comp = primary_tr.get("reference_comparison") or {}
            m_start, m_end = validate_interval(
                row["mutation_interval"], len(aa), name="mutation_interval", allow_empty=True
            )
            intervals: tuple[tuple[int, int], ...] = (
                ((m_start, m_end),)
                if row["contains_mutation"] and (m_start, m_end) != (len(aa), len(aa))
                else ()
            )
            n_term = row["n_terminus"]
            starts: bool | None = (
                True if n_term == "annotated_start_codon" else False if n_term == "local_window" else None
            )
            completeness, partial = completeness_flags(starts, stop)
            reasons: list[str] = []
            if passes_all is False:
                reasons.append("isovar_filters_failed")
            coding_sup = primary_tr.get("coding_support") or {}
            if coding_sup and coding_sup.get("fully_tiled") is False:
                reasons.append("coding_interval_not_observed")
            support = RNASupport.from_dict(row.get("rna_support"))
            if locus_counts:
                support = replace(support, extra={**locus_counts, **support.extra})
            candidates.append(
                RNACandidate(
                    candidate_id=row["hypothesis_id"],
                    kind="variant",
                    amino_acids=aa,
                    nucleotide_sequence=coding_dnas[0],
                    target_intervals=intervals,
                    ends_with_stop_codon=stop,
                    starts_at_reference_start=starts,
                    completeness=completeness,
                    partial=partial,
                    ambiguous=(n_term == "mixed"),
                    rna_support=support,
                    coding_support=coding_sup,
                    gene_ids=_nonempty_str_tuple(row.get("gene_ids", ())),
                    gene_names=_nonempty_str_tuple(row.get("gene_names", ())),
                    transcript_ids=_nonempty_str_tuple(row.get("transcript_ids", ())),
                    orf_id=None,
                    species=next(iter(species_set), None) if len(species_set) == 1 else None,
                    counterfactual_protein=ref_comp.get("reference_allele_counterfactual_protein"),
                    reference_protein=ref_comp.get("reference_protein_window"),
                    translation_table=tables[0],
                    reasons=tuple(reasons),
                    origin={
                        "initiator_coerced": False,
                        **control,
                        "event_id": event["event_id"],
                        "variant": deepcopy(variant),
                        "isovar_rank": row.get("isovar_rank"),
                        "representative": row.get("representative"),
                        **(
                            {"protein_sequence_limit": event["protein_sequence_limit"]}
                            if "protein_sequence_limit" in event
                            else {}
                        ),
                        **(
                            {"protein_hypotheses_complete": event["protein_hypotheses_complete"]}
                            if "protein_hypotheses_complete" in event
                            else {}
                        ),
                        "frameshift": row.get("frameshift"),
                        "contains_mutation": row.get("contains_mutation"),
                        "filters": deepcopy(filters),
                        "phased_variants": deepcopy(event.get("phased_variants")),
                        "observed_edits": deepcopy(primary_tr.get("observed_edits", [])),
                        "difference_summary": deepcopy(row.get("difference_summary")),
                        "translation_count": len(translations),
                        **deepcopy(consensus_initiation(translations)),
                    },
                )
            )

    metadata: dict[str, Any] = {"isovar_version": result.get("isovar_version")}
    if len(builds) > 1:
        metadata["declared_builds"] = sorted(builds)
    if ensembl_releases:
        metadata["ensembl_releases"] = sorted(ensembl_releases)
    return RNACandidateSet(
        candidates=tuple(candidates),
        sample_id=sample_id,
        source=source,
        reference_name=next(iter(builds), None) if len(builds) == 1 else None,
        species=next(iter(species_set), None) if len(species_set) == 1 else None,
        evidence_sets=dict(evidence_sets),
        unresolved=tuple(unresolved),
        limitations=(),
        metadata=metadata,
    )


def _variant_orf_frame(row: Mapping[str, Any], reference: Mapping[str, Any], schema: str):
    length = len(row["nucleotide_sequence"])
    coding_start, _ = validate_interval(row["coding_interval"], length, name="coding_interval")
    variant_start, _ = validate_interval(row["variant_cdna_interval"], length, name="variant_cdna_interval")
    model = reference.get("model")
    resolved = reference.get("resolved_transcript") or {}
    strand = resolved.get("strand") if "strand" in resolved else (model.get("strand") if isinstance(model, Mapping) else None)
    if strand is not None and strand not in ("+", "-"):
        raise ValueError("Isovar reference strand must be + or -")
    table = variant_orf_translation_table(row, reference, schema=schema)
    return strand, (variant_start - coding_start) % 3, table


def _from_variant_rna_orfs(result: Mapping[str, Any]) -> RNACandidateSet:
    sample_id, source = validate_evidence_scope(result.get("sample_id"), result.get("source"))
    evidence_sets = result.get("evidence_sets")
    if not isinstance(evidence_sets, Mapping):
        raise ValueError("Variant RNA ORFs require evidence_sets")
    for eid, payload in evidence_sets.items():
        validate_rna_evidence_set(eid, payload, sample_id, source)

    models_list = validate_json_rows(result.get("models"), "ORF models")
    models = index_unique_rows(models_list, "model_id")
    raw_candidates = validate_json_rows(result.get("protein_candidates"), "Protein candidates")
    index_unique_rows(raw_candidates, "candidate_id")

    schema = result["schema"]
    model_frames: dict[tuple[str, str], set[tuple[Any, int, int | None]]] = {}
    rna_frames: dict[str, set[tuple[Any, int, int | None]]] = {}
    for row in raw_candidates:
        ref = models[row["model_id"]]["reference"]
        strand, phase, table = _variant_orf_frame(row, ref, schema)
        orientation = strand or (ref.get("reference_key"), (ref.get("resolved_transcript") or {}).get("id"))
        rna_frames.setdefault(row["rna_candidate_id"], set()).add((orientation, phase, table))
        model_frames.setdefault((row["rna_candidate_id"], row["model_id"]), set()).add(
            (orientation, phase, table)
        )

    candidates: list[RNACandidate] = []
    species_set: set[str] = set()
    for row in raw_candidates:
        ref = models[row["model_id"]]["reference"]
        strand, phase, table = _variant_orf_frame(row, ref, schema)
        effective_table = 1 if table is None else table
        aa = row["protein_sequence"]
        stop = row["ends_with_stop_codon"]
        starts = row["starts_at_reference_start"]
        if (
            type(starts) is not bool
            or row.get("initiation_observed") is not False
            or row.get("translation_observed") is not False
        ):
            raise ValueError(
                "Variant RNA candidates must retain unobserved initiation/translation and start status"
            )
        dna = extract_coding_sequence(row["nucleotide_sequence"], row["coding_interval"])
        if starts and dna[:3] != ref["start_codon"]:
            raise ValueError("RNA start codon disagrees with the selected ORF model")
        validate_translation(dna, aa, stop, table=effective_table, start=starts)

        m_start, m_end = validate_interval(
            row["mutation_interval"], len(aa), name="mutation_interval", allow_empty=True
        )
        changed = row.get("focal_amino_acid_change")
        if changed is not None and type(changed) is not bool:
            raise ValueError("Isovar focal_amino_acid_change must be boolean or null")
        intervals: tuple[tuple[int, int], ...] = (
            ((m_start, m_end),) if changed is True and (m_start, m_end) != (len(aa), len(aa)) else ()
        )
        completeness, partial = completeness_flags(starts, stop)
        ambiguous = strand is None or len(model_frames[(row["rna_candidate_id"], row["model_id"])]) > 1
        reasons: list[str] = []
        coding_sup = row.get("coding_support") or {}
        if coding_sup and coding_sup.get("fully_tiled") is False:
            reasons.append("coding_interval_not_observed")
        model_kind = ref.get("kind")
        if model_kind not in ("annotated", "extra_orf"):
            raise ValueError(f"Unknown ORF model kind: {model_kind!r}")
        cand_kind = "variant" if model_kind == "annotated" else "ncorf"
        sp = (ref.get("resolved_transcript") or {}).get("species") or (
            (ref.get("reference_context") or {}).get("species")
        )
        if sp:
            species_set.add(sp)
        gene_id = ref.get("source_gene_id") if ref.get("on_source_transcript") else None
        candidates.append(
            RNACandidate(
                candidate_id=row["candidate_id"],
                kind=cand_kind,
                amino_acids=aa,
                nucleotide_sequence=dna,
                target_intervals=intervals,
                ends_with_stop_codon=stop,
                starts_at_reference_start=starts,
                completeness=completeness,
                partial=partial,
                ambiguous=ambiguous,
                rna_support=RNASupport.from_dict(row.get("rna_support")),
                coding_support=coding_sup,
                gene_ids=(gene_id,) if gene_id else (),
                gene_names=(row["gene_name"],) if row.get("gene_name") else (),
                transcript_ids=(row["transcript_id"],) if row.get("transcript_id") else (),
                orf_id=row.get("orf_id"),
                species=sp,
                counterfactual_protein=row.get("reference_allele_counterfactual_protein"),
                reference_protein=row.get("reference_protein_window"),
                translation_table=effective_table,
                reasons=tuple(reasons),
                origin={
                    "variant": deepcopy(result.get("variant")),
                    "model_id": row["model_id"],
                    "rna_candidate_id": row["rna_candidate_id"],
                    "orf_type": ref.get("orf_type"),
                    "model_kind": model_kind,
                    "frameshift": row.get("frameshift"),
                    "reference_strand": strand,
                    "variant_codon_phase": phase,
                    "competing_reference_frames": len(rna_frames[row["rna_candidate_id"]]),
                    "observed_edits": deepcopy(row.get("observed_edits", [])),
                    "phased_germline_variants": deepcopy(row.get("phased_germline_variants", [])),
                    "phased_co_somatic_variants": deepcopy(row.get("phased_co_somatic_variants", [])),
                    "unexplained_edit_count": row.get("unexplained_edit_count"),
                    "translation_table_source": row.get("translation_table_source"),
                    "annotation_comparison": deepcopy(row.get("annotation_comparison")),
                    "focal_allele_comparison": deepcopy(row.get("focal_allele_comparison")),
                    "focal_amino_acid_change": changed,
                    "is_amino_acid_changing": bool(
                        changed is True
                        or (row.get("annotation_comparison") or {}).get("status")
                        == "amino_acid_divergent"
                    ),
                    **deepcopy(consensus_initiation([row])),
                },
            )
        )

    unresolved = [
        {
            "kind": "ncorf" if m["reference"].get("kind") == "extra_orf" else "variant",
            "model_id": m["model_id"],
            "orf_id": m["reference"].get("orf_id"),
            "state": m.get("state"),
            "reason": m.get("reason"),
            **({"dna_initiation": deepcopy(m["dna_initiation"])} if "dna_initiation" in m else {}),
            "variant": deepcopy(result.get("variant")),
        }
        for m in models_list
        if m.get("state") != "rna_frame_candidates"
    ]
    model_ref_contexts: list[dict[str, Any]] = []
    seen_ref_ctx: set[str] = set()
    for m in models_list:
        ref_ctx = (m.get("reference") or {}).get("reference_context")
        if isinstance(ref_ctx, Mapping):
            key = canonical_json(ref_ctx)
            if key not in seen_ref_ctx:
                seen_ref_ctx.add(key)
                model_ref_contexts.append(dict(ref_ctx))
    variant_meta: dict[str, Any] = {"assembly_state": result.get("assembly_state")}
    if model_ref_contexts:
        variant_meta["model_reference_contexts"] = model_ref_contexts
    return RNACandidateSet(
        candidates=tuple(candidates),
        sample_id=sample_id,
        source=source,
        reference_name=(result.get("variant") or {}).get("reference_name"),
        species=next(iter(species_set), None) if len(species_set) == 1 else None,
        evidence_sets=dict(evidence_sets),
        unresolved=tuple(unresolved),
        limitations=tuple(result.get("limitations") or ()),
        metadata=variant_meta,
    )


def _sv_export_candidates(
    export: Mapping[str, Any],
    *,
    observations: Mapping[str, Any],
) -> tuple[list[RNACandidate], dict[str, dict[str, Any]]]:
    if export.get("interval_convention") != "zero_based_half_open":
        raise ValueError("Unsupported Isovar interval convention")
    sample_id, source = validate_evidence_scope(export.get("sample_id"), export.get("source"))
    raw_candidates = validate_json_rows(export.get("candidates"), "SV candidates")
    index_unique_rows(raw_candidates, "candidate_id")

    candidates: list[RNACandidate] = []
    evidence_sets: dict[str, dict[str, Any]] = {}
    ev_keys = ("evidence_set_id", "evidence_scope", "reads", "fragments", "read_ids", "fragment_ids")

    def _register_ev(support: Mapping[str, Any]) -> None:
        eid = support.get("evidence_set_id")
        if eid is not None:
            payload = {k: support.get(k) for k in ev_keys}
            validate_rna_evidence_set(eid, payload, sample_id, source)
            if eid in evidence_sets and evidence_sets[eid] != payload:
                raise ValueError(f"Conflicting SV RNA evidence set {eid!r}")
            evidence_sets[eid] = payload

    for row in raw_candidates:
        dna = row["nucleotide_sequence"]
        aa = row["amino_acids"]
        stop = row["ends_with_stop_codon"]
        validate_translation(dna, aa, stop, start=True, require_atg=True)
        occurrences = validate_json_rows(row.get("occurrences"), "SV occurrences")
        if (
            not occurrences
            or row.get("initiation_observed") is not False
            or row.get("translation_observed") is not False
        ):
            raise ValueError("SV RNA candidates require occurrences and unobserved initiation/translation")
        union_support = row["rna_support"]
        if not isinstance(union_support, Mapping):
            raise ValueError("SV candidate rna_support must be a JSON object")
        _register_ev(union_support)
        measured = [o for o in occurrences if "rna_support" in o]
        for occ in measured:
            scoped = occ["rna_support"]
            if not isinstance(scoped, Mapping):
                raise ValueError("SV occurrence rna_support must be a JSON object")
            if scoped.get("scope") != "full_interval_junction_linked_witnesses_for_occurrence":
                raise ValueError("SV occurrence RNA support must be measured for that occurrence")
            _register_ev(scoped)
            if bool(occ["witnesses"]) != bool(scoped["reads"]):
                raise ValueError("SV occurrence witnesses and RNA support disagree")
            for ids in ("read_ids", "fragment_ids"):
                if not set(scoped[ids]) <= set(union_support[ids]):
                    raise ValueError("SV occurrence support lies outside the candidate union")
            expected = evidence_set(
                scoped["evidence_scope"],
                {tuple(observations[w["observation"]]["identity"]) for w in occ["witnesses"]},
            )
            for ids in ("read_ids", "fragment_ids"):
                if set(scoped[ids]) != set(expected[ids]):
                    raise ValueError("SV occurrence support disagrees with original observations")
        if measured and len(measured) == len(occurrences):
            for ids in ("read_ids", "fragment_ids"):
                if set(union_support[ids]) != {v for o in measured for v in o["rna_support"][ids]}:
                    raise ValueError("SV candidate union disagrees with occurrence support")

        for idx, occ in enumerate(occurrences):
            lo, hi = occ["query_interval"]
            if type(lo) is not int or type(hi) is not int or lo < 0 or hi - lo != len(dna):
                raise ValueError("SV occurrence interval disagrees with its nucleotide sequence")
            occ_support_dict: Mapping[str, Any] = (
                occ["rna_support"]
                if "rna_support" in occ
                else rna_support(
                    {tuple(observations[w["observation"]]["identity"]) for w in occ["witnesses"]}
                )
            )

            starts: bool | None = True if occ.get("annotated_start") else None
            completeness, partial = completeness_flags(starts, stop)
            transcripts = _nonempty_str_tuple(
                c.get("transcript_id") for c in occ.get("reference_comparisons", ())
            )
            intervals = junction_target_intervals(occ.get("junctions", ()), lo, len(aa))
            candidates.append(
                RNACandidate(
                    candidate_id=f"{row['candidate_id']}:occurrence:{idx}",
                    kind="sv",
                    amino_acids=aa,
                    nucleotide_sequence=dna,
                    target_intervals=intervals,
                    ends_with_stop_codon=stop,
                    starts_at_reference_start=starts,
                    completeness=completeness,
                    partial=partial,
                    ambiguous=(occ.get("frame_status") != "translated" or not occ.get("annotated_start")),
                    rna_support=RNASupport.from_dict(occ_support_dict),
                    coding_support={
                        "candidate_union_support": deepcopy(union_support),
                        "witness_count": len(occ.get("witnesses", ())),
                    },
                    transcript_ids=transcripts,
                    reasons=tuple(row.get("uncertainty_flags") or ()),
                    origin={
                        "sv_mode": "exploratory_orf",
                        "event_id": export["event_id"],
                        "sv_candidate_id": row["candidate_id"],
                        "occurrence_index": idx,
                        "path_id": occ["path_id"],
                        "coding_start": lo,
                        "frame_status": occ.get("frame_status"),
                        "annotated_start": occ.get("annotated_start"),
                        "junctions": deepcopy(occ.get("junctions", [])),
                        "reference_comparisons": deepcopy(occ.get("reference_comparisons", [])),
                        "start_evidence_summary": deepcopy(row.get("start_evidence_summary")),
                        "initiation_efficiency": deepcopy(occ["start_evidence"]["initiation_efficiency"]),
                    },
                )
            )
    return candidates, evidence_sets


def junction_covers_any_departure(
    junction: Mapping[str, Any],
    departures: set[int],
    sequence_length: int,
) -> bool:
    """Return whether a junction interval contains any translation departure index."""
    interval = junction.get("query_interval")
    if not interval or len(interval) != 2:
        return False
    start, end = interval
    upper = sequence_length if junction.get("right") is None else end + 1
    return any(start <= pos < upper for pos in departures)


def _from_sv_native(result: Mapping[str, Any]) -> RNACandidateSet:
    sample_id, source = validate_evidence_scope(result.get("sample_id"), result.get("source"))
    for row in (result.get("cell_umi_evidence") or {}).get("reads", ()):
        scope = row.get("scope")
        if scope is None:
            continue
        if not isinstance(scope, Mapping):
            raise ValueError("Invalid SV RNA cell/UMI evidence scope")
        if any(
            scope.get(key) is not None and scope[key] != expected
            for key, expected in (("sample_id", sample_id), ("source", source))
        ):
            raise ValueError("SV RNA cell/UMI evidence scope contradicts sample_id or source")
    paths = validate_json_rows(result.get("paths"), "SV RNA paths")
    paths = [*paths, *validate_json_rows(result.get("rescued_paths", []), "rescued SV RNA paths")]
    index_unique_rows(paths, "path_id")

    candidates: list[RNACandidate] = []
    unresolved: list[dict[str, Any]] = []
    event_id = result["event_id"]

    for path in paths:
        translations = validate_json_rows(path.get("translations", []), "SV path translations")
        for idx, row in enumerate(translations):
            lo, hi = validate_interval(
                (row["translation_start"], row["translation_end"]),
                len(path["sequence"]),
                name="SV translation interval",
                allow_empty=False,
            )
            dna = path["sequence"][lo:hi]
            if type(row["complete_5prime"]) is not bool or row.get("translation_observed") is not False:
                raise ValueError("RNA candidates must retain unobserved translation and start status")
            if row["complete_5prime"] and dna[:3] not in standard_genetic_code.start_codons:
                raise ValueError("RNA start codon is unavailable")
            aa = row["amino_acids"]
            stop = row["ends_with_stop_codon"]
            validate_translation(dna, aa, stop, start=row["complete_5prime"])

            departures = {e["departure"] for e in row.get("frame_evidence", ()) if "departure" in e}
            junctions = [
                j
                for j in path.get("junctions", ())
                if not j.get("annotated")
                and (
                    not departures
                    or junction_covers_any_departure(j, departures, len(path["sequence"]))
                )
            ]
            frag_supports = [
                j["direct_support"]["fragments"]
                for j in junctions
                if isinstance(j.get("direct_support"), Mapping)
                and j["direct_support"].get("fragments") is not None
            ]
            read_supports = [
                j["direct_support"]["reads"]
                for j in junctions
                if isinstance(j.get("direct_support"), Mapping)
                and j["direct_support"].get("reads") is not None
            ]
            support = RNASupport(
                reads=min(read_supports) if read_supports else None,
                fragments=min(frag_supports) if frag_supports else None,
                scope="minimum_direct_junction_fragments",
            )
            completeness, partial = completeness_flags(row["complete_5prime"], stop)
            transcripts = _nonempty_str_tuple(
                list(row.get("transcript_ids", ()))
                + [r.get("transcript_id") for r in row.get("acceptor_frames", ())]
            )
            intervals = junction_target_intervals(junctions, lo, len(aa))
            candidates.append(
                RNACandidate(
                    candidate_id=f"{event_id}:{path['path_id']}:translation:{idx}",
                    kind="sv",
                    amino_acids=aa,
                    nucleotide_sequence=dna,
                    target_intervals=intervals,
                    ends_with_stop_codon=stop,
                    starts_at_reference_start=row["complete_5prime"],
                    completeness=completeness,
                    partial=partial,
                    ambiguous=(path.get("frame_status") != "translated"),
                    rna_support=support,
                    coding_support={
                        "voting_support": deepcopy((path.get("sequence_evidence") or {}).get("voting_support")),
                    },
                    transcript_ids=transcripts,
                    origin={
                        "sv_mode": "annotated_frame",
                        **({"source_kind": path["source_kind"]} if "source_kind" in path else {}),
                        "event_id": event_id,
                        "path_id": path["path_id"],
                        "translation_index": idx,
                        "coding_start": lo,
                        "frame_status": path.get("frame_status"),
                        "junctions": deepcopy(junctions),
                        "frame_evidence": deepcopy(row.get("frame_evidence", [])),
                    },
                )
            )
        if not translations and not (path.get("exploratory_orfs") or {}).get("candidates"):
            unresolved.append({
                "kind": "sv",
                "event_id": event_id,
                "path_id": path["path_id"],
                "frame_status": path.get("frame_status"),
            })

    exploratory_export = export_sv_rna_orfs(result)
    exploratory_candidates, evidence_sets = _sv_export_candidates(
        exploratory_export, observations=result.get("observations") or {}
    )
    candidates.extend(exploratory_candidates)

    if not candidates or result.get("limitations"):
        unresolved.append({
            "kind": "sv",
            "event_id": event_id,
            "status": "limited" if result.get("limitations") else "zero_product",
            "limitations": list(result.get("limitations") or ()),
        })

    return RNACandidateSet(
        candidates=tuple(candidates),
        sample_id=sample_id,
        source=source,
        reference_name=result.get("reference_name"),
        evidence_sets=evidence_sets,
        unresolved=tuple(unresolved),
        limitations=tuple(result.get("limitations") or ()),
        metadata={"event_id": event_id},
        sv_path_rows=tuple(sv_path_rows(result, junctions_only=True)),
    )


def _from_fusion(result: Mapping[str, Any]) -> RNACandidateSet:
    provenance = result.get("provenance") or {}
    sample_id, source = validate_evidence_scope(result.get("sample_id"), provenance.get("source"))
    observations = validate_json_rows(result["evidence"]["observations"], "Fusion observations")
    if provenance.get("sample_id") != sample_id or any(o["sample_id"] != sample_id for o in observations):
        raise ValueError("Fusion RNA evidence scope does not match sample_id")
    support = result["evidence"]["support"]
    fragments = {(o["sample_id"], o["library_id"], o["fragment_id"]) for o in observations}
    reads = {
        (o["sample_id"], o["library_id"], o["read_id"], o.get("mate_number"))
        for o in observations
    }
    if (
        type(support["reads"]) is not int
        or type(support["fragments"]) is not int
        or len(reads) != len(observations)
        or support["reads"] != len(reads)
        or support["fragments"] != len(fragments)
    ):
        raise ValueError("Fusion RNA support disagrees with its original observations")

    paths = validate_json_rows(result.get("paths"), "Fusion paths")
    index_unique_rows(paths, "path_id")
    candidates: list[RNACandidate] = []
    unresolved: list[dict[str, Any]] = []
    status = result["status"]

    for path in paths:
        seq = path["sequence"]
        if path.get("sequence_sha256") and sha256(seq.encode()).hexdigest() != path["sequence_sha256"]:
            raise ValueError("Isovar fusion sequence checksum mismatch")
        junctions = validate_json_rows(path.get("junctions", []), "Fusion junctions")
        direct_support = junctions[0]["direct_support"] if junctions else support
        translations = validate_json_rows(path.get("translations", []), "Fusion translations")
        for idx, row in enumerate(translations):
            lo, hi = validate_interval(
                (row["translation_start"], row["translation_end"]),
                len(seq),
                name="Fusion translation interval",
                allow_empty=False,
            )
            dna = seq[lo:hi]
            if type(row["complete_5prime"]) is not bool or row.get("translation_observed") is not False:
                raise ValueError("RNA candidates must retain unobserved translation and start status")
            if row["complete_5prime"] and dna[:3] not in standard_genetic_code.start_codons:
                raise ValueError("RNA start codon is unavailable")
            aa = row["amino_acids"]
            stop = row["ends_with_stop_codon"]
            validate_translation(dna, aa, stop, start=row["complete_5prime"])
            completeness, partial = completeness_flags(row["complete_5prime"], stop)
            intervals = junction_target_intervals(junctions, lo, len(aa))
            transcripts = _nonempty_str_tuple(
                list(row.get("transcript_ids", ()))
                + [r.get("transcript_id") for r in row.get("acceptor_frames", ())]
                + list((path.get("compatible_transcripts") or {}).get("acceptor", ()))
            )
            candidates.append(
                RNACandidate(
                    candidate_id=f"{result['event_id']}:{path['path_id']}:translation:{idx}",
                    kind="fusion",
                    amino_acids=aa,
                    nucleotide_sequence=dna,
                    target_intervals=intervals,
                    ends_with_stop_codon=stop,
                    starts_at_reference_start=row["complete_5prime"],
                    completeness=completeness,
                    partial=partial,
                    ambiguous=(status != "translated"),
                    rna_support=RNASupport.from_dict(direct_support),
                    coding_support={"total_fusion_support": deepcopy(support)},
                    transcript_ids=transcripts,
                    reasons=tuple(result.get("reasons") or ()),
                    origin={
                        "event_id": result["event_id"],
                        "path_id": path["path_id"],
                        "translation_index": idx,
                        "coding_start": lo,
                        "status": status,
                        "donor": deepcopy(result.get("donor")),
                        "acceptor": deepcopy(result.get("acceptor")),
                        "junctions": deepcopy(junctions),
                        "acceptor_frames": deepcopy(row.get("acceptor_frames", [])),
                        "frame_evidence": deepcopy(row.get("frame_evidence", [])),
                    },
                )
            )
    if not candidates:
        unresolved.append({
            "kind": "fusion",
            "event_id": result["event_id"],
            "status": status,
            "reasons": list(result.get("reasons") or ()),
        })

    return RNACandidateSet(
        candidates=tuple(candidates),
        sample_id=sample_id,
        source=source,
        reference_name=result.get("reference_name"),
        evidence_sets={},
        unresolved=tuple(unresolved),
        limitations=(),
        metadata={"event_id": result["event_id"], "status": status},
        transcript_paths=tuple(r.to_dict() for r in link_fusion_to_nominations(result)),
    )


def _from_viral(result: Mapping[str, Any]) -> RNACandidateSet:
    sample_id, source = validate_evidence_scope(result.get("sample_id"), result.get("source"))
    sequences = validate_json_rows(result.get("sequences"), "Viral sequences")
    index_unique_rows(sequences, "id")
    support = result.get("support")
    if not isinstance(support, Mapping):
        raise ValueError("Viral sequences require a support record")
    validate_json_rows(support.get("witnesses", []), "Viral witnesses")

    candidates: list[RNACandidate] = []
    unresolved: list[dict[str, Any]] = []
    for row in sequences:
        seq = row.get("sequence")
        if not isinstance(seq, str) or not seq:
            raise ValueError("Viral sequence entry requires a nonempty nucleotide sequence")
        if "rna_support" in row:
            validate_rna_support_counts(row["rna_support"], name="Viral RNA support")
        coding_rows = validate_json_rows(row.get("coding", []), "Viral coding predictions")
        if not coding_rows:
            unresolved.append({
                "kind": "viral",
                "sequence_id": row["id"],
                "viral_contigs": list(row.get("viral_contigs", ())),
                "coding_status": row.get("coding_status"),
                "sequence_status": row.get("sequence_status"),
            })
            continue
        for idx, coding in enumerate(coding_rows):
            lo, hi = validate_interval(
                (coding["query_start"], coding["query_end"]),
                len(seq),
                name="viral coding interval",
                allow_empty=False,
            )
            orientation = coding.get("orientation", "+")
            if orientation not in ("+", "-"):
                raise ValueError(f"Invalid viral coding orientation: {orientation!r}")
            expected_dna = seq[lo:hi] if orientation == "+" else reverse_complement_dna(seq[lo:hi])
            dna = coding.get("coding_sequence", expected_dna)
            aa = coding["amino_acids"]
            stop = coding["observed_stop"]
            starts = coding["complete_start"]
            table = coding.get("translation_table", 1)
            raw_frameshifts = coding.get("applied_frameshifts") or ()
            applied_frameshifts = tuple((int(off), int(shift)) for off, shift in raw_frameshifts)
            raw_recoded = coding.get("applied_recoded") or {}
            applied_recoded = {int(k): str(v) for k, v in raw_recoded.items()}
            start_codon = coding.get("start_codon") if starts else None
            has_coding_exceptions = bool(
                applied_frameshifts
                or applied_recoded
                or (start_codon and start_codon not in ("ATG", "TTG", "CTG"))
            )
            if has_coding_exceptions:
                from orfdata import ReferenceContext, TranscriptORF
                from orfdata.rna import SourceRNA

                tmp_ctx = ReferenceContext(10239, "viruses", "observed", "isovar", "1")
                tmp_rna = SourceRNA("viral-validate", expected_dna, tmp_ctx, "validation")
                checked = TranscriptORF.at(
                    tmp_rna,
                    0,
                    orf_id="viral-validate",
                    source="validation",
                    start_codon=start_codon,
                    recoded=applied_recoded or None,
                    translation_table=table,
                    start_complete=starts,
                    frameshifts=applied_frameshifts or None,
                )
                if checked.coding_sequence != dna:
                    raise ValueError(
                        "Viral coding sequence disagrees with its query interval, orientation, and frameshifts"
                    )
                if checked.protein_sequence != aa or checked.stop_complete != stop:
                    raise ValueError(
                        "Viral coding translation disagrees with its declared coding exceptions"
                    )
            else:
                if dna != expected_dna:
                    raise ValueError("Viral coding sequence disagrees with its query interval and orientation")
                validate_translation(
                    dna, aa, stop, table=table, start=starts, allow_trailing_partial_codon=True
                )
            ref_orfs = validate_json_rows(coding.get("reference_orfs", []), "Viral reference ORFs")
            species_vals = {
                r["reference_context"].get("species")
                for r in ref_orfs
                if isinstance(r.get("reference_context"), Mapping)
                and r["reference_context"].get("species")
            }
            if len(species_vals) > 1:
                raise ValueError("Viral coding prediction has conflicting source species")
            taxon_vals = {
                r["reference_context"].get("taxon_id")
                for r in ref_orfs
                if isinstance(r.get("reference_context"), Mapping)
                and r["reference_context"].get("taxon_id") is not None
            }
            if len(taxon_vals) > 1:
                raise ValueError("Viral coding prediction has conflicting source taxa")
            ref_proteins = {r["reference_amino_acids"] for r in ref_orfs if r.get("reference_amino_acids")}
            protein_ids = _nonempty_str_tuple(r.get("protein_id") for r in ref_orfs)
            gene_names = _nonempty_str_tuple(r.get("gene_name") for r in ref_orfs)
            completeness, partial = completeness_flags(starts, stop)
            reasons: list[str] = []
            if coding.get("all_bases_observed") is False:
                reasons.append("coding_interval_not_observed")
            origin_payload: dict[str, Any] = {
                "sequence_id": row["id"],
                "coding_index": idx,
                "orientation": orientation,
                "query_interval": [lo, hi],
                "viral_contigs": list(row.get("viral_contigs", ())),
                "other_contigs": list(row.get("other_contigs", ())),
                "sequence_status": row.get("sequence_status"),
                "coding_status": coding.get("status"),
                "reference_orfs": deepcopy(ref_orfs),
            }
            for extra_key in (
                "applied_frameshifts",
                "applied_recoded",
                "start_codon",
                "coding_exceptions",
                "mature_products",
                "overlapping_coding_ids",
                "polycistronic_coding_ids",
            ):
                if coding.get(extra_key):
                    origin_payload[extra_key] = deepcopy(coding[extra_key])
            candidates.append(
                RNACandidate(
                    candidate_id=coding.get("id") or f"{row['id']}:coding:{idx}",
                    kind="viral",
                    amino_acids=aa,
                    nucleotide_sequence=dna,
                    target_intervals=((0, len(aa)),),
                    ends_with_stop_codon=stop,
                    starts_at_reference_start=starts,
                    completeness=completeness,
                    partial=partial,
                    ambiguous=False,
                    rna_support=RNASupport.from_dict(row.get("rna_support")),
                    coding_support={
                        "all_bases_observed": coding.get("all_bases_observed"),
                        "whole_cds_segments": deepcopy(coding.get("whole_cds_segments", [])),
                        "compatible_fragments": row.get("compatible_fragments"),
                        "unique_fragments": row.get("unique_fragments"),
                    },
                    gene_names=gene_names,
                    orf_id=protein_ids[0] if len(protein_ids) == 1 else None,
                    species=next(iter(species_vals), None),
                    reference_protein=next(iter(ref_proteins), None) if len(ref_proteins) == 1 else None,
                    translation_table=table,
                    reasons=tuple(reasons),
                    origin=origin_payload,
                )
            )

    assembly = (result.get("reference") or {}).get("assembly")
    ref_name = assembly if isinstance(assembly, str) and assembly and assembly != "custom" else None
    return RNACandidateSet(
        candidates=tuple(candidates),
        sample_id=sample_id,
        source=source,
        reference_name=ref_name,
        evidence_sets={},
        unresolved=tuple(unresolved),
        limitations=tuple(result.get("limitations") or ()),
        metadata={"selected_contigs": list(result.get("selected_contigs", ()))},
    )


def _from_antigen_isoforms(result: Mapping[str, Any]) -> RNACandidateSet:
    sample_id, source = validate_evidence_scope(result.get("sample_id"), result.get("source"))
    targets = validate_json_rows(result.get("targets", []), "Antigen isoform targets")
    target_by_tid: dict[str, Mapping[str, Any]] = {}
    builds: set[str] = set()
    for target in targets:
        ref = target.get("reference")
        if not isinstance(ref, Mapping) or not isinstance(ref.get("transcript_id"), str):
            raise ValueError("Antigen isoform target requires a reference transcript_id")
        target_by_tid[ref["transcript_id"]] = target
        if ref.get("reference_name"):
            builds.add(ref["reference_name"])
    assembly = (result.get("reference") or {}).get("assembly")
    if isinstance(assembly, str) and assembly and assembly != "custom":
        builds.add(assembly)

    isoforms = validate_json_rows(result.get("isoforms"), "Antigen isoforms")
    partials = validate_json_rows(result.get("partial_sequences", []), "Antigen partial sequences")
    index_unique_rows(isoforms + partials, "id")
    support = result.get("support")
    if support is not None:
        if not isinstance(support, Mapping):
            raise ValueError("Antigen isoforms require a support record")
        validate_json_rows(support.get("witnesses", []), "Antigen isoform witnesses")

    candidates: list[RNACandidate] = []
    unresolved: list[dict[str, Any]] = []
    for is_partial_seq, rows in ((False, isoforms), (True, partials)):
        for row in rows:
            seq = row.get("sequence")
            if not isinstance(seq, str) or not seq:
                raise ValueError("Antigen isoform entry requires a nonempty nucleotide sequence")
            if "rna_support" in row:
                validate_rna_support_counts(row["rna_support"], name="Antigen isoform RNA support")
            coding_rows = validate_json_rows(row.get("coding", []), "Antigen isoform coding predictions")
            if not coding_rows:
                unresolved.append({
                    "kind": "antigen_isoform",
                    "isoform_id": row["id"],
                    "gene_ids": list(row.get("gene_ids", ())),
                    "sequence_status": row.get("sequence_status"),
                    "is_partial_sequence": is_partial_seq,
                })
                continue
            for idx, coding in enumerate(coding_rows):
                lo, hi = validate_interval(
                    (coding["query_start"], coding["query_end"]),
                    len(seq),
                    name="antigen isoform coding interval",
                    allow_empty=False,
                )
                dna = seq[lo:hi]
                aa = coding["amino_acids"]
                stop = coding["observed_stop"]
                starts = coding["complete_start"]
                table = coding.get("translation_table", 1)
                validate_translation(dna, aa, stop, table=table, start=starts)
                completeness, partial = completeness_flags(starts, stop)
                transcript_ids = _nonempty_str_tuple(coding.get("transcript_ids", ()))
                gene_ids = _nonempty_str_tuple(row.get("gene_ids", ()))
                gene_names = _nonempty_str_tuple(
                    target_by_tid[tid].get("gene_name")
                    for tid in transcript_ids
                    if tid in target_by_tid
                )
                reasons: list[str] = []
                if row.get("sequence_status") == "not_observed":
                    reasons.append("sequence_not_observed")
                if coding.get("all_bases_observed") is False:
                    reasons.append("coding_interval_not_observed")
                candidates.append(
                    RNACandidate(
                        candidate_id=f"{row['id']}:coding:{idx}",
                        kind="antigen_isoform",
                        amino_acids=aa,
                        nucleotide_sequence=dna,
                        target_intervals=((0, len(aa)),),
                        ends_with_stop_codon=stop,
                        starts_at_reference_start=starts,
                        completeness=completeness,
                        partial=partial,
                        ambiguous=False,
                        rna_support=RNASupport.from_dict(row.get("rna_support")),
                        coding_support={
                            "all_bases_observed": coding.get("all_bases_observed"),
                            "whole_cds_segments": deepcopy(coding.get("whole_cds_segments", [])),
                            "compatible_fragments": row.get("compatible_fragments"),
                            "unique_fragments": row.get("unique_fragments"),
                        },
                        gene_ids=gene_ids,
                        gene_names=gene_names,
                        transcript_ids=transcript_ids,
                        translation_table=table,
                        reasons=tuple(reasons),
                        origin={
                            "isoform_id": row["id"],
                            "coding_index": idx,
                            "query_interval": [lo, hi],
                            "origin": row.get("origin"),
                            "sequence_status": row.get("sequence_status"),
                            "coding_status": coding.get("status"),
                            "is_partial_sequence": is_partial_seq,
                            "annotated_transcript_ids": list(row.get("annotated_transcript_ids", ())),
                            "reaches_annotated_transcript_ends": row.get(
                                "reaches_annotated_transcript_ends"
                            ),
                        },
                    )
                )

    iso_meta: dict[str, Any] = {"quantification_attached": result.get("quantification") is not None}
    if len(builds) > 1:
        iso_meta["declared_builds"] = sorted(builds)
    return RNACandidateSet(
        candidates=tuple(candidates),
        sample_id=sample_id,
        source=source,
        reference_name=next(iter(builds), None) if len(builds) == 1 else None,
        evidence_sets={},
        unresolved=tuple(unresolved),
        limitations=tuple(result.get("limitations") or ()),
        metadata=iso_meta,
    )


def breakpoint_transcripts_for_variant(variant: Any) -> dict[str, Any]:
    """Collect transcripts overlapping any resolved breakpoint of ``variant``.

    Queries both breakends of paired translocations and rearrangements so
    reciprocal breakend mates resolve the exact same transcript pool.
    """
    from varcode import ContigResolver
    from varcode.errors import InvalidContigError

    from .contig_resolution import resolve_reference_contig
    from .ncorf_catalog import sv_breakpoint_positions

    transcripts: dict[str, Any] = {}
    try:
        for tx in getattr(variant, "transcripts", ()) or ():
            transcripts[tx.id] = tx
    except InvalidContigError:
        pass

    genome = getattr(variant, "genome", None)
    transcripts_at_locus = getattr(genome, "transcripts_at_locus", None)
    if not callable(transcripts_at_locus):
        return transcripts

    resolver: ContigResolver | None = None
    contigs_fn = getattr(genome, "contigs", None)
    if callable(contigs_fn):
        try:
            genome_contigs = tuple(str(c) for c in contigs_fn())
        except Exception:
            genome_contigs = ()
        if genome_contigs:
            resolver = ContigResolver(
                genome_contigs,
                reference_name=getattr(genome, "reference_name", None),
            )

    for contig, pos1 in sv_breakpoint_positions(variant):
        target_contig = contig
        if resolver is not None:
            resolved = resolve_reference_contig(resolver, contig).resolved_name
            if resolved is None:
                continue
            target_contig = resolved
        try:
            found = transcripts_at_locus(target_contig, pos1, pos1)
        except (InvalidContigError, ValueError):
            continue
        for tx in found or ():
            transcripts[tx.id] = tx
    return transcripts


def rna_resolved_sv_coding_candidates(result: IsovarResult) -> tuple[RNACandidate, ...]:
    """Select complete, directly supported, CDS-anchored SV coding paths that change protein.

    Parameters
    ----------
    result : IsovarResult
        A result from ``run_isovar``. Evaluated symmetrically across reciprocal
        breakend mates using all resolved breakpoint transcripts, independently
        of DNA-only ``predicted_effect`` asymmetry.

    Returns
    -------
    tuple of RNACandidate
        One candidate per qualifying path carrying a single placed direct
        adjacency join (``ADJACENCY_JOIN_RELATIONS``; never
        ``regional_retained_intron`` or exploratory ORFs), an
        ``exact_collinear_CDS_anchor`` start, a stop codon, direct read and
        fragment counts meeting the run's minima, and a Varcode
        ``MutantTranscript`` comparison confirming ``modifies_protein_sequence``
        against every anchor transcript. Empty for partial, unassessed,
        budget-stopped, literal-local, or non-qualifying events.
    """
    from varcode import MutantTranscript
    from varcode.effects import StructuralVariantEffect

    from .default_parameters import MIN_NUM_RNA_ALT_FRAGMENTS, MIN_NUM_RNA_ALT_READS
    from .sv_rna_relations import ADJACENCY_JOIN_RELATIONS

    summary = result.sv_rna_result
    if not isinstance(summary, Mapping) or not summary.get("views") or summary.get("budget_exceeded"):
        return ()

    minima = summary.get("junction_thresholds") or {}
    reads = max(1, minima.get("min_num_alt_reads", MIN_NUM_RNA_ALT_READS))
    fragments = max(1, minima.get("min_num_alt_fragments", MIN_NUM_RNA_ALT_FRAGMENTS))
    transcripts = breakpoint_transcripts_for_variant(result.variant)
    if not transcripts:
        return ()

    selected: list[RNACandidate] = []
    for view in summary["views"]:
        for candidate in _from_sv_native(view):
            if candidate.origin.get("sv_mode") != "annotated_frame" or candidate.completeness != "complete":
                continue
            # A single placed direct adjacency join makes direct counts
            # attributable to this departure. Regional retained introns and
            # unplaced inserted sequences do not qualify.
            joins = candidate.origin.get("junctions") or ()
            if len(joins) != 1:
                continue
            join = joins[0]
            query_interval = join.get("query_interval")
            if (
                join.get("relation") not in ADJACENCY_JOIN_RELATIONS
                or not join.get("left")
                or not join.get("right")
                or join.get("unplaced_bases")
                or not query_interval
                or (candidate.rna_support.reads or 0) < reads
                or (candidate.rna_support.fragments or 0) < fragments
            ):
                continue
            anchors = {
                f["transcript_id"]
                for f in candidate.origin.get("frame_evidence") or ()
                if f.get("basis") == "exact_collinear_CDS_anchor"
                and f.get("complete_5prime")
                and f.get("departure_relation") == join.get("relation")
                and f.get("departure") in query_interval
            }
            if not anchors or anchors != set(candidate.transcript_ids) or not anchors <= transcripts.keys():
                continue
            # Compare the complete RNA coding product separately against every
            # coding anchor transcript without mutating DNA-only predictions.
            for tid in candidate.transcript_ids:
                tx = transcripts[tid]
                if not getattr(tx, "protein_sequence", None):
                    break
                model = MutantTranscript.from_sequence(
                    candidate.nucleotide_sequence,
                    reference_transcript=tx,
                    mutant_protein_sequence=candidate.amino_acids,
                    annotator_name="isovar",
                    evidence={
                        "protein_completeness": "start_to_stop",
                        "evidence_kind": "rna",
                        "translation_observed": False,
                    },
                )
                comparison = StructuralVariantEffect(result.variant, tx, mutant_transcript=model)
                if comparison.modifies_protein_sequence is not True:
                    break
            else:
                selected.append(candidate)
    return tuple(selected)


def rna_resolved_sv_coding_status(result: IsovarResult) -> str | None:
    """Return RNA-resolved coding status for a junction SV result, or ``None``.

    Returns
    -------
    str or None
        ``None`` for non-SV variants and literal-assembled SVs
        (``resolution_mode == "literal_alt_assembly"``); ``"unassessed"`` when
        SV RNA reconstruction exceeded its resource budget;
        ``"rna_confirmed_protein_change"`` when
        :func:`rna_resolved_sv_coding_candidates` returns at least one
        qualifying path; ``"no_confirmed_coding_change"`` otherwise.
    """
    summary = getattr(result, "sv_rna_result", None)
    if not isinstance(summary, Mapping):
        return None
    if summary.get("resolution_mode") == "literal_alt_assembly":
        return None
    if summary.get("budget_exceeded"):
        return "unassessed"
    if rna_resolved_sv_coding_candidates(result):
        return "rna_confirmed_protein_change"
    return "no_confirmed_coding_change"


def sv_candidates_for_review(result: IsovarResult) -> tuple[RNACandidate, ...]:
    """Select complete SV coding paths for review when the DNA effect is unknown.

    Parameters
    ----------
    result : IsovarResult
        A result from run_isovar. Only the DNA protein-change filter may fail.
        The run's read and fragment minima apply again at the coding join.

    Returns
    -------
    tuple of RNACandidate
        One candidate per qualifying path from
        :func:`rna_resolved_sv_coding_candidates`. Paths can share witnesses.
        Empty for partial, unassessed or unqualified events. The original
        result and filters are unchanged.
    """
    summary = result.sv_rna_result
    if not summary or not summary.get("views") or summary.get("budget_exceeded"):
        return ()
    failed = {name for name, passed in result.filter_values.items() if not passed}
    if (
        failed != {"has_protein_changing_predicted_effect"}
        or result.filter_values.get("sv_rna_within_budget") is not True
        or result.predicted_effect is None
        or result.has_protein_changing_predicted_effect is not None
    ):
        return ()
    return rna_resolved_sv_coding_candidates(result)


def _integrated_sv_sets(item, summary, sample_id, source):
    """Adapt each oriented native result without treating the envelope as a path."""
    normal = getattr(item, "normal_rna", None)
    control = {} if normal is None else {"normal_rna": normal.to_record()}
    limits = tuple(summary.get("limitations") or ())
    if summary.get("resolution_mode") == "literal_alt_assembly":
        # This branch uses the ordinary literal translation pipeline. Recover
        # the exact variant it translated, including its normalized contig.
        literal = item.top_protein_sequence.translations[0].reference_context.variant
        export = export_protein_hypotheses(
            [item.clone_with_updates(variant=literal)], sample_id=sample_id, source=source,
        )
        native = _from_protein_hypotheses(export)
        yield replace(
            native, limitations=native.limitations + limits,
            candidates=tuple(replace(
                c, kind="sv", origin={**c.origin, "sv_mode": "literal_alt_assembly",
                                      "sv_event_id": summary["event_id"]},
            ) for c in native),
        )
        return
    coding_status = rna_resolved_sv_coding_status(item)
    if not summary["views"]:
        unresolved_row = {
            "kind": "sv", "event_id": summary["event_id"],
            "status": summary.get("status", "unresolved"),
            "reason": summary.get("budget_exceeded") or summary.get("resolution_mode") or "no_sv_views",
            **control,
        }
        if coding_status is not None:
            unresolved_row["sv_rna_coding_status"] = coding_status
        yield RNACandidateSet(
            candidates=(), sample_id=sample_id, source=source, limitations=limits,
            unresolved=(unresolved_row,),
        )
    confirmed_ids = {c.candidate_id for c in rna_resolved_sv_coding_candidates(item)}
    for view in summary["views"]:
        native = candidates_from_result(view)
        native = replace(
            native,
            candidates=tuple(
                replace(
                    c,
                    origin={
                        **c.origin,
                        **control,
                        "rna_resolved_coding_change": c.candidate_id in confirmed_ids,
                    },
                )
                for c in native
            ),
            unresolved=tuple({**row, **control} for row in native.unresolved) if control else native.unresolved,
        )
        yield replace(native, limitations=native.limitations + limits)


def _from_isovar_results(
    results: Sequence[IsovarResult],
    *,
    sample_id: str | None = None,
    source: str | None = None,
    **export_options: Any,
) -> RNACandidateSet:
    recorded_samples, recorded_sources = recorded_scopes_for_results(results)
    if len(recorded_samples) > 1:
        raise ValueError(
            "Cannot combine IsovarResult objects from multiple samples: "
            + ", ".join(repr(s) for s in sorted(recorded_samples))
        )
    if len(recorded_sources) > 1:
        raise ValueError(
            "Cannot combine IsovarResult objects from multiple RNA sources: "
            + ", ".join(repr(s) for s in sorted(recorded_sources))
        )
    if recorded_samples:
        recorded_sample = next(iter(recorded_samples))
        if sample_id is not None and sample_id != recorded_sample:
            raise ValueError(
                f"Supplied sample_id {sample_id!r} disagrees with recorded scope "
                f"sample_id {recorded_sample!r}; supply matching sample_id at "
                "reconstruction time or omit sample_id to use the recorded scope"
            )
        effective_sample: str | None = recorded_sample
    else:
        effective_sample = sample_id

    if recorded_sources:
        recorded_source = next(iter(recorded_sources))
        if source is not None and source != recorded_source:
            raise ValueError(
                f"Supplied source {source!r} disagrees with recorded scope "
                f"source {recorded_source!r}; supply matching source at "
                "reconstruction time or omit source to use the recorded scope"
            )
        effective_source: str | None = recorded_source
    else:
        effective_source = source

    if effective_sample is None or effective_source is None:
        raise ValueError("sample_id and source are required when adapting IsovarResult objects")
    validate_evidence_scope(effective_sample, effective_source)

    small_variant_results: list[IsovarResult] = []
    attached_sets: list[RNACandidateSet] = []
    attached_library_counts: list[VariantLibraryCounts] = []
    for item in results:
        item_counts = getattr(item, "library_counts", None)
        if isinstance(item_counts, VariantLibraryCounts):
            attached_library_counts.append(item_counts)
        sv_res = getattr(item, "sv_rna_result", None)
        if isinstance(sv_res, Mapping):
            if "views" in sv_res and "schema" not in sv_res:
                attached_sets.extend(_integrated_sv_sets(item, sv_res, effective_sample, effective_source))
            else:
                sv_raw = dict(sv_res)
                sv_raw.setdefault("sample_id", effective_sample)
                sv_raw.setdefault("source", effective_source)
                attached_sets.append(candidates_from_result(sv_raw))
        else:
            small_variant_results.append(item)
        nc_res = getattr(item, "nc_orf_result", None)
        if isinstance(nc_res, Mapping):
            nc_payload = (
                nc_res.get("result")
                if "schema" not in nc_res and isinstance(nc_res.get("result"), Mapping)
                else nc_res
            )
            if isinstance(nc_payload, Mapping) and "schema" in nc_payload:
                nc_raw = dict(nc_payload)
                nc_raw.setdefault("sample_id", effective_sample)
                nc_raw.setdefault("source", effective_source)
                attached_sets.append(candidates_from_result(nc_raw))

    export = export_protein_hypotheses(
        small_variant_results,
        sample_id=effective_sample,
        source=effective_source,
        **export_options,
    )
    combined = RNACandidateSet.merge_all([_from_protein_hypotheses(export), *attached_sets])
    if attached_library_counts:
        first_counts = attached_library_counts[0]
        if any(c != first_counts for c in attached_library_counts[1:]):
            raise ValueError(
                "Cannot combine IsovarResult objects with conflicting library_counts"
            )
        if first_counts.sample_id != effective_sample:
            raise ValueError(
                f"Attached library_counts sample_id {first_counts.sample_id!r} disagrees with "
                f"effective sample_id {effective_sample!r}"
            )
        combined = combined.with_library_counts(first_counts)
    return combined


def is_candidate_set_dict(data: Any) -> bool:
    """Return True if ``data`` is a serialized :class:`RNACandidateSet` mapping."""
    return (
        isinstance(data, Mapping)
        and "schema" not in data
        and "candidates" in data
        and "evidence_sets" in data
    )


_RESULT_ADAPTERS = {
    "isovar.protein_hypotheses.v2": _from_protein_hypotheses,
    "isovar.variant_rna_orfs.v2": _from_variant_rna_orfs,
    "isovar.sv_rna_candidates.v5": _from_sv_native,
    "isovar.fusion_rna.v3": _from_fusion,
    "isovar.viral_sequences.v1": _from_viral,
    "isovar.antigen_isoforms.v1": _from_antigen_isoforms,
}


def candidates_from_result(
    result: Any,
    *,
    sample_id: str | None = None,
    source: str | None = None,
    library_counts: VariantLibraryCounts | None = None,
    **export_options: Any,
) -> RNACandidateSet:
    """Normalize any Isovar result into one typed :class:`RNACandidateSet`.

    Parameters
    ----------
    result : RNACandidateSet, IsovarResult, Mapping, or iterable
        Accepts:
        - an existing :class:`RNACandidateSet`;
        - a single :class:`IsovarResult` or iterable of ``IsovarResult``
          (including any attached ``nc_orf_result`` and ``sv_rna_result``);
        - a serialized :class:`RNACandidateSet` dict or any per-family Isovar
          RNA JSON result dict across all 6 families;
        - an iterable of heterogeneous results from the same sample/source
          (merged into one :class:`RNACandidateSet`).
    sample_id, source : str, optional
        Required when adapting ``IsovarResult`` objects (unless ``sample_id``
        is already set on the results). For dict results that already record
        their scope, optional values are checked for agreement.
    library_counts : VariantLibraryCounts, optional
        Optional whole-library denominator object applied to every returned
        candidate via :meth:`RNACandidateSet.with_library_counts`.
    **export_options
        Forwarded to :func:`isovar.export_protein_hypotheses` for
        ``IsovarResult`` inputs.

    Returns
    -------
    RNACandidateSet
        Translation-verified candidates with unified ``target_intervals``,
        scoped RNA support, and explicit unresolved/limitation metadata.
    """
    if isinstance(result, RNACandidateSet):
        if sample_id is not None and result.sample_id != sample_id:
            raise ValueError("Supplied sample_id disagrees with RNACandidateSet")
        if source is not None and result.source != source:
            raise ValueError("Supplied source disagrees with RNACandidateSet")
        return result.with_library_counts(library_counts) if library_counts is not None else result

    if isinstance(result, IsovarResult):
        cset = _from_isovar_results([result], sample_id=sample_id, source=source, **export_options)
        return cset.with_library_counts(library_counts) if library_counts is not None else cset

    if isinstance(result, Mapping):
        if export_options:
            raise ValueError("export_options apply only to IsovarResult inputs")
        if is_candidate_set_dict(result):
            candidate_set = RNACandidateSet.from_dict(result)
        else:
            schema = result.get("schema")
            adapter = _RESULT_ADAPTERS.get(schema)
            if adapter is None:
                raise ValueError(
                    f"Unsupported Isovar RNA result {schema!r}; pass an RNACandidateSet, "
                    "its serialized dict, or one of: " + ", ".join(sorted(_RESULT_ADAPTERS))
                )
            try:
                candidate_set = adapter(result)
            except (KeyError, TypeError) as error:
                raise ValueError(f"Malformed {schema} result: {error}") from error
            embedded_counts = result.get("library_counts")
            if isinstance(embedded_counts, Mapping):
                restored_counts = VariantLibraryCounts.from_dict(embedded_counts)
                if restored_counts.sample_id != candidate_set.sample_id:
                    raise ValueError(
                        f"Embedded library_counts sample_id {restored_counts.sample_id!r} "
                        f"disagrees with result sample_id {candidate_set.sample_id!r}"
                    )
                candidate_set = candidate_set.with_library_counts(restored_counts)
        if sample_id is not None and candidate_set.sample_id != sample_id:
            raise ValueError("Supplied sample_id disagrees with the RNA result")
        if source is not None and candidate_set.source != source:
            raise ValueError("Supplied source disagrees with the RNA result")
        return (
            candidate_set.with_library_counts(library_counts)
            if library_counts is not None
            else candidate_set
        )

    if isinstance(result, Iterable) and not isinstance(result, (str, bytes)):
        items = list(result)
        if not items:
            if sample_id is None or source is None:
                raise ValueError("sample_id and source are required for an empty result sequence")
            empty = RNACandidateSet(candidates=(), sample_id=sample_id, source=source)
            return empty.with_library_counts(library_counts) if library_counts is not None else empty
        if all(isinstance(item, IsovarResult) for item in items):
            cset = _from_isovar_results(items, sample_id=sample_id, source=source, **export_options)
            return cset.with_library_counts(library_counts) if library_counts is not None else cset
        adapted_sets = [
            candidates_from_result(item, sample_id=sample_id, source=source)
            for item in items
        ]
        combined = RNACandidateSet.merge_all(adapted_sets)
        return combined.with_library_counts(library_counts) if library_counts is not None else combined

    raise TypeError(f"Unsupported Isovar result type: {type(result).__name__}")


def reconstruct_candidates(
    *,
    sample_id: str,
    source: str,
    alignment_file: Any = None,
    variants: Any = None,
    sv_variants: Any = None,
    nc_orf_catalog: Any = None,
    germline_variants: Any = None,
    variant_orf_inputs: Sequence[tuple[Any, Any, Any]] = (),
    fusion_inputs: Sequence[tuple[Any, Any, Any]] = (),
    viral_genome_fasta: Any = None,
    viral_contigs: Iterable[str] | None = None,
    viral_reference_profile: str | None = None,
    viral_reference_name: str | None = None,
    isoform_targets: Iterable[Any] | None = None,
    read_collector: Any = None,
    protein_sequence_creator: Any = None,
    run_isovar_kwargs: Mapping[str, Any] | None = None,
    viral_kwargs: Mapping[str, Any] | None = None,
    isoform_kwargs: Mapping[str, Any] | None = None,
    library_counts: VariantLibraryCounts | None = None,
) -> RNACandidateSet:
    """Reconstruct RNA candidates across any combination of the 6 target families.

    Dispatches each requested target modality to its underlying Isovar
    reconstructor without changing biological semantics, then normalizes and
    merges all outputs into a single :class:`RNACandidateSet`. When
    ``library_counts`` is supplied, the single precomputed whole-library
    denominator object is reused across every requested family without
    rescanning ``alignment_file``.
    """
    validate_evidence_scope(sample_id, source)
    if library_counts is not None:
        if not isinstance(library_counts, VariantLibraryCounts):
            raise TypeError("library_counts must be a VariantLibraryCounts instance or None")
        if library_counts.sample_id != sample_id:
            raise ValueError(
                f"library_counts sample_id {library_counts.sample_id!r} disagrees with "
                f"sample_id {sample_id!r}"
            )
    sets: list[RNACandidateSet] = []

    if variants is not None or sv_variants is not None:
        if alignment_file is None:
            raise ValueError("alignment_file is required for variant / SV reconstruction")
        from .main import run_isovar

        kwargs: dict[str, Any] = dict(run_isovar_kwargs or {})
        if "sample_id" in kwargs and kwargs["sample_id"] is not None and kwargs["sample_id"] != sample_id:
            raise ValueError(
                f"run_isovar_kwargs sample_id {kwargs['sample_id']!r} disagrees with sample_id {sample_id!r}"
            )
        if "source" in kwargs and kwargs["source"] is not None and kwargs["source"] != source:
            raise ValueError(
                f"run_isovar_kwargs source {kwargs['source']!r} disagrees with source {source!r}"
            )
        kwargs["sample_id"] = sample_id
        kwargs["source"] = source
        if read_collector is not None:
            kwargs.setdefault("read_collector", read_collector)
        if protein_sequence_creator is not None:
            kwargs.setdefault("protein_sequence_creator", protein_sequence_creator)
        if nc_orf_catalog is not None:
            kwargs.setdefault("nc_orf_catalog", nc_orf_catalog)
        if germline_variants is not None:
            kwargs.setdefault("germline_variants", germline_variants)
        if sv_variants is not None:
            kwargs.setdefault("sv_variants", sv_variants)
        if library_counts is not None:
            kwargs.setdefault("library_counts", library_counts)
        results = run_isovar(variants or (), alignment_file, **kwargs)
        sets.append(candidates_from_result(results, sample_id=sample_id, source=source))

    if variant_orf_inputs:
        from .variant_rna_orfs import reconstruct_variant_orfs

        for variant, read_evidence, reference_orfs in variant_orf_inputs:
            orf_res = reconstruct_variant_orfs(
                variant,
                read_evidence,
                reference_orfs,
                sample_id=sample_id,
                source=source,
                protein_sequence_creator=protein_sequence_creator,
            )
            sets.append(candidates_from_result(orf_res))

    if fusion_inputs:
        from .fusion import reconstruct_fusion

        for fusion, references, reads in fusion_inputs:
            fus_res = reconstruct_fusion(fusion, references, reads)
            sets.append(candidates_from_result(fus_res, sample_id=sample_id, source=source))

    if viral_genome_fasta is not None:
        if alignment_file is None:
            raise ValueError("alignment_file is required for viral sequence reconstruction")
        from .viral_sequences import reconstruct_viral_sequences

        v_kwargs: dict[str, Any] = dict(viral_kwargs or {})
        if read_collector is not None:
            v_kwargs.setdefault("read_collector", read_collector)
        if library_counts is not None:
            v_kwargs.setdefault("library_counts", library_counts)
        viral_res = reconstruct_viral_sequences(
            alignment_file,
            genome_fasta=viral_genome_fasta,
            sample_id=sample_id,
            source=source,
            contigs=viral_contigs,
            reference_profile=viral_reference_profile,
            reference_name=viral_reference_name,
            **v_kwargs,
        )
        sets.append(candidates_from_result(viral_res))

    if isoform_targets is not None:
        if alignment_file is None:
            raise ValueError("alignment_file is required for antigen isoform reconstruction")
        from .antigen_isoforms import reconstruct_antigen_isoforms

        i_kwargs: dict[str, Any] = dict(isoform_kwargs or {})
        if read_collector is not None:
            i_kwargs.setdefault("read_collector", read_collector)
        if library_counts is not None:
            i_kwargs.setdefault("library_counts", library_counts)
        iso_res = reconstruct_antigen_isoforms(
            alignment_file,
            targets=isoform_targets,
            sample_id=sample_id,
            source=source,
            **i_kwargs,
        )
        sets.append(candidates_from_result(iso_res))

    if not sets:
        empty = RNACandidateSet(candidates=(), sample_id=sample_id, source=source)
        return empty.with_library_counts(library_counts) if library_counts is not None else empty

    combined = RNACandidateSet.merge_all(sets)
    return combined.with_library_counts(library_counts) if library_counts is not None else combined


RNA_CANDIDATES_TSV_COLUMNS: tuple[str, ...] = (
    "sample_id",
    "source",
    "reference_name",
    "candidate_id",
    "kind",
    "amino_acids",
    "nucleotide_sequence",
    "target_intervals",
    "ends_with_stop_codon",
    "starts_at_reference_start",
    "completeness",
    "partial",
    "ambiguous",
    "reads",
    "fragments",
    "reads_per_million",
    "fragments_per_million",
    "aligned_reads_per_million",
    "aligned_fragments_per_million",
    "umis",
    "cells",
    "evidence_set_id",
    "gene_ids",
    "gene_names",
    "transcript_ids",
    "orf_id",
    "species",
    "translation_table",
    "reasons",
    *INITIATION_COLUMNS,
)


def export_rna_candidates(
    result: Any,
    *,
    sample_id: str | None = None,
    source: str | None = None,
    library_counts: VariantLibraryCounts | None = None,
    **export_options: Any,
) -> dict[str, Any]:
    """Export any Isovar result as a plain serialized :class:`RNACandidateSet` dict."""
    return candidates_from_result(
        result,
        sample_id=sample_id,
        source=source,
        library_counts=library_counts,
        **export_options,
    ).to_dict()


def load_rna_candidates(
    source: str | Path | Mapping[str, Any],
    *,
    sample_id: str | None = None,
    source_name: str | None = None,
) -> RNACandidateSet:
    """Load and validate an :class:`RNACandidateSet` from JSON/JSON.gz or a mapping."""
    payload = read_json(source) if isinstance(source, (str, Path)) else source
    return candidates_from_result(payload, sample_id=sample_id, source=source_name)


def rna_candidates_tsv_path(path: str | Path) -> Path:
    """Return the companion TSV path beside a unified RNA candidates JSON file."""
    stem = json_stem(Path(path).expanduser())
    return stem.with_name(stem.name + ".tsv")


def rna_candidates_tsv_rows(candidate_set: RNACandidateSet) -> list[dict[str, Any]]:
    """Project an :class:`RNACandidateSet` into flat TSV row dictionaries."""
    rows: list[dict[str, Any]] = []
    for cand in candidate_set:
        rows.append({
            "sample_id": candidate_set.sample_id,
            "source": candidate_set.source,
            "reference_name": candidate_set.reference_name or "",
            "candidate_id": cand.candidate_id,
            "kind": cand.kind,
            "amino_acids": cand.amino_acids,
            "nucleotide_sequence": cand.nucleotide_sequence,
            "target_intervals": ";".join(f"{a}-{b}" for a, b in cand.target_intervals),
            "ends_with_stop_codon": cand.ends_with_stop_codon,
            "starts_at_reference_start": (
                "" if cand.starts_at_reference_start is None else cand.starts_at_reference_start
            ),
            "completeness": cand.completeness,
            "partial": cand.partial,
            "ambiguous": cand.ambiguous,
            "reads": "" if cand.rna_support.reads is None else cand.rna_support.reads,
            "fragments": "" if cand.rna_support.fragments is None else cand.rna_support.fragments,
            "reads_per_million": (
                ""
                if cand.rna_support.extra.get("reads_per_million") is None
                else cand.rna_support.extra["reads_per_million"]
            ),
            "fragments_per_million": (
                ""
                if cand.rna_support.extra.get("fragments_per_million") is None
                else cand.rna_support.extra["fragments_per_million"]
            ),
            "aligned_reads_per_million": (
                ""
                if cand.rna_support.extra.get("aligned_reads_per_million") is None
                else cand.rna_support.extra["aligned_reads_per_million"]
            ),
            "aligned_fragments_per_million": (
                ""
                if cand.rna_support.extra.get("aligned_fragments_per_million") is None
                else cand.rna_support.extra["aligned_fragments_per_million"]
            ),
            "umis": "" if cand.rna_support.umis is None else cand.rna_support.umis,
            "cells": "" if cand.rna_support.cells is None else cand.rna_support.cells,
            "evidence_set_id": cand.rna_support.evidence_set_id or "",
            "gene_ids": ";".join(cand.gene_ids),
            "gene_names": ";".join(cand.gene_names),
            "transcript_ids": ";".join(cand.transcript_ids),
            "orf_id": cand.orf_id or "",
            "species": cand.species or "",
            "translation_table": cand.translation_table,
            "reasons": ";".join(cand.reasons),
            **initiation_columns(cand.origin),
        })
    return rows


def write_rna_candidates(
    candidates_or_result: Any,
    path: str | Path,
    *,
    write_tsv: bool = True,
    sample_id: str | None = None,
    source: str | None = None,
    library_counts: VariantLibraryCounts | None = None,
) -> dict[str, Path]:
    """Write CSV or TSV directly, or exchange JSON/JSON.gz with an optional TSV."""
    candidate_set = candidates_from_result(
        candidates_or_result,
        sample_id=sample_id,
        source=source,
        library_counts=library_counts,
    )
    out_path = Path(path).expanduser()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    written = {}
    extension = out_path.suffix.lower()
    if extension in (".csv", ".tsv"):
        table_path = out_path
    else:
        write_json(out_path, candidate_set.to_dict())
        written["json"] = out_path
        if not write_tsv:
            return written
        table_path = rna_candidates_tsv_path(out_path)
        extension = ".tsv"
    with table_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=RNA_CANDIDATES_TSV_COLUMNS,
            delimiter="," if extension == ".csv" else "\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rna_candidates_tsv_rows(candidate_set))
    written[extension[1:]] = table_path
    return written
