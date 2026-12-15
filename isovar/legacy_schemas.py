"""Isolated registry and retirement schedule for legacy per-family RNA schemas.

``isovar.rna_candidates.v1`` is the single canonical serialized exchange format
covering all six Isovar RNA target families (``variant``, ``ncorf``, ``sv``,
``fusion``, ``viral``, ``antigen_isoform``).

Historical per-family schemas remain isolated here during the bottom-up
migration of Topiary (openvax/topiary#709) and Vaxrank (openvax/vaxrank#1087),
with explicit retirement milestones.
"""

from __future__ import annotations

from dataclasses import dataclass
import warnings

CANONICAL_RNA_SCHEMA = "isovar.rna_candidates.v1"


@dataclass(frozen=True)
class LegacySchemaInfo:
    """Deprecation and retirement metadata for one superseded wire schema."""

    schema: str
    family: str
    status: str  # "retired" | "deprecated"
    replacement: str = CANONICAL_RNA_SCHEMA
    removal_target: str = "2.0.0"
    notes: str = ""


LEGACY_SCHEMA_REGISTRY: dict[str, LegacySchemaInfo] = {
    "isovar.protein_hypotheses.v1": LegacySchemaInfo(
        schema="isovar.protein_hypotheses.v1",
        family="variant",
        status="retired",
        removal_target="retired",
        notes="Superseded by protein_hypotheses.v2 and now isovar.rna_candidates.v1.",
    ),
    "isovar.protein_hypotheses.v2": LegacySchemaInfo(
        schema="isovar.protein_hypotheses.v2",
        family="variant",
        status="deprecated",
        notes="Prefer isovar.rna_candidates.v1 for cross-package exchange.",
    ),
    "isovar.variant_rna_orfs.v1": LegacySchemaInfo(
        schema="isovar.variant_rna_orfs.v1",
        family="ncorf",
        status="deprecated",
        notes="Historical schema lacking explicit effective translation_table; "
        "migrate to isovar.rna_candidates.v1.",
    ),
    "isovar.variant_rna_orfs.v2": LegacySchemaInfo(
        schema="isovar.variant_rna_orfs.v2",
        family="ncorf",
        status="deprecated",
        notes="Prefer isovar.rna_candidates.v1 for cross-package exchange.",
    ),
    "isovar.sv_rna_candidates.v5": LegacySchemaInfo(
        schema="isovar.sv_rna_candidates.v5",
        family="sv",
        status="deprecated",
        notes="Unified with exploratory SV ORFs under isovar.rna_candidates.v1 "
        "(removing the v5 vs v4 split for downstream consumers).",
    ),
    "isovar.sv_rna_orfs.v4": LegacySchemaInfo(
        schema="isovar.sv_rna_orfs.v4",
        family="sv",
        status="deprecated",
        notes="Redundant exploratory-only SV split; use isovar.rna_candidates.v1.",
    ),
    "isovar.fusion_rna.v3": LegacySchemaInfo(
        schema="isovar.fusion_rna.v3",
        family="fusion",
        status="deprecated",
        notes="Prefer isovar.rna_candidates.v1 for cross-package exchange.",
    ),
    "isovar.viral_sequences.v1": LegacySchemaInfo(
        schema="isovar.viral_sequences.v1",
        family="viral",
        status="deprecated",
        notes="Prefer isovar.rna_candidates.v1 for cross-package exchange.",
    ),
    "isovar.antigen_isoforms.v1": LegacySchemaInfo(
        schema="isovar.antigen_isoforms.v1",
        family="antigen_isoform",
        status="deprecated",
        notes="Prefer isovar.rna_candidates.v1 for cross-package exchange.",
    ),
}

# Schemas that emit an immediate DeprecationWarning when read via compatibility shims.
HISTORICAL_WARN_SCHEMAS: frozenset[str] = frozenset((
    "isovar.variant_rna_orfs.v1",
))


def warn_if_historical_schema(schema: str) -> None:
    """Emit a DeprecationWarning when a superseded historical v1 schema is adapted."""
    if schema in HISTORICAL_WARN_SCHEMAS:
        info = LEGACY_SCHEMA_REGISTRY[schema]
        warnings.warn(
            f"Schema {schema!r} is deprecated and scheduled for removal in isovar "
            f"{info.removal_target}; migrate to {info.replacement!r}.",
            DeprecationWarning,
            stacklevel=3,
        )
