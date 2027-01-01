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

"""Uniform internal representation of genomic variant nominations of any size.

Small variants (SNVs, MNVs, short indels), long literal indels, symbolic SVs
(``<DEL>``, ``<DUP>``, ``<INV>``, ``<INS>``, ``<TRA>``, ``<CNV>``), paired and
single breakends, ``SVSourceRecord`` rows, and SV VCF paths normalize into one
immutable :class:`VariantNomination` value object carrying explicit local-locus
and/or breakpoint-junction reconstruction strategies.
"""

from __future__ import annotations

from bisect import bisect_left
from collections.abc import Mapping, Sequence
import math
from numbers import Real
from dataclasses import dataclass, field, replace
import os
from pathlib import Path
from types import MappingProxyType
from typing import Any

from varcode import ContigResolver, Variant, local_edit
from varcode.reference import infer_genome
from varcode.structural_variant import StructuralVariant
from varcode.sv_allele_parser import insertion_evidence, parse_symbolic_alt

from .contig_resolution import resolve_reference_contig
from .default_parameters import DEFAULT_SV_SOURCE_PROFILE, SV_BREAKPOINT_WINDOW
from .file_identity import file_sha256
from .logging import get_logger
from .sv_source_preparation import ResolvedSVGeometry, resolve_sv_adjacencies
from .sv_sources import SVSourceRecord, SourceProfile, parse_vcf_info, read_sv_source
from .variant_helpers import (
    base0_interval_for_variant,
    bounded_deletion_reference,
    literal_indel_for_junction,
    precise_deletion_interval,
    require_literal_variant,
    variant_allele_key,
)

logger = get_logger(__name__)

_EMPTY_INFO: Mapping[str, Any] = MappingProxyType({})


def resolve_nomination_genome(genome=None, reference_name=None):
    """Resolve an explicit ``pyensembl.Genome`` object from a genome or reference name."""
    if genome is not None:
        if isinstance(genome, str):
            resolved, _ = infer_genome(genome)
            return resolved
        return genome
    if reference_name is not None:
        resolved, _ = infer_genome(reference_name)
        return resolved
    return None


def extract_vcf_record_ids(variants) -> dict[Any, str]:
    """Extract non-empty VCF ID values from a ``VariantCollection`` if available."""
    source_meta = getattr(variants, "source_to_metadata_dict", None)
    if not isinstance(source_meta, dict):
        return {}
    ids: dict[Any, str] = {}
    for entries in source_meta.values():
        if not isinstance(entries, dict):
            continue
        for variant, meta in entries.items():
            if variant in ids or not isinstance(meta, dict):
                continue
            raw_id = meta.get("id")
            if isinstance(raw_id, str) and raw_id and raw_id != ".":
                ids[variant] = raw_id
    return ids


def extract_vcf_record_info(variants) -> dict[Any, dict[str, Any]]:
    """Extract raw VCF INFO dicts from a ``VariantCollection`` if available."""
    source_meta = getattr(variants, "source_to_metadata_dict", None)
    if not isinstance(source_meta, dict):
        return {}
    infos: dict[Any, dict[str, Any]] = {}
    for entries in source_meta.values():
        if not isinstance(entries, dict):
            continue
        for variant, meta in entries.items():
            if variant in infos or not isinstance(meta, dict):
                continue
            raw_info = meta.get("info")
            if isinstance(raw_info, Mapping) and raw_info:
                infos[variant] = dict(raw_info)
    return infos


def indel_structural_variant(literal: Variant) -> StructuralVariant:
    """Express a junction-eligible literal indel as an oriented structural variant.

    Pure deletions map to ``DEL``, pure insertions map to ``INS``, and compound
    indels (both ``ref`` and ``alt`` non-empty) map to an oriented ``BND``
    carrying the replacement bases so ``varcode.allele_junctions`` matches the
    original literal indel identically.
    """
    edit = literal_indel_for_junction(literal)
    if edit is None:
        raise ValueError("Expected a junction-eligible literal indel")
    if not literal.ref:
        return StructuralVariant(
            contig=literal.contig,
            start=edit.start0,
            end=edit.end0,
            sv_type="INS",
            alt_assembly=edit.alt or None,
            genome=literal.genome,
            normalize_contig_names=False,
            convert_ucsc_contig_names=False,
        )
    if not literal.alt:
        return StructuralVariant(
            contig=literal.contig,
            start=edit.start0,
            end=edit.end0,
            sv_type="DEL",
            affected_start=edit.start0 + 1,
            genome=literal.genome,
            normalize_contig_names=False,
            convert_ucsc_contig_names=False,
        )
    inserted = edit.alt or ""
    return StructuralVariant(
        contig=literal.contig,
        start=edit.start0,
        end=edit.end0,
        sv_type="BND",
        mate_contig=literal.contig,
        mate_start=edit.end0 + 1,
        ref="N",
        alt=f"N{inserted}[{literal.contig}:{edit.end0 + 1}[",
        alt_assembly=edit.alt or None,
        genome=literal.genome,
        normalize_contig_names=False,
        convert_ucsc_contig_names=False,
    )


def wrap_structural_variant(variant, index: int, *, record_id: str | None = None) -> SVSourceRecord:
    """Wrap a ``StructuralVariant`` or junction-eligible literal indel as an ``SVSourceRecord``."""
    literal = None
    if not getattr(variant, "is_structural", False):
        literal = variant
        variant = indel_structural_variant(literal)
    resolved_id = (
        record_id
        if isinstance(record_id, str) and record_id and record_id != "."
        else (getattr(variant, "short_description", None) or f"sv_{index}")
    )
    return SVSourceRecord(
        line_number=index,
        original_row=str(variant),
        record_id=resolved_id,
        state="resolved_adjacency",
        reasons=(),
        interpreted_alt=getattr(variant, "alt", None),
        transformations=(),
        pcr_validation=None,
        caller_evidence=(),
        coordinate_claims=(),
        variant=variant,
        literal_variant=literal,
    )


def recover_standard_unresolved_record(
    rec: SVSourceRecord,
    *,
    reference_name: str,
    genome=None,
) -> tuple[SVSourceRecord, dict[str, Any]] | None:
    """Recover actionable SVs (INS, TRA/CHR2, CNV, single BND, literal indels) from strict rows."""
    if rec.state != "unresolved" or rec.variant is not None:
        return None
    columns = rec.original_row.split("\t")
    if len(columns) < 8:
        return None
    try:
        raw_info = parse_vcf_info(columns[7])
        alt = rec.interpreted_alt or columns[4]
        parsed = parse_symbolic_alt(
            columns[0],
            int(columns[1]),
            columns[3],
            alt,
            raw_info,
            genome=reference_name,
            normalize_contig_names=False,
            convert_ucsc_contig_names=False,
        )
    except (TypeError, ValueError):
        return None
    if parsed is None and set((columns[3] + alt).upper()) <= set("ACGTN"):
        try:
            literal = Variant(
                columns[0],
                int(columns[1]),
                columns[3],
                alt,
                genome=genome or reference_name,
                normalize_contig_names=False,
                convert_ucsc_contig_names=False,
            )
        except ValueError:
            return None
        if literal_indel_for_junction(literal) is not None:
            return replace(rec, variant=indel_structural_variant(literal), literal_variant=literal), raw_info
    if parsed is None or not resolve_sv_adjacencies(parsed, vcf_info=raw_info).is_actionable:
        return None
    return replace(rec, variant=parsed), dict(raw_info)


def local_allele_for_nomination(
    record: SVSourceRecord,
    geometry: ResolvedSVGeometry,
    genome,
    resolver: ContigResolver,
    vcf_info: Mapping[str, Any] | None = None,
) -> Variant | None:
    """Recover an exact, bounded local ``Variant`` equivalent when a structural nomination permits it."""
    variant = record.variant
    if variant is None:
        return None
    if record.literal_variant is not None:
        literal = record.literal_variant
        return literal if len(literal.ref) <= SV_BREAKPOINT_WINDOW else None
    if variant.sv_type not in ("DEL", "INS"):
        return None
    resolution = resolve_reference_contig(resolver, variant.contig)
    if resolution.resolved_name is None:
        return None
    contig = resolution.resolved_name
    if variant.sv_type == "INS":
        info = {**(vcf_info or {}), **(variant.info or {})}
        if (
            getattr(variant, "imprecise", False)
            or info.get("imprecise")
            or info.get("IMPRECISE")
            or any(
                ci and any(ci)
                for ci in (
                    variant.ci_start,
                    variant.ci_end,
                    getattr(variant, "ci_len", None),
                )
            )
        ):
            return None
        if not geometry.literal_insertion_sequence:
            return None
        try:
            svlen, primary, alternate = insertion_evidence(info)
        except ValueError:
            return None
        seq = geometry.literal_insertion_sequence
        if svlen is not None and svlen != len(seq):
            return None
        if any(
            claim and claim.upper() != seq.upper()
            for claim in (getattr(variant, "alt_assembly", None), primary, alternate)
        ):
            return None
        start, ref, alt = variant.start, "", seq
    else:
        interval = precise_deletion_interval(variant, vcf_info)
        if interval is None:
            return None
        ref = bounded_deletion_reference(genome, contig, interval)
        if ref is None:
            return None
        start, alt = interval[0] + 1, ""
    return Variant(
        contig,
        start,
        ref,
        alt,
        genome=genome,
        normalize_contig_names=False,
        convert_ucsc_contig_names=False,
    )


@dataclass(frozen=True, slots=True)
class VariantNomination:
    """Uniform immutable nomination for a genomic variant of any size or representation.

    Separates the caller-facing variant identity from the concrete RNA
    reconstruction strategies that apply to it:

    - ``local_variant``: exact bounded literal allele eligible for single-locus
      allele collection and local cDNA assembly.
    - ``structural_record`` / ``geometry``: oriented breakend, single-breakend,
      or insertion-site geometry eligible for breakpoint-window RNA path
      reconstruction (:func:`isovar.reconstruct_sv_rna`).

    Bounded literal indels (pure or compound, of any length with retained
    flanks) carry both strategies: local assembly runs first and
    breakpoint-window reconstruction runs when edit geometry or observed RNA
    breakpoint evidence warrants fallback. Exact bounded symbolic deletions
    and sequence-resolved insertions resolve their local equivalent up front
    and on demand via :meth:`resolve_local_variant`.
    """

    record_id: str
    variant: Any
    local_variant: Variant | None = None
    structural_record: SVSourceRecord | None = None
    geometry: ResolvedSVGeometry | None = None
    vcf_info: Mapping[str, Any] = field(default_factory=lambda: _EMPTY_INFO)
    from_literal: bool = False

    def __post_init__(self) -> None:
        if self.vcf_info is None:
            object.__setattr__(self, "vcf_info", _EMPTY_INFO)
        elif not isinstance(self.vcf_info, MappingProxyType):
            object.__setattr__(self, "vcf_info", MappingProxyType(dict(self.vcf_info)))

    def __reduce__(self):
        return (
            VariantNomination,
            (
                self.record_id,
                self.variant,
                self.local_variant,
                self.structural_record,
                self.geometry,
                dict(self.vcf_info),
                self.from_literal,
            ),
        )

    @property
    def supports_local_assembly(self) -> bool:
        """Whether this nomination has an upfront bounded literal allele for local assembly."""
        return self.local_variant is not None

    @property
    def supports_junction_reconstruction(self) -> bool:
        """Whether this nomination carries or can lazily materialize breakpoint-window RNA geometry."""
        if self.structural_record is not None and self.geometry is not None:
            return self.geometry.is_actionable
        return (
            self.from_literal
            and self.local_variant is not None
            and literal_indel_for_junction(self.local_variant) is not None
        )

    def ensure_junction_geometry(self) -> VariantNomination | None:
        """Return a nomination with concrete ``structural_record`` and ``geometry``, or ``None``."""
        if self.structural_record is not None and self.geometry is not None:
            return self if self.geometry.is_actionable else None
        if not self.from_literal or self.local_variant is None:
            return None
        if literal_indel_for_junction(self.local_variant) is None:
            return None
        wrapped = wrap_structural_variant(self.local_variant, 1, record_id=self.record_id)
        geometry = resolve_sv_adjacencies(wrapped.variant, vcf_info=self.vcf_info)
        if not geometry.is_actionable:
            return None
        return replace(self, structural_record=wrapped, geometry=geometry)

    @property
    def has_dual_routes(self) -> bool:
        """Whether both local assembly and breakpoint-window reconstruction apply."""
        return self.supports_local_assembly and self.supports_junction_reconstruction

    @property
    def allele_key(self):
        """Canonical representation-independent allele key via ``varcode.allele_key``."""
        return variant_allele_key(self.variant)

    def resolve_local_variant(self, genome, resolver: ContigResolver) -> Variant | None:
        """Return the bounded local ``Variant`` for this nomination, or ``None``."""
        if self.local_variant is not None:
            return self.local_variant
        if self.from_literal or self.structural_record is None or self.geometry is None:
            return None
        return local_allele_for_nomination(
            self.structural_record,
            self.geometry,
            genome,
            resolver,
            self.vcf_info,
        )

    @classmethod
    def from_variant(
        cls,
        variant: Any,
        *,
        record_id: str | None = None,
        vcf_info: Mapping[str, Any] | None = None,
    ) -> VariantNomination:
        """Build a single :class:`VariantNomination` from a ``Variant`` or ``StructuralVariant``."""
        record_ids = {variant: record_id} if record_id is not None else None
        record_info = {variant: dict(vcf_info)} if vcf_info is not None else None
        nominations, _ = nominate_variants(
            [variant],
            genome=getattr(variant, "genome", None),
            reference_name=getattr(variant, "reference_name", None),
            record_ids=record_ids,
            record_info=record_info,
        )
        if len(nominations) != 1:
            raise ValueError(f"Could not construct an actionable VariantNomination from {variant!r}")
        return nominations[0]

    @classmethod
    def from_source_record(
        cls,
        record: SVSourceRecord,
        *,
        vcf_info: Mapping[str, Any] | None = None,
        from_literal: bool | None = None,
    ) -> VariantNomination:
        """Build a :class:`VariantNomination` from an ``SVSourceRecord``."""
        geometry = resolve_sv_adjacencies(record.variant, vcf_info=vcf_info)
        literal = record.literal_variant
        is_literal = (literal is not None) if from_literal is None else bool(from_literal)
        bounded_local = (
            literal if literal is not None and len(literal.ref) <= SV_BREAKPOINT_WINDOW else None
        )
        return cls(
            record_id=record.record_id,
            variant=literal if literal is not None else record.variant,
            local_variant=bounded_local,
            structural_record=record,
            geometry=geometry,
            vcf_info=vcf_info or _EMPTY_INFO,
            from_literal=is_literal,
        )


def resolve_nomination_local_variants(
    nominations: Sequence[VariantNomination],
    genome,
) -> tuple[VariantNomination, ...]:
    """Resolve ``VariantNomination.local_variant`` upfront for every exact bounded edit."""
    if not nominations or genome is None:
        return tuple(nominations)
    contigs_fn = getattr(genome, "contigs", None)
    if not callable(contigs_fn):
        return tuple(nominations)
    try:
        resolver = ContigResolver(
            contigs_fn(),
            reference_name=getattr(genome, "reference_name", None),
        )
    except Exception:
        return tuple(nominations)
    resolved: list[VariantNomination] = []
    for nomination in nominations:
        if (
            nomination.local_variant is None
            and not nomination.from_literal
            and nomination.structural_record is not None
            and nomination.geometry is not None
        ):
            local_var = local_allele_for_nomination(
                nomination.structural_record,
                nomination.geometry,
                genome,
                resolver,
                nomination.vcf_info,
            )
            if local_var is not None:
                nomination = replace(nomination, local_variant=local_var)
        resolved.append(nomination)
    return tuple(resolved)


def validate_skip_non_coding_bam_fetch(value: object) -> None:
    """Require explicit boolean opt-in before interpreting the RNA fetch policy."""
    if not isinstance(value, bool):
        raise TypeError("skip_non_coding_bam_fetch must be a bool")


def rna_fetch_skip_reasons(
    variants, genome, *, skip_non_coding_bam_fetch=False, gene_tpm=None, nc_orf_index=None
):
    """Identify small variants that can bypass local RNA collection by request.

    Parameters
    ----------
    variants : iterable of varcode.Variant
        Literal small variants on the same reference.
    genome : pyensembl.Genome
        Annotation providing GTF coding intervals.
    skip_non_coding_bam_fetch : bool
        Skip changes outside annotated coding blocks.
    gene_tpm : mapping of str to float, optional
        Skip coding changes only when all overlapping coding genes have
        explicit zero TPM. Missing gene IDs retain their intervals.
    nc_orf_index : optional
        Resolved ncORF index. Overlaps always retain RNA collection.

    Returns
    -------
    dict
        Skipped variants mapped to "non_coding" or "zero_expression".
    """
    from .ncorf_catalog import variant_nc_orf_overlap_keys
    from .rna_path_geometry import merge_intervals

    validate_skip_non_coding_bam_fetch(skip_non_coding_bam_fetch)
    if gene_tpm is not None:
        if not isinstance(gene_tpm, Mapping):
            raise TypeError("gene_tpm must map gene IDs to nonnegative TPM values")
        for gene, tpm in gene_tpm.items():
            if (not isinstance(gene, str) or not gene.strip() or isinstance(tpm, bool)
                    or not isinstance(tpm, Real) or not math.isfinite(tpm) or tpm < 0):
                raise ValueError(f"Invalid gene_tpm entry {gene!r} = {tpm!r}")
    if not skip_non_coding_bam_fetch and not gene_tpm:
        return {}
    db = getattr(genome, "db", None)
    if db is None or not db.column_exists("CDS", "seqname"):
        raise ValueError("RNA fetch filtering requires a PyEnsembl annotation with CDS features")
    resolver = ContigResolver(genome.contigs(), reference_name=genome.reference_name)
    by_contig = {}
    skipped = {}

    def overlaps(intervals, start, end):
        i = bisect_left(intervals, (end,)) - 1
        return i >= 0 and intervals[i][1] > start

    for variant in variants:
        if getattr(variant, "is_structural", False):
            continue
        start, end = base0_interval_for_variant(variant)
        if max(end - start, len(variant.alt)) > SV_BREAKPOINT_WINDOW:
            continue
        if start == end:
            # An insertion adjacent to either coding base can change the frame.
            start, end = max(0, start - 1), end + 1
        contig = resolve_reference_contig(resolver, variant.contig).resolved_name
        if contig is None or (nc_orf_index is not None and variant_nc_orf_overlap_keys(nc_orf_index, variant)):
            continue
        if contig not in by_contig:
            # GTF endpoints are one-based inclusive. Stop codons can be
            # separate from CDS rows. Query each feature once per contig.
            blocks = []
            expressed = []
            for feature in ("CDS", "start_codon", "stop_codon"):
                columns = ["start", "end"]
                if gene_tpm and db.column_exists(feature, "gene_id"):
                    columns.append("gene_id")
                for row in db.query(columns, "seqname", contig, feature):
                    interval = (row[0] - 1, row[1])
                    blocks.append(interval)
                    if gene_tpm and (len(row) < 3 or gene_tpm.get(row[2]) != 0):
                        expressed.append(interval)
            by_contig[contig] = merge_intervals(blocks), merge_intervals(expressed)
        coding, active = by_contig[contig]
        if not overlaps(coding, start, end):
            if skip_non_coding_bam_fetch:
                skipped[variant] = "non_coding"
        elif gene_tpm and not overlaps(active, start, end):
            skipped[variant] = "zero_expression"
    return skipped


def nomination_local_allele_key(nomination: VariantNomination):
    """Return canonical allele key for an exact linear DNA edit, or ``None``.

    Exact linear edits include SNVs, MNVs, literal indels/compound indels,
    exact symbolic ``<DEL>`` calls, and sequence-resolved ``<INS>`` calls.
    Non-local rearrangements (such as reciprocal ``BND`` breakend pairs,
    inversions, duplications, and CNVs) and imprecise or unresolved calls
    return ``None`` so reciprocal breakend pairs remain intact for mate-adapted
    output while sharing a single reconstruction pass.
    """
    local_var = nomination.local_variant
    if local_var is not None and isinstance(local_var, Variant):
        try:
            local_ed = local_edit(local_var)
        except (AttributeError, TypeError, ValueError):
            local_ed = None
        if local_ed is not None and local_ed.alt is not None:
            return variant_allele_key(local_var)
    variant = nomination.variant
    if isinstance(variant, Variant):
        try:
            edit = local_edit(variant)
        except (AttributeError, TypeError, ValueError):
            edit = None
        if edit is not None and edit.alt is not None:
            return nomination.allele_key
    return None


def deduplicate_nominations(
    nominations: Sequence[VariantNomination],
) -> tuple[VariantNomination, ...]:
    """Collapse biologically identical exact linear edits by canonical ``allele_key``.

    Preserves the first nomination in input order while merging any missing
    local or breakpoint-junction capability from later duplicate encodings
    (for example a literal insertion and a symbolic ``<INS>`` in the same VCF).
    """
    if len(nominations) <= 1:
        return tuple(nominations)
    deduped: list[VariantNomination] = []
    seen_by_key: dict[Any, int] = {}
    for nomination in nominations:
        key = nomination_local_allele_key(nomination)
        if key is None:
            deduped.append(nomination)
            continue
        existing_idx = seen_by_key.get(key)
        if existing_idx is None:
            seen_by_key[key] = len(deduped)
            deduped.append(nomination)
            continue
        kept = deduped[existing_idx]
        updates: dict[str, Any] = {}
        if kept.local_variant is None and nomination.local_variant is not None:
            updates["local_variant"] = nomination.local_variant
        if (
            kept.structural_record is None
            and nomination.structural_record is not None
            and not kept.from_literal
        ):
            updates["structural_record"] = nomination.structural_record
            updates["geometry"] = nomination.geometry
        if not kept.vcf_info and nomination.vcf_info:
            updates["vcf_info"] = nomination.vcf_info
        if updates:
            deduped[existing_idx] = replace(kept, **updates)
    return tuple(deduped)


def infer_variant_genome(variant, resolved_genome, ref_name):
    """Fill in ``resolved_genome`` and ``ref_name`` from ``variant`` if not already known."""
    if resolved_genome is None and getattr(variant, "genome", None) is not None:
        resolved_genome = variant.genome
        ref_name = ref_name or getattr(resolved_genome, "reference_name", None)
    elif resolved_genome is None and getattr(variant, "reference_name", None):
        ref_name = ref_name or variant.reference_name
        resolved_genome = resolve_nomination_genome(None, ref_name)
    return resolved_genome, ref_name


def nominate_sv_inputs(
    sv_variants,
    *,
    genome=None,
    reference_name=None,
    sv_source_profile: SourceProfile = DEFAULT_SV_SOURCE_PROFILE,
    record_ids: Mapping[Any, str] | None = None,
    record_info: Mapping[Any, Mapping[str, Any]] | None = None,
) -> tuple[tuple[VariantNomination, ...], Any]:
    """Normalize SV inputs (VCF paths, ``SVSourceRecord``, ``StructuralVariant``, large indels).

    Parameters
    ----------
    sv_variants : str, Path, SVSourceRecord, Variant, iterable, or None
        Structural variants, literal indels of at least 50 bases with retained
        flanking anchors, ``SVSourceRecord`` objects, or SV VCF paths.
    genome : pyensembl.Genome or str or None
        Genome context used to infer ``reference_name`` when loading VCFs.
    reference_name : str or None
        Explicit reference assembly name (e.g. ``"GRCh38"``). Required when
        loading an SV VCF without a ``genome``.
    sv_source_profile : str
        Source profile passed to :func:`isovar.read_sv_source` (default ``"standard"``).
    record_ids : Mapping[Any, str] or None
        Optional mapping from variant objects to original VCF record IDs.
    record_info : Mapping[Any, Mapping[str, Any]] or None
        Optional mapping from variant objects to raw VCF INFO dicts.

    Returns
    -------
    tuple[tuple[VariantNomination, ...], pyensembl.Genome | None]
        Actionable nominations in input order and the resolved genome.
    """
    if sv_variants is None:
        return (), resolve_nomination_genome(genome, reference_name)

    resolved_genome = resolve_nomination_genome(genome, reference_name)
    ref_name = reference_name or (
        getattr(resolved_genome, "reference_name", None) if resolved_genome is not None else None
    )

    merged_ids = extract_vcf_record_ids(sv_variants)
    if record_ids:
        merged_ids.update(record_ids)
    merged_info = extract_vcf_record_info(sv_variants)
    if record_info:
        merged_info.update({k: dict(v) for k, v in record_info.items()})

    if isinstance(sv_variants, (str, os.PathLike, SVSourceRecord, Variant, VariantNomination)):
        items = [sv_variants]
    else:
        items = list(sv_variants)

    nominations: list[VariantNomination] = []
    for idx, item in enumerate(items, 1):
        if isinstance(item, VariantNomination):
            if not item.supports_junction_reconstruction:
                continue
            resolved_genome, ref_name = infer_variant_genome(item.variant, resolved_genome, ref_name)
            nominations.append(item)
        elif isinstance(item, (str, os.PathLike)):
            path = Path(item)
            if ref_name is None:
                raise ValueError(
                    f"Loading SV VCF {path} requires a genome or reference_name "
                    "(pass --genome or supply small variants with a genome)."
                )
            loaded = read_sv_source(
                path,
                sha256=file_sha256(path),
                reference_name=ref_name,
                profile=sv_source_profile,
            )
            unresolved = 0
            for rec in loaded:
                if rec.variant is None:
                    if sv_source_profile == "standard":
                        recovered = recover_standard_unresolved_record(
                            rec, reference_name=ref_name, genome=resolved_genome
                        )
                        if recovered is not None:
                            rec_obj, raw_info = recovered
                            nominations.append(
                                VariantNomination.from_source_record(rec_obj, vcf_info=raw_info)
                            )
                            continue
                    unresolved += 1
                    continue
                nominations.append(VariantNomination.from_source_record(rec))
            if unresolved:
                logger.warning("Skipped %d unresolved SV record(s) from %s", unresolved, path)
        elif isinstance(item, SVSourceRecord):
            if item.variant is None:
                logger.warning("Skipping unresolved SVSourceRecord %s (%s)", item.record_id, item.state)
                continue
            item_info = merged_info.get(item) or merged_info.get(item.variant)
            resolved_genome, ref_name = infer_variant_genome(item.variant, resolved_genome, ref_name)
            nominations.append(VariantNomination.from_source_record(item, vcf_info=item_info))
        elif getattr(item, "is_structural", False) or literal_indel_for_junction(item) is not None:
            item_info = merged_info.get(item)
            wrapped = wrap_structural_variant(item, idx, record_id=merged_ids.get(item))
            geometry = resolve_sv_adjacencies(wrapped.variant, vcf_info=item_info)
            if not geometry.is_actionable:
                logger.warning(
                    "Skipping unresolved structural variant %s (%s)%s",
                    getattr(item, "short_description", item),
                    getattr(item, "sv_type", "SV"),
                    ". Use isovar cpx-rna to inspect flanking exons"
                    if getattr(item, "sv_type", None) == "CPX"
                    else "",
                )
                continue
            resolved_genome, ref_name = infer_variant_genome(item, resolved_genome, ref_name)
            nominations.append(
                VariantNomination(
                    record_id=wrapped.record_id,
                    variant=item,
                    local_variant=(
                        item
                        if wrapped.literal_variant is not None
                        and len(wrapped.literal_variant.ref) <= SV_BREAKPOINT_WINDOW
                        else None
                    ),
                    structural_record=wrapped,
                    geometry=geometry,
                    vcf_info=item_info or _EMPTY_INFO,
                    from_literal=wrapped.literal_variant is not None,
                )
            )
        else:
            raise ValueError(
                "sv_variants entries must be structural variants, large indels, SVSourceRecord, or VCF paths; "
                f"got {type(item).__name__}: {item!r}"
            )

    if resolved_genome is None and ref_name is not None:
        resolved_genome = resolve_nomination_genome(None, ref_name)
    resolved_noms = resolve_nomination_local_variants(nominations, resolved_genome)
    return deduplicate_nominations(resolved_noms), resolved_genome


def nominate_variants(
    variants=None,
    *,
    sv_variants=None,
    genome=None,
    reference_name=None,
    sv_source_profile: SourceProfile = DEFAULT_SV_SOURCE_PROFILE,
    record_ids: Mapping[Any, str] | None = None,
    record_info: Mapping[Any, Mapping[str, Any]] | None = None,
) -> tuple[tuple[VariantNomination, ...], Any]:
    """Normalize any mix of small variants, large literal indels, and SVs into uniform nominations.

    Parameters
    ----------
    variants : iterable of Variant or StructuralVariant, optional
        Primary variant inputs (including mixed ``VariantCollection`` objects
        loaded with ``parse_structural_variants=True``).
    sv_variants : str, Path, SVSourceRecord, Variant, iterable, or None
        Additional structural-variant inputs (VCF paths, records, or variants).
    genome : pyensembl.Genome or str or None
        Optional explicit genome overriding inference from the variants.
    reference_name : str or None
        Optional assembly name when loading SV VCF paths without a genome.
    sv_source_profile : str
        Source profile for SV VCF loading (default ``"standard"``).
    record_ids, record_info : Mapping or None
        Optional VCF record ID and INFO metadata overrides.

    Returns
    -------
    tuple[tuple[VariantNomination, ...], pyensembl.Genome | None]
        Ordered :class:`VariantNomination` objects and the resolved genome.
    """
    resolved_genome = resolve_nomination_genome(genome, reference_name)
    ref_name = reference_name or (
        getattr(resolved_genome, "reference_name", None) if resolved_genome is not None else None
    )

    primary_ids = extract_vcf_record_ids(variants)
    if record_ids:
        primary_ids.update(record_ids)
    primary_info = extract_vcf_record_info(variants)
    if record_info:
        primary_info.update({k: dict(v) for k, v in record_info.items()})

    nominations: list[VariantNomination] = []
    for idx, item in enumerate(() if variants is None else variants, 1):
        if getattr(item, "is_structural", False):
            item_info = primary_info.get(item)
            wrapped = wrap_structural_variant(item, idx, record_id=primary_ids.get(item))
            geometry = resolve_sv_adjacencies(wrapped.variant, vcf_info=item_info)
            if not geometry.is_actionable:
                logger.warning(
                    "Skipping unresolved structural variant %s (%s)%s",
                    getattr(item, "short_description", item),
                    getattr(item, "sv_type", "SV"),
                    ". Use isovar cpx-rna to inspect flanking exons"
                    if getattr(item, "sv_type", None) == "CPX"
                    else "",
                )
                continue
            resolved_genome, ref_name = infer_variant_genome(item, resolved_genome, ref_name)
            nominations.append(
                VariantNomination(
                    record_id=wrapped.record_id,
                    variant=item,
                    local_variant=None,
                    structural_record=wrapped,
                    geometry=geometry,
                    vcf_info=item_info or _EMPTY_INFO,
                    from_literal=False,
                )
            )
            continue

        edit = literal_indel_for_junction(item)
        if edit is not None:
            item_info = primary_info.get(item)
            resolved_genome, ref_name = infer_variant_genome(item, resolved_genome, ref_name)
            if (edit.end0 - edit.start0) > SV_BREAKPOINT_WINDOW:
                wrapped = wrap_structural_variant(item, idx, record_id=primary_ids.get(item))
                geometry = resolve_sv_adjacencies(wrapped.variant, vcf_info=item_info)
                nominations.append(
                    VariantNomination(
                        record_id=wrapped.record_id,
                        variant=item,
                        local_variant=None,
                        structural_record=wrapped if geometry.is_actionable else None,
                        geometry=geometry if geometry.is_actionable else None,
                        vcf_info=item_info or _EMPTY_INFO,
                        from_literal=True,
                    )
                )
            else:
                require_literal_variant(item)
                item_id = (
                    primary_ids.get(item)
                    or getattr(item, "short_description", None)
                    or f"variant_{idx}"
                )
                nominations.append(
                    VariantNomination(
                        record_id=item_id,
                        variant=item,
                        local_variant=item,
                        structural_record=None,
                        geometry=None,
                        vcf_info=item_info or _EMPTY_INFO,
                        from_literal=True,
                    )
                )
            continue

        require_literal_variant(item)
        resolved_genome, ref_name = infer_variant_genome(item, resolved_genome, ref_name)
        item_id = primary_ids.get(item) or getattr(item, "short_description", None) or f"variant_{idx}"
        nominations.append(
            VariantNomination(
                record_id=item_id,
                variant=item,
                local_variant=item,
                structural_record=None,
                geometry=None,
                vcf_info=primary_info.get(item) or _EMPTY_INFO,
                from_literal=True,
            )
        )

    if sv_variants is not None:
        sv_nominations, sv_genome = nominate_sv_inputs(
            sv_variants,
            genome=resolved_genome,
            reference_name=ref_name,
            sv_source_profile=sv_source_profile,
            record_ids=record_ids,
            record_info=record_info,
        )
        nominations.extend(sv_nominations)
        if resolved_genome is None:
            resolved_genome = sv_genome

    if resolved_genome is None and ref_name is not None:
        resolved_genome = resolve_nomination_genome(None, ref_name)
    resolved_noms = resolve_nomination_local_variants(nominations, resolved_genome)
    return deduplicate_nominations(resolved_noms), resolved_genome


def load_sv_source_records(
    sv_variants,
    *,
    genome=None,
    reference_name=None,
    sv_source_profile: SourceProfile = DEFAULT_SV_SOURCE_PROFILE,
    record_ids: Mapping[Any, str] | None = None,
    record_info: Mapping[Any, Mapping[str, Any]] | None = None,
) -> tuple[tuple[SVSourceRecord, ...], Any]:
    """Normalize SV inputs (VCF paths, ``SVSourceRecord``, or ``StructuralVariant``) into resolved records.

    Parameters
    ----------
    sv_variants : str, Path, SVSourceRecord, Variant, iterable, or None
        VCF paths, resolved records, structural variants or literal indels of
        at least 50 bases with retained flanking anchors.
    genome : pyensembl.Genome or str or None
        Genome context used to infer ``reference_name`` when loading VCFs.
    reference_name : str or None
        Explicit reference assembly name (e.g. ``"GRCh38"``). Required when
        loading an SV VCF without a ``genome``.
    sv_source_profile : str
        Source profile passed to :func:`isovar.read_sv_source` (default ``"standard"``).
    record_ids : Mapping[Any, str] or None
        Optional mapping from ``StructuralVariant`` to its original VCF record ID.
    record_info : Mapping[Any, Mapping[str, Any]] or None
        Optional mapping from ``StructuralVariant`` to its original VCF INFO dict.

    Returns
    -------
    tuple[tuple[SVSourceRecord, ...], pyensembl.Genome | None]
        Resolved ``SVSourceRecord`` objects and resolved ``genome``.
    """
    nominations, resolved_genome = nominate_sv_inputs(
        sv_variants,
        genome=genome,
        reference_name=reference_name,
        sv_source_profile=sv_source_profile,
        record_ids=record_ids,
        record_info=record_info,
    )
    records = tuple(
        n.structural_record for n in nominations if n.structural_record is not None
    )
    return records, resolved_genome
