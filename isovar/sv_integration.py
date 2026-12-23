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

"""Integrate structural-variant RNA reconstruction into ``run_isovar`` and ``protein-sequences``."""

from __future__ import annotations

from collections import OrderedDict
from collections.abc import Mapping
from dataclasses import dataclass, replace
import os
from pathlib import Path
from typing import Any

from varcode import ContigResolver, Variant
from varcode.reference import infer_genome
from varcode.structural_variant import StructuralVariant
from varcode.sv_allele_parser import parse_symbolic_alt

from .allele_read import AlleleRead
from .common import normalize_base0_range_indices
from .contig_resolution import resolve_reference_contig
from .default_parameters import (
    SV_BREAKPOINT_WINDOW,
    SV_ANNOTATED_JUNCTION_TOLERANCE,
    SV_MAX_BREAKPOINT_SHIFT,
    SV_MIN_ANCHOR_BASES,
    SV_MAX_PATHS,
    SV_MAX_QUERIES,
    SV_MAX_RECORDS,
    SV_MAX_SCANNED_RECORDS,
    SV_MAX_READ_GROUPS,
    SV_MAX_QUERY_BASES,
    SV_TIMEOUT_SECONDS,
)
from .dna import reverse_complement_dna
from .effect_prediction import top_varcode_effect
from .file_identity import file_sha256
from .filtering import apply_filters
from .fusion import FusionBreakpoint, FusionReference
from .isovar_result import IsovarResult
from .logging import get_logger
from .protein_sequence import ProteinSequence
from .protein_sequence_helpers import distinct_reading_frame_protein_sequences
from .sv_rna_event import OrientedAdjacency
from .transcript_path_frames import TranscriptPathModel, sv_frame_evidence
from .protein_sequence_creator import ProteinSequenceCreator
from .read_collector import ReadCollector
from .read_evidence import ReadEvidence
from .rna_path_geometry import reverse_position
from .sv_rna import reconstruct_sv_rna
from .sv_rna_collection import PooledIndexedAlignments, SVBudgetExceeded, SVSearchBudget
from .sv_rna_orf_export import export_sv_rna_orfs
from .sv_rna_relations import EVENT_LINKED_RELATIONS, RETAINED_INTRON_RELATIONS
from .sv_source_preparation import prepare_sv_source_record, resolve_sv_adjacencies
from .sv_sources import SVSourceRecord, read_sv_source
from .translation_key import TranslationKey
from .unmapped_rescue import (
    RescuedRead,
    RescueTarget,
    UnmappedRescueReport,
    insertion_rescue_target,
    rescue_oea_at_loci,
    rescue_unmapped_tail as _rescue_unmapped_tail,
    sv_junction_rescue_target,
)
from .value_object import ValueObject
from .variant_helpers import (
    bounded_deletion_reference, interbase_range_affected_by_variant_on_transcript,
    literal_indel_for_junction, precise_deletion_interval,
)

logger = get_logger(__name__)

SV_ANNOTATION_FLANK = 10000


@dataclass(frozen=True)
class SVReferenceContext:
    """Minimal transcript context for an SV-derived ``ProteinSequence``."""

    transcripts: tuple[Any, ...]


class SVTranslation(TranslationKey):
    """Canonical-frame or exploratory SV-RNA translation compatible with ``ProteinSequence``.

    Exposes the subset of ``Translation`` attributes consumed by
    ``ProteinSequence``, ``IsovarResult``, and ``DataFrameBuilder`` while
    preserving SV event and junction-departure provenance.
    """

    __slots__ = [
        "cdna_sequence",
        "reads",
        "reference_context",
        "num_mismatches_before_variant",
        "num_mismatches_after_variant",
        "event_id",
        "view_id",
        "path_id",
        "departure_relations",
        "source_kind",
        "is_sv_translation",
        "reading_frame_keys",
    ]

    def __init__(
        self,
        *,
        amino_acids,
        contains_mutation,
        mutation_start_idx,
        mutation_end_idx,
        ends_with_stop_codon,
        frameshift,
        cdna_sequence,
        reads,
        reference_context,
        event_id,
        view_id,
        path_id,
        departure_relations=(),
        source_kind="sv_rna_annotated",
        reading_frame_keys=(),
    ):
        mutation_start_idx, mutation_end_idx = normalize_base0_range_indices(
            mutation_start_idx, mutation_end_idx, len(amino_acids)
        )
        ValueObject.__init__(
            self,
            amino_acids=amino_acids,
            contains_mutation=contains_mutation,
            mutation_start_idx=mutation_start_idx,
            mutation_end_idx=mutation_end_idx,
            ends_with_stop_codon=ends_with_stop_codon,
            frameshift=frameshift,
            cdna_sequence=cdna_sequence,
            reads=tuple(reads),
            reference_context=reference_context,
            num_mismatches_before_variant=0,
            num_mismatches_after_variant=0,
            event_id=event_id,
            view_id=view_id,
            path_id=path_id,
            departure_relations=tuple(departure_relations),
            source_kind=source_kind,
            is_sv_translation=True,
            reading_frame_keys=tuple(sorted(set(reading_frame_keys))),
        )


def _annotation_label(genome):
    release = getattr(genome, "release", None)
    if release is not None:
        return f"Ensembl {release}"
    ref_name = getattr(genome, "reference_name", None)
    return str(ref_name) if ref_name else "unknown"


def _resolve_genome(genome=None, reference_name=None):
    if genome is not None:
        if isinstance(genome, str):
            resolved, _ = infer_genome(genome)
            return resolved
        return genome
    if reference_name is not None:
        resolved, _ = infer_genome(reference_name)
        return resolved
    return None


def _has_resolved_sv_adjacencies(variant, *, vcf_info=None) -> bool:
    return resolve_sv_adjacencies(variant, vcf_info=vcf_info).is_actionable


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


def _parse_vcf_info_column(column: str) -> dict[str, str | bool]:
    """Parse a raw VCF INFO column into literal key-value entries."""
    fields: dict[str, str | bool] = {}
    for entry in () if column == "." else column.split(";"):
        key, separator, value = entry.partition("=")
        if not key or key in fields:
            raise ValueError("Empty or repeated INFO key: " + key)
        fields[key] = value if separator else True
    return fields


def _recover_standard_unresolved_record(
    rec: SVSourceRecord,
    *,
    reference_name: str,
    genome=None,
) -> tuple[SVSourceRecord, dict[str, Any]] | None:
    """Recover actionable SVs (INS, TRA/CHR2, CNV, single BND) from strict ``read_sv_source`` rows."""
    if rec.state != "unresolved" or rec.variant is not None:
        return None
    columns = rec.original_row.split("\t")
    if len(columns) < 8:
        return None
    try:
        raw_info = _parse_vcf_info_column(columns[7])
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
                columns[0], int(columns[1]), columns[3], alt, genome=genome or reference_name,
                normalize_contig_names=False, convert_ucsc_contig_names=False,
            )
        except ValueError:
            return None
        if literal_indel_for_junction(literal) is not None:
            return replace(rec, variant=_indel_junction(literal), literal_variant=literal), raw_info
    if parsed is None or not resolve_sv_adjacencies(parsed, vcf_info=raw_info).is_actionable:
        return None
    recovered = replace(rec, variant=parsed)
    return recovered, dict(raw_info)


def _indel_junction(literal):
    """Express a pure indel as retained bases for Varcode's oriented junctions."""
    edit = literal_indel_for_junction(literal)
    if edit is None:
        raise ValueError("Expected a junction-eligible literal indel")
    return StructuralVariant(
        contig=literal.contig, start=edit.start0, end=edit.end0,
        sv_type="DEL" if literal.ref else "INS",
        affected_start=edit.start0 + 1 if literal.ref else None,
        alt_assembly=edit.alt or None, genome=literal.genome,
        normalize_contig_names=False, convert_ucsc_contig_names=False,
    )


def _wrap_structural_variant(variant, index, *, record_id=None):
    literal = None
    if not getattr(variant, "is_structural", False):
        literal = variant
        variant = _indel_junction(literal)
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


def _load_sv_source_records_with_info(
    sv_variants,
    *,
    genome=None,
    reference_name=None,
    sv_source_profile="standard",
    record_ids=None,
    record_info=None,
):
    if sv_variants is None:
        return (), _resolve_genome(genome, reference_name), {}

    resolved_genome = _resolve_genome(genome, reference_name)
    ref_name = (
        reference_name
        or (getattr(resolved_genome, "reference_name", None) if resolved_genome is not None else None)
    )

    merged_record_ids = extract_vcf_record_ids(sv_variants)
    if record_ids:
        merged_record_ids.update(record_ids)
    merged_record_info = extract_vcf_record_info(sv_variants)
    if record_info:
        merged_record_info.update(record_info)

    if isinstance(sv_variants, (str, os.PathLike, SVSourceRecord, Variant)):
        items = [sv_variants]
    else:
        items = list(sv_variants)

    records: list[SVSourceRecord] = []
    per_record_info: dict[SVSourceRecord, dict[str, Any]] = {}
    for idx, item in enumerate(items, 1):
        if isinstance(item, (str, os.PathLike)):
            path = Path(item)
            if ref_name is None:
                raise ValueError(
                    f"Loading SV VCF {path} requires a genome or reference_name "
                    "(pass --genome or supply small variants with a genome)."
                )
            sha = file_sha256(path)
            loaded = read_sv_source(
                path,
                sha256=sha,
                reference_name=ref_name,
                profile=sv_source_profile,
            )
            unresolved = 0
            for rec in loaded:
                if rec.variant is None:
                    if sv_source_profile == "standard":
                        recovered = _recover_standard_unresolved_record(
                            rec, reference_name=ref_name, genome=resolved_genome
                        )
                        if recovered is not None:
                            rec_obj, raw_info = recovered
                            records.append(rec_obj)
                            per_record_info[rec_obj] = raw_info
                            continue
                    unresolved += 1
                    continue
                records.append(rec)
            if unresolved:
                logger.warning(
                    "Skipped %d unresolved SV record(s) from %s", unresolved, path
                )
        elif isinstance(item, SVSourceRecord):
            if item.variant is None:
                logger.warning("Skipping unresolved SVSourceRecord %s (%s)", item.record_id, item.state)
                continue
            if resolved_genome is None and getattr(item.variant, "genome", None) is not None:
                resolved_genome = item.variant.genome
                ref_name = ref_name or getattr(resolved_genome, "reference_name", None)
            elif resolved_genome is None and getattr(item.variant, "reference_name", None):
                ref_name = ref_name or item.variant.reference_name
                resolved_genome = _resolve_genome(None, ref_name)
            records.append(item)
        elif getattr(item, "is_structural", False) or literal_indel_for_junction(item) is not None:
            item_info = merged_record_info.get(item)
            wrapped = _wrap_structural_variant(item, idx, record_id=merged_record_ids.get(item))
            if not _has_resolved_sv_adjacencies(wrapped.variant, vcf_info=item_info):
                logger.warning(
                    "Skipping unresolved structural variant %s (%s)%s",
                    getattr(item, "short_description", item),
                    getattr(item, "sv_type", "SV"),
                    ". Use isovar cpx-rna to inspect flanking exons"
                    if getattr(item, "sv_type", None) == "CPX" else "",
                )
                continue
            if resolved_genome is None and getattr(item, "genome", None) is not None:
                resolved_genome = item.genome
                ref_name = ref_name or getattr(resolved_genome, "reference_name", None)
            elif resolved_genome is None and getattr(item, "reference_name", None):
                ref_name = ref_name or item.reference_name
                resolved_genome = _resolve_genome(None, ref_name)
            records.append(wrapped)
            if item_info:
                per_record_info[wrapped] = item_info
        else:
            raise ValueError(
                "sv_variants entries must be structural variants, large indels, SVSourceRecord, or VCF paths; "
                f"got {type(item).__name__}: {item!r}"
            )

    if resolved_genome is None and ref_name is not None:
        resolved_genome = _resolve_genome(None, ref_name)
    return tuple(records), resolved_genome, per_record_info


def load_sv_source_records(
    sv_variants,
    *,
    genome=None,
    reference_name=None,
    sv_source_profile="standard",
    record_ids=None,
    record_info=None,
):
    """Normalize SV inputs (VCF paths, ``SVSourceRecord`` or ``StructuralVariant``) into resolved records.

    Parameters
    ----------
    sv_variants : str, Path, SVSourceRecord, Variant, iterable, or None
        VCF paths, resolved records, structural variants or pure literal
        indels of at least 50 bases with a retained left anchor.
    genome : pyensembl.Genome or str or None
        Genome context used to infer ``reference_name`` when loading VCFs.
    reference_name : str or None
        Explicit reference assembly name (e.g. ``"GRCh38"``). Required when
        loading an SV VCF without a ``genome``.
    sv_source_profile : str
        Source profile passed to :func:`isovar.read_sv_source` (default ``"standard"``).
    record_ids : Mapping[StructuralVariant, str] or None
        Optional mapping from ``StructuralVariant`` to its original VCF record ID.
    record_info : Mapping[StructuralVariant, Mapping[str, Any]] or None
        Optional mapping from ``StructuralVariant`` to its original VCF INFO dict.

    Returns
    -------
    tuple[tuple[SVSourceRecord, ...], pyensembl.Genome | None]
        Resolved ``SVSourceRecord`` objects and resolved ``genome``.
    """
    records, resolved_genome, _ = _load_sv_source_records_with_info(
        sv_variants,
        genome=genome,
        reference_name=reference_name,
        sv_source_profile=sv_source_profile,
        record_ids=record_ids,
        record_info=record_info,
    )
    return records, resolved_genome


def build_bam_contig_resolver(alignment_file, genome) -> ContigResolver | None:
    """Build a ``ContigResolver`` over ``alignment_file.references`` when available."""
    references = getattr(alignment_file, "references", None)
    if not references:
        return None
    return ContigResolver(
        [str(ref) for ref in references],
        reference_name=getattr(genome, "reference_name", None),
    )


def resolve_bam_contig(contig: str, bam_resolver: ContigResolver | None) -> str | None:
    """Resolve ``contig`` to a BAM header contig name, or None when absent."""
    if bam_resolver is None:
        return contig
    return resolve_reference_contig(bam_resolver, contig).resolved_name


def _observation_to_allele_read(obs_key: str, obs: dict[str, Any]) -> AlleleRead:
    identity = obs.get("identity") or ("", obs_key, 0)
    rg = identity[0] or ""
    if isinstance(rg, list):
        rg = tuple(rg)
    qname = str(identity[1]) if len(identity) > 1 and identity[1] is not None else obs_key
    mate_bits = int(identity[2]) if len(identity) > 2 and identity[2] is not None else 0
    seg_id = (rg, qname, mate_bits)
    aln_id = (obs_key,)
    return AlleleRead(
        prefix="",
        allele="",
        suffix="",
        name=qname,
        source_alignments=((seg_id, aln_id),),
    )


def _witness_reads_from_path(path: dict[str, Any], observations: dict[str, Any], *, include_retained_introns: bool = False) -> list[AlleleRead]:
    """Collect deduplicated supporting read proxies for an SV path."""
    obs_keys: list[str] = []
    seen_keys: set[str] = set()
    allowed_relations = (
        set(EVENT_LINKED_RELATIONS) | set(RETAINED_INTRON_RELATIONS)
        if include_retained_introns
        else set(EVENT_LINKED_RELATIONS)
    )
    for j in path.get("junctions") or ():
        if j.get("relation") in allowed_relations:
            for key in j.get("direct_observations") or ():
                if key not in seen_keys:
                    seen_keys.add(key)
                    obs_keys.append(key)
    for key in (path.get("sequence_evidence") or {}).get("voting_observations") or ():
        if key not in seen_keys:
            seen_keys.add(key)
            obs_keys.append(key)
    reads = []
    for key in obs_keys:
        obs = observations.get(key)
        if obs is not None:
            reads.append(_observation_to_allele_read(key, obs))
    return reads


def _resolve_transcripts(transcript_ids, genome):
    transcripts = []
    seen = set()
    for tid in transcript_ids or ():
        base_tid = str(tid).split(".")[0]
        if base_tid in seen:
            continue
        seen.add(base_tid)
        try:
            transcripts.append(genome.transcript_by_id(base_tid))
        except Exception:
            continue
    return tuple(transcripts)


def _sv_variant_for_result(record: SVSourceRecord, genome, resolver: ContigResolver):
    """Return a genome-bound StructuralVariant for ``IsovarResult`` and ``DataFrameBuilder``."""
    try:
        return record.for_annotation(genome, resolver)
    except Exception:
        return record.variant


def _local_allele(record, geometry, genome, resolver, vcf_info):
    """Recover an exact, bounded local equivalent when the nomination permits it."""
    variant = record.variant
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
        if (info.get("imprecise") or info.get("IMPRECISE")
                or any(ci and any(ci) for ci in (variant.ci_start, variant.ci_end))):
            return None
        if not geometry.literal_insertion_sequence:
            return None
        start, ref, alt = variant.start, "", geometry.literal_insertion_sequence
    else:
        interval = precise_deletion_interval(variant, vcf_info)
        if interval is None:
            return None
        ref = bounded_deletion_reference(genome, contig, interval)
        if ref is None:
            return None
        start, alt = interval[0] + 1, ""
    return Variant(contig, start, ref, alt, genome=genome,
                   normalize_contig_names=False, convert_ucsc_contig_names=False)


def _top_sv_effect(variant, transcript_id_whitelist=None, *, literal_fallback=None):
    effect = None
    try:
        effects = variant.effects()
        if transcript_id_whitelist is not None:
            filtered = effects.filter(
                lambda e: getattr(e, "transcript_id", None) in transcript_id_whitelist
            )
            if len(filtered) > 0:
                effects = filtered
        if len(effects) > 0:
            effect = effects.top_priority_effect()
    except Exception:
        effect = None
    if literal_fallback is not None and (
        effect is None or getattr(effect, "mutant_protein_sequence", None) is None
    ):
        try:
            literal_effect = top_varcode_effect(
                variant=literal_fallback,
                transcript_id_whitelist=transcript_id_whitelist,
            )
            if literal_effect is not None:
                return literal_effect
        except Exception:
            pass
    return effect


def _insertion_rescue_targets_for_variant(
    literal_variant,
    inserted_sequence: str,
    *,
    record_id: str,
    bam_contig: str,
    transcript_id_whitelist=None,
    flank: int = 150,
) -> list[RescueTarget]:
    """Build genomic-plus-oriented ``RescueTarget`` templates around a literal insertion."""
    targets: list[RescueTarget] = []
    seen_templates: set[tuple[str, str, str]] = set()
    try:
        transcripts = list(getattr(literal_variant, "transcripts", ()) or ())
    except Exception:
        transcripts = []
    for transcript in transcripts:
        if transcript_id_whitelist is not None and transcript.id not in transcript_id_whitelist:
            continue
        strand = getattr(transcript, "strand", None)
        if strand not in ("+", "-"):
            continue
        try:
            t_seq = transcript.sequence.upper()
            start_off, end_off = interbase_range_affected_by_variant_on_transcript(
                literal_variant, transcript
            )
        except Exception:
            continue
        if start_off != end_off or not (0 <= start_off <= len(t_seq)):
            continue
        if strand == "+":
            left_flank = t_seq[max(0, start_off - flank) : start_off]
            right_flank = t_seq[start_off : min(len(t_seq), start_off + flank)]
        else:
            left_flank = reverse_complement_dna(t_seq[start_off : min(len(t_seq), start_off + flank)])
            right_flank = reverse_complement_dna(t_seq[max(0, start_off - flank) : start_off])
        if len(left_flank) < 8 or len(right_flank) < 8:
            continue
        key = (left_flank, inserted_sequence.upper(), right_flank)
        if key in seen_templates:
            continue
        seen_templates.add(key)
        targets.append(
            insertion_rescue_target(
                target_id=f"{record_id}:ins:{transcript.id}",
                left_flank=left_flank,
                inserted_sequence=inserted_sequence,
                right_flank=right_flank,
                ref_allele="",
                contig=bam_contig,
                breakpoint=int(literal_variant.start),
                metadata={"transcript_id": transcript.id},
            )
        )
    return targets


def _rescued_insertion_read_to_allele_read(
    rescued: RescuedRead,
    target: RescueTarget,
) -> AlleleRead | None:
    """Convert a full-interval rescued insertion read into a genomic-plus ``AlleleRead``."""
    if rescued.span_mode != "full_interval" or target.required_interval is None:
        return None
    req_lo, req_hi = target.required_interval
    q_plus = (
        rescued.screened_sequence
        if rescued.strand == "+"
        else reverse_complement_dna(rescued.screened_sequence)
    )
    prefix_len = req_lo - rescued.target_start
    allele_len = req_hi - req_lo
    if prefix_len < 0 or allele_len <= 0:
        return None
    if rescued.edit_distance == 0:
        if prefix_len + allele_len > len(q_plus):
            return None
        prefix = q_plus[:prefix_len]
        allele = q_plus[prefix_len : prefix_len + allele_len]
        suffix = q_plus[prefix_len + allele_len :]
    else:
        import edlib  # ty: ignore[import-not-found]
        import re

        target_slice = target.sequence[rescued.target_start : rescued.target_end]
        aln = edlib.align(q_plus, target_slice, mode="NW", task="path")
        cigar = aln.get("cigar")
        if not cigar:
            return None
        t_pos = rescued.target_start
        q_pos = 0
        q_req_lo: int | None = None
        q_req_hi: int | None = None
        for length_str, op in re.findall(r"(\d+)([=XID])", cigar):
            length = int(length_str)
            if op in ("=", "X"):
                for _ in range(length):
                    if q_req_lo is None and t_pos >= req_lo:
                        q_req_lo = q_pos
                    if q_req_hi is None and t_pos >= req_hi:
                        q_req_hi = q_pos
                    t_pos += 1
                    q_pos += 1
            elif op == "I":
                # Insertion in target relative to query (deletion in query)
                for _ in range(length):
                    if q_req_lo is None and t_pos >= req_lo:
                        q_req_lo = q_pos
                    if q_req_hi is None and t_pos >= req_hi:
                        q_req_hi = q_pos
                    t_pos += 1
            elif op == "D":
                # Extra query base relative to target
                q_pos += length
        if q_req_lo is None:
            q_req_lo = q_pos
        if q_req_hi is None:
            q_req_hi = q_pos
        if not (0 <= q_req_lo < q_req_hi <= len(q_plus)):
            return None
        prefix = q_plus[:q_req_lo]
        allele = q_plus[q_req_lo:q_req_hi]
        suffix = q_plus[q_req_hi:]
    return AlleleRead(
        prefix=prefix,
        allele=allele,
        suffix=suffix,
        name=rescued.segment_identity[1],
        source_alignments=((rescued.segment_identity, not bool(rescued.sam_flag & 256)),),
    )


def _reference_flank_at_breakpoint(
    refs: list[FusionReference],
    breakpoint: FusionBreakpoint,
    *,
    keep_side: str,
    flank: int = 150,
):
    """Return the retained sequence, wild-type competitor and exact placements."""
    donor = keep_side == "donor"
    base = breakpoint.position - int(donor == (breakpoint.strand == "+"))
    for ref in refs:
        if ref.contig != breakpoint.contig:
            continue
        idx = ref.spliced_offset(base)
        if idx is None:
            continue
        seq = ref.sequence.upper()
        positions = TranscriptPathModel(ref).positions
        if ref.strand != breakpoint.strand:
            seq = reverse_complement_dna(seq)
            positions = positions[::-1]
            idx = len(seq) - 1 - idx
        boundary = idx + int(donor)
        lo, hi = max(0, boundary - flank), boundary + flank
        kept = slice(lo, boundary) if donor else slice(boundary, hi)
        if len(seq[kept]) >= 12:
            placed = tuple((contig, pos, breakpoint.strand) for contig, pos, _ in positions[kept])
            return seq[kept], seq[lo:hi], placed
    return None


def _sv_junction_rescue_targets(
    *,
    record_id: str,
    view_id: str,
    donor: FusionBreakpoint | None,
    acceptor: FusionBreakpoint | None,
    refs: list[FusionReference],
) -> list[RescueTarget]:
    """Build donor+acceptor junction ``RescueTarget``(s) for Tier 1 OEA / Tier 2 ``*`` rescue."""
    if donor is None or acceptor is None or not refs:
        return []
    donor_info = _reference_flank_at_breakpoint(refs, donor, keep_side="donor")
    acceptor_info = _reference_flank_at_breakpoint(refs, acceptor, keep_side="acceptor")
    if donor_info is None or acceptor_info is None:
        return []
    donor_seq, wt_donor, left = donor_info
    acceptor_seq, wt_acceptor, right = acceptor_info
    target = sv_junction_rescue_target(
        target_id=f"{record_id}:{view_id}:junction",
        donor_sequence=donor_seq,
        acceptor_sequence=acceptor_seq,
        wild_type_donor=wt_donor,
        wild_type_acceptor=wt_acceptor,
        contig=donor.contig,
        breakpoint=donor.position,
        metadata=dict(view_id=view_id, positions=left + right, donor=donor, acceptor=acceptor),
    )
    targets = [target]
    if acceptor.contig != donor.contig or abs(acceptor.position - donor.position) > 500:
        targets.append(replace(
            target, target_id=target.target_id + ":acceptor_anchor",
            contig=acceptor.contig, breakpoint=acceptor.position,
        ))
    return targets


def _rescued_junction_paths(rescued, targets, refs, event_reads, budget, max_paths):
    """Assess exact, observed junction spans without fabricating mapped observations."""
    if not rescued:
        return
    models = [TranscriptPathModel(ref) for ref in refs]
    annotated = set().union(*(m.junctions() for m in models))
    by_id = {target.target_id: target for target in targets}
    by_view = {target.metadata["view_id"]: target for target in targets}
    relations = {}
    reciprocal = {}
    for view_id, target in by_view.items():
        budget.check()
        info = target.metadata
        event = OrientedAdjacency(
            info["donor"], info["acceptor"], SV_MAX_BREAKPOINT_SHIFT,
            annotated, SV_ANNOTATED_JUNCTION_TOLERANCE,
        )
        positions = info["positions"]
        join = target.required_interval[0]
        relation, _ = event.relation(positions[join - 1], positions[join], 0)
        if relation not in EVENT_LINKED_RELATIONS:
            continue
        relations[view_id] = relation
        # Screening picks a single target on ties. Accept the reciprocal
        # orientation only if its placements, join and bases agree exactly.
        opposite = tuple(reverse_position(p) for p in reversed(positions))
        for other, candidate in by_view.items():
            if (other != view_id and candidate.required_interval[0] == len(positions) - join
                    and candidate.metadata["positions"] == opposite
                    and candidate.sequence == reverse_complement_dna(target.sequence)):
                reciprocal[view_id] = other
                break

    existing = {key for rd in event_reads.values() for key, _ in rd.source_alignments}
    grouped = {}
    for rr in rescued:
        budget.check()
        target = by_id[rr.target_id]
        view_id = target.metadata["view_id"]
        if rr.segment_identity in existing or view_id not in relations:
            continue
        existing.add(rr.segment_identity)
        budget.account_group(rr.original_length)
        rd = AlleleRead(
            prefix="", allele=rr.screened_sequence, suffix="", name=rr.segment_identity[1],
            source_alignments=((rr.segment_identity, not bool(rr.sam_flag & 256)),),
        )
        event_reads[rd.source_alignments] = rd
        # Approximate matches remain RNA evidence. Edits alone cannot tell
        # us where each base lies relative to the reading frame.
        if rr.edit_distance or rr.span_mode != "full_interval":
            continue
        seq = rr.screened_sequence if rr.strand == "+" else reverse_complement_dna(rr.screened_sequence)
        if seq != target.sequence[rr.target_start:rr.target_end]:
            continue
        grouped.setdefault((view_id, rr.target_start, seq), []).append(rd)
        other = reciprocal.get(view_id)
        if other in relations:
            key = (other, len(target.sequence) - rr.target_end, reverse_complement_dna(seq))
            grouped.setdefault(key, []).append(rd)

    counts = {}
    for (view_id, start, sequence), reads in sorted(grouped.items()):
        budget.check()
        end = start + len(sequence)
        target = by_view[view_id]
        positions = target.metadata["positions"][start:end]
        departure = target.required_interval[0] - start
        relation = relations[view_id]
        counts[view_id] = counts.get(view_id, 0) + 1
        if counts[view_id] > max_paths:
            raise SVBudgetExceeded("rescued_path_limit")
        evidence = sv_frame_evidence(
            sequence, positions, {departure: relation}, models, SV_MIN_ANCHOR_BASES, set(), (),
        )
        path = dict(
            path_id=f"rescue-{start}-{end}", sequence=sequence, source_kind="sv_rna_unmapped_rescue",
            junctions=[dict(
                relation=relation, query_interval=[departure, departure], annotated=False,
                direct_support=dict(reads=len(reads), fragments=len({r.source_alignments[0][0][:2] for r in reads})),
            )], **evidence,
        )
        yield view_id, path, reads
    budget.check()


def _run_unmapped_rescue_for_targets(
    alignment_file,
    targets: list[RescueTarget],
    *,
    rescue_unmapped_oea: bool,
    rescue_unmapped_tail: bool,
    budget: SVSearchBudget | None = None,
) -> tuple[list[RescuedRead], dict[str, Any] | None]:
    if not targets or (not rescue_unmapped_oea and not rescue_unmapped_tail):
        return [], None
    reports: dict[str, Any] = {}
    rescued: list[RescuedRead] = []
    seen_seg: set[tuple[str, str, int]] = set()
    if rescue_unmapped_oea:
        try:
            oea_report: UnmappedRescueReport = rescue_oea_at_loci(
                alignment_file, targets, on_scan=budget.scan if budget is not None else None,
            )
            if budget is not None:
                budget.check()
            reports["oea"] = oea_report.to_dict()
            for r in oea_report.rescued_reads:
                if r.segment_identity not in seen_seg:
                    seen_seg.add(r.segment_identity)
                    rescued.append(r)
        except SVBudgetExceeded:
            raise
        except Exception as error:
            logger.debug("Tier 1 OEA unmapped rescue skipped: %s", error)
    if rescue_unmapped_tail:
        try:
            tail_report: UnmappedRescueReport = _rescue_unmapped_tail(
                alignment_file, targets, on_scan=budget.scan if budget is not None else None,
            )
            reports["unmapped_tail"] = tail_report.to_dict()
            for r in tail_report.rescued_reads:
                if r.segment_identity not in seen_seg:
                    seen_seg.add(r.segment_identity)
                    rescued.append(r)
        except SVBudgetExceeded:
            raise
        except Exception as error:
            logger.debug("Tier 2 unmapped-tail rescue skipped: %s", error)
    return rescued, (reports if reports else None)


def _annotated_sv_translations(path, path_reads, event_id, view_id, genome, include_retained_introns):
    """Apply the same event and CDS requirements to mapped and rescued paths."""
    admitted_relations = (
        set(EVENT_LINKED_RELATIONS) | set(RETAINED_INTRON_RELATIONS)
        if include_retained_introns
        else set(EVENT_LINKED_RELATIONS)
    )
    for tr in path.get("translations") or ():
        dep_rels = tr.get("departure_relations") or ()
        is_event_linked = any(rel in EVENT_LINKED_RELATIONS for rel in dep_rels)
        is_retained_intron = include_retained_introns and any(
            rel in RETAINED_INTRON_RELATIONS for rel in dep_rels
        )
        if not (is_event_linked or is_retained_intron):
            continue
        aa = (tr.get("amino_acids") or "").strip().upper().rstrip("*")
        if not aa:
            continue
        t_start = int(tr.get("translation_start", 0))
        t_end = int(tr.get("translation_end", t_start + 3 * len(aa)))
        cdna = (path.get("sequence") or "")[t_start:t_end]
        departures = [
            int(fe["departure"])
            for fe in (tr.get("frame_evidence") or ())
            if fe.get("departure") is not None and fe.get("departure_relation") in admitted_relations
        ]
        mut_start = max(0, (min(departures) - t_start) // 3) if departures else 0
        mut_start = min(mut_start, max(0, len(aa) - 1))
        transcripts = _resolve_transcripts(tr.get("transcript_ids"), genome)
        yield SVTranslation(
            amino_acids=aa,
            contains_mutation=True,
            mutation_start_idx=mut_start,
            mutation_end_idx=len(aa),
            ends_with_stop_codon=bool(tr.get("ends_with_stop_codon", False)),
            frameshift=True,
            cdna_sequence=cdna,
            reads=path_reads,
            reference_context=SVReferenceContext(transcripts=transcripts),
            event_id=event_id,
            view_id=view_id,
            path_id=path.get("path_id", ""),
            departure_relations=dep_rels,
            reading_frame_keys=[
                (view_id, (fe["departure"] - t_start) % 3, 1)
                for fe in tr.get("frame_evidence") or ()
                if fe.get("departure_relation") in EVENT_LINKED_RELATIONS
                and fe.get("departure") is not None and path_reads
            ],
            source_kind=path.get("source_kind") or (
                "sv_rna_annotated" if is_event_linked else "sv_rna_retained_intron"
            ),
        )


def _limit_sv_proteins(ranked, limit):
    """Reserve the leader and distinct supported frames, then fill in rank order."""
    if not limit or limit < 0 or len(ranked) <= limit:
        return ranked
    keep = {id(p) for p in distinct_reading_frame_protein_sequences(ranked)}
    for p in ranked:
        if len(keep) >= limit:
            break
        keep.add(id(p))
    return [p for p in ranked if id(p) in keep]


def group_and_rank_sv_proteins(
    sv_translations: list[SVTranslation],
    max_protein_sequences: int,
) -> list[ProteinSequence]:
    """Group equivalent SV translations into ranked, frame-diverse ``ProteinSequence`` objects."""
    grouped: OrderedDict[tuple, list[SVTranslation]] = OrderedDict()
    for tr in sv_translations:
        key = (
            tr.amino_acids,
            tr.contains_mutation,
            tr.mutation_start_idx,
            tr.mutation_end_idx,
            tr.ends_with_stop_codon,
            tr.frameshift,
        )
        grouped.setdefault(key, []).append(tr)

    protein_sequences = [
        ProteinSequence.from_translations(trs)
        for trs in grouped.values()
    ]
    protein_sequences.sort(
        key=lambda p: (
            -p.num_supporting_fragments,
            -p.num_supporting_reads,
            -len(p.amino_acids),
            p.amino_acids,
        )
    )
    return _limit_sv_proteins(protein_sequences, max_protein_sequences)


def collect_exploratory_sv_translations(
    sv_rna_result: dict[str, Any],
    *,
    record_id: str,
    view_id: str,
) -> tuple[dict[str, Any], list[SVTranslation]]:
    """Export exploratory ORFs for one SV view and wrap them as ``SVTranslation`` objects."""
    observations = sv_rna_result.get("observations") or {}
    export = export_sv_rna_orfs(sv_rna_result)
    translations: list[SVTranslation] = []
    for cand in export.get("candidates") or ():
        aa = (cand.get("amino_acids") or "").strip().upper().rstrip("*")
        if not aa:
            continue
        dna = cand.get("nucleotide_sequence") or ""
        obs_set: OrderedDict[tuple, AlleleRead] = OrderedDict()
        for occ in cand.get("occurrences") or ():
            for w in occ.get("witnesses") or ():
                ok = w.get("observation")
                if ok and ok in observations:
                    rd = _observation_to_allele_read(ok, observations[ok])
                    obs_set.setdefault(rd.source_alignments, rd)
        translations.append(
            SVTranslation(
                amino_acids=aa,
                contains_mutation=True,
                mutation_start_idx=0,
                mutation_end_idx=len(aa),
                ends_with_stop_codon=bool(cand.get("ends_with_stop_codon", False)),
                frameshift=True,
                cdna_sequence=dna,
                reads=list(obs_set.values()),
                reference_context=SVReferenceContext(transcripts=()),
                event_id=record_id,
                view_id=view_id,
                path_id="",
                departure_relations=("exploratory_orf",),
                source_kind="sv_rna_exploratory_orf",
            )
        )
    return export, translations


def reconstruct_literal_sv_allele(
    record: SVSourceRecord,
    variant,
    geometry,
    literal_variant,
    alignment_file,
    *,
    genome,
    read_collector,
    protein_sequence_creator,
    transcript_id_whitelist=None,
    rescue_unmapped_oea: bool = True,
    rescue_unmapped_tail: bool = False,
    local_evidence=None,
):
    """Attempt local allele assembly (plus optional unmapped insertion rescue) for a bounded indel.

    Returns ``(literal_read_evidence, literal_rescue_reports, assembled_result)`` where
    ``assembled_result`` is ``(variant, read_evidence, proteins, summary)`` when local
    assembly yields protein sequences, or ``None`` to fall back to SV-RNA reconstruction.
    """
    literal_read_evidence = local_evidence
    literal_rescue_reports = None
    literal_proteins: list[ProteinSequence] = []
    try:
        if literal_read_evidence is None:
            literal_read_evidence = read_collector.read_evidence_for_variant(
                variant=literal_variant,
                alignment_file=alignment_file,
            )
        bam_resolver = build_bam_contig_resolver(alignment_file, genome)
        if (
            geometry.literal_insertion_sequence
            and (rescue_unmapped_oea or rescue_unmapped_tail)
            and bam_resolver is not None
        ):
            bam_c = resolve_bam_contig(literal_variant.contig, bam_resolver) or literal_variant.contig
            ins_targets = _insertion_rescue_targets_for_variant(
                literal_variant,
                geometry.literal_insertion_sequence,
                record_id=record.record_id,
                bam_contig=bam_c,
                transcript_id_whitelist=transcript_id_whitelist,
            )
            rescued_ins, literal_rescue_reports = _run_unmapped_rescue_for_targets(
                alignment_file,
                ins_targets,
                rescue_unmapped_oea=rescue_unmapped_oea,
                rescue_unmapped_tail=rescue_unmapped_tail,
            )
            if rescued_ins:
                targets_by_id = {t.target_id: t for t in ins_targets}
                existing_segs = {
                    sa[0]
                    for r in literal_read_evidence.alt_reads
                    for sa in (getattr(r, "source_alignments", ()) or ())
                }
                extra_reads: list[AlleleRead] = []
                for rr in rescued_ins:
                    if rr.segment_identity in existing_segs:
                        continue
                    converted = _rescued_insertion_read_to_allele_read(
                        rr, targets_by_id[rr.target_id]
                    )
                    if converted is not None:
                        existing_segs.add(rr.segment_identity)
                        extra_reads.append(converted)
                if extra_reads:
                    literal_read_evidence = ReadEvidence(
                        trimmed_base1_start=literal_read_evidence.trimmed_base1_start,
                        trimmed_ref=literal_read_evidence.trimmed_ref,
                        trimmed_alt=literal_read_evidence.trimmed_alt,
                        ref_reads=literal_read_evidence.ref_reads,
                        alt_reads=tuple(literal_read_evidence.alt_reads) + tuple(extra_reads),
                        other_reads=literal_read_evidence.other_reads,
                    )
        # A failed local assembly has already run in run_isovar.
        # Reassemble only if insertion rescue added new molecules.
        if local_evidence is None or literal_read_evidence is not local_evidence:
            assessment = protein_sequence_creator.assess_variant_reads(
                literal_variant,
                literal_read_evidence.alt_reads,
                transcript_id_whitelist,
            )
            literal_proteins = list(
                protein_sequence_creator.protein_sequences_from_assessment(assessment)
            )
    except Exception as error:
        logger.debug(
            "Local indel reconstruction for %s fell back to SV-RNA: %s",
            record.record_id,
            error,
        )
        literal_proteins = []

    if not literal_proteins:
        return literal_read_evidence, literal_rescue_reports, None

    gene_names = sorted(
        {g for p in literal_proteins for g in getattr(p, "gene_names", ()) if g}
    )
    if not gene_names:
        try:
            gene_names = sorted(
                {
                    g.name
                    for g in genome.genes_at_locus(
                        literal_variant.contig,
                        max(1, literal_variant.start - 1),
                        literal_variant.start + 1,
                    )
                    if g.name
                }
            )
        except Exception:
            gene_names = []
    sv_rna_summary = dict(
        event_id=record.record_id,
        sv_type=getattr(variant, "sv_type", None),
        resolution_mode="literal_alt_assembly",
        inserted_sequence=geometry.literal_insertion_sequence,
        gene_names=gene_names,
        limitations=list(geometry.limitations),
        views=[],
        exploratory_orfs=None,
    )
    if literal_rescue_reports is not None:
        sv_rna_summary["unmapped_rescue"] = literal_rescue_reports
    return (
        literal_read_evidence,
        literal_rescue_reports,
        (variant, literal_read_evidence, literal_proteins, sv_rna_summary),
    )


def adapt_prepared_references(
    prepared_references,
    bam_resolver: ContigResolver | None,
    transcript_id_whitelist=None,
) -> list[FusionReference]:
    """Resolve prepared reference transcript contigs to BAM header names once per event."""
    refs: list[FusionReference] = []
    for model in prepared_references:
        if transcript_id_whitelist is not None and model.transcript_id not in transcript_id_whitelist:
            continue
        bam_contig = resolve_bam_contig(model.contig, bam_resolver)
        if bam_contig is None:
            continue
        refs.append(
            FusionReference(
                transcript_id=model.transcript_id,
                reference_name=model.reference_name,
                annotation=model.annotation,
                contig=bam_contig,
                strand=model.strand,
                exons=model.exons,
                sequence=model.sequence,
                cds_start=model.cds_start,
                cds_end=model.cds_end,
            )
        )
    return refs


def reconstruct_sv_protein_sequences(
    record: SVSourceRecord,
    alignment_file,
    *,
    genome,
    resolver: ContigResolver,
    read_collector,
    protein_sequence_creator,
    transcript_id_whitelist=None,
    sample_id="sample",
    source="rna",
    annotation_flank=SV_ANNOTATION_FLANK,
    region_flank=SV_BREAKPOINT_WINDOW,
    max_records=SV_MAX_RECORDS,
    max_queries=SV_MAX_QUERIES,
    max_paths=SV_MAX_PATHS,
    max_scanned_records=SV_MAX_SCANNED_RECORDS,
    max_read_groups=SV_MAX_READ_GROUPS,
    max_query_bases=SV_MAX_QUERY_BASES,
    timeout_seconds=SV_TIMEOUT_SECONDS,
    include_regional_candidates=True,
    include_retained_introns=True,
    exon_anchored_clips=False,
    include_exploratory_orfs=False,
    vcf_info=None,
    rescue_unmapped_oea=True,
    rescue_unmapped_tail=False,
    local_evidence=None,
):
    """Run ``reconstruct_sv_rna`` for one SV nomination and assemble ``ProteinSequence`` objects.

    The integrated indexed search stays within the larger of the annotation,
    region and primary breakpoint flanks. The standalone SV audit can search
    more broadly. All orientations share a scan limit, a limit on segment
    groups and their query bases, and a cooperative wall-clock deadline.
    Budget exhaustion returns an explicitly unassessed event with no partial
    translations. Symbolic SV rescue shares these limits, including opt-in tail scans.

    Returns
    -------
    tuple[StructuralVariant, ReadEvidence, list[ProteinSequence], dict]
        Annotated structural variant, event-linked ``ReadEvidence``, ranked
        ``ProteinSequence`` list, and full ``sv_rna_result`` summary dict.
    """
    from .sample_manifest import PooledAlignmentFiles

    annotation = _annotation_label(genome)
    geometry = resolve_sv_adjacencies(record.variant, vcf_info=vcf_info)
    variant = _sv_variant_for_result(record, genome, resolver)
    pooled = isinstance(alignment_file, PooledAlignmentFiles)
    if pooled and variant.sv_type != "DEL":
        raise ValueError("Pooled SV reconstruction currently supports deletions only")

    literal_read_evidence = local_evidence
    literal_rescue_reports = None
    literal_variant = _local_allele(record, geometry, genome, resolver, vcf_info)
    if literal_variant is not None:
        literal_read_evidence, literal_rescue_reports, assembled = reconstruct_literal_sv_allele(
            record,
            variant,
            geometry,
            literal_variant,
            alignment_file,
            genome=genome,
            read_collector=read_collector,
            protein_sequence_creator=protein_sequence_creator,
            transcript_id_whitelist=transcript_id_whitelist,
            rescue_unmapped_oea=rescue_unmapped_oea,
            rescue_unmapped_tail=rescue_unmapped_tail,
            local_evidence=local_evidence,
        )
        if assembled is not None:
            return assembled

    if pooled:
        alignment_file = PooledIndexedAlignments(alignment_file, record.variant, read_collector)
    budget = SVSearchBudget(
        flank=max(annotation_flank, region_flank, SV_BREAKPOINT_WINDOW),
        max_scanned_records=max_scanned_records,
        max_read_groups=max_read_groups,
        max_query_bases=max_query_bases,
        timeout_seconds=timeout_seconds,
    )
    prepared = prepare_sv_source_record(
        record,
        genome,
        resolver,
        annotation=annotation,
        annotation_flank=annotation_flank,
        region_flank=region_flank,
        geometry=geometry,
        include_hypotheses=False,
    )

    bam_resolver = build_bam_contig_resolver(alignment_file, genome)
    refs = adapt_prepared_references(prepared.references, bam_resolver, transcript_id_whitelist)
    include_screened_soft_clips = (
        isinstance(read_collector, ReadCollector)
        and read_collector.soft_clip_policy == "screened"
    )
    use_exon_clips = bool(
        exon_anchored_clips
        and (
            getattr(read_collector, "use_soft_clipped_bases", False)
            or include_screened_soft_clips
        )
    )

    results_by_view = {}
    exploratory_exports = []
    sv_translations: list[SVTranslation] = []
    all_event_reads: OrderedDict[tuple, AlleleRead] = OrderedDict()
    sv_rescue_targets: list[RescueTarget] = []

    def unassessed(reason):
        logger.warning(
            "Stopped SV RNA reconstruction for %s (%s): %s",
            record.record_id,
            reason,
            budget.summary(),
        )
        evidence = ReadEvidence(variant.start, variant.ref or "", variant.alt or "", (), (), ())
        return variant, evidence, [], dict(
            event_id=record.record_id,
            sv_type=variant.sv_type,
            gene_names=list(prepared.gene_names),
            status="unassessed",
            budget_exceeded=str(reason),
            budget=budget.summary(),
            limitations=[*prepared.limitations, str(reason)],
            views=[],
            exploratory_orfs=None,
        )

    for view in prepared.views:
        if view.donor is not None:
            donor_c = resolve_bam_contig(view.donor.contig, bam_resolver)
            if donor_c is None:
                continue
            donor = FusionBreakpoint(donor_c, view.donor.position, view.donor.strand)
        else:
            donor = None
        if view.acceptor is not None:
            acc_c = resolve_bam_contig(view.acceptor.contig, bam_resolver)
            if acc_c is None:
                continue
            acceptor = FusionBreakpoint(acc_c, view.acceptor.position, view.acceptor.strand)
        else:
            acceptor = None
        if donor is None and acceptor is None:
            continue

        regions = []
        for contig, start, end in view.regions:
            resolved_c = resolve_bam_contig(contig, bam_resolver)
            if resolved_c is not None:
                regions.append((resolved_c, start, end))

        try:
            res = reconstruct_sv_rna(
                alignment_file,
                event_id=f"{record.record_id}:{view.view_id}",
                reference_name=genome.reference_name,
                donor=donor,
                acceptor=acceptor,
                regions=regions,
                references=refs,
                sample_id=sample_id,
                source=source,
                event_provenance={
                    "record_id": record.record_id,
                    "view_id": view.view_id,
                    "sv_type": variant.sv_type,
                },
                read_collector=read_collector,
                include_screened_soft_clips=include_screened_soft_clips,
                max_records=max_records,
                max_queries=max_queries,
                max_paths=max_paths,
                include_regional_candidates=include_regional_candidates,
                include_retained_introns=include_retained_introns,
                exon_anchored_clips=use_exon_clips,
                budget=budget,
            )
        except SVBudgetExceeded as error:
            return unassessed(error)
        results_by_view[view.view_id] = res
        if rescue_unmapped_oea or rescue_unmapped_tail:
            sv_rescue_targets.extend(
                _sv_junction_rescue_targets(
                    record_id=record.record_id,
                    view_id=view.view_id,
                    donor=donor,
                    acceptor=acceptor,
                    refs=refs,
                )
            )
        observations = res.get("observations") or {}

        for path in res.get("paths") or ():
            path_reads = _witness_reads_from_path(
                path, observations, include_retained_introns=include_retained_introns
            )
            path_has_event_junction = any(
                j.get("relation") in EVENT_LINKED_RELATIONS
                for j in (path.get("junctions") or ())
            )
            path_has_retained_intron = include_retained_introns and any(
                j.get("relation") in RETAINED_INTRON_RELATIONS
                for j in (path.get("junctions") or ())
            )
            if path_has_event_junction or path_has_retained_intron:
                for rd in path_reads:
                    all_event_reads.setdefault(rd.source_alignments, rd)

            sv_translations.extend(
                _annotated_sv_translations(
                    path,
                    path_reads,
                    record.record_id,
                    view.view_id,
                    genome,
                    include_retained_introns,
                )
            )

        if include_exploratory_orfs:
            exp, exp_translations = collect_exploratory_sv_translations(
                res, record_id=record.record_id, view_id=view.view_id
            )
            exploratory_exports.append(exp)
            sv_translations.extend(exp_translations)

    sv_rescue_reports = literal_rescue_reports
    if sv_rescue_targets and (rescue_unmapped_oea or rescue_unmapped_tail):
        try:
            rescued_sv, junction_reports = _run_unmapped_rescue_for_targets(
                alignment_file,
                sv_rescue_targets,
                rescue_unmapped_oea=rescue_unmapped_oea,
                rescue_unmapped_tail=rescue_unmapped_tail,
                budget=budget,
            )
        except SVBudgetExceeded as error:
            return unassessed(error)
        if junction_reports is not None:
            sv_rescue_reports = junction_reports
        try:
            for view_id, path, reads in _rescued_junction_paths(
                rescued_sv, sv_rescue_targets, refs, all_event_reads, budget, max_paths,
            ):
                results_by_view[view_id].setdefault("rescued_paths", []).append(path)
                sv_translations.extend(
                    _annotated_sv_translations(
                        path, reads, record.record_id, view_id, genome, False
                    )
                )
        except SVBudgetExceeded as error:
            return unassessed(error)

    max_prots = getattr(protein_sequence_creator, "max_protein_sequences_per_variant", 0)
    protein_sequences = group_and_rank_sv_proteins(sv_translations, max_prots)

    if not all_event_reads and not protein_sequences and literal_read_evidence is not None:
        read_evidence = literal_read_evidence
    else:
        read_evidence = ReadEvidence(
            trimmed_base1_start=getattr(variant, "start", 0),
            trimmed_ref=getattr(variant, "ref", "") or "",
            trimmed_alt=getattr(variant, "alt", "") or "",
            ref_reads=(),
            alt_reads=tuple(all_event_reads.values()),
            other_reads=(),
        )
    sv_rna_summary = dict(
        event_id=record.record_id,
        sv_type=getattr(variant, "sv_type", None),
        gene_names=list(prepared.gene_names),
        limitations=list(prepared.limitations),
        views=list(results_by_view.values()),
        budget=budget.summary(),
        exploratory_orfs=exploratory_exports if include_exploratory_orfs else None,
    )
    if sv_rescue_reports is not None:
        sv_rna_summary["unmapped_rescue"] = sv_rescue_reports
    return variant, read_evidence, protein_sequences, sv_rna_summary


def iter_sv_reconstructions(
    sv_variants,
    alignment_file,
    *,
    genome=None,
    reference_name=None,
    sv_source_profile="standard",
    transcript_id_whitelist=None,
    read_collector=None,
    protein_sequence_creator=None,
    sample_id="sample",
    source="rna",
    sv_options=None,
    record_ids=None,
    record_info=None,
    local_evidence=None,
):
    """Yield ``(record, variant, read_evidence, protein_sequences, sv_rna_summary)`` per resolved SV."""
    records, resolved_genome, per_record_info = _load_sv_source_records_with_info(
        sv_variants,
        genome=genome,
        reference_name=reference_name,
        sv_source_profile=sv_source_profile,
        record_ids=record_ids,
        record_info=record_info,
    )
    if not records:
        return
    if resolved_genome is None:
        raise ValueError(
            "SV RNA reconstruction requires a genome (pass --genome or variants with a genome)."
        )

    collector = ReadCollector() if read_collector is None else read_collector
    creator = (
        ProteinSequenceCreator()
        if protein_sequence_creator is None
        else protein_sequence_creator
    )
    resolver = ContigResolver(
        resolved_genome.contigs(), reference_name=resolved_genome.reference_name
    )
    opts = dict(sv_options or {})
    local_map = local_evidence or {}
    for record in records:
        variant, read_evidence, protein_sequences, sv_rna_summary = reconstruct_sv_protein_sequences(
            record,
            alignment_file,
            genome=resolved_genome,
            resolver=resolver,
            read_collector=collector,
            protein_sequence_creator=creator,
            transcript_id_whitelist=transcript_id_whitelist,
            sample_id=sample_id,
            source=source,
            vcf_info=per_record_info.get(record),
            local_evidence=local_map.get(record.literal_variant),
            **opts,
        )
        yield record, variant, read_evidence, protein_sequences, sv_rna_summary, creator


def run_sv_variants(
    sv_variants,
    alignment_file,
    *,
    genome=None,
    reference_name=None,
    sv_source_profile="standard",
    transcript_id_whitelist=None,
    read_collector=None,
    protein_sequence_creator=None,
    filter_thresholds=None,
    filter_flags=None,
    sample_id="sample",
    source="rna",
    sv_options=None,
    record_ids=None,
    record_info=None,
    local_evidence=None,
):
    """Reconstruct junctions and return one result per resolved nomination.

    For literal indels already attempted by ``run_isovar``, ``local_evidence``
    maps failed local assemblies to their collected reads. Reuse those
    observations without collecting or counting the same molecule twice.
    """
    junction_thresholds = {
        key: value
        for key, value in (filter_thresholds or {}).items()
        if key in ("min_num_alt_reads", "min_num_alt_fragments")
    }
    results: list[IsovarResult] = []
    for record, variant, read_evidence, protein_sequences, sv_rna_summary, creator in iter_sv_reconstructions(
        sv_variants,
        alignment_file,
        genome=genome,
        reference_name=reference_name,
        sv_source_profile=sv_source_profile,
        transcript_id_whitelist=transcript_id_whitelist,
        read_collector=read_collector,
        protein_sequence_creator=protein_sequence_creator,
        sample_id=sample_id,
        source=source,
        sv_options=sv_options,
        record_ids=record_ids,
        record_info=record_info,
        local_evidence=local_evidence,
    ):
        literal_fallback = None
        if sv_rna_summary.get("resolution_mode") == "literal_alt_assembly":
            literal_fallback = protein_sequences[0].translations[0].reference_context.variant
        predicted_effect = _top_sv_effect(
            variant,
            transcript_id_whitelist=transcript_id_whitelist,
            literal_fallback=literal_fallback,
        )
        # Retain the actual per-run minima for optional junction-level review.
        summary_with_thresholds = dict(sv_rna_summary, junction_thresholds=junction_thresholds)
        isovar_result = IsovarResult(
            variant=record.literal_variant or variant,
            predicted_effect=predicted_effect,
            read_evidence=read_evidence,
            sorted_protein_sequences=protein_sequences,
            protein_sequence_settings=creator.settings(),
            sv_rna_result=summary_with_thresholds,
        )
        isovar_result = apply_filters(
            isovar_result,
            filter_thresholds=filter_thresholds,
            filter_flags=filter_flags,
        )
        filter_values = OrderedDict(isovar_result.filter_values.items())
        filter_values["sv_rna_within_budget"] = not summary_with_thresholds.get("budget_exceeded")
        results.append(isovar_result.clone_with_updates(filter_values=filter_values))
    return results


def sv_protein_sequences_generator(
    sv_variants,
    alignment_file,
    *,
    genome=None,
    reference_name=None,
    sv_source_profile="standard",
    transcript_id_whitelist=None,
    read_collector=None,
    protein_sequence_creator=None,
    sample_id="sample",
    source="rna",
    sv_options=None,
    record_ids=None,
    record_info=None,
):
    """Yield ``(StructuralVariant, list[ProteinSequence])`` pairs for ``protein-sequences``."""
    for record, variant, _read_evidence, protein_sequences, _summary, _creator in iter_sv_reconstructions(
        sv_variants,
        alignment_file,
        genome=genome,
        reference_name=reference_name,
        sv_source_profile=sv_source_profile,
        transcript_id_whitelist=transcript_id_whitelist,
        read_collector=read_collector,
        protein_sequence_creator=protein_sequence_creator,
        sample_id=sample_id,
        source=source,
        sv_options=sv_options,
        record_ids=record_ids,
        record_info=record_info,
    ):
        yield record.literal_variant or variant, protein_sequences
