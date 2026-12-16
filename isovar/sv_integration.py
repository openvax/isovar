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
from collections.abc import Set
from dataclasses import dataclass
import os
from pathlib import Path
from typing import Any

from varcode import ContigResolver
from varcode.reference import infer_genome
from varcode.structural_variant import StructuralVariant

from .allele_read import AlleleRead
from .common import normalize_base0_range_indices
from .default_parameters import (
    SV_BREAKPOINT_WINDOW,
    SV_MAX_PATHS,
    SV_MAX_QUERIES,
    SV_MAX_RECORDS,
)
from .file_identity import file_sha256
from .filtering import apply_filters
from .fusion import FusionBreakpoint, FusionReference
from .isovar_result import IsovarResult
from .logging import get_logger
from .protein_sequence import ProteinSequence
from .protein_sequence_creator import ProteinSequenceCreator
from .read_collector import ReadCollector
from .read_evidence import ReadEvidence
from .sv_rna import reconstruct_sv_rna
from .sv_rna_orf_export import export_sv_rna_orfs
from .sv_rna_relations import EVENT_LINKED_RELATIONS, RETAINED_INTRON_RELATIONS
from .sv_source_preparation import prepare_sv_source_record
from .sv_sources import SVSourceRecord, read_sv_source
from .translation_key import TranslationKey
from .value_object import ValueObject

logger = get_logger(__name__)

_DEFAULT_SV_MAX_RECORDS = SV_MAX_RECORDS
_DEFAULT_SV_MAX_QUERIES = SV_MAX_QUERIES
_DEFAULT_SV_MAX_PATHS = SV_MAX_PATHS
_DEFAULT_SV_ANNOTATION_FLANK = 10000
_DEFAULT_SV_REGION_FLANK = SV_BREAKPOINT_WINDOW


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


def _has_resolved_sv_adjacencies(variant) -> bool:
    junctions = getattr(variant, "junctions", None)
    if not junctions:
        return False
    return all(
        getattr(end, "keeps", None) in ("left", "right")
        for pair in junctions
        for end in pair
    )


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


def _wrap_structural_variant(variant, index, *, record_id=None):
    if not getattr(variant, "is_structural", False):
        raise ValueError(
            "sv_variants entries must be structural variants, SVSourceRecord, or VCF paths; "
            f"got {type(variant).__name__}: {variant!r}"
        )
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
    )


def load_sv_source_records(
    sv_variants,
    *,
    genome=None,
    reference_name=None,
    sv_source_profile="standard",
    record_ids=None,
):
    """Normalize SV inputs (VCF paths, ``SVSourceRecord`` or ``StructuralVariant``) into resolved records.

    Parameters
    ----------
    sv_variants : str, Path, SVSourceRecord, StructuralVariant, iterable, or None
        One SV VCF path, an iterable of VCF paths, or an iterable of
        ``SVSourceRecord`` / ``varcode.StructuralVariant`` objects.
    genome : pyensembl.Genome or str or None
        Genome context used to infer ``reference_name`` when loading VCFs.
    reference_name : str or None
        Explicit reference assembly name (e.g. ``"GRCh38"``). Required when
        loading an SV VCF without a ``genome``.
    sv_source_profile : str
        Source profile passed to :func:`isovar.read_sv_source` (default ``"standard"``).
    record_ids : Mapping[StructuralVariant, str] or None
        Optional mapping from ``StructuralVariant`` to its original VCF record ID.

    Returns
    -------
    tuple[tuple[SVSourceRecord, ...], pyensembl.Genome | None]
        Resolved ``SVSourceRecord`` objects and resolved ``genome``.
    """
    if sv_variants is None:
        return (), _resolve_genome(genome, reference_name)

    resolved_genome = _resolve_genome(genome, reference_name)
    ref_name = (
        reference_name
        or (getattr(resolved_genome, "reference_name", None) if resolved_genome is not None else None)
    )

    merged_record_ids = extract_vcf_record_ids(sv_variants)
    if record_ids:
        merged_record_ids.update(record_ids)

    if isinstance(sv_variants, (str, os.PathLike, SVSourceRecord, StructuralVariant)):
        items = [sv_variants]
    else:
        items = list(sv_variants)

    records: list[SVSourceRecord] = []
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
        elif getattr(item, "is_structural", False):
            if not _has_resolved_sv_adjacencies(item):
                logger.warning(
                    "Skipping unresolved structural variant %s (%s)",
                    getattr(item, "short_description", item),
                    getattr(item, "sv_type", "SV"),
                )
                continue
            if resolved_genome is None and getattr(item, "genome", None) is not None:
                resolved_genome = item.genome
                ref_name = ref_name or getattr(resolved_genome, "reference_name", None)
            elif resolved_genome is None and getattr(item, "reference_name", None):
                ref_name = ref_name or item.reference_name
                resolved_genome = _resolve_genome(None, ref_name)
            records.append(
                _wrap_structural_variant(
                    item,
                    idx,
                    record_id=merged_record_ids.get(item),
                )
            )
        else:
            raise ValueError(
                "sv_variants entries must be structural variants, SVSourceRecord, or VCF paths; "
                f"got {type(item).__name__}: {item!r}"
            )

    if resolved_genome is None and ref_name is not None:
        resolved_genome = _resolve_genome(None, ref_name)
    return tuple(records), resolved_genome


def _adapt_contig(contig: str, bam_refs: Set[str], has_chr: bool) -> str:
    if contig in bam_refs:
        return contig
    if has_chr and not contig.startswith("chr"):
        candidate = "chr" + ("M" if contig == "MT" else contig)
        if candidate in bam_refs:
            return candidate
    if not has_chr and contig.startswith("chr"):
        stripped = contig[3:]
        candidate = "MT" if stripped == "M" else stripped
        if candidate in bam_refs:
            return candidate
    return contig


def _observation_to_allele_read(obs_key: str, obs: dict[str, Any]) -> AlleleRead:
    identity = obs.get("identity") or ("", obs_key, 0)
    rg = str(identity[0]) if len(identity) > 0 and identity[0] is not None else ""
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


def _top_sv_effect(variant, transcript_id_whitelist=None):
    try:
        effects = variant.effects()
        if transcript_id_whitelist is not None:
            filtered = effects.filter(
                lambda e: getattr(e, "transcript_id", None) in transcript_id_whitelist
            )
            if len(filtered) > 0:
                effects = filtered
        if len(effects) == 0:
            return None
        return effects.top_priority_effect()
    except Exception:
        return None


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
    annotation_flank=_DEFAULT_SV_ANNOTATION_FLANK,
    region_flank=_DEFAULT_SV_REGION_FLANK,
    max_records=_DEFAULT_SV_MAX_RECORDS,
    max_queries=_DEFAULT_SV_MAX_QUERIES,
    max_paths=_DEFAULT_SV_MAX_PATHS,
    include_regional_candidates=True,
    include_retained_introns=True,
    exon_anchored_clips=False,
    include_exploratory_orfs=False,
):
    """Run ``reconstruct_sv_rna`` for one SV nomination and assemble ``ProteinSequence`` objects.

    Returns
    -------
    tuple[StructuralVariant, ReadEvidence, list[ProteinSequence], dict]
        Annotated structural variant, event-linked ``ReadEvidence``, ranked
        ``ProteinSequence`` list, and full ``sv_rna_result`` summary dict.
    """
    annotation = _annotation_label(genome)
    prepared = prepare_sv_source_record(
        record,
        genome,
        resolver,
        annotation=annotation,
        annotation_flank=annotation_flank,
        region_flank=region_flank,
    )
    variant = _sv_variant_for_result(record, genome, resolver)

    bam_refs: set[str] = {str(ref) for ref in (getattr(alignment_file, "references", ()) or ())}
    has_chr = any(ref.startswith("chr") for ref in bam_refs)

    # Ensure SV read collector tolerates clipped/long-read alignments cleanly while honoring caller config.
    use_exon_clips = bool(exon_anchored_clips and getattr(read_collector, "use_soft_clipped_bases", False))

    view_results = []
    exploratory_exports = []
    sv_translations: list[SVTranslation] = []
    all_event_reads: OrderedDict[tuple, AlleleRead] = OrderedDict()

    for view in prepared.views:
        donor_c = _adapt_contig(view.donor.contig, bam_refs, has_chr)
        acc_c = _adapt_contig(view.acceptor.contig, bam_refs, has_chr)
        if bam_refs and (donor_c not in bam_refs or acc_c not in bam_refs):
            continue

        donor = FusionBreakpoint(donor_c, view.donor.position, view.donor.strand)
        acceptor = FusionBreakpoint(acc_c, view.acceptor.position, view.acceptor.strand)
        regions = [
            (_adapt_contig(c, bam_refs, has_chr), s, e)
            for c, s, e in view.regions
            if not bam_refs or _adapt_contig(c, bam_refs, has_chr) in bam_refs
        ]
        refs = [
            FusionReference(
                transcript_id=m.transcript_id,
                reference_name=m.reference_name,
                annotation=m.annotation,
                contig=_adapt_contig(m.contig, bam_refs, has_chr),
                strand=m.strand,
                exons=m.exons,
                sequence=m.sequence,
                cds_start=m.cds_start,
                cds_end=m.cds_end,
            )
            for m in prepared.references
            if (not bam_refs or _adapt_contig(m.contig, bam_refs, has_chr) in bam_refs)
            and (transcript_id_whitelist is None or m.transcript_id in transcript_id_whitelist)
        ]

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
            event_provenance={"record_id": record.record_id, "view_id": view.view_id},
            read_collector=read_collector,
            max_records=max_records,
            max_queries=max_queries,
            max_paths=max_paths,
            include_regional_candidates=include_regional_candidates,
            include_retained_introns=include_retained_introns,
            exon_anchored_clips=use_exon_clips,
        )
        view_results.append(res)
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
                sv_translations.append(
                    SVTranslation(
                        amino_acids=aa,
                        contains_mutation=True,
                        mutation_start_idx=mut_start,
                        mutation_end_idx=len(aa),
                        ends_with_stop_codon=bool(tr.get("ends_with_stop_codon", False)),
                        frameshift=True,
                        cdna_sequence=cdna,
                        reads=path_reads,
                        reference_context=SVReferenceContext(transcripts=transcripts),
                        event_id=record.record_id,
                        view_id=view.view_id,
                        path_id=path.get("path_id", ""),
                        departure_relations=dep_rels,
                        source_kind="sv_rna_annotated" if is_event_linked else "sv_rna_retained_intron",
                    )
                )

        if include_exploratory_orfs:
            exp = export_sv_rna_orfs(res)
            exploratory_exports.append(exp)
            for cand in exp.get("candidates") or ():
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
                sv_translations.append(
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
                        event_id=record.record_id,
                        view_id=view.view_id,
                        path_id="",
                        departure_relations=("exploratory_orf",),
                        source_kind="sv_rna_exploratory_orf",
                    )
                )

    # Group equivalent SV translations into ProteinSequence objects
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
    max_prots = getattr(protein_sequence_creator, "max_protein_sequences_per_variant", 0)
    if max_prots and max_prots > 0:
        protein_sequences = protein_sequences[:max_prots]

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
        views=view_results,
        exploratory_orfs=exploratory_exports if include_exploratory_orfs else None,
    )
    return variant, read_evidence, protein_sequences, sv_rna_summary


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
):
    """Reconstruct RNA-backed SV translations and return unified ``IsovarResult`` objects."""
    records, resolved_genome = load_sv_source_records(
        sv_variants,
        genome=genome,
        reference_name=reference_name,
        sv_source_profile=sv_source_profile,
        record_ids=record_ids,
    )
    if not records:
        return []
    if resolved_genome is None:
        raise ValueError(
            "SV RNA reconstruction requires a genome (pass --genome or variants with a genome)."
        )

    if read_collector is None:
        read_collector = ReadCollector()
    if protein_sequence_creator is None:
        protein_sequence_creator = ProteinSequenceCreator()

    resolver = ContigResolver(
        resolved_genome.contigs(), reference_name=resolved_genome.reference_name
    )
    opts = dict(sv_options or {})
    results: list[IsovarResult] = []
    for record in records:
        variant, read_evidence, protein_sequences, sv_rna_summary = reconstruct_sv_protein_sequences(
            record,
            alignment_file,
            genome=resolved_genome,
            resolver=resolver,
            read_collector=read_collector,
            protein_sequence_creator=protein_sequence_creator,
            transcript_id_whitelist=transcript_id_whitelist,
            sample_id=sample_id,
            source=source,
            **opts,
        )
        predicted_effect = _top_sv_effect(
            variant, transcript_id_whitelist=transcript_id_whitelist
        )
        isovar_result = IsovarResult(
            variant=variant,
            predicted_effect=predicted_effect,
            read_evidence=read_evidence,
            sorted_protein_sequences=protein_sequences,
            protein_sequence_settings=protein_sequence_creator.settings(),
            sv_rna_result=sv_rna_summary,
        )
        isovar_result = apply_filters(
            isovar_result,
            filter_thresholds=filter_thresholds,
            filter_flags=filter_flags,
        )
        results.append(isovar_result)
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
):
    """Yield ``(StructuralVariant, list[ProteinSequence])`` pairs for ``protein-sequences``."""
    records, resolved_genome = load_sv_source_records(
        sv_variants,
        genome=genome,
        reference_name=reference_name,
        sv_source_profile=sv_source_profile,
        record_ids=record_ids,
    )
    if not records:
        return
    if resolved_genome is None:
        raise ValueError(
            "SV RNA reconstruction requires a genome (pass --genome or variants with a genome)."
        )

    if read_collector is None:
        read_collector = ReadCollector()
    if protein_sequence_creator is None:
        protein_sequence_creator = ProteinSequenceCreator()

    resolver = ContigResolver(
        resolved_genome.contigs(), reference_name=resolved_genome.reference_name
    )
    opts = dict(sv_options or {})
    for record in records:
        variant, _read_evidence, protein_sequences, _summary = reconstruct_sv_protein_sequences(
            record,
            alignment_file,
            genome=resolved_genome,
            resolver=resolver,
            read_collector=read_collector,
            protein_sequence_creator=protein_sequence_creator,
            transcript_id_whitelist=transcript_id_whitelist,
            sample_id=sample_id,
            source=source,
            **opts,
        )
        yield variant, protein_sequences
