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

"""Bridge breakpoint-window SV RNA reconstruction into ``ProteinSequence`` and ``IsovarResult``."""

from __future__ import annotations

import atexit
from collections import OrderedDict, defaultdict
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from copy import deepcopy
from functools import lru_cache
import multiprocessing
import pickle
from typing import Any
from weakref import WeakKeyDictionary

from varcode import ContigResolver, StructuralVariant, Variant, VariantCollection

from .alignment_open import (
    open_worker_alignment,
    resolve_cram_reference,
    resolve_worker_alignment_spec,
)
from .dna import reverse_complement_dna
from .dna_annotation import DNAAnnotationOptions

from .allele_read import AlleleRead
from .contig_resolution import resolve_reference_contig
from .default_parameters import (
    DEFAULT_SV_SOURCE_PROFILE,
    SV_BREAKPOINT_WINDOW,
    SV_MAX_PATHS,
    SV_MAX_QUERIES,
    SV_MAX_QUERY_BASES,
    SV_MAX_READ_GROUPS,
    SV_MAX_RECORDS,
    SV_MAX_SCANNED_RECORDS,
    SV_TIMEOUT_SECONDS,
)
from .effect_prediction import top_varcode_effect
from .filtering import apply_filters
from .fusion import FusionBreakpoint, FusionReference
from .isovar_result import IsovarResult
from .logging import get_logger
from .protein_sequence import ProteinSequence
from .protein_sequence_creator import ProteinSequenceCreator
from .protein_sequence_helpers import (
    group_equivalent_translations,
    limit_protein_sequences,
)
from .read_collector import ReadCollector
from .read_evidence import ReadEvidence
from .rescue_paths import (
    insertion_rescue_targets,
    rescued_insertion_to_allele_read,
    rescued_junction_paths,
    run_unmapped_rescue_for_targets,
    sv_junction_rescue_targets,
)
from .sv_rna import reconstruct_sv_rna
from .sv_rna_collection import PooledIndexedAlignments, SVBudgetExceeded, SVSearchBudget
from .rna_path_geometry import merge_intervals
from .variant_helpers import rebind_unpickled_genome
from .sv_rna_orf_export import export_sv_rna_orfs
from .sv_rna_relations import EVENT_LINKED_RELATIONS, RETAINED_INTRON_RELATIONS
from .sv_source_preparation import breakend_to_fusion_breakpoint, prepare_sv_source_record
from .sv_sources import SVSourceRecord
from .translation import SVReferenceContext, SVTranslation
from .unmapped_rescue import RescueTarget, UnmappedRescueReport, rescue_unmapped_tail_by_group
from .variant_nomination import (
    VariantNomination,
    extract_vcf_record_ids as extract_vcf_record_ids,
    extract_vcf_record_info as extract_vcf_record_info,
    load_sv_source_records as load_sv_source_records,
    nominate_sv_inputs,
)
from .worker_budget import run_adaptive_pool_tasks, worker_budget_decision

logger = get_logger(__name__)

SV_ANNOTATION_FLANK = 10000


def annotation_label(genome) -> str:
    """Return a concise reproducible annotation label for ``genome``."""
    release = getattr(genome, "release", None)
    if release is not None:
        return f"Ensembl {release}"
    ref_name = getattr(genome, "reference_name", None)
    return str(ref_name) if ref_name else "unknown"


@lru_cache(maxsize=64)
def _cached_bam_contig_resolver(
    references: tuple[str, ...],
    reference_name: str | None,
) -> ContigResolver:
    return ContigResolver(references, reference_name=reference_name)


def build_bam_contig_resolver(alignment_file, genome) -> ContigResolver | None:
    """Build a ``ContigResolver`` over ``alignment_file.references`` when available."""
    references = getattr(alignment_file, "references", None)
    if not references:
        return None
    ref_tuple = tuple(str(ref) for ref in references)
    return _cached_bam_contig_resolver(
        ref_tuple,
        getattr(genome, "reference_name", None),
    )


def resolve_bam_contig(contig: str, bam_resolver: ContigResolver | None) -> str | None:
    """Resolve ``contig`` to a BAM header contig name, or None when absent."""
    if bam_resolver is None:
        return contig
    return resolve_reference_contig(bam_resolver, contig).resolved_name


def observation_to_allele_read(obs_key: str, obs: dict[str, Any]) -> AlleleRead:
    """Project an SV observation record to an immutable supporting-read identity proxy."""
    identity = obs.get("identity") or ("", obs_key, 0)
    rg = identity[0] or ""
    if isinstance(rg, list):
        rg = tuple(rg)
    qname = str(identity[1]) if len(identity) > 1 and identity[1] is not None else obs_key
    mate_bits = int(identity[2]) if len(identity) > 2 and identity[2] is not None else 0
    seg_id = (rg, qname, mate_bits)
    return AlleleRead(
        prefix="",
        allele="",
        suffix="",
        name=qname,
        source_alignments=((seg_id, (obs_key,)),),
    )


def witness_reads_from_path(
    path: dict[str, Any],
    observations: dict[str, Any],
    *,
    include_retained_introns: bool = False,
) -> list[AlleleRead]:
    """Collect deduplicated supporting read proxies for an SV RNA path."""
    obs_keys: list[str] = []
    seen_keys: set[str] = set()
    allowed_relations = (
        set(EVENT_LINKED_RELATIONS) | set(RETAINED_INTRON_RELATIONS)
        if include_retained_introns
        else set(EVENT_LINKED_RELATIONS)
    )
    for junction in path.get("junctions") or ():
        if junction.get("relation") in allowed_relations:
            for key in junction.get("direct_observations") or ():
                if key not in seen_keys:
                    seen_keys.add(key)
                    obs_keys.append(key)
    for key in (path.get("sequence_evidence") or {}).get("voting_observations") or ():
        if key not in seen_keys:
            seen_keys.add(key)
            obs_keys.append(key)
    return [
        observation_to_allele_read(key, observations[key])
        for key in obs_keys
        if key in observations
    ]


def resolve_transcripts(transcript_ids, genome) -> tuple[Any, ...]:
    """Resolve Ensembl transcript IDs against ``genome``, deduplicating version suffixes."""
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


def sv_variant_for_result(record: SVSourceRecord, genome, resolver: ContigResolver):
    """Return a genome-bound StructuralVariant for ``IsovarResult`` and ``DataFrameBuilder``."""
    try:
        return record.for_annotation(genome, resolver)
    except Exception:
        return record.variant


def top_sv_effect(
    variant,
    transcript_id_whitelist=None,
    *,
    literal_fallback=None,
    germline=None,
    precomputed_effects=None,
    dna_annotation_options=None,
):
    """Select the highest-priority Varcode effect for an SV or bounded literal fallback."""
    opts = (
        DNAAnnotationOptions.coerce(dna_annotation_options)
        if dna_annotation_options is not None
        else None
    )
    raise_on_error = opts.raise_on_error if opts is not None else None
    has_custom_opts = opts is not None and (
        opts.extra_orfs is not None
        or opts.annotator is not None
        or opts.raise_on_error is not None
    )
    effect = None
    try:
        if precomputed_effects is not None:
            effects = precomputed_effects.effects_for_variant(variant)
        elif (has_custom_opts or germline is not None) and isinstance(
            variant, (Variant, StructuralVariant)
        ):
            effect_kwargs = (
                opts.to_effect_kwargs(germline=germline)
                if opts is not None
                else {"germline": germline}
            )
            effects = VariantCollection([variant]).effects(**effect_kwargs)
        else:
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
        if raise_on_error is True:
            raise
        effect = None
    if literal_fallback is not None and (
        effect is None or getattr(effect, "mutant_protein_sequence", None) is None
    ):
        try:
            literal_kwargs = {}
            if opts is not None:
                literal_kwargs = {
                    "extra_orfs": opts.extra_orfs,
                    "annotator": opts.annotator,
                    "raise_on_error": opts.raise_on_error,
                }
            literal_effect = top_varcode_effect(
                variant=literal_fallback,
                transcript_id_whitelist=transcript_id_whitelist,
                germline=germline,
                precomputed_effects=precomputed_effects,
                **literal_kwargs,
            )
            if literal_effect is not None:
                return literal_effect
        except Exception:
            if raise_on_error is True:
                raise
    return effect


def annotated_sv_translations(
    path: dict[str, Any],
    path_reads: Sequence[AlleleRead],
    event_id: str,
    view_id: str,
    genome,
    include_retained_introns: bool,
):
    """Yield annotated ``SVTranslation`` objects from a mapped or rescued SV RNA path."""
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
        # Never clamp an immediate junction stop backwards onto the final
        # wild-type amino acid (#1062).
        raw_mut_start = max(0, (min(departures) - t_start) // 3) if departures else 0
        mut_start = min(raw_mut_start, len(aa))
        contains_mutation = mut_start < len(aa)
        transcripts = resolve_transcripts(tr.get("transcript_ids"), genome)
        yield SVTranslation(
            amino_acids=aa,
            contains_mutation=contains_mutation,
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
                and fe.get("departure") is not None
                and path_reads
            ],
            source_kind=path.get("source_kind")
            or ("sv_rna_annotated" if is_event_linked else "sv_rna_retained_intron"),
        )


def limit_sv_proteins(ranked: list[ProteinSequence], limit: int) -> list[ProteinSequence]:
    """Reserve the leader and distinct supported reading frames, then fill in rank order."""
    return limit_protein_sequences(ranked, limit)


def group_and_rank_sv_proteins(
    sv_translations: list[SVTranslation],
    max_protein_sequences: int,
) -> list[ProteinSequence]:
    """Group equivalent SV translations into ranked, frame-diverse ``ProteinSequence`` objects."""
    protein_sequences = group_equivalent_translations(sv_translations)
    protein_sequences.sort(
        key=lambda p: (
            -p.num_supporting_fragments,
            -p.num_supporting_reads,
            -len(p.amino_acids),
            p.amino_acids,
        )
    )
    return limit_protein_sequences(protein_sequences, max_protein_sequences)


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
                    rd = observation_to_allele_read(ok, observations[ok])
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
    nomination: VariantNomination,
    variant,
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
    precomputed_tail_report: tuple[UnmappedRescueReport, int] | None = None,
):
    """Attempt local allele assembly (plus optional unmapped insertion rescue) for a bounded indel."""
    geometry = nomination.geometry
    assert geometry is not None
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
            ins_targets = insertion_rescue_targets(
                literal_variant,
                geometry.literal_insertion_sequence,
                record_id=nomination.record_id,
                bam_contig=bam_c,
                transcript_id_whitelist=transcript_id_whitelist,
            )
            rescued_ins, literal_rescue_reports = run_unmapped_rescue_for_targets(
                alignment_file,
                ins_targets,
                rescue_unmapped_oea=rescue_unmapped_oea,
                rescue_unmapped_tail=rescue_unmapped_tail,
                precomputed_tail_report=precomputed_tail_report,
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
                    converted = rescued_insertion_to_allele_read(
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
            nomination.record_id,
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
        event_id=nomination.record_id,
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


_ADAPTED_REFERENCE_CACHE: WeakKeyDictionary[FusionReference, dict[str, FusionReference]] = WeakKeyDictionary()


def adapt_prepared_references(
    prepared_references,
    bam_resolver: ContigResolver | None,
    transcript_id_whitelist=None,
) -> list[FusionReference]:
    """Resolve prepared reference transcript contigs to BAM header names once per event."""
    refs: list[FusionReference] = []
    contig_cache: dict[str, str | None] = {}
    for model in prepared_references:
        if transcript_id_whitelist is not None and model.transcript_id not in transcript_id_whitelist:
            continue
        model_contig = model.contig
        if model_contig in contig_cache:
            bam_contig = contig_cache[model_contig]
        else:
            bam_contig = resolve_bam_contig(model_contig, bam_resolver)
            contig_cache[model_contig] = bam_contig
        if bam_contig is None:
            continue
        if bam_contig == model_contig:
            refs.append(model)
            continue
        by_contig = _ADAPTED_REFERENCE_CACHE.get(model)
        if by_contig is not None:
            cached = by_contig.get(bam_contig)
            if cached is not None:
                refs.append(cached)
                continue
        else:
            by_contig = {}
            _ADAPTED_REFERENCE_CACHE[model] = by_contig
        adapted = FusionReference(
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
        by_contig[bam_contig] = adapted
        refs.append(adapted)
    return refs


def reconstruct_nomination(
    nomination: VariantNomination,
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
    rescue_unmapped_oea=True,
    rescue_unmapped_tail=False,
    local_evidence=None,
    prepared=None,
    precomputed_literal_tail: tuple[UnmappedRescueReport, int] | None = None,
    precomputed_junction_tail: tuple[UnmappedRescueReport, int] | None = None,
):
    """Run bounded local/breakpoint RNA reconstruction for one :class:`VariantNomination`.

    Returns
    -------
    tuple[StructuralVariant, ReadEvidence, list[ProteinSequence], dict]
        Annotated structural variant, event-linked ``ReadEvidence``, ranked
        ``ProteinSequence`` list, and full ``sv_rna_result`` summary dict.
    """
    from .sample_manifest import PooledAlignmentFiles

    record = nomination.structural_record
    geometry = nomination.geometry
    if record is None or geometry is None:
        raise ValueError(f"Nomination {nomination.record_id!r} has no actionable junction geometry")

    annotation = annotation_label(genome)
    variant = sv_variant_for_result(record, genome, resolver)
    pooled = isinstance(alignment_file, PooledAlignmentFiles)
    if pooled and variant.sv_type != "DEL":
        raise ValueError("Pooled SV reconstruction currently supports deletions only")

    literal_read_evidence = local_evidence
    literal_rescue_reports = None
    literal_variant = nomination.resolve_local_variant(genome, resolver)
    if literal_variant is not None:
        literal_read_evidence, literal_rescue_reports, assembled = reconstruct_literal_sv_allele(
            nomination,
            variant,
            literal_variant,
            alignment_file,
            genome=genome,
            read_collector=read_collector,
            protein_sequence_creator=protein_sequence_creator,
            transcript_id_whitelist=transcript_id_whitelist,
            rescue_unmapped_oea=rescue_unmapped_oea,
            rescue_unmapped_tail=rescue_unmapped_tail,
            local_evidence=local_evidence,
            precomputed_tail_report=precomputed_literal_tail,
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
    if prepared is None:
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
    use_exon_clips = bool(
        exon_anchored_clips
        and getattr(read_collector, "soft_clips", "none") != "none"
    )

    results_by_view = {}
    exploratory_exports = []
    sv_translations: list[SVTranslation] = []
    all_event_reads: OrderedDict[tuple, AlleleRead] = OrderedDict()
    sv_rescue_targets: list[RescueTarget] = []
    covered_oea_windows: dict[str, list[tuple[int, int]]] = {}
    cached_oea_reads: dict[Any, Any] = {}
    regional_covered_loci: set[frozenset] = set()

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

        # Regional novel junctions and retained introns are locus-wide, not
        # orientation-specific; seed them once per breakpoint locus set instead
        # of repeating all regional paths on both forward and reverse views (#1068).
        loci_sig = frozenset(regions) | frozenset(
            (bp.contig, bp.position) for bp in (donor, acceptor) if bp is not None
        )
        view_include_regional = include_regional_candidates and (loci_sig not in regional_covered_loci)
        view_include_retained = include_retained_introns and (loci_sig not in regional_covered_loci)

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
                max_records=max_records,
                max_queries=max_queries,
                max_paths=max_paths,
                include_regional_candidates=view_include_regional,
                include_retained_introns=view_include_retained,
                exon_anchored_clips=use_exon_clips,
                budget=budget,
            )
        except SVBudgetExceeded as error:
            return unassessed(error)
        regional_covered_loci.add(loci_sig)
        results_by_view[view.view_id] = res
        if rescue_unmapped_oea:
            cs = budget.completed_search
            if (
                cs is not None
                and cs.bam is alignment_file
                and "record_limit" not in cs.audit.get("limitations", ())
            ):
                for row in cs.audit.get("region_queries", ()):
                    if row.get("complete"):
                        c_name = row["contig"]
                        covered_oea_windows[c_name] = merge_intervals(
                            covered_oea_windows.get(c_name, [])
                            + [(int(row["start"]), int(row["end"]))]
                        )
                for r_key, r_obj in cs.records.items():
                    if (
                        r_obj.is_unmapped
                        and not r_obj.is_qcfail
                        and not (r_obj.is_paired and r_obj.mate_is_unmapped)
                    ):
                        cached_oea_reads.setdefault(r_key, r_obj)
        if rescue_unmapped_oea or rescue_unmapped_tail:
            sv_rescue_targets.extend(
                sv_junction_rescue_targets(
                    record_id=record.record_id,
                    view_id=view.view_id,
                    donor=donor,
                    acceptor=acceptor,
                    refs=refs,
                    inserted_sequence=view.inserted_sequence,
                )
            )
        observations = res.get("observations") or {}

        for path in res.get("paths") or ():
            path_reads = witness_reads_from_path(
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
                annotated_sv_translations(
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
            rescued_sv, junction_reports = run_unmapped_rescue_for_targets(
                alignment_file,
                sv_rescue_targets,
                rescue_unmapped_oea=rescue_unmapped_oea,
                rescue_unmapped_tail=rescue_unmapped_tail,
                budget=budget,
                preloaded_oea_reads=list(cached_oea_reads.values()) if covered_oea_windows else None,
                covered_oea_windows=covered_oea_windows if covered_oea_windows else None,
                precomputed_tail_report=precomputed_junction_tail,
            )
        except SVBudgetExceeded as error:
            return unassessed(error)
        if junction_reports is not None:
            sv_rescue_reports = junction_reports
        try:
            for view_id, path, reads in rescued_junction_paths(
                rescued_sv, sv_rescue_targets, refs, all_event_reads, budget, max_paths
            ):
                results_by_view[view_id].setdefault("rescued_paths", []).append(path)
                sv_translations.extend(
                    annotated_sv_translations(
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


_SV_WORKER_STATE: dict[str, Any] = {}


def sv_nomination_priority_key(index: int, nomination: VariantNomination) -> tuple[int, int, int, int, int]:
    """Order heavier SV nominations first for dynamic work-stealing dispatch (#972)."""
    geometry = nomination.geometry
    if geometry is None:
        return (0, 0, 0, 0, index)
    n_junctions = len(geometry.junctions)
    interchromosomal = any(
        first.contig != second.contig for first, second in geometry.junctions
    )
    n_single = len(geometry.single_breakends)
    has_literal_ins = bool(geometry.literal_insertion_sequence)
    return (
        -n_junctions,
        -int(interchromosomal),
        -n_single,
        -int(has_literal_ins),
        index,
    )


def close_sv_nomination_worker() -> None:
    """Close any open BAM/CRAM handle held by an SV reconstruction worker process."""
    stack = _SV_WORKER_STATE.pop("stack", None)
    _SV_WORKER_STATE.clear()
    if stack is not None:
        stack.close()


def init_sv_nomination_worker(config) -> None:
    """Initialize persistent BAM/CRAM handle and contig resolver once per SV worker (#972)."""
    close_sv_nomination_worker()
    (
        alignment_spec,
        reference_filename,
        genome,
        transcript_id_whitelist,
        read_collector,
        protein_sequence_creator,
        sample_id,
        source,
        sv_options,
    ) = config

    stack = ExitStack()
    aln = open_worker_alignment(
        alignment_spec,
        stack=stack,
        reference_filename=reference_filename,
        threads=1,
    )
    resolver = ContigResolver(genome.contigs(), reference_name=genome.reference_name)
    _SV_WORKER_STATE.update(
        stack=stack,
        alignment=aln,
        genome=genome,
        resolver=resolver,
        transcript_id_whitelist=transcript_id_whitelist,
        read_collector=read_collector,
        protein_sequence_creator=protein_sequence_creator,
        sample_id=sample_id,
        source=source,
        sv_options=sv_options,
    )
    atexit.register(close_sv_nomination_worker)


def reconstruct_sv_nomination_in_worker(task):
    """Run ``reconstruct_nomination`` for one nomination inside a persistent SV worker (#972, #1036)."""
    orig_idx, nomination, local_ev, precomputed_literal_tail, precomputed_junction_tail = task
    state = _SV_WORKER_STATE
    rebind_unpickled_genome(nomination, state["genome"])
    variant, read_evidence, protein_sequences, sv_rna_summary = reconstruct_nomination(
        nomination,
        state["alignment"],
        genome=state["genome"],
        resolver=state["resolver"],
        read_collector=state["read_collector"],
        protein_sequence_creator=state["protein_sequence_creator"],
        transcript_id_whitelist=state["transcript_id_whitelist"],
        sample_id=state["sample_id"],
        source=state["source"],
        local_evidence=local_ev,
        precomputed_literal_tail=precomputed_literal_tail,
        precomputed_junction_tail=precomputed_junction_tail,
        **state["sv_options"],
    )
    reused_local = local_ev is not None and read_evidence is local_ev
    return (
        orig_idx,
        variant,
        None if reused_local else read_evidence,
        protein_sequences,
        sv_rna_summary,
        reused_local,
    )


def precompute_shared_unmapped_tail_rescue(
    nominations: Sequence[VariantNomination],
    alignment_file,
    *,
    genome,
    resolver: ContigResolver,
    transcript_id_whitelist=None,
    sv_options: dict[str, Any],
) -> tuple[dict[tuple[int, str], tuple[UnmappedRescueReport, int]], dict[int, Any]]:
    """Scan ``bam.fetch('*')`` once across all nominations before per-event SV reconstruction (#1027)."""
    from .sample_manifest import PooledAlignmentFiles

    if len(nominations) <= 1 or isinstance(alignment_file, PooledAlignmentFiles):
        return {}, {}

    bam_resolver = build_bam_contig_resolver(alignment_file, genome)
    annotation = annotation_label(genome)
    annotation_flank = sv_options.get("annotation_flank", SV_ANNOTATION_FLANK)
    region_flank = sv_options.get("region_flank", SV_BREAKPOINT_WINDOW)
    target_groups: dict[tuple[int, str], list[RescueTarget]] = {}
    prepared_by_idx: dict[int, Any] = {}

    for idx, nomination in enumerate(nominations):
        record = nomination.structural_record
        geometry = nomination.geometry
        if record is None or geometry is None:
            continue
        literal_variant = nomination.resolve_local_variant(genome, resolver)
        if (
            literal_variant is not None
            and geometry.literal_insertion_sequence
            and bam_resolver is not None
        ):
            bam_c = resolve_bam_contig(literal_variant.contig, bam_resolver) or literal_variant.contig
            ins_targets = insertion_rescue_targets(
                literal_variant,
                geometry.literal_insertion_sequence,
                record_id=nomination.record_id,
                bam_contig=bam_c,
                transcript_id_whitelist=transcript_id_whitelist,
            )
            if ins_targets:
                target_groups[(idx, "literal")] = ins_targets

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
        prepared_by_idx[idx] = prepared
        refs = adapt_prepared_references(prepared.references, bam_resolver, transcript_id_whitelist)
        junc_targets: list[RescueTarget] = []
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
            junc_targets.extend(
                sv_junction_rescue_targets(
                    record_id=record.record_id,
                    view_id=view.view_id,
                    donor=donor,
                    acceptor=acceptor,
                    refs=refs,
                    inserted_sequence=view.inserted_sequence,
                )
            )
        if junc_targets:
            target_groups[(idx, "junction")] = junc_targets

    if not target_groups:
        return {}, prepared_by_idx

    has_literal_targets = any(kind == "literal" for _idx, kind in target_groups)
    max_scan = None if has_literal_targets else sv_options.get("max_scanned_records", SV_MAX_SCANNED_RECORDS)
    try:
        reports_by_group, total_iterated = rescue_unmapped_tail_by_group(
            alignment_file,
            target_groups,
            max_unmapped_records=max_scan,
        )
    except Exception as error:
        logger.debug("Shared Tier 2 unmapped-tail rescue pre-pass skipped: %s", error)
        return {}, prepared_by_idx
    return (
        {key: (report, total_iterated) for key, report in reports_by_group.items()},
        prepared_by_idx,
    )


def _canonical_breakend(end, resolver: ContigResolver) -> tuple[str, int, str | None]:
    resolved = resolve_reference_contig(resolver, end.contig).resolved_name or end.contig
    return (resolved, int(end.position), end.keeps)


def _junction_inserted_dna(variant, first, second) -> str:
    get_ins = getattr(variant, "junction_inserted_sequence", None)
    if not callable(get_ins):
        return ""
    try:
        raw = get_ins((first, second))
    except (TypeError, ValueError):
        return ""
    return raw.upper() if isinstance(raw, str) and raw else ""


def canonical_sv_geometry_key(
    nomination: VariantNomination,
    genome,
    resolver: ContigResolver,
) -> tuple | None:
    """Return an orientation-invariant key for deduplicating reciprocal SV nominations (#1068).

    Pure structural nominations (such as reciprocal ``BND`` breakend pairs
    ``MATEID``-linked across two VCF rows) evaluate both forward and reverse
    orientations in ``prepare_sv_source_record``; grouping by canonical
    unordered breakend pairs (including orientation-matched inserted bases)
    lets us reconstruct once and project results onto every reciprocal mate.
    """
    if nomination.from_literal or nomination.local_variant is not None:
        return None
    record = nomination.structural_record
    geometry = nomination.geometry
    if record is None or geometry is None or geometry.literal_insertion_sequence is not None:
        return None
    if nomination.resolve_local_variant(genome, resolver) is not None:
        return None
    canon_junctions_list = []
    for first, second in geometry.junctions:
        fwd_ins = _junction_inserted_dna(record.variant, first, second)
        rev_ins = reverse_complement_dna(fwd_ins) if fwd_ins else ""
        a = _canonical_breakend(first, resolver)
        b = _canonical_breakend(second, resolver)
        canon_junctions_list.append(min((a, b, fwd_ins), (b, a, rev_ins)))
    canon_junctions = tuple(sorted(canon_junctions_list))
    canon_singles = tuple(
        sorted(_canonical_breakend(end, resolver) for end in geometry.single_breakends)
    )
    is_deletion = getattr(record.variant, "sv_type", None) == "DEL"
    return (
        is_deletion,
        canon_junctions,
        canon_singles,
        tuple(sorted(set(geometry.limitations))),
    )


def _oriented_view_signatures(nomination: VariantNomination, resolver: ContigResolver) -> list[tuple[str, tuple]]:
    """Return ordered ``(view_id, normalized_donor_acceptor_key)`` pairs for a nomination."""
    geometry = nomination.geometry
    assert geometry is not None
    record = nomination.structural_record

    def norm_bp(end, is_donor: bool):
        bp = breakend_to_fusion_breakpoint(end, is_donor)
        resolved = resolve_reference_contig(resolver, bp.contig).resolved_name or bp.contig
        return (resolved, bp.position, bp.strand)

    sigs: list[tuple[str, tuple]] = []
    for index, (first, second) in enumerate(geometry.junctions, 1):
        fwd_ins = _junction_inserted_dna(record.variant, first, second) if record is not None else ""
        rev_ins = reverse_complement_dna(fwd_ins) if fwd_ins else ""
        for orientation, (left, right), ins in (
            ("forward", (first, second), fwd_ins),
            ("reverse", (second, first), rev_ins),
        ):
            sigs.append((f"{index}-{orientation}", (norm_bp(left, True), norm_bp(right, False), ins)))
    for index, end in enumerate(geometry.single_breakends, 1):
        sigs.append((f"single-{index}-donor", (norm_bp(end, True), None, "")))
        sigs.append((f"single-{index}-acceptor", (None, norm_bp(end, False), "")))
    return sigs


def sv_view_id_mapping(
    representative: VariantNomination,
    mate: VariantNomination,
    resolver: ContigResolver,
) -> tuple[dict[str, str], list[str]]:
    """Map representative view IDs onto a reciprocal mate's view IDs and order."""
    rep_by_sig: dict[tuple, list[str]] = defaultdict(list)
    for vid, sig in _oriented_view_signatures(representative, resolver):
        rep_by_sig[sig].append(vid)
    rep_to_mate: dict[str, str] = {}
    mate_order: list[str] = []
    for mate_vid, sig in _oriented_view_signatures(mate, resolver):
        mate_order.append(mate_vid)
        rep_vids = rep_by_sig.get(sig)
        if rep_vids:
            rep_to_mate[rep_vids.pop(0)] = mate_vid
    return rep_to_mate, mate_order


def adapt_sv_reconstruction_for_mate(
    rep_nomination: VariantNomination,
    rep_result: tuple[Any, ReadEvidence, list[ProteinSequence], dict[str, Any]],
    mate_nomination: VariantNomination,
    *,
    genome,
    resolver: ContigResolver,
) -> tuple[Any, ReadEvidence, list[ProteinSequence], dict[str, Any]]:
    """Project a deduplicated SV RNA reconstruction onto its reciprocal breakend mate."""
    _rep_variant, rep_read_evidence, rep_proteins, rep_summary = rep_result
    mate_record = mate_nomination.structural_record
    assert mate_record is not None
    mate_variant = sv_variant_for_result(mate_record, genome, resolver)
    mate_id = mate_record.record_id
    mate_sv_type = getattr(mate_variant, "sv_type", None)
    rep_to_mate, mate_order = sv_view_id_mapping(rep_nomination, mate_nomination, resolver)

    mate_read_evidence = ReadEvidence(
        trimmed_base1_start=getattr(mate_variant, "start", 0),
        trimmed_ref=getattr(mate_variant, "ref", "") or "",
        trimmed_alt=getattr(mate_variant, "alt", "") or "",
        ref_reads=rep_read_evidence.ref_reads,
        alt_reads=rep_read_evidence.alt_reads,
        other_reads=rep_read_evidence.other_reads,
    )

    mate_proteins: list[ProteinSequence] = []
    for protein in rep_proteins:
        cloned_translations = []
        for tr in protein.translations:
            if isinstance(tr, SVTranslation):
                new_vid = rep_to_mate.get(tr.view_id, tr.view_id)
                new_rf = [
                    (rep_to_mate.get(vid, vid), phase, table)
                    for vid, phase, table in tr.reading_frame_keys
                ]
                cloned_translations.append(
                    SVTranslation(
                        amino_acids=tr.amino_acids,
                        contains_mutation=tr.contains_mutation,
                        mutation_start_idx=tr.mutation_start_idx,
                        mutation_end_idx=tr.mutation_end_idx,
                        ends_with_stop_codon=tr.ends_with_stop_codon,
                        frameshift=tr.frameshift,
                        cdna_sequence=tr.cdna_sequence,
                        reads=tr.reads,
                        reference_context=tr.reference_context,
                        event_id=mate_id,
                        view_id=new_vid,
                        path_id=tr.path_id,
                        departure_relations=tr.departure_relations,
                        source_kind=tr.source_kind,
                        reading_frame_keys=new_rf,
                    )
                )
            else:
                cloned_translations.append(tr)
        mate_proteins.append(ProteinSequence.from_translations(cloned_translations))

    mate_summary = deepcopy(rep_summary)
    mate_summary["event_id"] = mate_id
    mate_summary["sv_type"] = mate_sv_type
    order_index = {vid: pos for pos, vid in enumerate(mate_order)}
    views = mate_summary.get("views")
    if isinstance(views, list) and views:
        remapped_views = []
        for view in views:
            prov = view.get("event_provenance")
            old_vid = (
                prov.get("view_id")
                if isinstance(prov, dict) and prov.get("view_id")
                else str(view.get("event_id", "")).rsplit(":", 1)[-1]
            )
            new_vid = rep_to_mate.get(old_vid, old_vid)
            view["event_id"] = f"{mate_id}:{new_vid}"
            if isinstance(prov, dict):
                prov["record_id"] = mate_id
                prov["view_id"] = new_vid
                prov["sv_type"] = mate_sv_type
            remapped_views.append((order_index.get(new_vid, len(order_index)), view))
        remapped_views.sort(key=lambda item: item[0])
        mate_summary["views"] = [view for _, view in remapped_views]
    exploratory = mate_summary.get("exploratory_orfs")
    if isinstance(exploratory, list):
        for exp in exploratory:
            if isinstance(exp, dict) and isinstance(exp.get("event_id"), str):
                old_vid = exp["event_id"].rsplit(":", 1)[-1]
                new_vid = rep_to_mate.get(old_vid, old_vid)
                exp["event_id"] = f"{mate_id}:{new_vid}"
    return mate_variant, mate_read_evidence, mate_proteins, mate_summary


def iter_nomination_reconstructions(
    nominations: Sequence[VariantNomination],
    alignment_file,
    *,
    genome,
    transcript_id_whitelist=None,
    read_collector=None,
    protein_sequence_creator=None,
    sample_id="sample",
    source="rna",
    sv_options=None,
    local_evidence=None,
    num_workers: int = 1,
    alignment_spec=None,
    reference_filename=None,
    executor=None,
    executor_task_fn=None,
):
    """Yield reconstruction outputs for each junction-capable ``VariantNomination``."""
    if isinstance(num_workers, bool) or not isinstance(num_workers, int) or num_workers < 1:
        raise ValueError(f"num_workers must be a positive integer, got {num_workers!r}")
    if not nominations:
        return
    if genome is None:
        raise ValueError(
            "SV RNA reconstruction requires a genome (pass --genome or variants with a genome)."
        )

    collector = ReadCollector() if read_collector is None else read_collector
    creator = (
        ProteinSequenceCreator()
        if protein_sequence_creator is None
        else protein_sequence_creator
    )
    opts = dict(sv_options or {})
    local_map = local_evidence or {}
    resolver = ContigResolver(genome.contigs(), reference_name=genome.reference_name)

    # Deduplicate reciprocal pure-SV nominations (e.g. MATEID-linked BND pairs)
    # so identical unordered breakend geometries are reconstructed once (#1068).
    rep_index_by_key: dict[tuple, int] = {}
    unique_orig_indices: list[int] = []
    duplicate_to_rep_slot: dict[int, int] = {}
    for orig_idx, nomination in enumerate(nominations):
        geom_key = canonical_sv_geometry_key(nomination, genome, resolver)
        if geom_key is not None and geom_key in rep_index_by_key:
            duplicate_to_rep_slot[orig_idx] = rep_index_by_key[geom_key]
        else:
            slot = len(unique_orig_indices)
            unique_orig_indices.append(orig_idx)
            if geom_key is not None:
                rep_index_by_key[geom_key] = slot

    unique_nominations = [nominations[idx] for idx in unique_orig_indices]

    precomputed_tail: dict[tuple[int, str], tuple[UnmappedRescueReport, int]] = {}
    prepared_by_slot: dict[int, Any] = {}
    if opts.get("rescue_unmapped_tail", False) and len(unique_nominations) > 1:
        precomputed_tail, prepared_by_slot = precompute_shared_unmapped_tail_rescue(
            unique_nominations,
            alignment_file,
            genome=genome,
            resolver=resolver,
            transcript_id_whitelist=transcript_id_whitelist,
            sv_options=opts,
        )

    slot_by_orig_idx = {orig_idx: slot for slot, orig_idx in enumerate(unique_orig_indices)}
    reconstructed_by_slot: dict[int, tuple[Any, Any, list[ProteinSequence], dict[str, Any]]] = {}

    def _emit_ordered():
        for orig_idx, nomination in enumerate(nominations):
            rep_slot = duplicate_to_rep_slot.get(orig_idx)
            if rep_slot is None:
                slot = slot_by_orig_idx[orig_idx]
                variant, read_evidence, protein_sequences, sv_rna_summary = reconstructed_by_slot[slot]
            else:
                rep_nomination = unique_nominations[rep_slot]
                variant, read_evidence, protein_sequences, sv_rna_summary = adapt_sv_reconstruction_for_mate(
                    rep_nomination,
                    reconstructed_by_slot[rep_slot],
                    nomination,
                    genome=genome,
                    resolver=resolver,
                )
            yield nomination, variant, read_evidence, protein_sequences, sv_rna_summary, creator

    # Fast path 1: reuse an already-warm worker pool owned by ``run_isovar`` (#1069).
    if executor is not None and executor_task_fn is not None and len(unique_nominations) > 1:
        shared_tasks = [
            (
                slot,
                nomination,
                local_map.get(nomination.local_variant),
                precomputed_tail.get((slot, "literal")),
                precomputed_tail.get((slot, "junction")),
                sample_id,
                source,
                opts,
            )
            for slot, nomination in enumerate(unique_nominations)
        ]
        try:
            pickle.dumps(shared_tasks[0])
        except (pickle.PicklingError, TypeError, AttributeError) as error:
            logger.warning(
                "Falling back to serial SV RNA reconstruction because inputs are not picklable: %s",
                error,
            )
        else:
            from .main import adaptive_worker_budget

            dispatched = sorted(
                shared_tasks,
                key=lambda item: sv_nomination_priority_key(item[0], item[1]),
            )
            completed = run_adaptive_pool_tasks(
                executor,
                executor_task_fn,
                dispatched,
                max_workers=max(1, num_workers),
                budget_fn=adaptive_worker_budget,
            )
            for slot, variant, read_evidence, protein_sequences, sv_rna_summary, reused_local in completed:
                nomination = unique_nominations[slot]
                rebind_unpickled_genome((variant, protein_sequences, sv_rna_summary), genome)
                if variant == nomination.variant:
                    variant = nomination.variant
                elif nomination.local_variant is not None and variant == nomination.local_variant:
                    variant = nomination.local_variant
                if reused_local:
                    read_evidence = local_map.get(nomination.local_variant)
                reconstructed_by_slot[slot] = (variant, read_evidence, protein_sequences, sv_rna_summary)
            yield from _emit_ordered()
            return

    worker_spec = (
        alignment_spec
        if alignment_spec is not None
        else (resolve_worker_alignment_spec(alignment_file) if num_workers > 1 else None)
    )
    if num_workers > 1 and len(unique_nominations) > 1 and worker_spec is not None:
        from .main import adaptive_worker_budget
        from .sample_manifest import SampleGroup

        requested = min(num_workers, len(unique_nominations))
        workers = adaptive_worker_budget(requested)
        if workers < requested:
            detail = worker_budget_decision(requested).describe_reduction()
            logger.warning(
                "Reducing SV RNA workers from %d to %d due to system strain (%s).",
                requested,
                workers,
                detail,
            )
        if workers > 1:
            effective_ref = reference_filename
            if effective_ref is None:
                if isinstance(worker_spec, SampleGroup):
                    for lib in worker_spec.libraries:
                        if lib.path is not None:
                            candidate = resolve_cram_reference(lib.path, genome=genome)
                            if candidate is not None:
                                effective_ref = candidate
                                break
                else:
                    effective_ref = resolve_cram_reference(worker_spec, genome=genome)

            worker_config = (
                worker_spec,
                effective_ref,
                genome,
                transcript_id_whitelist,
                collector,
                creator,
                sample_id,
                source,
                opts,
            )
            tasks = [
                (
                    slot,
                    nomination,
                    local_map.get(nomination.local_variant),
                    precomputed_tail.get((slot, "literal")),
                    precomputed_tail.get((slot, "junction")),
                )
                for slot, nomination in enumerate(unique_nominations)
            ]
            try:
                pickle.dumps((worker_config, tasks[0]))
            except (pickle.PicklingError, TypeError, AttributeError) as error:
                logger.warning(
                    "Falling back to num_workers=1 for SV RNA reconstruction because inputs "
                    "are not picklable: %s",
                    error,
                )
            else:
                dispatched = sorted(
                    tasks,
                    key=lambda item: sv_nomination_priority_key(item[0], item[1]),
                )
                mp_context = multiprocessing.get_context("spawn")
                with ProcessPoolExecutor(
                    max_workers=workers,
                    mp_context=mp_context,
                    initializer=init_sv_nomination_worker,
                    initargs=(worker_config,),
                ) as pool:
                    completed = run_adaptive_pool_tasks(
                        pool,
                        reconstruct_sv_nomination_in_worker,
                        dispatched,
                        max_workers=workers,
                        budget_fn=adaptive_worker_budget,
                    )
                for (
                    slot,
                    variant,
                    read_evidence,
                    protein_sequences,
                    sv_rna_summary,
                    reused_local,
                ) in completed:
                    nomination = unique_nominations[slot]
                    rebind_unpickled_genome(
                        (variant, protein_sequences, sv_rna_summary), genome
                    )
                    if variant == nomination.variant:
                        variant = nomination.variant
                    elif nomination.local_variant is not None and variant == nomination.local_variant:
                        variant = nomination.local_variant
                    if reused_local:
                        read_evidence = local_map.get(nomination.local_variant)
                    reconstructed_by_slot[slot] = (variant, read_evidence, protein_sequences, sv_rna_summary)
                yield from _emit_ordered()
                return

    for slot, nomination in enumerate(unique_nominations):
        reconstructed_by_slot[slot] = reconstruct_nomination(
            nomination,
            alignment_file,
            genome=genome,
            resolver=resolver,
            read_collector=collector,
            protein_sequence_creator=creator,
            transcript_id_whitelist=transcript_id_whitelist,
            sample_id=sample_id,
            source=source,
            local_evidence=local_map.get(nomination.local_variant),
            prepared=prepared_by_slot.get(slot),
            precomputed_literal_tail=precomputed_tail.get((slot, "literal")),
            precomputed_junction_tail=precomputed_tail.get((slot, "junction")),
            **opts,
        )
    yield from _emit_ordered()


def run_nomination_junctions(
    nominations: Sequence[VariantNomination],
    alignment_file,
    *,
    genome,
    transcript_id_whitelist=None,
    read_collector=None,
    protein_sequence_creator=None,
    filter_thresholds=None,
    filter_flags=None,
    sample_id="sample",
    source="rna",
    sv_options=None,
    local_evidence=None,
    germline=None,
    precomputed_effects=None,
    dna_annotation_options=None,
    retain_varcode_effects=False,
    num_workers: int = 1,
    alignment_spec=None,
    reference_filename=None,
    executor=None,
    executor_task_fn=None,
) -> list[IsovarResult]:
    """Reconstruct junctions for pre-normalized :class:`VariantNomination` objects."""
    junction_thresholds = {
        key: value
        for key, value in (filter_thresholds or {}).items()
        if key in ("min_num_alt_reads", "min_num_alt_fragments")
    }
    results: list[IsovarResult] = []
    for nomination, variant, read_evidence, protein_sequences, sv_rna_summary, creator in iter_nomination_reconstructions(
        nominations,
        alignment_file,
        genome=genome,
        transcript_id_whitelist=transcript_id_whitelist,
        read_collector=read_collector,
        protein_sequence_creator=protein_sequence_creator,
        sample_id=sample_id,
        source=source,
        sv_options=sv_options,
        local_evidence=local_evidence,
        num_workers=num_workers,
        alignment_spec=alignment_spec,
        reference_filename=reference_filename,
        executor=executor,
        executor_task_fn=executor_task_fn,
    ):
        literal_fallback = None
        if sv_rna_summary.get("resolution_mode") == "literal_alt_assembly":
            literal_fallback = protein_sequences[0].translations[0].reference_context.variant
        result_variant = (
            nomination.variant
            if nomination.from_literal
            else variant
        )
        predicted_effect = top_sv_effect(
            result_variant,
            transcript_id_whitelist=transcript_id_whitelist,
            literal_fallback=literal_fallback,
            germline=germline,
            precomputed_effects=precomputed_effects,
            dna_annotation_options=dna_annotation_options,
        )
        summary_with_thresholds = dict(sv_rna_summary, junction_thresholds=junction_thresholds)
        retained_effects = None
        if retain_varcode_effects and precomputed_effects is not None:
            retained_effects = precomputed_effects.effects_for_variant(result_variant)
        isovar_result = IsovarResult(
            variant=result_variant,
            predicted_effect=predicted_effect,
            read_evidence=read_evidence,
            sorted_protein_sequences=protein_sequences,
            protein_sequence_settings=creator.settings(),
            sv_rna_result=summary_with_thresholds,
            varcode_effects=retained_effects,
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


def iter_nomination_proteins(
    nominations: Sequence[VariantNomination],
    alignment_file,
    *,
    genome,
    transcript_id_whitelist=None,
    read_collector=None,
    protein_sequence_creator=None,
    sample_id="sample",
    source="rna",
    sv_options=None,
    num_workers: int = 1,
    alignment_spec=None,
    reference_filename=None,
):
    """Yield ``(variant, list[ProteinSequence])`` pairs for junction-capable nominations."""
    for nomination, variant, _read_evidence, protein_sequences, _summary, _creator in iter_nomination_reconstructions(
        nominations,
        alignment_file,
        genome=genome,
        transcript_id_whitelist=transcript_id_whitelist,
        read_collector=read_collector,
        protein_sequence_creator=protein_sequence_creator,
        sample_id=sample_id,
        source=source,
        sv_options=sv_options,
        num_workers=num_workers,
        alignment_spec=alignment_spec,
        reference_filename=reference_filename,
    ):
        yield (nomination.variant if nomination.from_literal else variant), protein_sequences


def run_sv_variants(
    sv_variants,
    alignment_file,
    *,
    genome=None,
    reference_name=None,
    sv_source_profile=DEFAULT_SV_SOURCE_PROFILE,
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
    num_workers: int = 1,
    reference_filename=None,
) -> list[IsovarResult]:
    """Reconstruct junctions and return one ``IsovarResult`` per resolved SV nomination."""
    nominations, resolved_genome = nominate_sv_inputs(
        sv_variants,
        genome=genome,
        reference_name=reference_name,
        sv_source_profile=sv_source_profile,
        record_ids=record_ids,
        record_info=record_info,
    )
    return run_nomination_junctions(
        nominations,
        alignment_file,
        genome=resolved_genome,
        transcript_id_whitelist=transcript_id_whitelist,
        read_collector=read_collector,
        protein_sequence_creator=protein_sequence_creator,
        filter_thresholds=filter_thresholds,
        filter_flags=filter_flags,
        sample_id=sample_id,
        source=source,
        sv_options=sv_options,
        local_evidence=local_evidence,
        num_workers=num_workers,
        reference_filename=reference_filename,
    )


def sv_protein_sequences_generator(
    sv_variants,
    alignment_file,
    *,
    genome=None,
    reference_name=None,
    sv_source_profile=DEFAULT_SV_SOURCE_PROFILE,
    transcript_id_whitelist=None,
    read_collector=None,
    protein_sequence_creator=None,
    sample_id="sample",
    source="rna",
    sv_options=None,
    record_ids=None,
    record_info=None,
    num_workers: int = 1,
    reference_filename=None,
):
    """Yield ``(variant, list[ProteinSequence])`` pairs for ``protein-sequences``."""
    nominations, resolved_genome = nominate_sv_inputs(
        sv_variants,
        genome=genome,
        reference_name=reference_name,
        sv_source_profile=sv_source_profile,
        record_ids=record_ids,
        record_info=record_info,
    )
    yield from iter_nomination_proteins(
        nominations,
        alignment_file,
        genome=resolved_genome,
        transcript_id_whitelist=transcript_id_whitelist,
        read_collector=read_collector,
        protein_sequence_creator=protein_sequence_creator,
        sample_id=sample_id,
        source=source,
        sv_options=sv_options,
        num_workers=num_workers,
        reference_filename=reference_filename,
    )
