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

from collections import OrderedDict
from collections.abc import Sequence
from functools import lru_cache
from typing import Any

from varcode import ContigResolver, StructuralVariant, Variant, VariantCollection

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
from .dna import reverse_complement_dna
from .dna_annotation import DNAAnnotationOptions
from .effect_prediction import top_varcode_effect
from .filtering import apply_filters
from .fusion import FusionBreakpoint, FusionReference
from .isovar_result import IsovarResult
from .logging import get_logger
from .nomination_runner import (
    adapt_sv_reconstruction_for_mate as adapt_sv_reconstruction_for_mate,
    canonical_sv_geometry_key as canonical_sv_geometry_key,
    iter_junction_reconstructions,
    precompute_shared_unmapped_tail_rescue as precompute_shared_unmapped_tail_rescue,
    sv_nomination_priority_key as sv_nomination_priority_key,
    sv_view_id_mapping as sv_view_id_mapping,
)
from .protein_sequence import ProteinSequence
from .protein_sequence_helpers import (
    group_equivalent_translations,
    limit_protein_sequences,
    sort_protein_sequences,
)
from .read_evidence import ReadEvidence
from .rescue_paths import (
    rescued_junction_paths,
    run_unmapped_rescue_for_targets,
    sv_junction_rescue_targets,
)
from .rna_path_geometry import merge_intervals
from .sv_rna import reconstruct_sv_rna
from .sv_rna_collection import PooledIndexedAlignments, SVBudgetExceeded, SVSearchBudget
from .sv_rna_orf_export import export_sv_rna_orfs
from .sv_rna_relations import EVENT_LINKED_RELATIONS, RETAINED_INTRON_RELATIONS
from .sv_source_preparation import prepare_sv_source_record
from .sv_sources import SVSourceRecord
from .translation import SVReferenceContext as SVReferenceContext, SVTranslation as SVTranslation
from .unmapped_rescue import RescueTarget, UnmappedRescueReport
from .variant_helpers import literal_indel_for_junction
from .variant_nomination import (
    VariantNomination,
    extract_vcf_record_ids as extract_vcf_record_ids,
    extract_vcf_record_info as extract_vcf_record_info,
    load_sv_source_records as load_sv_source_records,
    nominate_sv_inputs,
)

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


def junction_matches_literal_indel(
    junction: dict[str, Any],
    edit,
    *,
    allow_splice_ambiguous: bool = False,
) -> bool:
    """Return True when an observed SV RNA junction reproduces a bounded literal indel.

    Requires a directly supported, both-sides-placed ``breakpoint_junction``
    (or ``splice_ambiguous_event_junction`` when ``allow_splice_ambiguous=True``)
    whose observed deletion span and inserted sequence match ``edit`` exactly.
    Rejects unplaced soft clips (``breakpoint_clip_partner_unplaced``),
    zero-direct-fragment paths, wrong-length indels, and homopolymer sequence
    mismatches (#1155).
    """
    allowed = (
        ("breakpoint_junction", "splice_ambiguous_event_junction")
        if allow_splice_ambiguous
        else ("breakpoint_junction",)
    )
    if junction.get("relation") not in allowed:
        return False
    direct_fragments = int((junction.get("direct_support") or {}).get("fragments") or 0)
    if direct_fragments <= 0:
        return False
    left = junction.get("left")
    right = junction.get("right")
    if not left or not right or len(left) < 3 or len(right) < 3:
        return False
    if left[0] != right[0] or left[2] != right[2] or left[2] not in ("+", "-"):
        return False
    strand = left[2]
    left_pos = int(left[1])
    right_pos = int(right[1])
    obs_del = (right_pos - left_pos - 1) if strand == "+" else (left_pos - right_pos - 1)
    if obs_del < 0:
        return False
    raw_ins = (junction.get("unplaced_bases") or "").upper()
    obs_ins = raw_ins if strand == "+" else reverse_complement_dna(raw_ins)
    expected_del = edit.end0 - edit.start0
    expected_ins = (edit.alt or "").upper()
    if expected_del == 0:
        return obs_del == 0 and obs_ins == expected_ins
    if not expected_ins:
        return obs_del >= expected_del and (obs_del - len(obs_ins)) == expected_del
    if (len(obs_ins) - obs_del) != (len(expected_ins) - expected_del):
        return False
    if obs_del == expected_del:
        return obs_ins == expected_ins
    return True


def sv_rna_has_matching_literal_junction(sv_rna_result: dict[str, Any] | None, edit) -> bool:
    """Return True when ``sv_rna_result`` records an exact-edit splice-ambiguous/competing junction."""
    if not isinstance(sv_rna_result, dict) or edit is None:
        return False
    expected_del = edit.end0 - edit.start0
    expected_ins = (edit.alt or "").upper()
    for view in sv_rna_result.get("views") or ():
        for path in view.get("paths") or ():
            for junction in path.get("junctions") or ():
                if (
                    junction.get("relation") == "splice_ambiguous_event_junction"
                    and junction_matches_literal_indel(
                        junction, edit, allow_splice_ambiguous=True
                    )
                ):
                    return True
        if expected_del > 0 and not expected_ins:
            for comp in view.get("competing_annotated_junctions") or ():
                left = comp.get("left")
                right = comp.get("right")
                if (
                    int(comp.get("fragments") or 0) > 0
                    and left
                    and right
                    and len(left) >= 3
                    and len(right) >= 3
                    and left[0] == right[0]
                    and left[2] == right[2]
                    and left[2] in ("+", "-")
                ):
                    obs_del = (
                        int(right[1]) - int(left[1]) - 1
                        if left[2] == "+"
                        else int(left[1]) - int(right[1]) - 1
                    )
                    if obs_del == expected_del:
                        return True
    return False


def witness_reads_from_path(
    path: dict[str, Any],
    observations: dict[str, Any],
    *,
    include_retained_introns: bool = False,
    literal_edit=None,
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
        if literal_edit is not None:
            if not junction_matches_literal_indel(junction, literal_edit):
                continue
        elif junction.get("relation") not in allowed_relations:
            continue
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
    *,
    allowed_event_relations=EVENT_LINKED_RELATIONS,
):
    """Yield annotated ``SVTranslation`` objects from a mapped or rescued SV RNA path."""
    event_rel_set = set(allowed_event_relations)
    admitted_relations = (
        event_rel_set | set(RETAINED_INTRON_RELATIONS)
        if include_retained_introns
        else event_rel_set
    )
    for tr in path.get("translations") or ():
        dep_rels = tr.get("departure_relations") or ()
        is_event_linked = any(rel in event_rel_set for rel in dep_rels)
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
                if fe.get("departure_relation") in event_rel_set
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
    *,
    protein_sequence_creator=None,
) -> list[ProteinSequence]:
    """Group equivalent SV translations into ranked, frame-diverse ``ProteinSequence`` objects."""
    if protein_sequence_creator is not None and hasattr(
        protein_sequence_creator, "rank_translations"
    ):
        return protein_sequence_creator.rank_translations(
            sv_translations,
            max_protein_sequences=max_protein_sequences,
        )
    protein_sequences = group_equivalent_translations(sv_translations)
    protein_sequences = sort_protein_sequences(protein_sequences)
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
        refs.append(model.with_contig(bam_contig))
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
    precomputed_junction_tail: tuple[UnmappedRescueReport, int] | None = None,
    literal_rescue_reports: dict[str, Any] | None = None,
):
    """Run breakpoint-window RNA reconstruction for one :class:`VariantNomination`.

    Returns
    -------
    tuple[StructuralVariant, ReadEvidence, list[ProteinSequence], dict]
        Annotated structural variant, event-linked ``ReadEvidence``, ranked
        ``ProteinSequence`` list, and full ``sv_rna_result`` summary dict.
    """
    from .sample_manifest import PooledAlignmentFiles

    materialized = nomination.ensure_junction_geometry()
    if materialized is not None:
        nomination = materialized
    record = nomination.structural_record
    geometry = nomination.geometry
    if record is None or geometry is None:
        raise ValueError(f"Nomination {nomination.record_id!r} has no actionable junction geometry")

    # Bounded literal-indel junction fallback runs event-linked direct breakpoint
    # matching ONLY so unrelated wild-type retained-intron reads, unplaced soft clips,
    # and wrong-sequence indels never produce false-positive proteins (#1085, #1155).
    is_bounded_literal_fallback = bool(
        nomination.from_literal and nomination.local_variant is not None
    )
    literal_edit = (
        literal_indel_for_junction(nomination.local_variant)
        if is_bounded_literal_fallback
        else None
    )
    if is_bounded_literal_fallback:
        include_regional_candidates = False
        include_retained_introns = False

    annotation = annotation_label(genome)
    variant = sv_variant_for_result(record, genome, resolver)
    literal_read_evidence = local_evidence

    if isinstance(alignment_file, PooledAlignmentFiles):
        alignment_file = PooledIndexedAlignments(alignment_file, None, read_collector)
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
            if literal_edit is not None:
                if not any(
                    junction_matches_literal_indel(j, literal_edit)
                    for j in (path.get("junctions") or ())
                ):
                    continue
                path_reads = witness_reads_from_path(
                    path,
                    observations,
                    include_retained_introns=False,
                    literal_edit=literal_edit,
                )
                for rd in path_reads:
                    all_event_reads.setdefault(rd.source_alignments, rd)
                sv_translations.extend(
                    annotated_sv_translations(
                        path,
                        path_reads,
                        record.record_id,
                        view.view_id,
                        genome,
                        False,
                        allowed_event_relations=("breakpoint_junction",),
                    )
                )
                continue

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
    protein_sequences = group_and_rank_sv_proteins(
        sv_translations,
        max_prots,
        protein_sequence_creator=protein_sequence_creator,
    )
    if is_bounded_literal_fallback:
        min_cov = getattr(protein_sequence_creator, "min_variant_sequence_coverage", 1)
        if min_cov > 0:
            protein_sequences = [
                p for p in protein_sequences if p.num_supporting_reads >= min_cov
            ]

    if (
        (not protein_sequences and is_bounded_literal_fallback and literal_read_evidence is not None)
        or (not all_event_reads and not protein_sequences and literal_read_evidence is not None)
    ):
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
    skip_local: bool = False,
):
    """Yield reconstruction outputs for each junction-capable ``VariantNomination``."""
    yield from iter_junction_reconstructions(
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
        skip_local=skip_local,
    )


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
    skip_local: bool = False,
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
        skip_local=skip_local,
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
        results.append(isovar_result)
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
