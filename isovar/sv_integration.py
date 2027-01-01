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

"""Adapter mapping breakpoint-window SV RNA views into ``AlleleRead`` and ``ProteinSequence``."""

from __future__ import annotations

from collections import OrderedDict
from collections.abc import Mapping, Sequence
from typing import Any

from .allele_read import AlleleRead
from .chimeric_alignment import AlignmentPath, source_alignment_paths_from_sam_fields
from .default_parameters import DEFAULT_SV_SOURCE_PROFILE
from .isovar_result import IsovarResult
from .nomination_runner import (
    SV_ANNOTATION_FLANK as SV_ANNOTATION_FLANK,
    adapt_sv_reconstruction_for_mate as adapt_sv_reconstruction_for_mate,
    canonical_sv_geometry_key as canonical_sv_geometry_key,
    iter_junction_reconstructions,
    iter_nomination_proteins as iter_nomination_proteins,
    junction_matches_literal_indel as junction_matches_literal_indel,
    precompute_shared_unmapped_tail_rescue as precompute_shared_unmapped_tail_rescue,
    reconstruct_sv_nomination,
    run_nomination_junctions as run_nomination_junctions,
    run_sv_variants as run_sv_variants,
    sv_nomination_priority_key as sv_nomination_priority_key,
    sv_protein_sequences_generator as sv_protein_sequences_generator,
    sv_rna_has_matching_literal_junction as sv_rna_has_matching_literal_junction,
    sv_view_id_mapping as sv_view_id_mapping,
    top_sv_effect as top_sv_effect,
)
from .protein_sequence import ProteinSequence
from .protein_sequence_helpers import (
    group_equivalent_translations,
    limit_protein_sequences,
    sort_protein_sequences,
)
from .sv_rna_collection import PooledIndexedAlignments
from .sv_rna_orf_export import export_sv_rna_orfs
from .sv_rna_relations import EVENT_LINKED_RELATIONS, RETAINED_INTRON_RELATIONS
from .sv_source_preparation import (
    adapt_prepared_references as adapt_prepared_references,
    annotation_label as annotation_label,
    build_bam_contig_resolver as build_bam_contig_resolver,
    resolve_bam_contig as resolve_bam_contig,
    resolve_transcripts as resolve_transcripts,
    sv_variant_for_result as sv_variant_for_result,
)
from .translation import SVReferenceContext as SVReferenceContext, SVTranslation as SVTranslation
from .variant_nomination import (
    VariantNomination,
    extract_vcf_record_ids as extract_vcf_record_ids,
    extract_vcf_record_info as extract_vcf_record_info,
    load_sv_source_records as load_sv_source_records,
)


def build_tid_lookup(
    alignment_file,
) -> tuple[dict[str, int] | None, dict[str, dict[str, int]] | None]:
    """Build contig-name-to-TID lookup tables for single or pooled alignment handles."""
    references = getattr(alignment_file, "references", None)
    default_tids = (
        {str(ref): idx for idx, ref in enumerate(references)}
        if references
        else None
    )
    if isinstance(alignment_file, PooledIndexedAlignments):
        tids_by_library: dict[str, dict[str, int]] = {}
        for lib_id, lib_bam in alignment_file.libraries:
            lib_refs = getattr(lib_bam, "references", None)
            if lib_refs:
                tids_by_library[lib_id] = {str(ref): idx for idx, ref in enumerate(lib_refs)}
        return default_tids, tids_by_library or None
    return default_tids, None


def sam_record_placement_and_path(
    sam_line: str,
    seg_id: tuple[Any, str, int],
    tid_by_contig: Mapping[str, int],
) -> tuple[tuple[int, int, str, bool], tuple[tuple[Any, AlignmentPath], ...], bool, bool] | None:
    """Parse one serialized SAM record into a genomic placement tuple and optional SA path.

    Returns ``(placement, source_alignment_paths, is_secondary, is_supplementary)``
    where ``placement`` matches ``source_alignments_from_pysam``'s
    ``(reference_id, reference_start, cigar, is_reverse)`` tuple.
    """
    fields = sam_line.split("\t")
    if len(fields) < 11:
        return None
    try:
        flag = int(fields[1])
        pos1 = int(fields[3])
    except ValueError:
        return None
    rname = fields[2]
    cigar = fields[5]
    if (flag & 0x4) != 0 or rname == "*" or pos1 <= 0 or cigar in ("*", ""):
        return None
    tid = tid_by_contig.get(rname)
    if tid is None:
        return None
    ref_start = pos1 - 1
    is_reverse = bool(flag & 0x10)
    is_secondary = bool(flag & 0x100)
    is_supplementary = bool(flag & 0x800)
    placement = (tid, ref_start, cigar, is_reverse)

    sa_value = None
    for token in fields[11:]:
        if token.startswith("SA:Z:"):
            sa_value = token[5:]
            break

    paths = source_alignment_paths_from_sam_fields(
        rname,
        ref_start,
        is_reverse,
        cigar,
        sa_value,
        seg_id=seg_id,
        tid_by_contig=tid_by_contig,
        is_secondary=is_secondary,
        is_supplementary=is_supplementary,
    )
    return placement, paths, is_secondary, is_supplementary


def observation_to_allele_read(
    obs_key: str,
    obs: dict[str, Any],
    *,
    original_records: Mapping[str, str] | None = None,
    tid_by_contig: Mapping[str, int] | None = None,
    tid_by_library: Mapping[str, Mapping[str, int]] | None = None,
) -> AlleleRead:
    """Project an SV observation record to an ``AlleleRead`` with real genomic placement metadata."""
    identity = obs.get("identity") or ("", obs_key, 0)
    rg = identity[0] or ""
    if isinstance(rg, list):
        rg = tuple(rg)
    qname = str(identity[1]) if len(identity) > 1 and identity[1] is not None else obs_key
    mate_bits = int(identity[2]) if len(identity) > 2 and identity[2] is not None else 0
    seg_id = (rg, qname, mate_bits)

    tids = tid_by_contig
    if isinstance(rg, tuple) and len(rg) == 2 and tid_by_library and rg[0] in tid_by_library:
        tids = tid_by_library[rg[0]]

    if original_records and tids:
        parsed_candidates = []
        for rid in obs.get("records") or ():
            sam_line = original_records.get(rid)
            if not sam_line:
                continue
            parsed = sam_record_placement_and_path(sam_line, seg_id, tids)
            if parsed is None and tids is not tid_by_contig and tid_by_contig:
                parsed = sam_record_placement_and_path(sam_line, seg_id, tid_by_contig)
            if parsed is not None:
                parsed_candidates.append(parsed)
        if parsed_candidates:
            parsed_candidates.sort(
                key=lambda item: (
                    item[2],
                    item[3],
                    not bool(item[1]),
                    item[0][0],
                    item[0][1],
                    item[0][2],
                )
            )
            placement, paths, is_secondary, _is_supp = parsed_candidates[0]
            return AlleleRead(
                prefix="",
                allele="",
                suffix="",
                name=qname,
                source_alignments=((seg_id, placement),),
                source_alignment_paths=paths,
                is_secondary=is_secondary,
            )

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
    original_records: Mapping[str, str] | None = None,
    tid_by_contig: Mapping[str, int] | None = None,
    tid_by_library: Mapping[str, Mapping[str, int]] | None = None,
    literal_edit=None,
) -> list[AlleleRead]:
    """Collect deduplicated supporting read observations for an SV RNA path."""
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
        observation_to_allele_read(
            key,
            observations[key],
            original_records=original_records,
            tid_by_contig=tid_by_contig,
            tid_by_library=tid_by_library,
        )
        for key in obs_keys
        if key in observations
    ]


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
    """Group equivalent SV translations using the shared ``ProteinSequenceCreator`` ranking."""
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
    tid_by_contig: Mapping[str, int] | None = None,
    tid_by_library: Mapping[str, Mapping[str, int]] | None = None,
) -> tuple[dict[str, Any], list[SVTranslation]]:
    """Export exploratory ORFs for one SV view and wrap them as ``SVTranslation`` objects."""
    observations = sv_rna_result.get("observations") or {}
    original_records = sv_rna_result.get("original_records") or {}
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
                    rd = observation_to_allele_read(
                        ok,
                        observations[ok],
                        original_records=original_records,
                        tid_by_contig=tid_by_contig,
                        tid_by_library=tid_by_library,
                    )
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


def reconstruct_nomination(nomination: VariantNomination, alignment_file, **kwargs):
    """Run breakpoint-window RNA reconstruction for one :class:`VariantNomination`."""
    return reconstruct_sv_nomination(nomination, alignment_file, **kwargs)


def iter_nomination_reconstructions(
    nominations: Sequence[VariantNomination],
    alignment_file,
    **kwargs,
):
    """Yield reconstruction outputs for each junction-capable ``VariantNomination``."""
    yield from iter_junction_reconstructions(nominations, alignment_file, **kwargs)


__all__ = [
    "DEFAULT_SV_SOURCE_PROFILE", "IsovarResult", "SVReferenceContext", "SVTranslation",
    "SV_ANNOTATION_FLANK", "adapt_prepared_references", "adapt_sv_reconstruction_for_mate",
    "annotated_sv_translations", "annotation_label", "build_bam_contig_resolver",
    "build_tid_lookup", "canonical_sv_geometry_key", "collect_exploratory_sv_translations",
    "extract_vcf_record_ids", "extract_vcf_record_info", "group_and_rank_sv_proteins",
    "iter_nomination_proteins", "iter_nomination_reconstructions",
    "junction_matches_literal_indel", "limit_sv_proteins", "load_sv_source_records",
    "observation_to_allele_read", "precompute_shared_unmapped_tail_rescue",
    "reconstruct_nomination", "resolve_bam_contig", "resolve_transcripts",
    "run_nomination_junctions", "run_sv_variants", "sam_record_placement_and_path",
    "sv_nomination_priority_key", "sv_protein_sequences_generator",
    "sv_rna_has_matching_literal_junction", "sv_variant_for_result",
    "sv_view_id_mapping", "top_sv_effect", "witness_reads_from_path",
]
