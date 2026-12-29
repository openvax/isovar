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

"""Build unmapped-read rescue targets and translate rescued hits into allele/junction paths."""

from __future__ import annotations

from dataclasses import replace
import re
from typing import Any

import edlib  # ty: ignore[import-not-found]

from .allele_read import AlleleRead
from .default_parameters import (
    SV_ANNOTATED_JUNCTION_TOLERANCE,
    SV_MAX_BREAKPOINT_SHIFT,
    SV_MIN_ANCHOR_BASES,
)
from .dna import reverse_complement_dna
from .fusion import FusionBreakpoint, FusionReference
from .logging import get_logger
from .rna_path_geometry import reverse_position
from .sv_rna_collection import SVBudgetExceeded, SVSearchBudget
from .sv_rna_event import OrientedAdjacency
from .sv_rna_relations import EVENT_LINKED_RELATIONS
from .transcript_path_frames import TranscriptPathModel, sv_frame_evidence
from .unmapped_rescue import (
    RescuedRead,
    RescueTarget,
    UnmappedRescueReport,
    insertion_rescue_target,
    rescue_oea_at_loci,
    rescue_unmapped_tail as _rescue_unmapped_tail,
    sv_junction_rescue_target,
)
from .variant_helpers import interbase_range_affected_by_variant_on_transcript

logger = get_logger(__name__)


def insertion_rescue_targets(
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


def rescued_insertion_to_allele_read(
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
                for _ in range(length):
                    if q_req_lo is None and t_pos >= req_lo:
                        q_req_lo = q_pos
                    if q_req_hi is None and t_pos >= req_hi:
                        q_req_hi = q_pos
                    t_pos += 1
            elif op == "D":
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


def reference_flank_at_breakpoint(
    refs: list[FusionReference],
    breakpoint: FusionBreakpoint,
    *,
    keep_side: str,
    flank: int = 150,
):
    """Return the retained sequence, wild-type competitor, and exact placements at a breakpoint."""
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


def sv_junction_rescue_targets(
    *,
    record_id: str,
    view_id: str,
    donor: FusionBreakpoint | None,
    acceptor: FusionBreakpoint | None,
    refs: list[FusionReference],
    inserted_sequence: str = "",
) -> list[RescueTarget]:
    """Build donor+acceptor junction ``RescueTarget`` templates for Tier 1 OEA / Tier 2 ``*`` rescue."""
    if donor is None or acceptor is None or not refs:
        return []
    donor_info = reference_flank_at_breakpoint(refs, donor, keep_side="donor")
    acceptor_info = reference_flank_at_breakpoint(refs, acceptor, keep_side="acceptor")
    if donor_info is None or acceptor_info is None:
        return []
    donor_seq, wt_donor, left = donor_info
    acceptor_seq, wt_acceptor, right = acceptor_info
    ins = (inserted_sequence or "").upper()
    positions = left + (None,) * len(ins) + right
    target = sv_junction_rescue_target(
        target_id=f"{record_id}:{view_id}:junction",
        donor_sequence=donor_seq,
        acceptor_sequence=acceptor_seq,
        wild_type_donor=wt_donor,
        wild_type_acceptor=wt_acceptor,
        inserted_sequence=ins,
        contig=donor.contig,
        breakpoint=donor.position,
        metadata=dict(view_id=view_id, positions=positions, donor=donor, acceptor=acceptor),
    )
    targets = [target]
    if acceptor.contig != donor.contig or abs(acceptor.position - donor.position) > 500:
        targets.append(
            replace(
                target,
                target_id=target.target_id + ":acceptor_anchor",
                contig=acceptor.contig,
                breakpoint=acceptor.position,
            )
        )
    return targets


def rescued_junction_paths(rescued, targets, refs, event_reads, budget, max_paths):
    """Assess exact, observed junction spans from rescued reads without fabricating mapped placements."""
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
            info["donor"],
            info["acceptor"],
            SV_MAX_BREAKPOINT_SHIFT,
            annotated,
            SV_ANNOTATED_JUNCTION_TOLERANCE,
        )
        positions = info["positions"]
        join_start, join_end = target.required_interval
        unplaced = join_end - join_start
        relation, _ = event.relation(positions[join_start - 1], positions[join_end], unplaced)
        if relation not in EVENT_LINKED_RELATIONS:
            continue
        relations[view_id] = relation
        # Screening picks a single target on ties. Accept the reciprocal
        # orientation only if its placements, join and bases agree exactly.
        opposite = tuple(
            reverse_position(p) if p is not None else None for p in reversed(positions)
        )
        for other, candidate in by_view.items():
            if (
                other != view_id
                and candidate.required_interval == (len(positions) - join_end, len(positions) - join_start)
                and candidate.metadata["positions"] == opposite
                and candidate.sequence == reverse_complement_dna(target.sequence)
            ):
                reciprocal[view_id] = other
                break

    existing = {key for rd in event_reads.values() for key, _ in rd.source_alignments}
    grouped: dict[tuple[str, int, str], list[AlleleRead]] = {}
    for rr in rescued:
        budget.check()
        target = by_id[rr.target_id]
        view_id = target.metadata["view_id"]
        if rr.segment_identity in existing or view_id not in relations:
            continue
        existing.add(rr.segment_identity)
        budget.account_group(rr.original_length)
        rd = AlleleRead(
            prefix="",
            allele=rr.screened_sequence,
            suffix="",
            name=rr.segment_identity[1],
            source_alignments=((rr.segment_identity, not bool(rr.sam_flag & 256)),),
        )
        event_reads[rd.source_alignments] = rd
        # Approximate matches remain RNA evidence. Edits alone cannot tell
        # us where each base lies relative to the reading frame.
        if rr.edit_distance or rr.span_mode != "full_interval":
            continue
        seq = (
            rr.screened_sequence
            if rr.strand == "+"
            else reverse_complement_dna(rr.screened_sequence)
        )
        if seq != target.sequence[rr.target_start : rr.target_end]:
            continue
        grouped.setdefault((view_id, rr.target_start, seq), []).append(rd)
        other = reciprocal.get(view_id)
        if other is not None and other in relations:
            key = (other, len(target.sequence) - rr.target_end, reverse_complement_dna(seq))
            grouped.setdefault(key, []).append(rd)

    counts: dict[str, int] = {}
    for (view_id, start, sequence), reads in sorted(grouped.items()):
        budget.check()
        end = start + len(sequence)
        target = by_view[view_id]
        positions = target.metadata["positions"][start:end]
        join_start, join_end = target.required_interval
        departure = join_start - start
        unplaced = join_end - join_start
        relation = relations[view_id]
        counts[view_id] = counts.get(view_id, 0) + 1
        if counts[view_id] > max_paths:
            raise SVBudgetExceeded("rescued_path_limit")
        evidence = sv_frame_evidence(
            sequence,
            positions,
            {q: relation for q in range(departure, departure + unplaced + 1)},
            models,
            SV_MIN_ANCHOR_BASES,
            set(),
            (),
        )
        path = dict(
            path_id=f"rescue-{start}-{end}",
            sequence=sequence,
            source_kind="sv_rna_unmapped_rescue",
            junctions=[
                dict(
                    relation=relation,
                    query_interval=[departure, departure + unplaced],
                    annotated=False,
                    direct_support=dict(
                        reads=len(reads),
                        fragments=len(
                            {
                                seg_id[:2]
                                for r in reads
                                for seg_id, _ in (r.source_alignments or ())
                            }
                        ),
                    ),
                )
            ],
            **evidence,
        )
        yield view_id, path, reads
    budget.check()


def run_unmapped_rescue_for_targets(
    alignment_file,
    targets: list[RescueTarget],
    *,
    rescue_unmapped_oea: bool,
    rescue_unmapped_tail: bool,
    budget: SVSearchBudget | None = None,
    preloaded_oea_reads=None,
    covered_oea_windows=None,
    precomputed_tail_report: tuple[UnmappedRescueReport, int] | None = None,
) -> tuple[list[RescuedRead], dict[str, Any] | None]:
    """Run Tier 1 OEA and/or Tier 2 unmapped-tail rescue across ``targets`` under ``budget``."""
    if not targets or (not rescue_unmapped_oea and not rescue_unmapped_tail):
        return [], None
    reports: dict[str, Any] = {}
    rescued: list[RescuedRead] = []
    seen_seg: set[tuple[str, str, int]] = set()
    if rescue_unmapped_oea:
        try:
            oea_report: UnmappedRescueReport = rescue_oea_at_loci(
                alignment_file,
                targets,
                on_scan=budget.scan if budget is not None else None,
                preloaded_reads=preloaded_oea_reads,
                covered_windows=covered_oea_windows,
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
            if precomputed_tail_report is not None:
                tail_report, total_tail_scanned = precomputed_tail_report
                if budget is not None:
                    budget.check()
                    if (
                        tail_report.rejected_counts.get("scan_limit_reached")
                        or budget.scanned_records + total_tail_scanned > budget.max_scanned_records
                    ):
                        raise SVBudgetExceeded("scanned_record_limit")
                    budget.scanned_records += total_tail_scanned
            else:
                tail_report = _rescue_unmapped_tail(
                    alignment_file,
                    targets,
                    on_scan=budget.scan if budget is not None else None,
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
