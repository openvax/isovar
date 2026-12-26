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

"""Unified per-interval provenance for differences from reference in protein sequences.

Every difference between an observed RNA-derived protein sequence and its
reference protein is represented as a :class:`ProteinDifference` carrying:

* the altered observed and reference amino-acid intervals (zero-based half-open),
* the canonical cause(s) explaining the change (``somatic``, ``co_somatic``,
  ``germline``, ``splicing``, ``structural_variant``, ``unexplained``),
* source variant or junction identifiers, and
* any interaction between causes (``same_codon``, ``frameshift_x_variant``,
  ``splice_x_variant``), plus window-level ``cis_haplotype`` when distinct
  causes alter separate positions within the same protein window.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING, Literal, TypedDict

from .transcript_edit_helpers import transcript_edit_from_variant
from .variant_orf import reference_codon_offset

if TYPE_CHECKING:
    from .translation import Translation

DifferenceKind = Literal[
    "substitution",
    "insertion",
    "deletion",
    "frameshift_tail",
    "stop_gain",
    "stop_loss",
    "splice_junction",
    "sv_junction",
]
DifferenceCause = Literal[
    "somatic",
    "co_somatic",
    "germline",
    "splicing",
    "structural_variant",
    "unexplained",
]
DifferenceInteraction = Literal[
    "none",
    "same_codon",
    "frameshift_x_variant",
    "splice_x_variant",
]
WindowInteraction = Literal[
    "same_codon",
    "frameshift_x_variant",
    "splice_x_variant",
    "cis_haplotype",
]
ProvenanceStatus = Literal["complete", "partial", "unexplained_present"]

CAUSE_ORDER: tuple[DifferenceCause, ...] = (
    "somatic",
    "co_somatic",
    "germline",
    "splicing",
    "structural_variant",
    "unexplained",
)
_CAUSE_RANK = {cause: idx for idx, cause in enumerate(CAUSE_ORDER)}

INTERACTION_ORDER: tuple[WindowInteraction, ...] = (
    "same_codon",
    "frameshift_x_variant",
    "splice_x_variant",
    "cis_haplotype",
)
_INTERACTION_RANK = {name: idx for idx, name in enumerate(INTERACTION_ORDER)}

_ORIGIN_TO_CAUSE: dict[str, DifferenceCause] = {
    "nominated_variant": "somatic",
    "co_somatic_variant": "co_somatic",
    "germline_variant": "germline",
    "splicing": "splicing",
    "structural_variant": "structural_variant",
    "unexplained": "unexplained",
}


class ProteinDifference(TypedDict):
    """One attributed difference interval between an observed protein and reference."""

    kind: DifferenceKind
    aa_interval: list[int]
    ref_aa_interval: list[int]
    ref_amino_acids: str
    alt_amino_acids: str
    causes: list[DifferenceCause]
    source_event_ids: list[str]
    source_variants: list[str]
    interaction: DifferenceInteraction


class ProteinDifferenceSummary(TypedDict):
    """Window-level provenance summary over all differences from reference."""

    differences: list[ProteinDifference]
    causes_present: list[DifferenceCause]
    interactions_present: list[WindowInteraction]
    cis_composite_causes: list[DifferenceCause]
    provenance_status: ProvenanceStatus


@dataclass(frozen=True)
class _EditToken:
    cause: DifferenceCause
    source_event_id: str | None
    source_variant: str | None
    ref_start: int
    ref_end: int
    obs_start: int
    obs_end: int
    delta: int

    @property
    def is_frameshift(self) -> bool:
        return self.delta % 3 != 0


def canonical_cause(origin: str) -> DifferenceCause:
    """Map an edit origin label to the canonical :data:`DifferenceCause` vocabulary."""
    return _ORIGIN_TO_CAUSE.get(origin, "unexplained")


def _sort_causes(causes) -> list[DifferenceCause]:
    unique = set(causes)
    return sorted(unique, key=lambda c: _CAUSE_RANK.get(c, len(CAUSE_ORDER)))


def _sort_interactions(interactions) -> list[WindowInteraction]:
    unique = {i for i in interactions if i != "none"}
    return sorted(unique, key=lambda i: _INTERACTION_RANK.get(i, len(INTERACTION_ORDER)))


def summarize_protein_differences(
        differences: Sequence[ProteinDifference],
        *,
        provenance_status: ProvenanceStatus | None = None,
) -> ProteinDifferenceSummary:
    """Build a :class:`ProteinDifferenceSummary` from per-interval differences."""
    items = list(differences)
    causes_present = _sort_causes(c for d in items for c in d["causes"])
    interactions: set[str] = {d["interaction"] for d in items if d["interaction"] != "none"}
    cis_composite = causes_present if len(causes_present) >= 2 else []
    # Distinct altered intervals in the same protein window carrying >= 2 causes
    # form a cis composite haplotype (e.g. somatic SNV + cis germline SNP 4 aa apart).
    if len(items) >= 2 and len(causes_present) >= 2:
        interactions.add("cis_haplotype")
    if provenance_status is None:
        provenance_status = (
            "unexplained_present" if "unexplained" in causes_present else "complete"
        )
    return dict(
        differences=items,
        causes_present=causes_present,
        interactions_present=_sort_interactions(interactions),
        cis_composite_causes=cis_composite,
        provenance_status=provenance_status,
    )


def protein_difference_from_junction(
        *,
        kind: Literal["splice_junction", "sv_junction"],
        aa_interval: Sequence[int],
        ref_aa_interval: Sequence[int] = (0, 0),
        ref_amino_acids: str = "",
        alt_amino_acids: str = "",
        causes: Sequence[DifferenceCause] | None = None,
        source_event_ids: Sequence[str] = (),
        source_variants: Sequence[str] = (),
        interaction: DifferenceInteraction | None = None,
) -> ProteinDifference:
    """Construct a :class:`ProteinDifference` for a splice or SV/fusion junction."""
    default_cause: DifferenceCause = "splicing" if kind == "splice_junction" else "structural_variant"
    resolved_causes = _sort_causes(causes if causes else (default_cause,))
    if interaction is None:
        has_variant_cause = bool(set(resolved_causes) & {"somatic", "co_somatic", "germline"})
        has_splice_or_sv = bool(set(resolved_causes) & {"splicing", "structural_variant"})
        interaction = "splice_x_variant" if (has_variant_cause and has_splice_or_sv) else "none"
    return dict(
        kind=kind,
        aa_interval=[int(aa_interval[0]), int(aa_interval[1])],
        ref_aa_interval=[int(ref_aa_interval[0]), int(ref_aa_interval[1])],
        ref_amino_acids=ref_amino_acids,
        alt_amino_acids=alt_amino_acids,
        causes=resolved_causes,
        source_event_ids=sorted({s for s in source_event_ids if s}),
        source_variants=sorted({s for s in source_variants if s}),
        interaction=interaction,
    )


def _tokens_attributes(tokens: Sequence[_EditToken]) -> tuple[list[DifferenceCause], list[str], list[str]]:
    causes = _sort_causes(t.cause for t in tokens)
    event_ids = sorted({t.source_event_id for t in tokens if t.source_event_id})
    variants = sorted({t.source_variant for t in tokens if t.source_variant})
    return causes, event_ids, variants


def _token_overlaps_ref(token: _EditToken, r_start: int, r_end: int) -> bool:
    if token.ref_start == token.ref_end:
        return r_start <= token.ref_start < r_end
    return token.ref_start < r_end and r_start < token.ref_end


def _token_overlaps_obs(token: _EditToken, o_start: int, o_end: int) -> bool:
    if token.obs_start == token.obs_end:
        return o_start <= token.obs_start < o_end
    return token.obs_start < o_end and o_start < token.obs_end


def _replay_transcript_edits(
        reference: str,
        obs_cdna: str,
        left: int,
        selected_edits: Sequence[Mapping],
        variant_descriptions: Mapping[str, str],
) -> tuple[list[_EditToken], list[tuple[int, int, int]]] | None:
    """Replay ``selected_edits`` onto ``reference`` and return edit tokens + unchanged segments.

    Each unchanged segment is ``(ref_local_start, obs_local_start, length)`` with
    the cumulative nucleotide length delta ``obs_local_start - ref_local_start``.
    Returns ``None`` if the edits do not replay cleanly onto ``obs_cdna``.
    """
    right = left + len(reference)
    cursor = left
    obs_cursor = 0
    assembled_parts: list[str] = []
    tokens: list[_EditToken] = []
    unchanged: list[tuple[int, int, int]] = []

    for edit in selected_edits:
        a, b = edit["cdna_interval"]
        if not left <= a <= b <= right or a < cursor:
            return None
        if a > cursor:
            seg = reference[cursor - left:a - left]
            unchanged.append((cursor - left, obs_cursor, len(seg)))
            assembled_parts.append(seg)
            obs_cursor += len(seg)
        alt_bases = edit["alt_bases"]
        ref_local_start = a - left
        ref_local_end = b - left
        obs_local_start = obs_cursor
        obs_local_end = obs_cursor + len(alt_bases)
        source_event_id = edit.get("source_event_id")
        source_variant = edit.get("source_variant")
        if source_variant is None and source_event_id is not None:
            source_variant = variant_descriptions.get(source_event_id)
        tokens.append(
            _EditToken(
                cause=canonical_cause(edit["origin"]),
                source_event_id=source_event_id,
                source_variant=source_variant,
                ref_start=ref_local_start,
                ref_end=ref_local_end,
                obs_start=obs_local_start,
                obs_end=obs_local_end,
                delta=len(alt_bases) - (b - a),
            )
        )
        assembled_parts.append(alt_bases)
        obs_cursor = obs_local_end
        cursor = b

    if cursor < right and obs_cursor < len(obs_cdna):
        remaining = len(obs_cdna) - obs_cursor
        if cursor - left + remaining > len(reference):
            return None
        seg = reference[cursor - left:cursor - left + remaining]
        unchanged.append((cursor - left, obs_cursor, len(seg)))
        assembled_parts.append(seg)

    if "".join(assembled_parts) != obs_cdna:
        return None
    return tokens, unchanged


def _inframe_codon_sync_points(
        unchanged: Sequence[tuple[int, int, int]],
        offset: int,
        n_ref: int,
        n_obs: int,
        *,
        ref_offset: int | None = None,
) -> list[tuple[int, int]]:
    """Find all codon-aligned sync points ``(ref_aa_idx, obs_aa_idx)`` in unchanged in-frame DNA."""
    r_off = offset if ref_offset is None else ref_offset
    syncs: list[tuple[int, int]] = []
    seen: set[tuple[int, int]] = set()
    for ref_s, obs_s, length in unchanged:
        coding_delta = (obs_s - offset) - (ref_s - r_off)
        if coding_delta % 3 != 0:
            continue
        # Walk every codon boundary inside [ref_s, ref_s + length] (inclusive of endpoints).
        first_nt = max(r_off, ref_s, ref_s + (offset - obs_s))
        rem = (first_nt - r_off) % 3
        if rem:
            first_nt += 3 - rem
        last_nt = ref_s + length
        for r_nt in range(first_nt, last_nt + 1, 3):
            o_nt = obs_s + (r_nt - ref_s)
            if o_nt < offset:
                continue
            r_aa = (r_nt - r_off) // 3
            o_aa = (o_nt - offset) // 3
            if 0 <= r_aa <= n_ref and 0 <= o_aa <= n_obs:
                pair = (r_aa, o_aa)
                if pair not in seen:
                    seen.add(pair)
                    syncs.append(pair)
    syncs.sort()
    return syncs


def _differences_for_replayed_transcript(
        tokens: Sequence[_EditToken],
        unchanged: Sequence[tuple[int, int, int]],
        offset: int,
        ref_aa: str,
        obs_aa: str,
        ref_stop: bool,
        obs_stop: bool,
        *,
        ref_offset: int | None = None,
) -> list[ProteinDifference]:
    """Derive per-interval :class:`ProteinDifference` records from exact nucleotide replay."""
    r_off = offset if ref_offset is None else ref_offset
    n_ref, n_obs = len(ref_aa), len(obs_aa)
    syncs = _inframe_codon_sync_points(
        unchanged, offset, n_ref, n_obs, ref_offset=r_off
    )
    if not syncs or syncs[0] != (0, 0):
        # Anchor start of translated window at (0, 0) when edits start before/at codon 0.
        syncs = [(0, 0)] + syncs

    # Edits strictly inside 5' UTR before the start codon shift obs_offset
    # relative to ref_offset without shifting the CDS reading frame.
    coding_tokens = [
        t for t in tokens
        if t.obs_end > offset or t.ref_end > r_off
    ]

    differences: list[ProteinDifference] = []

    def _tokens_for_span(r0: int, r1: int, o0: int, o1: int) -> list[_EditToken]:
        r_nt0, r_nt1 = r_off + 3 * r0, r_off + 3 * r1
        o_nt0, o_nt1 = offset + 3 * o0, offset + 3 * o1
        return [
            t for t in coding_tokens
            if _token_overlaps_ref(t, r_nt0, r_nt1) or _token_overlaps_obs(t, o_nt0, o_nt1)
        ]

    # 1. Walk every interval between consecutive in-frame codon sync points.
    for (r0, o0), (r1, o1) in zip(syncs, syncs[1:]):
        if r0 == r1 and o0 == o1:
            continue
        # Single aligned codon with no indel: either identical or single-residue substitution.
        if r1 - r0 == 1 and o1 - o0 == 1:
            if ref_aa[r0] == obs_aa[o0]:
                continue
            hit = _tokens_for_span(r0, r1, o0, o1)
            causes, event_ids, variants = _tokens_attributes(hit)
            if not causes:
                causes.append("unexplained")
            interaction: DifferenceInteraction = (
                "same_codon" if len(hit) >= 2 else "none"
            )
            differences.append(
                dict(
                    kind="substitution",
                    aa_interval=[o0, o1],
                    ref_aa_interval=[r0, r1],
                    ref_amino_acids=ref_aa[r0:r1],
                    alt_amino_acids=obs_aa[o0:o1],
                    causes=causes,
                    source_event_ids=event_ids,
                    source_variants=variants,
                    interaction=interaction,
                )
            )
            continue

        # Multi-codon or length-changing block between two in-frame sync points.
        hit = _tokens_for_span(r0, r1, o0, o1)
        has_fs = any(t.is_frameshift for t in hit)

        # Trim identical leading/trailing codons that sit outside changed residues
        # (e.g. a 3-bp deletion straddling two codons where the flanking residue is unchanged).
        lr0, lo0, lr1, lo1 = r0, o0, r1, o1
        while lr0 < lr1 and lo0 < lo1 and ref_aa[lr0] == obs_aa[lo0]:
            lr0 += 1
            lo0 += 1
        while lr1 > lr0 and lo1 > lo0 and ref_aa[lr1 - 1] == obs_aa[lo1 - 1]:
            lr1 -= 1
            lo1 -= 1
        if lr0 == lr1 and lo0 == lo1:
            continue

        causes, event_ids, variants = _tokens_attributes(hit)
        if not causes:
            causes.append("unexplained")
        if lo0 == lo1 and lr1 > lr0:
            kind: DifferenceKind = "deletion"
        elif lr0 == lr1 and lo1 > lo0:
            kind = "insertion"
        else:
            kind = "substitution"

        if has_fs and len(hit) >= 2:
            interaction = "frameshift_x_variant"
        elif len(hit) >= 2 and (lo1 - lo0 <= 1 and lr1 - lr0 <= 1):
            interaction = "same_codon"
        elif len(hit) >= 2:
            # Check whether at least two edits touch a shared codon in this block.
            shared_codon = any(
                len([t for t in hit if _token_overlaps_obs(t, offset + 3 * k, offset + 3 * (k + 1))]) >= 2
                for k in range(lo0, lo1)
            )
            interaction = "same_codon" if shared_codon else "none"
        else:
            interaction = "none"

        differences.append(
            dict(
                kind=kind,
                aa_interval=[lo0, lo1],
                ref_aa_interval=[lr0, lr1],
                ref_amino_acids=ref_aa[lr0:lr1],
                alt_amino_acids=obs_aa[lo0:lo1],
                causes=causes,
                source_event_ids=event_ids,
                source_variants=variants,
                interaction=interaction,
            )
        )

    # 2. Handle trailing region after the last in-frame sync point (frameshift tail or stop change).
    last_r, last_o = syncs[-1]
    if last_o < n_obs or last_r < n_ref:
        # Check whether the trailing region is in a shifted frame.
        tail_obs_nt = offset + 3 * last_o
        # Determine active frameshift tokens at or before each tail codon.
        fs_tokens_in_tail = [
            t for t in coding_tokens
            if t.is_frameshift and t.obs_start <= offset + 3 * n_obs
        ]
        # Compute cumulative delta through the end of the observed sequence.
        cum_delta_at_end = sum(t.delta for t in coding_tokens if t.obs_start < offset + 3 * n_obs)
        is_unrescued_frameshift = bool(fs_tokens_in_tail) and (cum_delta_at_end % 3 != 0)

        if is_unrescued_frameshift and last_o < n_obs:
            # Per-codon attribution across the shifted tail so any downstream variant
            # sitting inside a frameshift tail is explicitly marked frameshift_x_variant.
            tail_segments: list[tuple[int, int, tuple[DifferenceCause, ...], tuple[str, ...], tuple[str, ...], DifferenceInteraction]] = []
            for o_idx in range(last_o, n_obs):
                c0, c1 = offset + 3 * o_idx, offset + 3 * (o_idx + 1)
                active_fs = [t for t in coding_tokens if t.is_frameshift and t.obs_start < c1]
                direct = [t for t in coding_tokens if _token_overlaps_obs(t, c0, c1)]
                non_fs_direct = [t for t in direct if not t.is_frameshift]
                combined = list(dict.fromkeys(active_fs + direct))
                if not combined:
                    combined = list(fs_tokens_in_tail)
                causes, event_ids, variants = _tokens_attributes(combined)
                if not causes:
                    causes.append("unexplained")
                seg_interaction: DifferenceInteraction = (
                    "frameshift_x_variant"
                    if (active_fs and (non_fs_direct or len(active_fs) >= 2))
                    else "none"
                )
                key = (tuple(causes), tuple(event_ids), tuple(variants), seg_interaction)
                if tail_segments and tail_segments[-1][2:] == key:
                    prev = tail_segments[-1]
                    tail_segments[-1] = (prev[0], o_idx + 1, *key)
                else:
                    tail_segments.append((o_idx, o_idx + 1, *key))

            for seg_o0, seg_o1, seg_causes, seg_eids, seg_vars, seg_inter in tail_segments:
                # Reference slice corresponds only to the start of the tail on the first segment.
                seg_r0 = min(last_r + (seg_o0 - last_o), n_ref)
                seg_r1 = min(last_r + (seg_o1 - last_o), n_ref)
                differences.append(
                    dict(
                        kind="frameshift_tail",
                        aa_interval=[seg_o0, seg_o1],
                        ref_aa_interval=[seg_r0, seg_r1],
                        ref_amino_acids=ref_aa[seg_r0:seg_r1],
                        alt_amino_acids=obs_aa[seg_o0:seg_o1],
                        causes=list(seg_causes),
                        source_event_ids=list(seg_eids),
                        source_variants=list(seg_vars),
                        interaction=seg_inter,
                    )
                )
        elif last_o < n_obs and ref_stop and last_r == n_ref:
            # Stop-loss readthrough past the reference stop codon.
            stop_hit = [
                t for t in coding_tokens
                if _token_overlaps_obs(t, tail_obs_nt, offset + 3 * n_obs)
                or _token_overlaps_ref(t, r_off + 3 * n_ref, r_off + 3 * (n_ref + 1))
            ]
            causes, event_ids, variants = _tokens_attributes(stop_hit)
            if not causes:
                causes.append("unexplained")
            inter: DifferenceInteraction = (
                "same_codon"
                if len([t for t in stop_hit if _token_overlaps_obs(t, tail_obs_nt, tail_obs_nt + 3)]) >= 2
                else "none"
            )
            differences.append(
                dict(
                    kind="stop_loss",
                    aa_interval=[last_o, n_obs],
                    ref_aa_interval=[n_ref, n_ref],
                    ref_amino_acids="*",
                    alt_amino_acids=obs_aa[last_o:n_obs],
                    causes=causes,
                    source_event_ids=event_ids,
                    source_variants=variants,
                    interaction=inter,
                )
            )

    # 3. Detect premature stop gain (observed stops earlier than reference).
    if obs_stop:
        stop_c0, stop_c1 = offset + 3 * n_obs, offset + 3 * (n_obs + 1)
        # Check if reference had a sense codon (or different length) where observed stopped.
        final_delta = sum(t.delta for t in coding_tokens if t.obs_start < stop_c0)
        in_frame_ref_stop_idx = n_obs - (final_delta // 3) if final_delta % 3 == 0 else None
        premature_stop = (
            (in_frame_ref_stop_idx is None)
            or (in_frame_ref_stop_idx < n_ref)
            or (not ref_stop and in_frame_ref_stop_idx == n_ref and False)
        )
        # Only emit an explicit stop_gain if reference has a sense residue at the observed stop
        # position (or if an in-frame edit directly created the stop codon).
        if in_frame_ref_stop_idx is not None and 0 <= in_frame_ref_stop_idx < n_ref:
            stop_hit = [
                t for t in coding_tokens
                if _token_overlaps_obs(t, stop_c0, stop_c1)
                or _token_overlaps_ref(t, r_off + 3 * in_frame_ref_stop_idx, r_off + 3 * (in_frame_ref_stop_idx + 1))
            ]
            causes, event_ids, variants = _tokens_attributes(stop_hit)
            if not causes:
                causes.append("unexplained")
            inter = "same_codon" if len(stop_hit) >= 2 else "none"
            differences.append(
                dict(
                    kind="stop_gain",
                    aa_interval=[n_obs, n_obs],
                    ref_aa_interval=[in_frame_ref_stop_idx, in_frame_ref_stop_idx + 1],
                    ref_amino_acids=ref_aa[in_frame_ref_stop_idx:in_frame_ref_stop_idx + 1],
                    alt_amino_acids="*",
                    causes=causes,
                    source_event_ids=event_ids,
                    source_variants=variants,
                    interaction=inter,
                )
            )
        elif premature_stop and in_frame_ref_stop_idx is None:
            # Frameshift created a premature stop codon at n_obs.
            fs_hit = [t for t in coding_tokens if t.is_frameshift and t.obs_start < stop_c1]
            direct_hit = [t for t in coding_tokens if _token_overlaps_obs(t, stop_c0, stop_c1)]
            combined = list(dict.fromkeys(fs_hit + direct_hit))
            causes, event_ids, variants = _tokens_attributes(combined)
            if not causes:
                causes.append("unexplained")
            inter = "frameshift_x_variant" if (fs_hit and any(not t.is_frameshift for t in direct_hit)) else "none"
            differences.append(
                dict(
                    kind="stop_gain",
                    aa_interval=[n_obs, n_obs],
                    ref_aa_interval=[min(n_obs, n_ref), min(n_obs, n_ref)],
                    ref_amino_acids="",
                    alt_amino_acids="*",
                    causes=causes,
                    source_event_ids=event_ids,
                    source_variants=variants,
                    interaction=inter,
                )
            )

    return differences


def protein_differences_from_translation(
        translation: Translation,
        edits: Sequence[Mapping],
        *,
        reference_window: str,
        reference_stop: bool,
        variant_descriptions: Mapping[str, str] | None = None,
        ref_offset: int | None = None,
) -> ProteinDifferenceSummary:
    """Compute unified :class:`ProteinDifferenceSummary` for one Isovar ``Translation``."""
    orf, context = translation.variant_orf, translation.reference_context
    offset = orf.offset_to_first_complete_codon
    r_off = reference_codon_offset(orf, context) if ref_offset is None else ref_offset
    reference = (
        orf.reference_cdna_sequence_before_variant
        + context.sequence_at_variant_locus
        + orf.reference_cdna_sequence_after_variant
    )
    obs_cdna = orf.cdna_sequence
    descriptions = dict(variant_descriptions or {})

    per_transcript: list[list[ProteinDifference]] = []
    for transcript in getattr(context, "transcripts", ()) or ():
        if not edits:
            continue
        try:
            focal = transcript_edit_from_variant(context.variant, transcript)
        except Exception:
            continue
        left = focal.cdna_start - len(orf.reference_cdna_sequence_before_variant)
        selected = sorted(
            (e for e in edits if e["transcript_id"] == transcript.id),
            key=lambda e: e["cdna_interval"],
        )
        replayed = _replay_transcript_edits(reference, obs_cdna, left, selected, descriptions)
        if replayed is None:
            continue
        tokens, unchanged = replayed
        # Limit reference window to the replayed reference extent (plus full reference
        # when checking premature stop gain) so unobserved 3' reference bases aren't deletions.
        ref_covered_end = max(
            [t.ref_end for t in tokens] + [r_s + length for r_s, _, length in unchanged],
            default=0,
        )
        ref_covered_aa = (
            reference_window
            if translation.ends_with_stop_codon
            else reference_window[:max(0, (ref_covered_end - r_off) // 3)]
        )
        diffs = _differences_for_replayed_transcript(
            tokens,
            unchanged,
            offset,
            ref_covered_aa,
            translation.amino_acids,
            reference_stop and len(ref_covered_aa) == len(reference_window),
            translation.ends_with_stop_codon,
            ref_offset=r_off,
        )
        per_transcript.append(diffs)

    if not per_transcript:
        # No transcript replayed (e.g., empty transcripts or edits unavailable).
        if not edits and reference_window[:len(translation.amino_acids)] == translation.amino_acids and (
            not translation.ends_with_stop_codon or reference_stop
        ):
            return summarize_protein_differences([], provenance_status="complete")
        return summarize_protein_differences([], provenance_status="partial")

    # Require consensus across compatible transcripts when multiple transcripts replay.
    first = per_transcript[0]
    if all(other == first for other in per_transcript[1:]):
        return summarize_protein_differences(first)
    # Conflicting transcript attributions stay explicit as partial using the shared differences.
    shared = [d for d in first if all(d in other for other in per_transcript[1:])]
    return summarize_protein_differences(shared, provenance_status="partial")


def format_protein_differences(summary: Mapping | None) -> str:
    """Format a :class:`ProteinDifferenceSummary` into a compact tabular string.

    Examples
    --------
    * ``"16:G>E[somatic]"``
    * ``"24:P>F[somatic+co_somatic:same_codon]"``
    * ``"16:G>E[somatic];20:Y>C[germline]"``
    * ``"12-28:frameshift_tail[somatic]"``
    """
    if not summary:
        return ""
    parts: list[str] = []
    for diff in summary.get("differences", ()):
        a0, a1 = diff["aa_interval"]
        pos = f"{a0}" if a1 - a0 <= 1 else f"{a0}-{a1}"
        cause_tag = "+".join(diff["causes"])
        if diff["interaction"] != "none":
            tag = f"{cause_tag}:{diff['interaction']}"
        else:
            tag = cause_tag
        kind = diff["kind"]
        if kind in ("frameshift_tail", "splice_junction", "sv_junction"):
            parts.append(f"{pos}:{kind}[{tag}]")
        else:
            parts.append(f"{pos}:{diff['ref_amino_acids']}>{diff['alt_amino_acids']}[{tag}]")
    return ";".join(parts)
