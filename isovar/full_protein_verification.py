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

"""Full-protein RNA context verification and phased full-protein hypotheses (#759).

Full-length mutant protein builders for mass spectrometry and antigen discovery
must not emit unphased single-SNV ghost proteins when RNA reads establish cis
co-somatic MNVs or cis germline variants, and must not promote an unphased
full-length candidate via a short truncated RNA snippet when a longer observed
RNA translation for the same transcript contradicts it.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from typing import Any

from .effect_prediction import effect_protein_comparisons
from .variant_helpers import interbase_range_affected_by_variant_on_transcript


def _base_transcript_id(transcript_id: str | None) -> str | None:
    if not transcript_id:
        return None
    return str(transcript_id).split(".")[0]


def _normalize_context_record(context: Any, rank: int) -> dict[str, Any]:
    """Normalize a ``ProteinSequence`` or mapping record into a uniform dict."""
    if isinstance(context, Mapping):
        seq = str(context.get("amino_acids") or context.get("protein_sequence") or "")
        mut_start = int(context["mutation_start_idx"])
        mut_end = int(context["mutation_end_idx"])
        raw_tids = context.get("compatible_transcript_ids")
        if raw_tids is None:
            raw_tids = context.get("transcript_ids")
        if isinstance(raw_tids, str):
            tids = tuple(t.strip() for t in raw_tids.split(";") if t.strip())
        elif raw_tids is None:
            tids = ()
        else:
            tids = tuple(str(t) for t in raw_tids if t)
        fragments = int(
            context.get("supporting_fragments", context.get("num_supporting_fragments", 0))
        )
        reads = int(
            context.get("supporting_reads", context.get("num_supporting_reads", 0))
        )
        ends_with_stop = context.get("ends_with_stop_codon")
        ctx_rank = int(context.get("rank", rank))
        return {
            "amino_acids": seq,
            "mutation_start_idx": mut_start,
            "mutation_end_idx": mut_end,
            "transcript_ids": tids,
            "supporting_fragments": fragments,
            "supporting_reads": reads,
            "ends_with_stop_codon": ends_with_stop,
            "rank": ctx_rank,
        }

    tids = tuple(
        getattr(t, "id", str(t))
        for t in (getattr(context, "transcripts", ()) or ())
    )
    return {
        "amino_acids": str(context.amino_acids),
        "mutation_start_idx": int(context.mutation_start_idx),
        "mutation_end_idx": int(context.mutation_end_idx),
        "transcript_ids": tids,
        "supporting_fragments": int(getattr(context, "num_supporting_fragments", 0)),
        "supporting_reads": int(getattr(context, "num_supporting_reads", 0)),
        "ends_with_stop_codon": bool(getattr(context, "ends_with_stop_codon", False)),
        "rank": rank,
    }


def _context_matches_transcript(record: Mapping[str, Any], transcript_id: str | None) -> bool:
    if transcript_id is None:
        return True
    tids = record["transcript_ids"]
    if not tids:
        return True
    wanted = _base_transcript_id(transcript_id)
    return any(_base_transcript_id(t) == wanted for t in tids)


def _aligned_mismatches(
        full_protein: str,
        offset: int,
        observed_seq: str,
) -> list[dict[str, Any]]:
    mismatches = []
    for idx, obs_aa in enumerate(observed_seq):
        full_pos = offset + idx
        if 0 <= full_pos < len(full_protein):
            pred_aa = full_protein[full_pos]
            if pred_aa != obs_aa:
                mismatches.append({
                    "position0": full_pos,
                    "predicted_aa": pred_aa,
                    "observed_aa": obs_aa,
                })
        else:
            mismatches.append({
                "position0": full_pos,
                "predicted_aa": None,
                "observed_aa": obs_aa,
            })
    return mismatches


def verify_full_protein_against_rna_contexts(
        full_protein: str,
        mutation_start_idx: int,
        mutation_end_idx: int,
        contexts: Iterable[Any],
        *,
        transcript_id: str | None = None,
        genomic_mutation_start_idx: int | None = None,
) -> dict[str, Any]:
    """Verify a full-length mutant protein against observed local RNA translations.

    Unlike naive substring matching, a shorter truncated RNA snippet cannot
    promote an unphased full-length protein to ``"matched"`` when a longer
    observed RNA translation for the same transcript/locus contradicts it
    (e.g., an adjacent cis germline SNP or cis co-somatic MNV observed in the
    longer RNA read context).

    Parameters
    ----------
    full_protein : str
        Candidate complete mutant protein sequence.
    mutation_start_idx : int
        0-based start offset of the focal mutation interval in ``full_protein``.
    mutation_end_idx : int
        0-based end-exclusive offset of the focal mutation interval in ``full_protein``.
    contexts : iterable of ProteinSequence or mapping
        Observed local RNA translations for this variant/locus.
    transcript_id : str, optional
        If provided, only RNA contexts compatible with this transcript
        (comparing versionless Ensembl IDs) are evaluated.

    Returns
    -------
    dict
        Verification report with keys:
        - ``status``: ``"matched"``, ``"contradicted"``, or ``"no_rna_context"``
        - ``best_matching_context``: winning context dict when ``status == "matched"`` else ``None``
        - ``context_start0``: 0-based start of ``best_matching_context`` in ``full_protein`` else ``None``
        - ``matched_contexts``: list of all consistent RNA context matches
        - ``contradicting_contexts``: list of all contradicting RNA contexts with residue diffs
        - ``best_contradicting_context``: strongest contradicting context if any else ``None``
    """
    matched: list[dict[str, Any]] = []
    contradicting: list[dict[str, Any]] = []

    for rank, raw in enumerate(contexts, start=1):
        rec = _normalize_context_record(raw, rank)
        if not rec["amino_acids"] or not _context_matches_transcript(rec, transcript_id):
            continue
        seq = rec["amino_acids"]
        candidate_offsets = [mutation_start_idx - rec["mutation_start_idx"]]
        if (
            genomic_mutation_start_idx is not None
            and genomic_mutation_start_idx != mutation_start_idx
        ):
            genomic_off = genomic_mutation_start_idx - rec["mutation_start_idx"]
            if genomic_off not in candidate_offsets:
                candidate_offsets.append(genomic_off)

        eval_candidates = []
        for offset in candidate_offsets:
            expected_mut_end = min(mutation_end_idx, offset + len(seq))
            mut_end_ok = (offset + rec["mutation_end_idx"]) == expected_mut_end
            in_bounds = 0 <= offset and (offset + len(seq)) <= len(full_protein)
            stop_ok = (
                not rec["ends_with_stop_codon"]
                or (offset + len(seq)) == len(full_protein)
            )
            mismatches = _aligned_mismatches(full_protein, offset, seq)
            ok = in_bounds and mut_end_ok and stop_ok and not mismatches
            eval_candidates.append((not ok, len(mismatches), offset, in_bounds, mut_end_ok, stop_ok, mismatches))

        _, _, offset, in_bounds, mut_end_ok, stop_ok, mismatches = min(
            eval_candidates, key=lambda item: (item[0], item[1])
        )
        if in_bounds and mut_end_ok and stop_ok and not mismatches:
            matched.append({
                **rec,
                "context_start0": offset,
            })
        else:
            contradicting.append({
                **rec,
                "context_start0": offset,
                "in_bounds": in_bounds,
                "mutation_end_agrees": mut_end_ok,
                "stop_agrees": stop_ok,
                "mismatches": mismatches,
            })

    if not matched and not contradicting:
        return {
            "status": "no_rna_context",
            "best_matching_context": None,
            "context_start0": None,
            "matched_contexts": [],
            "contradicting_contexts": [],
            "best_contradicting_context": None,
        }

    def _rank_key(item: Mapping[str, Any]) -> tuple[int, int, int, int]:
        return (
            item["supporting_fragments"],
            item["supporting_reads"],
            len(item["amino_acids"]),
            -item["rank"],
        )

    best_contra = max(contradicting, key=_rank_key) if contradicting else None

    if not matched:
        return {
            "status": "contradicted",
            "best_matching_context": None,
            "context_start0": None,
            "matched_contexts": [],
            "contradicting_contexts": contradicting,
            "best_contradicting_context": best_contra,
        }

    best_match = max(matched, key=_rank_key)
    max_match_len = max(len(m["amino_acids"]) for m in matched)
    longer_or_stronger_contra = [
        c for c in contradicting
        if (
            len(c["amino_acids"]) > max_match_len
            or (
                c["supporting_fragments"] > best_match["supporting_fragments"]
                and len(c["amino_acids"]) >= len(best_match["amino_acids"])
            )
        )
    ]
    if longer_or_stronger_contra:
        strongest_contra = max(longer_or_stronger_contra, key=_rank_key)
        return {
            "status": "contradicted",
            "best_matching_context": None,
            "context_start0": None,
            "matched_contexts": matched,
            "contradicting_contexts": contradicting,
            "best_contradicting_context": strongest_contra,
        }

    return {
        "status": "matched",
        "best_matching_context": best_match,
        "context_start0": best_match["context_start0"],
        "matched_contexts": matched,
        "contradicting_contexts": contradicting,
        "best_contradicting_context": best_contra,
    }


def _mutant_interval_for_effect(
        effect: Any,
        baseline_protein: str | None,
        mutant_protein: str,
) -> tuple[int, int]:
    """Infer 0-based ``(start, end)`` altered interval on ``mutant_protein``."""
    start = getattr(effect, "aa_mutation_start_offset", None)
    end = getattr(effect, "aa_mutation_end_offset", None)
    if (
        isinstance(start, int)
        and isinstance(end, int)
        and 0 <= start <= end <= len(mutant_protein)
    ):
        # For frameshifts / extensions the altered region extends to the protein end.
        if getattr(effect, "short_description", "") and "fs" in str(effect.short_description):
            return start, len(mutant_protein)
        return start, end
    if baseline_protein is not None:
        a = 0
        min_len = min(len(baseline_protein), len(mutant_protein))
        while a < min_len and baseline_protein[a] == mutant_protein[a]:
            a += 1
        w = len(baseline_protein)
        b = len(mutant_protein)
        while b > a and w > a and baseline_protein[w - 1] == mutant_protein[b - 1]:
            b -= 1
            w -= 1
        return a, b
    return 0, len(mutant_protein)


def _result_germline_variants(result: Any) -> set[Any]:
    germline: set[Any] = set()
    for gv in getattr(result, "germline_variants_in_top_protein_sequence", ()) or ():
        germline.add(gv)
    phase_group = getattr(result, "phase_group", None)
    if phase_group is not None:
        for gv in getattr(phase_group, "germline_variants", ()) or ():
            germline.add(gv)
    return germline


def _result_somatic_group_variants(result: Any) -> tuple[Any, ...]:
    germline = _result_germline_variants(result)
    effect = getattr(result, "predicted_effect", None)
    effect_variants = getattr(effect, "variants", None)
    if effect_variants:
        somatic = tuple(v for v in effect_variants if v not in germline)
        if somatic:
            return somatic
    return (result.variant,)


def _variant_sort_key(variant: Any) -> tuple[str, int, str, str]:
    return (
        str(getattr(variant, "contig", "")),
        int(getattr(variant, "start", 0)),
        str(getattr(variant, "ref", "")),
        str(getattr(variant, "alt", "")),
    )


def phased_full_protein_hypotheses(
        isovar_results: Sequence[Any],
        *,
        include_unverified: bool = False,
) -> list[dict[str, Any]]:
    """Build deduplicated, RNA-verified phased full-length mutant protein hypotheses.

    Consumes :class:`~isovar.IsovarResult` objects (such as those returned by
    :func:`~isovar.run_isovar`, which already applies Varcode's phase resolver
    and germline context), deduplicates cis co-somatic MNV groups so adjacent
    phased SNVs produce one phased full-length protein instead of separate
    unphased single-SNV ghosts, and verifies every candidate full-length
    protein with :func:`verify_full_protein_against_rna_contexts` so unphased
    or trans candidates contradicted by longer RNA translations are rejected.

    Parameters
    ----------
    isovar_results : sequence of IsovarResult
        Results from :func:`isovar.run_isovar`.
    include_unverified : bool, default False
        If ``True``, retain non-contradicted hypotheses that have no compatible
        local RNA translation (``status == "no_rna_context"``). Hypotheses
        explicitly contradicted by RNA are always rejected.

    Returns
    -------
    list of dict
        Deduplicated full-length mutant protein hypothesis records.
    """
    results = tuple(isovar_results)
    if not results:
        return []

    # Group results that belong to the same cis-phased somatic haplotype on a transcript.
    grouped: dict[tuple[str | None, tuple[Any, ...]], list[Any]] = {}
    for result in results:
        effect = getattr(result, "predicted_effect", None)
        if effect is None:
            continue
        transcript = getattr(effect, "transcript", None)
        tx_id = getattr(transcript, "id", None) if transcript is not None else None
        somatic_vars = tuple(sorted(_result_somatic_group_variants(result), key=_variant_sort_key))
        key = (_base_transcript_id(tx_id), somatic_vars)
        grouped.setdefault(key, []).append(result)

    hypotheses: list[dict[str, Any]] = []
    seen_output_keys: set[tuple[str | None, str, tuple[Any, ...]]] = set()

    for (_, somatic_vars), group_results in grouped.items():
        primary = group_results[0]
        effect = primary.predicted_effect
        transcript = getattr(effect, "transcript", None)
        tx_id = getattr(transcript, "id", None) if transcript is not None else None
        gene_name = (
            getattr(transcript, "gene_name", None)
            or getattr(effect, "gene_name", None)
            or ""
        )

        # Collect all observed local RNA ProteinSequence contexts across the group.
        all_contexts: list[Any] = []
        observed_germline: set[Any] = set()
        for r in group_results:
            observed_germline.update(_result_germline_variants(r))
            for ps in getattr(r, "sorted_protein_sequences", ()) or ():
                all_contexts.append(ps)

        # Evaluate each distinct realized full-length mutant protein outcome for this effect.
        seen_mutant_seqs: set[str] = set()
        for outcome_effect, baseline_protein, mutant_protein in effect_protein_comparisons(effect):
            if not mutant_protein or mutant_protein in seen_mutant_seqs:
                continue
            seen_mutant_seqs.add(mutant_protein)
            mut_start, mut_end = _mutant_interval_for_effect(
                outcome_effect or effect, baseline_protein, mutant_protein
            )
            genomic_mut_start = None
            if len(somatic_vars) == 1 and transcript is not None and getattr(transcript, "complete", False):
                cds_start = getattr(transcript, "first_start_codon_spliced_offset", None)
                if cds_start is not None:
                    try:
                        ref_cdna_start, _ = interbase_range_affected_by_variant_on_transcript(
                            somatic_vars[0], transcript
                        )
                    except Exception:
                        ref_cdna_start = None
                    if ref_cdna_start is not None and ref_cdna_start >= cds_start:
                        genomic_mut_start = (ref_cdna_start - cds_start) // 3
            verification = verify_full_protein_against_rna_contexts(
                mutant_protein,
                mut_start,
                mut_end,
                all_contexts,
                transcript_id=tx_id,
                genomic_mutation_start_idx=genomic_mut_start,
            )
            status = verification["status"]
            if status == "contradicted":
                continue
            if status == "no_rna_context" and not include_unverified:
                continue

            out_key = (_base_transcript_id(tx_id), mutant_protein, somatic_vars)
            if out_key in seen_output_keys:
                continue
            seen_output_keys.add(out_key)

            best_ctx = verification["best_matching_context"]
            hypotheses.append({
                "transcript_id": tx_id,
                "gene_name": gene_name,
                "full_protein_sequence": mutant_protein,
                "baseline_protein_sequence": baseline_protein,
                "mutation_start_idx": mut_start,
                "mutation_end_idx": mut_end,
                "somatic_variants": somatic_vars,
                "germline_variants": tuple(sorted(observed_germline, key=_variant_sort_key)),
                "predicted_effect": outcome_effect or effect,
                "verification_status": status,
                "best_context_aa": best_ctx["amino_acids"] if best_ctx else None,
                "context_start0": verification["context_start0"],
                "supporting_fragments": best_ctx["supporting_fragments"] if best_ctx else 0,
                "supporting_reads": best_ctx["supporting_reads"] if best_ctx else 0,
                "protein_completeness": "start_to_stop",
                "verification": verification,
            })

    return hypotheses
