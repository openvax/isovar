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

"""Error-tolerant long-read isoform consensus assembly and compatibility matching (#1049).

Clusters noisy long reads (ONT / PacBio) by splice-junction chain, separates
well-supported phased alleles/haplotypes from single-read sequencing errors,
polishes each phased haplotype by majority vote strictly over observed
coordinates (never filling uncovered gaps from reference), and attributes noisy
reads to compatible isoform candidates while preserving competing-paralog and
shared-exon ambiguity.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from typing import Any, Sequence

from .rna_observation import RnaObservation
from .rna_path_geometry import Position, position_runs

MIN_INTRON_GAP = 20


@dataclass(frozen=True, slots=True)
class PolishedIsoformPath:
    """Consensus path emitted from a splice-chain haplotype cluster with per-base fragment support."""

    sequence: str
    positions: tuple[Position | None, ...]
    base_support: tuple[int, ...]
    deletion_support: dict[Position, int]
    cluster_fragments: int


def observation_splice_chain(
    positions: Sequence[Position | None],
    *,
    min_intron_gap: int = MIN_INTRON_GAP,
) -> tuple[tuple[Any, ...], ...]:
    """Return the ordered intron / structural junction chain of ``positions``.

    Small alignment deletions (``< min_intron_gap`` bp, default 20 bp) are
    treated as intra-exon indels rather than splice junctions so noisy ONT and
    PacBio reads with 1-19 bp sequencing deletions remain in the same isoform
    splice cluster.
    """
    runs = position_runs(positions)
    junctions: list[tuple[Any, ...]] = []
    for prev_run, next_run in zip(runs, runs[1:]):
        _, _, contig_a, low_a, high_a, strand_a = prev_run
        _, _, contig_b, low_b, high_b, strand_b = next_run
        if (contig_a, strand_a) != (contig_b, strand_b):
            end_a = high_a if strand_a == "+" else low_a
            start_b = low_b if strand_b == "+" else high_b
            junctions.append(("chimeric", contig_a, end_a, strand_a, contig_b, start_b, strand_b))
            continue
        if strand_a == "+":
            gap = low_b - high_a
            if gap >= min_intron_gap:
                junctions.append((contig_a, high_a, low_b, "+"))
            elif gap < 0:
                junctions.append(("noncollinear", contig_a, high_a, low_b, "+"))
        else:
            gap = low_a - high_b
            if gap >= min_intron_gap:
                junctions.append((contig_a, high_b, low_a, "-"))
            elif gap < 0:
                junctions.append(("noncollinear", contig_a, low_a, high_b, "-"))
    return tuple(junctions)


def observation_contig_strand(positions: Sequence[Position | None]) -> tuple[str, str] | None:
    """Return ``(contig, strand)`` of the first placed coordinate in ``positions``."""
    for pos in positions:
        if pos is not None:
            return pos[0], pos[2]
    return None


def extract_observation_alleles(
    obs: RnaObservation,
    backbone_index: dict[Position, int],
    *,
    min_intron_gap: int = MIN_INTRON_GAP,
) -> tuple[int, int, dict[int, tuple[str, int]], dict[int, str]]:
    """Map an observation onto ``backbone_index`` as per-index bases/deletions and insertions.

    Returns ``(min_idx, max_idx, base_by_idx, ins_after_idx)`` where
    ``base_by_idx[idx] = (allele, qual)`` with ``allele`` in ``{"A","C","G","T","-"}``,
    and ``ins_after_idx[idx]`` is the inserted string (``""`` if contiguous with no
    insertion) immediately following backbone index ``idx``.
    """
    base_by_idx: dict[int, tuple[str, int]] = {}
    ins_after_idx: dict[int, str] = {}
    placed_entries: list[tuple[int, int]] = []  # (query_idx, backbone_idx)

    quals = obs.qualities
    seq = obs.sequence
    for q, pos in enumerate(obs.positions):
        if pos is None:
            continue
        b_idx = backbone_index.get(pos)
        if b_idx is None:
            continue
        raw_q = None if quals is None else quals[q]
        weight = 20 if raw_q is None else max(1, int(raw_q))
        base_by_idx[b_idx] = (seq[q], weight)
        placed_entries.append((q, b_idx))

    if not placed_entries:
        return 0, -1, base_by_idx, ins_after_idx

    min_idx = min(b for _, b in placed_entries)
    max_idx = max(b for _, b in placed_entries)

    for (q_a, idx_a), (q_b, idx_b) in zip(placed_entries, placed_entries[1:]):
        pos_a = obs.positions[q_a]
        pos_b = obs.positions[q_b]
        if pos_a is None or pos_b is None:
            continue
        if (pos_a[0], pos_a[2]) != (pos_b[0], pos_b[2]):
            continue
        genomic_gap = (
            (pos_b[1] - pos_a[1] - 1) if pos_a[2] == "+" else (pos_a[1] - pos_b[1] - 1)
        )
        if genomic_gap >= min_intron_gap or idx_b <= idx_a:
            continue
        # Small intra-exon deletion spans backbone positions strictly between idx_a and idx_b.
        for missing_idx in range(idx_a + 1, idx_b):
            if missing_idx not in base_by_idx:
                base_by_idx[missing_idx] = ("-", 10)
        # Pure insertion (unplaced query bases between adjacent placed bases).
        if idx_b == idx_a + 1:
            ins_seq = seq[q_a + 1 : q_b] if q_b > q_a + 1 else ""
            ins_after_idx[idx_a] = ins_seq

    return min_idx, max_idx, base_by_idx, ins_after_idx


def polish_haplotype_cluster(
    members: list[tuple[RnaObservation, int, int, dict[int, tuple[str, int]], dict[int, str]]],
    backbone: list[Position],
    *,
    min_allele_support: int,
) -> list[PolishedIsoformPath]:
    """Build contiguous polished consensus path(s) over observed positions of ``members``."""
    if not members:
        return []
    cluster_frags = len({m[0].identity[:2] for m in members})
    base_frags: dict[int, dict[str, set[tuple[str, str]]]] = defaultdict(lambda: defaultdict(set))
    base_quals: dict[int, Counter[str]] = defaultdict(Counter)
    ins_frags: dict[int, dict[str, set[tuple[str, str]]]] = defaultdict(lambda: defaultdict(set))

    for obs, _lo, _hi, bmap, imap in members:
        frag = obs.identity[:2]
        for idx, (allele, weight) in bmap.items():
            base_frags[idx][allele].add(frag)
            base_quals[idx][allele] += weight
        for idx, ins_seq in imap.items():
            ins_frags[idx][ins_seq].add(frag)

    covered_indices = sorted(base_frags.keys())
    if not covered_indices:
        return []

    # Split into contiguous observed segments (never invent bases across uncovered zero-depth gaps).
    segments: list[list[int]] = [[covered_indices[0]]]
    for idx in covered_indices[1:]:
        if idx == segments[-1][-1] + 1:
            segments[-1].append(idx)
        else:
            segments.append([idx])

    results: list[PolishedIsoformPath] = []
    for seg in segments:
        seq_chars: list[str] = []
        pos_list: list[Position | None] = []
        support_list: list[int] = []
        deletion_support: dict[Position, int] = {}
        for idx in seg:
            counts = base_frags[idx]
            # Rank alleles by (distinct fragment support, total quality weight, prefer non-deletion on tie)
            best_allele = max(
                counts.keys(),
                key=lambda a: (len(counts[a]), base_quals[idx][a], a != "-", a),
            )
            if best_allele != "-":
                seq_chars.append(best_allele)
                pos_list.append(backbone[idx])
                support_list.append(len(counts[best_allele]))
            else:
                deletion_support[backbone[idx]] = len(counts["-"])
            if idx in ins_frags:
                icounts = ins_frags[idx]
                best_ins = max(
                    icounts.keys(),
                    key=lambda s: (len(icounts[s]), s == "", -len(s), s),
                )
                if best_ins and len(icounts[best_ins]) >= min(
                    min_allele_support, max(1, cluster_frags)
                ):
                    ins_sup = len(icounts[best_ins])
                    for ch in best_ins:
                        seq_chars.append(ch)
                        pos_list.append(None)
                        support_list.append(ins_sup)
        if seq_chars:
            results.append(
                PolishedIsoformPath(
                    sequence="".join(seq_chars),
                    positions=tuple(pos_list),
                    base_support=tuple(support_list),
                    deletion_support=deletion_support,
                    cluster_fragments=cluster_frags,
                )
            )
    return results


def has_supported_difference(
    polished: PolishedIsoformPath,
    competitor_sequence: str,
    competitor_positions: Sequence[Position | None],
    competitor_index: dict[Position, int],
    min_allele_support: int,
) -> bool:
    """Return True if at least one difference from ``competitor`` has >= ``min_allele_support`` fragments."""
    shared_pairs: list[tuple[int, int]] = []
    for pq, pos in enumerate(polished.positions):
        if pos is None:
            continue
        cq = competitor_index.get(pos)
        if cq is not None:
            shared_pairs.append((pq, cq))
    if not shared_pairs:
        return True

    first_pq = shared_pairs[0][0]
    last_pq = shared_pairs[-1][0]
    for q in range(first_pq):
        if polished.base_support[q] >= min_allele_support:
            return True
    for q in range(last_pq + 1, len(polished.sequence)):
        if polished.base_support[q] >= min_allele_support:
            return True

    for pq, cq in shared_pairs:
        if polished.sequence[pq] != competitor_sequence[cq]:
            if polished.base_support[pq] >= min_allele_support:
                return True

    for (pq_a, cq_a), (pq_b, cq_b) in zip(shared_pairs, shared_pairs[1:]):
        p_between = polished.sequence[pq_a + 1 : pq_b]
        c_between = competitor_sequence[cq_a + 1 : cq_b]
        if p_between == c_between and (
            tuple(polished.positions[pq_a + 1 : pq_b])
            == tuple(competitor_positions[cq_a + 1 : cq_b])
        ):
            continue
        for q in range(pq_a + 1, pq_b):
            if polished.base_support[q] >= min_allele_support:
                return True
        for c_pos in competitor_positions[cq_a + 1 : cq_b]:
            if c_pos is not None and polished.deletion_support.get(c_pos, 0) >= min_allele_support:
                return True
    return False


def is_subpath_contained(
    first: tuple[str, Sequence[Position | None]],
    second: tuple[str, Sequence[Position | None]],
) -> bool:
    """Return True if ``second`` appears verbatim with matching coordinates inside ``first``."""
    sequence, positions = first
    other, mapping = second
    start = sequence.find(other)
    while start >= 0:
        if tuple(positions[start : start + len(other)]) == tuple(mapping):
            return True
        start = sequence.find(other, start + 1)
    return False


def assemble_error_tolerant_isoforms(
    observations: Sequence[RnaObservation],
    *,
    max_paths: int = 256,
    min_allele_support: int = 2,
    min_allele_fraction: float = 0.20,
    min_intron_gap: int = MIN_INTRON_GAP,
    reference_paths: Sequence[tuple[str, Sequence[Position | None]]] = (),
    max_error_rate: float = 0.05,
) -> tuple[list[tuple[str, tuple[Position | None, ...]]], set[str]]:
    """Cluster noisy long-read observations by splice chain, phase true alleles, and polish consensus.

    Parameters
    ----------
    observations : sequence of RnaObservation
        Target-oriented read observations.
    max_paths : int, optional
        Maximum number of polished paths retained (default 256).
    min_allele_support : int, optional
        Minimum distinct fragments required to call a segregating allele or
        phased haplotype site (default 2).
    min_allele_fraction : float, optional
        Minimum fraction of fragments covering a position required for an
        allele to be treated as segregating rather than sequencing error
        (default 0.20).
    min_intron_gap : int, optional
        Minimum genomic gap treated as a splice junction rather than an
        intra-exon sequencing deletion (default 20 bp).
    reference_paths : sequence of (sequence, positions), optional
        Known reference transcript paths. Low-support unpolished paths
        (``< min_allele_support`` distinct fragments) that are contained within
        a reference path or a higher-support polished path within
        ``max_error_rate`` are omitted so their reads attribute directly to the
        matching competitor(s) instead of creating spurious self-matching
        singleton hypotheses. Genuine novel splice paths remain preserved.
    max_error_rate : float, optional
        Edit-rate tolerance used when filtering redundant low-support
        unpolished paths against reference or polished competitors (default 0.05).

    Returns
    -------
    tuple[list[tuple[str, tuple]], set[str]]
        Deduplicated maximal polished ``(sequence, positions)`` paths and limitation notes.
    """
    if max_paths < 1:
        raise ValueError("max_paths must be a positive integer")
    if min_allele_support < 1:
        raise ValueError("min_allele_support must be a positive integer")
    if not 0.0 < min_allele_fraction <= 0.5:
        raise ValueError("min_allele_fraction must be in (0, 0.5]")
    if (
        isinstance(max_error_rate, bool)
        or not isinstance(max_error_rate, (int, float))
        or not 0.0 <= float(max_error_rate) < 0.5
    ):
        raise ValueError("max_error_rate must be in [0.0, 0.5)")

    notes: set[str] = set()
    by_cluster: dict[tuple[Any, ...], list[RnaObservation]] = defaultdict(list)
    for obs in observations:
        cs = observation_contig_strand(obs.positions)
        if cs is None:
            continue
        chain = observation_splice_chain(obs.positions, min_intron_gap=min_intron_gap)
        by_cluster[(cs[0], cs[1], chain)].append(obs)

    # Order clusters by descending unique fragment support so abundant isoforms get priority.
    ranked_clusters = sorted(
        by_cluster.items(),
        key=lambda item: (-len({o.identity[:2] for o in item[1]}), item[0]),
    )

    polished_by_key: dict[tuple[str, tuple[Position | None, ...]], PolishedIsoformPath] = {}
    for (_contig, strand, _chain), cluster_obs in ranked_clusters:
        if len(polished_by_key) >= max_paths:
            notes.add("path_limit")
            break
        distinct_frags = {o.identity[:2] for o in cluster_obs}
        if len(distinct_frags) == 1:
            # Single-fragment splice cluster: retain observed sequence directly without altering it.
            longest = max(cluster_obs, key=lambda o: (len(o.sequence), o.sequence))
            key = (longest.sequence, tuple(longest.positions))
            if key not in polished_by_key:
                polished_by_key[key] = PolishedIsoformPath(
                    sequence=longest.sequence,
                    positions=tuple(longest.positions),
                    base_support=(1,) * len(longest.sequence),
                    deletion_support={},
                    cluster_fragments=1,
                )
            continue

        # Build ordered genomic backbone for all placed positions observed in this splice cluster.
        all_pos = {p for o in cluster_obs for p in o.positions if p is not None}
        backbone = sorted(
            all_pos,
            key=lambda p: (p[0], p[1] if strand == "+" else -p[1], p[2]),
        )
        backbone_index = {p: i for i, p in enumerate(backbone)}

        parsed = []
        base_frags: dict[int, dict[str, set[tuple[str, str]]]] = defaultdict(
            lambda: defaultdict(set)
        )
        ins_frags: dict[int, dict[str, set[tuple[str, str]]]] = defaultdict(
            lambda: defaultdict(set)
        )
        for obs in cluster_obs:
            lo, hi, bmap, imap = extract_observation_alleles(
                obs, backbone_index, min_intron_gap=min_intron_gap
            )
            if hi < lo:
                continue
            parsed.append((obs, lo, hi, bmap, imap))
            frag = obs.identity[:2]
            for idx, (allele, _w) in bmap.items():
                base_frags[idx][allele].add(frag)
            for idx, ins_seq in imap.items():
                ins_frags[idx][ins_seq].add(frag)

        # Find segregating sites (genuine polymorphisms / phased alleles) vs random errors.
        segregating_sites: list[tuple[str, int, set[str]]] = []
        for idx, amap in sorted(base_frags.items()):
            covering = set().union(*amap.values())
            if len(covering) < 2 * min_allele_support:
                continue
            supported = {
                a
                for a, fset in amap.items()
                if len(fset) >= min_allele_support
                and len(fset) / len(covering) >= min_allele_fraction
            }
            if len(supported) >= 2:
                segregating_sites.append(("base", idx, supported))
        for idx, imap in sorted(ins_frags.items()):
            covering = set().union(*imap.values())
            if len(covering) < 2 * min_allele_support:
                continue
            supported = {
                s
                for s, fset in imap.items()
                if len(fset) >= min_allele_support
                and len(fset) / len(covering) >= min_allele_fraction
            }
            if len(supported) >= 2:
                segregating_sites.append(("ins", idx, supported))

        if not segregating_sites:
            haplotype_groups = [parsed]
        else:
            # Extract per-read allele signature across segregating sites.
            sig_frags: dict[tuple[str | None, ...], set[tuple[str, str]]] = defaultdict(set)
            read_sigs: list[tuple[str | None, ...]] = []
            for obs, _lo, _hi, bmap, imap in parsed:
                sig_parts: list[str | None] = []
                for kind, idx, valid in segregating_sites:
                    if kind == "base":
                        val = bmap[idx][0] if idx in bmap else None
                    else:
                        val = imap.get(idx)
                    sig_parts.append(val if val in valid else None)
                sig = tuple(sig_parts)
                read_sigs.append(sig)
                if None not in sig:
                    sig_frags[sig].add(obs.identity[:2])

            # Seed phased haplotypes from complete well-supported signatures (falling back to partial if needed).
            haplotypes = sorted(
                (sig for sig, fset in sig_frags.items() if len(fset) >= min_allele_support),
                key=lambda s: (-len(sig_frags[s]), s),
            )
            if not haplotypes:
                partial_frags: dict[tuple[str | None, ...], set[tuple[str, str]]] = defaultdict(set)
                for (obs, *_), sig in zip(parsed, read_sigs):
                    if any(v is not None for v in sig):
                        partial_frags[sig].add(obs.identity[:2])
                haplotypes = sorted(
                    (
                        sig
                        for sig, fset in partial_frags.items()
                        if len(fset) >= min_allele_support
                    ),
                    key=lambda s: (-len(partial_frags[s]), s),
                )
            if not haplotypes:
                haplotype_groups = [parsed]
            else:
                buckets: dict[tuple[str | None, ...], list[Any]] = {h: [] for h in haplotypes}
                for item, sig in zip(parsed, read_sigs):
                    scored = []
                    for h in haplotypes:
                        mismatches = 0
                        matches = 0
                        for a, b in zip(sig, h):
                            if a is None or b is None:
                                continue
                            if a == b:
                                matches += 1
                            else:
                                mismatches += 1
                        scored.append((mismatches, -matches, h))
                    scored.sort()
                    best_mm, best_neg_m, _ = scored[0]
                    for mm, neg_m, h in scored:
                        if mm == best_mm and neg_m == best_neg_m:
                            buckets[h].append(item)
                haplotype_groups = [buckets[h] for h in haplotypes if buckets[h]]

        for group in haplotype_groups:
            for polished in polish_haplotype_cluster(
                group, backbone, min_allele_support=min_allele_support
            ):
                key = (polished.sequence, polished.positions)
                if len(polished_by_key) >= max_paths and key not in polished_by_key:
                    notes.add("path_limit")
                    break
                prev = polished_by_key.get(key)
                if prev is None or polished.cluster_fragments > prev.cluster_fragments:
                    polished_by_key[key] = polished

    # Drop uncorroborated error hypotheses: when a polished path differs from a
    # known reference transcript (or higher-support polished isoform) within
    # max_error_rate AND every differing base/indel has < min_allele_support
    # distinct fragments (e.g. a singleton noisy read or a depth-2 1-vs-1 tie),
    # omit it so reads attribute cleanly to the true competitor(s).
    kept_paths = list(polished_by_key.keys())
    if float(max_error_rate) > 0.0 and kept_paths:
        ref_competitors = [
            (
                c_seq,
                tuple(c_pos),
                {pos: i for i, pos in enumerate(c_pos) if pos is not None},
                set(observation_splice_chain(c_pos, min_intron_gap=min_intron_gap)),
                None,
            )
            for c_seq, c_pos in reference_paths
        ]
        polished_competitors = [
            (
                p.sequence,
                p.positions,
                {pos: i for i, pos in enumerate(p.positions) if pos is not None},
                set(observation_splice_chain(p.positions, min_intron_gap=min_intron_gap)),
                p.cluster_fragments,
            )
            for p in polished_by_key.values()
            if p.cluster_fragments >= min_allele_support
        ]
        all_competitors = [*ref_competitors, *polished_competitors]
        if all_competitors:
            filtered: list[tuple[str, tuple[Position | None, ...]]] = []
            for key in kept_paths:
                polished = polished_by_key[key]
                absorbed = False
                for c_seq, c_pos, c_idx, c_introns, c_frags in all_competitors:
                    if c_seq == polished.sequence and c_pos == polished.positions:
                        continue
                    if c_frags is not None and c_frags <= polished.cluster_fragments:
                        continue
                    match = error_tolerant_path_match(
                        c_seq,
                        c_pos,
                        polished.sequence,
                        polished.positions,
                        max_error_rate=float(max_error_rate),
                        min_intron_gap=min_intron_gap,
                        candidate_index=c_idx,
                        candidate_introns=c_introns,
                    )
                    if match is None or not match[4] or match[2] == 0:
                        continue
                    if not has_supported_difference(
                        polished, c_seq, c_pos, c_idx, min_allele_support
                    ):
                        absorbed = True
                        break
                if not absorbed:
                    filtered.append(key)
            kept_paths = filtered

    # Retain maximal paths only, matching assemble_rna_paths semantics.
    maximal = [
        p
        for p in kept_paths
        if not any(len(q[0]) > len(p[0]) and is_subpath_contained(q, p) for q in kept_paths)
    ]
    return maximal, notes


def error_tolerant_path_match(
    candidate_sequence: str,
    candidate_positions: Sequence[Position | None],
    query_sequence: str,
    query_positions: Sequence[Position | None],
    *,
    max_error_rate: float = 0.05,
    min_intron_gap: int = MIN_INTRON_GAP,
    candidate_index: dict[Position, int] | None = None,
    candidate_introns: set[tuple[Any, ...]] | None = None,
) -> tuple[int, int, int, int, bool] | None:
    """Compare a noisy RNA sequence path against a candidate isoform path.

    Requires splice-junction compatibility over their jointly covered span and
    rejects structural divergence at exon boundaries (e.g., intron retention vs
    spliced exons).

    Returns ``(cand_lo, cand_hi, edits, aligned_bases, contained)`` if the
    query matches within ``max_error_rate``, else ``None``.
    """
    if max_error_rate < 0.0:
        raise ValueError("max_error_rate must be nonnegative")

    pos_to_cand = (
        {p: i for i, p in enumerate(candidate_positions) if p is not None}
        if candidate_index is None
        else candidate_index
    )

    shared_pairs: list[tuple[int, int]] = []  # (query_q, cand_q)
    for q, pos in enumerate(query_positions):
        if pos is None:
            continue
        c_idx = pos_to_cand.get(pos)
        if c_idx is not None:
            shared_pairs.append((q, c_idx))

    if not shared_pairs:
        return None

    # Require collinear monotonicity along the candidate path.
    cand_indices = [c for _, c in shared_pairs]
    if any(b <= a for a, b in zip(cand_indices, cand_indices[1:])):
        return None

    first_obs_q, cand_lo = shared_pairs[0]
    last_obs_q, cand_hi_incl = shared_pairs[-1]
    cand_hi = cand_hi_incl + 1

    # Reject structural divergence at left/right boundaries (e.g., intron retention
    # extending into an intron while the candidate continues into the next exon).
    left_overhang_placed = sum(1 for q in range(first_obs_q) if query_positions[q] is not None)
    right_overhang_placed = sum(
        1 for q in range(last_obs_q + 1, len(query_positions)) if query_positions[q] is not None
    )
    if left_overhang_placed > 0 and any(p is not None for p in candidate_positions[:cand_lo]):
        return None
    if right_overhang_placed > 0 and any(p is not None for p in candidate_positions[cand_hi:]):
        return None

    # Splice-junction compatibility within jointly covered genomic coordinates.
    obs_introns = set(observation_splice_chain(query_positions, min_intron_gap=min_intron_gap))
    cand_sub_introns = set(
        observation_splice_chain(candidate_positions[cand_lo:cand_hi], min_intron_gap=min_intron_gap)
    )
    if candidate_introns is None:
        candidate_introns = set(
            observation_splice_chain(candidate_positions, min_intron_gap=min_intron_gap)
        )

    # Every intron observed inside the candidate span must exist in the candidate,
    # and every candidate intron inside the query's span must be observed.
    obs_sub_introns = set(
        observation_splice_chain(
            query_positions[first_obs_q : last_obs_q + 1], min_intron_gap=min_intron_gap
        )
    )
    if obs_sub_introns != cand_sub_introns:
        return None
    if obs_introns - candidate_introns:
        return None

    # Count substitutions at shared placed positions + intra-exon indels between shared anchors.
    edits = sum(1 for oq, cq in shared_pairs if query_sequence[oq] != candidate_sequence[cq])
    shared_placed = len(shared_pairs)
    indel_bases = 0
    for (oq_a, cq_a), (oq_b, cq_b) in zip(shared_pairs, shared_pairs[1:]):
        pos_a = query_positions[oq_a]
        pos_b = query_positions[oq_b]
        if pos_a is not None and pos_b is not None and (pos_a[0], pos_a[2]) == (pos_b[0], pos_b[2]):
            genomic_gap = (
                (pos_b[1] - pos_a[1] - 1) if pos_a[2] == "+" else (pos_a[1] - pos_b[1] - 1)
            )
            if genomic_gap >= min_intron_gap:
                # Intron jump: only count unplaced/extra query bases across the junction.
                obs_between = oq_b - oq_a - 1
                cand_between = cq_b - cq_a - 1
                if obs_between != cand_between:
                    indel_bases += abs(obs_between - cand_between)
                elif obs_between > 0:
                    edits += sum(
                        1
                        for a, b in zip(
                            query_sequence[oq_a + 1 : oq_b], candidate_sequence[cq_a + 1 : cq_b]
                        )
                        if a != b
                    )
                continue
        obs_between = oq_b - oq_a - 1
        cand_between = cq_b - cq_a - 1
        if obs_between == cand_between and obs_between > 0:
            edits += sum(
                1
                for a, b in zip(
                    query_sequence[oq_a + 1 : oq_b], candidate_sequence[cq_a + 1 : cq_b]
                )
                if a != b
            )
            shared_placed += obs_between
        else:
            indel_bases += abs(obs_between - cand_between) + min(obs_between, cand_between)

    # Check overhangs outside [first_obs_q, last_obs_q] for containment.
    overhang_placed = left_overhang_placed + right_overhang_placed
    total_overhang = first_obs_q + (len(query_sequence) - 1 - last_obs_q)
    unplaced_overhang = total_overhang - overhang_placed
    contained = overhang_placed == 0 and unplaced_overhang == 0
    if not contained:
        # Allow tiny terminal unplaced/mismatched ends only if all placed overhangs are zero
        # and total edits including unplaced ends stay within max_error_rate.
        if overhang_placed == 0 and unplaced_overhang <= max(
            2, int(len(query_sequence) * max_error_rate)
        ):
            indel_bases += unplaced_overhang
            contained = True

    total_edits = edits + indel_bases
    aligned_bases = shared_placed + indel_bases
    if aligned_bases == 0 or total_edits / aligned_bases > max_error_rate + 1e-12:
        return None
    return cand_lo, cand_hi, total_edits, aligned_bases, contained


def error_tolerant_observation_match(
    candidate_sequence: str,
    candidate_positions: Sequence[Position | None],
    observation: RnaObservation,
    *,
    max_error_rate: float = 0.05,
    min_intron_gap: int = MIN_INTRON_GAP,
    candidate_index: dict[Position, int] | None = None,
    candidate_introns: set[tuple[Any, ...]] | None = None,
) -> tuple[int, int, int, int, bool] | None:
    """Compare a noisy ``RnaObservation`` against a candidate isoform path."""
    return error_tolerant_path_match(
        candidate_sequence,
        candidate_positions,
        observation.sequence,
        observation.positions,
        max_error_rate=max_error_rate,
        min_intron_gap=min_intron_gap,
        candidate_index=candidate_index,
        candidate_introns=candidate_introns,
    )
