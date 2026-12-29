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

Clusters noisy long reads (ONT / PacBio) by splice-junction chain and overlapping
connected components, separates well-supported phased alleles/haplotypes from
single-read sequencing errors, polishes each phased haplotype by majority vote
strictly over observed coordinates (never bridging uncovered zero-depth gaps or
filling uncovered gaps from reference), and attributes noisy reads to compatible
isoform candidates while preserving competing-paralog and shared-exon ambiguity.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass, field
from typing import Any, Sequence

from .rna_observation import RnaObservation
from .rna_path_geometry import Position, path_contains, position_runs

MIN_INTRON_GAP = 20

IntronSpan = tuple[int, int, tuple[Any, ...]]


@dataclass(frozen=True, slots=True)
class PolishedIsoformPath:
    """Consensus path emitted from a splice-chain haplotype cluster with per-base fragment support."""

    sequence: str
    positions: tuple[Position | None, ...]
    base_support: tuple[int, ...]
    deletion_support: dict[Position, int]
    cluster_fragments: int
    gap_bridge_support: dict[tuple[Position, Position], int] = field(default_factory=dict)


def observation_intron_spans(
    positions: Sequence[Position | None],
    *,
    min_intron_gap: int = MIN_INTRON_GAP,
) -> tuple[IntronSpan, ...]:
    """Return ordered ``(prev_q_last, next_q_first, junction)`` intron/structural spans.

    Small alignment deletions (``< min_intron_gap`` bp, default 20 bp) are
    treated as intra-exon indels rather than splice junctions so noisy ONT and
    PacBio reads with 1-19 bp sequencing deletions remain in the same isoform
    splice cluster.
    """
    runs = position_runs(positions)
    spans: list[IntronSpan] = []
    for prev_run, next_run in zip(runs, runs[1:]):
        _q0_a, q1_a, contig_a, low_a, high_a, strand_a = prev_run
        q0_b, _q1_b, contig_b, low_b, high_b, strand_b = next_run
        prev_q_last = q1_a - 1
        next_q_first = q0_b
        if (contig_a, strand_a) != (contig_b, strand_b):
            end_a = high_a if strand_a == "+" else low_a
            start_b = low_b if strand_b == "+" else high_b
            spans.append(
                (
                    prev_q_last,
                    next_q_first,
                    ("chimeric", contig_a, end_a, strand_a, contig_b, start_b, strand_b),
                )
            )
            continue
        if strand_a == "+":
            gap = low_b - high_a
            if gap >= min_intron_gap:
                spans.append((prev_q_last, next_q_first, (contig_a, high_a, low_b, "+")))
            elif gap < 0:
                spans.append(
                    (prev_q_last, next_q_first, ("noncollinear", contig_a, high_a, low_b, "+"))
                )
        else:
            gap = low_a - high_b
            if gap >= min_intron_gap:
                spans.append((prev_q_last, next_q_first, (contig_a, high_b, low_a, "-")))
            elif gap < 0:
                spans.append(
                    (prev_q_last, next_q_first, ("noncollinear", contig_a, low_a, high_b, "-"))
                )
    return tuple(spans)


def observation_splice_chain(
    positions: Sequence[Position | None],
    *,
    min_intron_gap: int = MIN_INTRON_GAP,
) -> tuple[tuple[Any, ...], ...]:
    """Return the ordered intron / structural junction chain of ``positions``."""
    return tuple(
        junction for _qa, _qb, junction in observation_intron_spans(positions, min_intron_gap=min_intron_gap)
    )


def observation_contig_strand(positions: Sequence[Position | None]) -> tuple[str, str] | None:
    """Return ``(contig, strand)`` of the first placed coordinate in ``positions``."""
    for pos in positions:
        if pos is not None:
            return pos[0], pos[2]
    return None


def split_overlapping_components(
    cluster_obs: Sequence[RnaObservation],
) -> list[list[RnaObservation]]:
    """Partition observations sharing a splice chain into coordinate-overlapping components.

    Prevents disjoint unspliced read piles (e.g., two different genes on the same
    chromosome or exon 1 and exon 3 with zero spanning reads) from being packed
    onto one backbone and stitched across uncovered zero-depth gaps.
    """
    n = len(cluster_obs)
    if n <= 1:
        return [list(cluster_obs)] if n == 1 else []
    parent = list(range(n))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    first_owner: dict[Position, int] = {}
    for idx, obs in enumerate(cluster_obs):
        for pos in obs.positions:
            if pos is None:
                continue
            prev = first_owner.get(pos)
            if prev is None:
                first_owner[pos] = idx
            else:
                ra, rb = find(prev), find(idx)
                if ra != rb:
                    parent[rb] = ra

    grouped: dict[int, list[RnaObservation]] = defaultdict(list)
    for idx, obs in enumerate(cluster_obs):
        grouped[find(idx)].append(obs)
    return list(grouped.values())


def build_cluster_backbone(
    cluster_obs: Sequence[RnaObservation],
    chain: tuple[tuple[Any, ...], ...],
    primary_strand: str,
    *,
    min_intron_gap: int = MIN_INTRON_GAP,
) -> tuple[list[Position], dict[tuple[int, Position], int], bool]:
    """Build an ordered genomic backbone respecting chimeric/inverted/back-spliced segment order.

    Returns ``(backbone, slot_pos_to_index, slotted)``. For collinear single-strand
    clusters ``slotted=False`` and all coordinates use slot ``0``. For clusters
    with chimeric or noncollinear junctions, coordinates are partitioned by
    splice-chain segment slot ``0..len(chain)`` and sorted in each slot's own
    genomic strand orientation.
    """
    needs_slots = any(j and j[0] in ("chimeric", "noncollinear") for j in chain)
    if not needs_slots:
        all_pos = {p for o in cluster_obs for p in o.positions if p is not None}
        backbone = sorted(
            all_pos,
            key=lambda p: (p[0], p[1] if primary_strand == "+" else -p[1], p[2]),
        )
        return backbone, {(0, p): i for i, p in enumerate(backbone)}, False

    slot_positions: list[set[Position]] = [set() for _ in range(len(chain) + 1)]
    for obs in cluster_obs:
        spans = observation_intron_spans(obs.positions, min_intron_gap=min_intron_gap)
        slot = 0
        span_idx = 0
        n_spans = len(spans)
        for q, pos in enumerate(obs.positions):
            while span_idx < n_spans and q >= spans[span_idx][1]:
                slot += 1
                span_idx += 1
            if pos is not None and slot < len(slot_positions):
                slot_positions[slot].add(pos)

    backbone = []
    slot_pos_to_index: dict[tuple[int, Position], int] = {}
    for slot, pos_set in enumerate(slot_positions):
        if not pos_set:
            continue
        sample_strand = next(iter(pos_set))[2]
        ordered = sorted(
            pos_set,
            key=lambda p: (p[0], p[1] if sample_strand == "+" else -p[1], p[2]),
        )
        for pos in ordered:
            slot_pos_to_index[(slot, pos)] = len(backbone)
            backbone.append(pos)
    return backbone, slot_pos_to_index, True


def extract_observation_alleles(
    obs: RnaObservation,
    backbone_index: dict[tuple[int, Position], int],
    *,
    slotted: bool = False,
    min_intron_gap: int = MIN_INTRON_GAP,
) -> tuple[
    int,
    int,
    dict[int, tuple[str, int]],
    dict[int, str],
    set[tuple[Position, Position]],
    set[tuple[int, int]],
]:
    """Map an observation onto ``backbone_index`` as sparse bases, deletions, and non-empty insertions.

    Only non-empty insertions are stored in ``ins_after_idx`` (avoiding dense
    ``""`` allocations across every base). Also returns direct intra-exon
    deletion ``gap_bridges`` (genomic gaps ``1 < gap < min_intron_gap``) and
    direct consecutive backbone bridges ``idx_bridges``.
    """
    base_by_idx: dict[int, tuple[str, int]] = {}
    ins_after_idx: dict[int, str] = {}
    gap_bridges: set[tuple[Position, Position]] = set()
    idx_bridges: set[tuple[int, int]] = set()
    placed_entries: list[tuple[int, int]] = []  # (query_idx, backbone_idx)

    quals = obs.qualities
    seq = obs.sequence
    spans = observation_intron_spans(obs.positions, min_intron_gap=min_intron_gap) if slotted else ()
    slot = 0
    span_idx = 0
    n_spans = len(spans)

    for q, pos in enumerate(obs.positions):
        if slotted:
            while span_idx < n_spans and q >= spans[span_idx][1]:
                slot += 1
                span_idx += 1
        if pos is None:
            continue
        b_idx = backbone_index.get((slot, pos))
        if b_idx is None:
            continue
        raw_q = None if not quals or q >= len(quals) else quals[q]
        weight = 20 if raw_q is None else max(1, int(raw_q))
        base_by_idx[b_idx] = (seq[q], weight)
        placed_entries.append((q, b_idx))

    if not placed_entries:
        return 0, -1, base_by_idx, ins_after_idx, gap_bridges, idx_bridges

    min_idx = min(b for _, b in placed_entries)
    max_idx = max(b for _, b in placed_entries)

    for (q_a, idx_a), (q_b, idx_b) in zip(placed_entries, placed_entries[1:]):
        pos_a = obs.positions[q_a]
        pos_b = obs.positions[q_b]
        if pos_a is None or pos_b is None:
            continue
        if idx_b <= idx_a:
            continue
        idx_bridges.add((idx_a, idx_b))
        # Retain any non-empty inserted bases between placed anchors (pure insertions,
        # complex indels, and untemplated splice-junction insertions).
        if q_b > q_a + 1:
            ins_after_idx[idx_a] = seq[q_a + 1 : q_b]

        if (pos_a[0], pos_a[2]) != (pos_b[0], pos_b[2]):
            continue
        genomic_gap = (
            (pos_b[1] - pos_a[1] - 1) if pos_a[2] == "+" else (pos_a[1] - pos_b[1] - 1)
        )
        if genomic_gap >= min_intron_gap or genomic_gap < 0:
            continue
        if genomic_gap > 0:
            gap_bridges.add((pos_a, pos_b))
        # Small intra-exon deletion spans backbone positions strictly between idx_a and idx_b.
        for missing_idx in range(idx_a + 1, idx_b):
            if missing_idx not in base_by_idx:
                base_by_idx[missing_idx] = ("-", 10)

    return min_idx, max_idx, base_by_idx, ins_after_idx, gap_bridges, idx_bridges


def _haplotype_sig_sort_key(sig: tuple[str | None, ...]) -> tuple[tuple[bool, str], ...]:
    """Total ordering over partial haplotype signatures containing ``None``."""
    return tuple((val is None, "" if val is None else val) for val in sig)


def polish_haplotype_cluster(
    members: list[
        tuple[
            int,
            int,
            int,
            dict[int, tuple[str, int]],
            dict[int, str],
            set[tuple[Position, Position]],
            set[tuple[int, int]],
        ]
    ],
    backbone: list[Position],
    *,
    min_allele_support: int,
) -> list[PolishedIsoformPath]:
    """Build contiguous polished consensus path(s) over observed positions of ``members``.

    Never stitches across zero-depth gaps lacking any directly bridging read.
    """
    if not members:
        return []
    cluster_frags = len({m[0] for m in members})
    base_frags: dict[int, dict[str, set[int]]] = defaultdict(lambda: defaultdict(set))
    base_quals: dict[int, Counter[str]] = defaultdict(Counter)
    ins_frags: dict[int, dict[str, set[int]]] = defaultdict(lambda: defaultdict(set))
    gap_frags: dict[tuple[Position, Position], set[int]] = defaultdict(set)
    bridged_steps: set[int] = set()

    for fid, _lo, _hi, bmap, imap, gbridges, ibridges in members:
        for idx, (allele, weight) in bmap.items():
            base_frags[idx][allele].add(fid)
            base_quals[idx][allele] += weight
        for idx, ins_seq in imap.items():
            ins_frags[idx][ins_seq].add(fid)
        for pair in gbridges:
            gap_frags[pair].add(fid)
        for idx_a, idx_b in ibridges:
            for step in range(idx_a, idx_b):
                bridged_steps.add(step)

    covered_indices = sorted(base_frags.keys())
    if not covered_indices:
        return []

    # Split into contiguous observed segments strictly where at least one read bridges
    # consecutive backbone coordinates (never fabricating joins across zero-depth gaps).
    segments: list[list[int]] = [[covered_indices[0]]]
    for idx in covered_indices[1:]:
        prev_idx = segments[-1][-1]
        if idx == prev_idx + 1 and prev_idx in bridged_steps:
            segments[-1].append(idx)
        else:
            segments.append([idx])

    results: list[PolishedIsoformPath] = []
    for seg in segments:
        seq_chars: list[str] = []
        pos_list: list[Position | None] = []
        support_list: list[int] = []
        deletion_support: dict[Position, int] = {}
        seg_gap_support: dict[tuple[Position, Position], int] = {}

        # Decide winning allele at every index in the segment first so insertion voting
        # only considers reads agreeing with the flanking non-deletion state.
        called_alleles: dict[int, str] = {}
        for idx in seg:
            counts = base_frags[idx]
            called_alleles[idx] = max(
                counts.keys(),
                key=lambda a: (len(counts[a]), base_quals[idx][a], a != "-", a),
            )

        seg_pos_set: set[Position] = set()
        for idx in seg:
            best_allele = called_alleles[idx]
            counts = base_frags[idx]
            if best_allele != "-":
                seq_chars.append(best_allele)
                pos_list.append(backbone[idx])
                support_list.append(len(counts[best_allele]))
                seg_pos_set.add(backbone[idx])
            else:
                deletion_support[backbone[idx]] = len(counts["-"])

            # Only consider insertions after non-deleted anchor positions; compare against
            # covering fragments at this site so a deletion+insertion chimera cannot form.
            if best_allele != "-" and idx in ins_frags:
                icounts = ins_frags[idx]
                best_ins = max(
                    icounts.keys(),
                    key=lambda s: (len(icounts[s]), -len(s), s),
                )
                ins_sup = len(icounts[best_ins])
                # Covering fragments that carried a non-deletion base at idx and span past idx.
                covering_at_idx = {
                    fid
                    for fid, _lo, hi, bmap, _imap, _gb, _ib in members
                    if idx in bmap and bmap[idx][0] != "-" and hi > idx
                }
                all_ins_fids = set().union(*icounts.values())
                no_ins_sup = len(covering_at_idx - all_ins_fids)
                if (
                    ins_sup >= min(min_allele_support, max(1, cluster_frags))
                    and ins_sup > no_ins_sup
                ):
                    for ch in best_ins:
                        seq_chars.append(ch)
                        pos_list.append(None)
                        support_list.append(ins_sup)

        for pair, fids in gap_frags.items():
            if pair[0] in seg_pos_set and pair[1] in seg_pos_set:
                seg_gap_support[pair] = len(fids)

        if seq_chars:
            results.append(
                PolishedIsoformPath(
                    sequence="".join(seq_chars),
                    positions=tuple(pos_list),
                    base_support=tuple(support_list),
                    deletion_support=deletion_support,
                    cluster_fragments=cluster_frags,
                    gap_bridge_support=seg_gap_support,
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
        pos_a = polished.positions[pq_a]
        pos_b = polished.positions[pq_b]
        if (
            pos_a is not None
            and pos_b is not None
            and polished.gap_bridge_support.get((pos_a, pos_b), 0) >= min_allele_support
        ):
            return True
        for c_pos in competitor_positions[cq_a + 1 : cq_b]:
            if c_pos is not None and polished.deletion_support.get(c_pos, 0) >= min_allele_support:
                return True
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
        Known reference transcript paths. Uncorroborated error hypotheses whose
        differences from a reference or higher-support polished path all have
        ``< min_allele_support`` distinct fragments are omitted so reads
        attribute directly to matching competitor(s).
    max_error_rate : float, optional
        Edit-rate tolerance used when filtering uncorroborated error hypotheses
        against reference or polished competitors (default 0.05).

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
    by_chain: dict[tuple[Any, ...], list[RnaObservation]] = defaultdict(list)
    for obs in observations:
        cs = observation_contig_strand(obs.positions)
        if cs is None:
            continue
        chain = observation_splice_chain(obs.positions, min_intron_gap=min_intron_gap)
        by_chain[(cs[0], cs[1], chain)].append(obs)

    # Split each splice-chain group into overlapping connected components so disjoint
    # read piles never bridge across uncovered zero-depth gaps.
    components: list[tuple[tuple[Any, ...], list[RnaObservation]]] = []
    for key, chain_obs in by_chain.items():
        for comp_idx, comp in enumerate(split_overlapping_components(chain_obs)):
            components.append(((*key, comp_idx), comp))

    # Order components by descending unique fragment support so abundant isoforms get priority.
    ranked_clusters = sorted(
        components,
        key=lambda item: (-len({o.identity[:2] for o in item[1]}), item[0]),
    )

    polished_by_key: dict[tuple[str, tuple[Position | None, ...]], PolishedIsoformPath] = {}
    for (_contig, strand, chain, _comp_idx), cluster_obs in ranked_clusters:
        if len(polished_by_key) >= max_paths:
            notes.add("path_limit")
            break
        distinct_frags = {o.identity[:2] for o in cluster_obs}
        if len(distinct_frags) == 1:
            longest = max(cluster_obs, key=lambda o: (len(o.sequence), o.sequence))
            key = (longest.sequence, tuple(longest.positions))
            if key not in polished_by_key:
                polished_by_key[key] = PolishedIsoformPath(
                    sequence=longest.sequence,
                    positions=tuple(longest.positions),
                    base_support=(1,) * len(longest.sequence),
                    deletion_support={},
                    cluster_fragments=1,
                    gap_bridge_support={},
                )
            continue

        # Map fragment identities to compact ints to keep per-base sets small.
        frag_to_id: dict[tuple[str, str], int] = {}
        for obs in cluster_obs:
            frag = obs.identity[:2]
            if frag not in frag_to_id:
                frag_to_id[frag] = len(frag_to_id)

        backbone, backbone_index, slotted = build_cluster_backbone(
            cluster_obs, chain, strand, min_intron_gap=min_intron_gap
        )

        parsed = []
        base_frags: dict[int, dict[str, set[int]]] = defaultdict(lambda: defaultdict(set))
        ins_frags: dict[int, dict[str, set[int]]] = defaultdict(lambda: defaultdict(set))
        for obs in cluster_obs:
            lo, hi, bmap, imap, gbridges, ibridges = extract_observation_alleles(
                obs, backbone_index, slotted=slotted, min_intron_gap=min_intron_gap
            )
            if hi < lo:
                continue
            fid = frag_to_id[obs.identity[:2]]
            parsed.append((fid, lo, hi, bmap, imap, gbridges, ibridges))
            for idx, (allele, _w) in bmap.items():
                base_frags[idx][allele].add(fid)
            for idx, ins_seq in imap.items():
                ins_frags[idx][ins_seq].add(fid)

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
            # Sparse ins_frags holds only non-empty insertions; derive "" count from non-deleted covering depth.
            covering_base: set[int] = set()
            if idx in base_frags:
                for allele, fset in base_frags[idx].items():
                    if allele != "-":
                        covering_base.update(fset)
            inserted = set().union(*imap.values())
            covering = covering_base | inserted
            if len(covering) < 2 * min_allele_support:
                continue
            no_ins_count = len(covering - inserted)
            supported = {
                s
                for s, fset in imap.items()
                if len(fset) >= min_allele_support
                and len(fset) / len(covering) >= min_allele_fraction
            }
            if no_ins_count >= min_allele_support and no_ins_count / len(covering) >= min_allele_fraction:
                supported.add("")
            if len(supported) >= 2:
                segregating_sites.append(("ins", idx, supported))

        if not segregating_sites:
            haplotype_groups = [parsed]
        else:
            sig_frags: dict[tuple[str | None, ...], set[int]] = defaultdict(set)
            read_sigs: list[tuple[str | None, ...]] = []
            for fid, _lo, hi, bmap, imap, _gb, _ib in parsed:
                sig_parts: list[str | None] = []
                for kind, idx, valid in segregating_sites:
                    if kind == "base":
                        val = bmap[idx][0] if idx in bmap else None
                    else:
                        if idx in imap:
                            val = imap[idx]
                        elif idx in bmap and hi > idx:
                            val = ""
                        else:
                            val = None
                    sig_parts.append(val if val in valid else None)
                sig = tuple(sig_parts)
                read_sigs.append(sig)
                if None not in sig:
                    sig_frags[sig].add(fid)

            haplotypes = sorted(
                (sig for sig, fset in sig_frags.items() if len(fset) >= min_allele_support),
                key=lambda s: (-len(sig_frags[s]), _haplotype_sig_sort_key(s)),
            )
            if not haplotypes:
                partial_frags: dict[tuple[str | None, ...], set[int]] = defaultdict(set)
                for (fid, *_), sig in zip(parsed, read_sigs):
                    if any(v is not None for v in sig):
                        partial_frags[sig].add(fid)
                haplotypes = sorted(
                    (
                        sig
                        for sig, fset in partial_frags.items()
                        if len(fset) >= min_allele_support
                    ),
                    key=lambda s: (-len(partial_frags[s]), _haplotype_sig_sort_key(s)),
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
                        scored.append((mismatches, -matches, _haplotype_sig_sort_key(h), h))
                    scored.sort()
                    best_mm, best_neg_m, _, _ = scored[0]
                    for mm, neg_m, _, h in scored:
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

    # Drop uncorroborated error hypotheses whose differences from a reference or
    # higher-support polished isoform all have < min_allele_support fragments.
    # Index competitors by (contig, strand) so unrelated chromosomes are skipped.
    kept_paths = list(polished_by_key.keys())
    if float(max_error_rate) > 0.0 and kept_paths:
        competitors_by_cs: dict[tuple[str, str], list[tuple[Any, ...]]] = defaultdict(list)
        for c_seq, c_pos in reference_paths:
            cs = observation_contig_strand(c_pos)
            if cs is None:
                continue
            c_pos_tuple = tuple(c_pos)
            c_spans = observation_intron_spans(c_pos_tuple, min_intron_gap=min_intron_gap)
            competitors_by_cs[cs].append(
                (
                    c_seq,
                    c_pos_tuple,
                    {pos: i for i, pos in enumerate(c_pos_tuple) if pos is not None},
                    c_spans,
                    None,
                )
            )
        for p in polished_by_key.values():
            if p.cluster_fragments < min_allele_support:
                continue
            cs = observation_contig_strand(p.positions)
            if cs is None:
                continue
            p_spans = observation_intron_spans(p.positions, min_intron_gap=min_intron_gap)
            competitors_by_cs[cs].append(
                (
                    p.sequence,
                    p.positions,
                    {pos: i for i, pos in enumerate(p.positions) if pos is not None},
                    p_spans,
                    p.cluster_fragments,
                )
            )
        if competitors_by_cs:
            filtered: list[tuple[str, tuple[Position | None, ...]]] = []
            for key in kept_paths:
                polished = polished_by_key[key]
                cs = observation_contig_strand(polished.positions)
                cands = competitors_by_cs.get(cs, ()) if cs is not None else ()
                q_spans = observation_intron_spans(polished.positions, min_intron_gap=min_intron_gap)
                absorbed = False
                for c_seq, c_pos, c_idx, c_spans, c_frags in cands:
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
                        candidate_intron_spans=c_spans,
                        query_intron_spans=q_spans,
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
        if not any(len(q[0]) > len(p[0]) and path_contains(q, p) for q in kept_paths)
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
    candidate_intron_spans: Sequence[IntronSpan] | None = None,
    query_intron_spans: Sequence[IntronSpan] | None = None,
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

    # Splice-junction compatibility within jointly covered genomic coordinates
    # using precomputed intron spans (O(#introns) instead of O(L) rescanning).
    q_spans = (
        observation_intron_spans(query_positions, min_intron_gap=min_intron_gap)
        if query_intron_spans is None
        else query_intron_spans
    )
    c_spans = (
        observation_intron_spans(candidate_positions, min_intron_gap=min_intron_gap)
        if candidate_intron_spans is None
        else candidate_intron_spans
    )
    obs_introns = {j for _qa, _qb, j in q_spans}
    cand_all_introns = (
        {j for _qa, _qb, j in c_spans} if candidate_introns is None else candidate_introns
    )
    if obs_introns - cand_all_introns:
        return None
    obs_sub_introns = {
        j for qa, qb, j in q_spans if qa >= first_obs_q and qb <= last_obs_q
    }
    cand_sub_introns = {
        j for qa, qb, j in c_spans if qa >= cand_lo and qb < cand_hi
    }
    if obs_sub_introns != cand_sub_introns:
        return None

    # Count substitutions at shared placed positions + indels/junction insertions between anchors.
    edits = sum(1 for oq, cq in shared_pairs if query_sequence[oq] != candidate_sequence[cq])
    shared_placed = len(shared_pairs)
    indel_bases = 0
    for (oq_a, cq_a), (oq_b, cq_b) in zip(shared_pairs, shared_pairs[1:]):
        obs_between = oq_b - oq_a - 1
        cand_between = cq_b - cq_a - 1
        if obs_between == 0 and cand_between == 0:
            continue
        if obs_between == cand_between:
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
    candidate_intron_spans: Sequence[IntronSpan] | None = None,
    query_intron_spans: Sequence[IntronSpan] | None = None,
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
        candidate_intron_spans=candidate_intron_spans,
        query_intron_spans=query_intron_spans,
    )
