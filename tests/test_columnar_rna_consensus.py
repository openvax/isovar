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

"""Unit and regression tests for columnar RNA consensus and indexed containment (#1111 PR 1)."""

from __future__ import annotations

from collections import Counter
from pathlib import Path
import random

import pysam
import pytest

from isovar.fusion import FusionReference
from isovar.long_read_isoforms import (
    CandidateMatchIndex,
    assemble_error_tolerant_isoforms,
    error_tolerant_observation_match,
    error_tolerant_path_match,
    observation_intron_spans,
    split_overlapping_components,
)
from isovar.read_collector import ReadCollector
from isovar.read_identity import segment_identity
from isovar.rna_observation import (
    ObservationGeometryCache,
    RnaObservation,
    build_segment_observations,
)
from isovar.rna_path_geometry import (
    PathPositions,
    path_contains,
    position_runs,
    prune_contained_paths,
)
from isovar.transcript_path_frames import TranscriptPathModel


def _make_obs(
    name: str,
    seq: str,
    positions,
    *,
    qualities=(),
    group: str = "a",
    mate: int = 0,
) -> RnaObservation:
    pp = positions if isinstance(positions, PathPositions) else PathPositions(positions)
    return RnaObservation(
        key=f"{group}:{name}:{mate}+",
        identity=(group, name, mate),
        records=(f"{group}:{name}:{mate}",),
        sequence=seq,
        positions=pp,
        breaks=(),
        reverse_complement=False,
        query_interval=(0, len(seq)),
        missing_qualities=not qualities,
        secondary=False,
        qualities=tuple(qualities),
    )


def test_prune_contained_paths_matches_bruteforce_including_chimeric_and_unplaced():
    e1 = [("chr1", p, "+") for p in range(100, 110)]
    e2 = [("chr2", p, "-") for p in range(509, 499, -1)]
    chim_long = ("ACGTACGTAC" + "TTGGCCAATT", PathPositions(e1 + e2))
    sub_e1 = ("ACGTACGTAC", PathPositions(e1))
    sub_e2 = ("TTGGCCAATT", PathPositions(e2))
    sub_junction = ("GTACTTGG", PathPositions(e1[-4:] + e2[:4]))
    unplaced_sub = ("GTTGG", PathPositions([None] * 5))
    unplaced_long = ("AAGTTGGA", PathPositions([None] * 8))
    distinct_other = ("CCCCCCCCCC", PathPositions([("chr3", p, "+") for p in range(10, 20)]))
    same_len_alt = ("ACGTACGTAA", PathPositions(e1))

    paths = [
        sub_e1,
        unplaced_sub,
        chim_long,
        sub_e2,
        sub_junction,
        distinct_other,
        unplaced_long,
        same_len_alt,
    ]
    expected = [
        p
        for p in paths
        if not any(len(q[0]) > len(p[0]) and path_contains(q, p) for q in paths)
    ]
    assert prune_contained_paths(paths) == expected
    # Chimeric sub-pieces and junction slice are pruned; distinct contig and alt survive.
    assert chim_long in expected
    assert sub_e1 not in expected
    assert sub_e2 not in expected
    assert sub_junction not in expected
    assert unplaced_sub not in expected
    assert unplaced_long in expected
    assert distinct_other in expected
    assert same_len_alt in expected


@pytest.mark.parametrize("strand", ["+", "-"])
def test_transcript_path_model_positions_preserves_cached_runs(strand):
    exons = ((100, 120), (120, 135), (200, 225))
    seq = "ATG" + "GCT" * 18 + "TAA"
    ref = FusionReference("TX1", "test", "test:1", "chr1", strand, exons, seq, 0, 60)
    model = TranscriptPathModel(ref)
    pos = model.positions
    assert isinstance(pos, PathPositions)
    assert pos.runs is not None
    # Recomputing runs from a plain tuple must match precomputed runs exactly.
    assert pos.runs == position_runs(tuple(pos))


def test_columnar_consensus_deduplicates_overlapping_mates_and_handles_non_acgt():
    positions = [("chr1", p, "+") for p in range(100, 130)]
    wt = "A" * 30
    alt = "A" * 10 + "G" + "A" * 19
    n_seq = "A" * 15 + "N" + "A" * 14

    # Fragment "pair" has overlapping R1 and R2 both carrying G at idx 10;
    # two independent fragments carry A at idx 10 -> A (2 frags) must beat G (1 frag, 2 mates).
    obs = [
        _make_obs("pair", alt[:20], positions[:20], qualities=[40] * 20, mate=64),
        _make_obs("pair", alt[5:], positions[5:], qualities=[40] * 25, mate=128),
        _make_obs("wt1", wt, positions, qualities=[20] * 30),
        _make_obs("wt2", wt, positions, qualities=[20] * 30),
    ]
    paths, _ = assemble_error_tolerant_isoforms(obs, min_allele_support=2, min_allele_fraction=0.20)
    assert len(paths) == 1
    seq, pos = paths[0]
    assert seq == wt
    assert isinstance(pos, PathPositions) and pos.runs is not None

    # Non-ACGT consensus base ("N") supported by all 3 reads is preserved cleanly.
    n_obs = [_make_obs(f"n{i}", n_seq, positions, qualities=[25] * 30) for i in range(3)]
    n_paths, _ = assemble_error_tolerant_isoforms(n_obs)
    assert len(n_paths) == 1
    assert n_paths[0][0] == n_seq
    assert isinstance(n_paths[0][1], PathPositions) and n_paths[0][1].runs is not None


def test_candidate_match_index_handles_duplicate_positions_and_negative_strand():
    # Negative-strand two-exon candidate
    e1 = [("chr1", p, "-") for p in range(599, 549, -1)]
    e2 = [("chr1", p, "-") for p in range(299, 249, -1)]
    cand_pos = PathPositions(e1 + e2)
    cand_seq = "ACGT" * 25
    noisy_q = "T" + cand_seq[1:60] + "C" + cand_seq[61:]
    match_idx = CandidateMatchIndex.from_positions(cand_pos)
    assert not match_idx.has_duplicates
    m_indexed = error_tolerant_path_match(
        cand_seq, cand_pos, noisy_q, cand_pos, max_error_rate=0.05, candidate_match_index=match_idx
    )
    m_direct = error_tolerant_path_match(
        cand_seq, cand_pos, noisy_q, cand_pos, max_error_rate=0.05
    )
    assert m_indexed == m_direct == (0, 100, 2, 100, True)

    # Synthetic tandem duplicate candidate with repeated genomic positions
    dup_block = [("chr1", p, "+") for p in range(100, 120)]
    dup_pos = PathPositions(dup_block + dup_block)
    dup_seq = "ACGT" * 10
    dup_idx = CandidateMatchIndex.from_positions(dup_pos)
    assert dup_idx.has_duplicates
    assert dup_idx.pos_map is not None
    q_pos = PathPositions(dup_block)
    q_seq = "ACGT" * 5
    m_dup = error_tolerant_path_match(
        dup_seq, dup_pos, q_seq, q_pos, max_error_rate=0.05, candidate_match_index=dup_idx
    )
    assert m_dup == (20, 40, 0, 20, True)


def test_split_overlapping_components_preserves_order_and_disjoint_separation():
    p_a = [("chr1", p, "+") for p in range(100, 120)]
    p_b = [("chr1", p, "+") for p in range(115, 135)]
    p_c = [("chr1", p, "+") for p in range(500, 520)]
    o1 = _make_obs("o1", "A" * 20, p_a)
    o2 = _make_obs("o2", "C" * 20, p_c)
    o3 = _make_obs("o3", "A" * 20, p_b)
    comps = split_overlapping_components([o1, o2, o3])
    assert [[o.identity[1] for o in c] for c in comps] == [["o1", "o3"], ["o2"]]


def test_deep_competing_isoforms_and_real_ont_pacbio_preserve_path_positions():
    # Deep 3-isoform / phased-haplotype consensus recovers all 3 true paths cleanly.
    rng = random.Random(1111)
    e1 = "".join(rng.choice("ACGT") for _ in range(300))
    e2 = "".join(rng.choice("ACGT") for _ in range(300))
    e3 = "".join(rng.choice("ACGT") for _ in range(300))
    p1 = [("chr1", p, "+") for p in range(1000, 1300)]
    p2 = [("chr1", p, "+") for p in range(3000, 3300)]
    p3 = [("chr1", p, "+") for p in range(6000, 6300)]
    t1_seq, t1_pos = e1 + e2 + e3, p1 + p2 + p3
    hap2_seq = (
        t1_seq[:100]
        + ("A" if t1_seq[100] != "A" else "C")
        + t1_seq[101:450]
        + ("A" if t1_seq[450] != "A" else "C")
        + t1_seq[451:]
    )
    t2_seq, t2_pos = e1 + e3, p1 + p3
    obs = []
    for tag, seq, pos, count in [
        ("t1", t1_seq, t1_pos, 40),
        ("hap2", hap2_seq, t1_pos, 25),
        ("t2", t2_seq, t2_pos, 25),
    ]:
        for i in range(count):
            s = list(seq)
            p = list(pos)
            q = [20] * len(s)
            for k in rng.sample(range(len(s)), 15):
                s[k] = "G" if s[k] != "G" else "T"
                q[k] = 10
            del_i = rng.randrange(20, 280)  # strictly inside exon 1
            del s[del_i]
            del p[del_i]
            del q[del_i]
            obs.append(_make_obs(f"{tag}_{i}", "".join(s), p, qualities=q))
    paths, _ = assemble_error_tolerant_isoforms(obs)
    assert {s for s, _ in paths} == {t1_seq, hap2_seq, t2_seq}
    assert all(isinstance(pos, PathPositions) and pos.runs is not None for _, pos in paths)

    # Real ONT and PacBio fixtures preserve cached PathPositions and match cleanly.
    collector = ReadCollector.for_rna_paths()
    data_dir = Path(__file__).parent / "data"
    for rel_path in (
        "read_ends/ont_pcs114_hg002.bam",
        "read_ends/ont_rna004_hg002.bam",
        "hcc1395_colo829_original/hcc1395_srr23456709.bam",
    ):
        with pysam.AlignmentFile(data_dir / rel_path) as bam:
            by_seg = {}
            for rec in bam.fetch(until_eof=True):
                if collector.alignment_filter_reason(rec) is not None:
                    continue
                by_seg.setdefault(segment_identity(rec), []).append(rec)
            reasons, cache, intern = Counter(), ObservationGeometryCache(), {}
            real_obs = []
            for ident, recs in by_seg.items():
                real_obs.extend(
                    build_segment_observations(ident, recs, collector, reasons, intern, cache)
                )
        real_paths, _ = assemble_error_tolerant_isoforms(real_obs)
        assert real_paths
        assert all(isinstance(pos, PathPositions) and pos.runs is not None for _, pos in real_paths)
        sample_cand_seq, sample_cand_pos = real_paths[0]
        cm = CandidateMatchIndex.from_positions(sample_cand_pos)
        matched = sum(
            error_tolerant_observation_match(
                sample_cand_seq,
                sample_cand_pos,
                o,
                max_error_rate=0.05,
                candidate_match_index=cm,
                query_intron_spans=observation_intron_spans(o.positions),
            )
            is not None
            for o in real_obs
        )
        assert matched >= 1
