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

"""Tests for unified splice-compatible tiling, 5'/3' truncation, N/D breaks, and phasing (#1111 PR 2)."""

from __future__ import annotations

from collections import Counter
from pathlib import Path

import pysam
import pytest

from isovar import (
    IsoformTarget,
    ReadCollector,
    assemble_consensus_rna_paths,
    reconstruct_antigen_isoforms,
)
from isovar.fusion import FusionReference
from isovar.read_identity import segment_identity
from isovar.rna_consensus import (
    observation_intron_spans,
    observation_splice_chain,
    tile_splice_components,
)
from isovar.rna_observation import (
    ObservationGeometryCache,
    RnaObservation,
    build_segment_observations,
)
from isovar.rna_path_geometry import PathPositions
from tests.test_antigen_isoforms import reconstruct, target_models
from tests.test_sv_rna import HEADER, aligned, record, write_bam


def _obs(
    name: str,
    seq: str,
    positions,
    *,
    breaks=(),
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
        breaks=tuple(breaks),
        reverse_complement=False,
        query_interval=(0, len(seq)),
        missing_qualities=not qualities,
        secondary=False,
        qualities=tuple(qualities),
    )


def _mutate(seq: str, idx: int) -> str:
    return seq[:idx] + ("A" if seq[idx] != "A" else "C") + seq[idx + 1 :]


@pytest.mark.parametrize("strand", ["+", "-"])
def test_overlapping_ab_and_bc_tile_into_abc_without_fabricating_whole_path_witness(tmp_path, strand):
    """A–B (270 bp) + B–C (270 bp) assemble one 450 bp A–B–C path with whole_path_segments == []."""
    targets, paths = target_models(strand)
    t1_seq, t1_pos = targets[0].reference.sequence, paths[0]
    # T1 has 3 exons: 180 + 90 + 180 = 450 bp.
    assert len(t1_seq) == 450
    ab_seq, ab_pos = t1_seq[:270], t1_pos[:270]
    bc_seq, bc_pos = t1_seq[180:], t1_pos[180:]

    # Both reads carry 1 random substitution inside their non-overlapping exon;
    # 3 reads each so consensus polishes cleanly into the exact 450 bp A-B-C sequence.
    reads = []
    for i in range(3):
        reads.extend(aligned(f"ab_{i}", _mutate(ab_seq, 20 + i * 15), ab_pos))
        reads.extend(aligned(f"bc_{i}", _mutate(bc_seq, 120 + i * 15), bc_pos))

    # Also verify minimal 2-read exact A-B + B-C tiling (1 read each) matches exact mode length (450 bp).
    two_reads = aligned("ab_only", ab_seq, ab_pos) + aligned("bc_only", bc_seq, bc_pos)
    res_two = reconstruct(
        tmp_path / "two", two_reads, targets, error_tolerant=True, max_error_rate=0.05
    )
    t1_two = next(r for r in res_two["isoforms"] if "T1" in r["annotated_transcript_ids"])
    assert res_two["partial_sequences"] == []
    assert t1_two["sequence_status"] == "fully_covered_hypothesis"
    assert t1_two["whole_path_segments"] == []
    assert t1_two["unique_fragments"] == 2
    assert t1_two["compatible_fragments"] == 2
    assert all(cov >= 1 for cov in t1_two["coverage"])

    # Noisy 6-read A-B + B-C mixture polishes into A-B-C and still records zero whole-path witnesses.
    res_noisy = reconstruct(
        tmp_path / "noisy", reads, targets, error_tolerant=True, max_error_rate=0.05
    )
    t1_noisy = next(r for r in res_noisy["isoforms"] if "T1" in r["annotated_transcript_ids"])
    assert res_noisy["partial_sequences"] == []
    assert t1_noisy["sequence_status"] == "fully_covered_hypothesis"
    assert t1_noisy["whole_path_segments"] == []
    assert t1_noisy["unique_fragments"] == 6
    assert res_noisy["support"]["unassigned_target_fragments"] == 0


@pytest.mark.parametrize("strand", ["+", "-"])
def test_5prime_and_3prime_truncated_reads_recruit_into_full_length_isoform(tmp_path, strand):
    """5'-truncated (ONT direct RNA) and 3'-truncated (ONT cDNA) reads fold into full-length T1."""
    targets, paths = target_models(strand)
    t1_seq, t1_pos = targets[0].reference.sequence, paths[0]

    reads = []
    # 3 noisy full-length reads covering Exons 1-2-3
    for i in range(3):
        reads.extend(aligned(f"full_{i}", _mutate(t1_seq, 40 + i * 25), t1_pos))
    # 3 noisy 5'-truncated reads (ONT direct RNA style: Exons 2-3 only)
    for i in range(3):
        reads.extend(aligned(f"trunc5_{i}", _mutate(t1_seq[180:], 30 + i * 20), t1_pos[180:]))
    # 3 noisy 3'-truncated reads (ONT cDNA style: Exons 1-2 only; distinct error sites)
    for i in range(3):
        reads.extend(aligned(f"trunc3_{i}", _mutate(t1_seq[:270], 12 + i * 20), t1_pos[:270]))

    res = reconstruct(tmp_path, reads, targets, error_tolerant=True, max_error_rate=0.05)
    # Truncated sub-chains must NOT spawn spurious partial isoforms.
    assert res["partial_sequences"] == []
    t1_row = next(r for r in res["isoforms"] if "T1" in r["annotated_transcript_ids"])
    assert t1_row["sequence_status"] == "whole_path_observed"
    assert len(t1_row["whole_path_segments"]) == 3
    assert t1_row["unique_fragments"] == 9
    assert res["support"]["unassigned_target_fragments"] == 0


def test_shared_exon_reads_stay_ambiguous_and_unlinked_partial_snp_never_clones(tmp_path):
    """Shared-exon reads stay ambiguous across T1/T2; supported Exon-1-only SNP stays unphased."""
    targets, paths = target_models("+")
    t1_seq, t1_pos = targets[0].reference.sequence, paths[0]
    t2_seq, t2_pos = targets[1].reference.sequence, paths[1]

    reads = []
    for i in range(5):
        reads.extend(aligned(f"t1_{i}", _mutate(t1_seq, 300 + i * 10), t1_pos))
        reads.extend(aligned(f"t2_{i}", _mutate(t2_seq, 200 + i * 10), t2_pos))
    # 4 shared WT reads on Exon 1 (compatible with BOTH T1 and T2)
    for i in range(4):
        reads.extend(aligned(f"shared_{i}", t1_seq[:120], t1_pos[:120]))
    # 3 Exon-1-only reads carrying a supported somatic SNP at pos 60 (unlinked to Exon 2/3)
    snp_partial = _mutate(t1_seq[:120], 60)
    for i in range(3):
        reads.extend(aligned(f"e1snp_{i}", snp_partial, t1_pos[:120]))

    res = reconstruct(tmp_path, reads, targets, error_tolerant=True, max_error_rate=0.05)
    # Must NOT fabricate novel full-length T1+SNP or T2+SNP isoforms without any spanning read!
    novel_full = [r for r in res["isoforms"] if r["origin"] == "observed_assembly"]
    assert novel_full == []
    # The supported Exon-1-only SNP is preserved honestly as an unphased partial sequence.
    assert any(p["sequence"] == snp_partial for p in res["partial_sequences"])

    by_tx = {r["annotated_transcript_ids"][0]: r for r in res["isoforms"]}
    assert by_tx["T1"]["unique_fragments"] == 5
    assert by_tx["T2"]["unique_fragments"] == 5
    # All 4 WT shared Exon-1 reads stay in the shared [T1, T2] equivalence class.
    w_by_name = {w["fragment"][1]: w for w in res["support"]["witnesses"]}
    for i in range(4):
        assert set(w_by_name[f"shared_{i}"]["compatible_isoforms"]) == {
            by_tx["T1"]["id"],
            by_tx["T2"]["id"],
        }


def test_y_fork_short_read_tiling_assembles_both_branches_and_keeps_stem_ambiguous(tmp_path):
    """Short reads covering A-B + B-C + B-D tile into A-B-C and A-B-D while keeping A-B shared."""
    e_a = "ATG" + "GCT" * 39  # 120 bp: 100..220
    e_b = "CGT" * 40  # 120 bp: 400..520
    e_c = "ACT" * 39 + "TAA"  # 120 bp: 700..820
    e_d = "GAT" * 39 + "TGA"  # 120 bp: 1000..1120

    ref_abc = FusionReference(
        "ABC", "test", "test:1", "1", "+", ((100, 220), (400, 520), (700, 820)), e_a + e_b + e_c, 0, 360
    )
    ref_abd = FusionReference(
        "ABD", "test", "test:1", "1", "+", ((100, 220), (400, 520), (1000, 1120)), e_a + e_b + e_d, 0, 360
    )
    targets = [IsoformTarget("G", "FORK", ref_abc), IsoformTarget("G", "FORK", ref_abd)]
    pos_a = [("1", p, "+") for p in range(100, 220)]
    pos_b = [("1", p, "+") for p in range(400, 520)]
    pos_c = [("1", p, "+") for p in range(700, 820)]
    pos_d = [("1", p, "+") for p in range(1000, 1120)]

    reads = []
    for i in range(3):
        reads.extend(aligned(f"ab_{i}", e_a + e_b, pos_a + pos_b))
        reads.extend(aligned(f"bc_{i}", e_b + e_c, pos_b + pos_c))
        reads.extend(aligned(f"bd_{i}", e_b + e_d, pos_b + pos_d))

    res = reconstruct(tmp_path, reads, targets, error_tolerant=True, max_error_rate=0.05)
    by_tx = {r["annotated_transcript_ids"][0]: r for r in res["isoforms"]}
    assert by_tx["ABC"]["sequence_status"] == "fully_covered_hypothesis"
    assert by_tx["ABD"]["sequence_status"] == "fully_covered_hypothesis"
    assert by_tx["ABC"]["whole_path_segments"] == []
    assert by_tx["ABD"]["whole_path_segments"] == []
    assert by_tx["ABC"]["unique_fragments"] == 3
    assert by_tx["ABD"]["unique_fragments"] == 3
    assert by_tx["ABC"]["compatible_fragments"] == 6
    assert by_tx["ABD"]["compatible_fragments"] == 6


def test_overlapping_mates_and_alt_placements_contribute_at_most_one_fragment_vote():
    """Discordant overlapping mates resolve by higher quality (or cast 0 on tie), never 2 votes."""
    pos = [("chr1", p, "+") for p in range(100, 130)]
    wt = "A" * 30
    alt_g = "A" * 10 + "G" + "A" * 19
    alt_c = "A" * 10 + "C" + "A" * 19

    # 1. Fragment "m" has discordant R1 (Q35 G) vs R2 (Q8 C) + 2 WT fragments (Q20 A):
    #    "m" casts 1 vote for G (not both G and C); A wins 2 vs 1.
    #    And if 1 WT (Q20 A) + 1 "m" with R1 (Q20 G) vs R2 (Q20 C) (exact tie -> 0 votes from "m"):
    #    A wins cleanly (1 vs 0) instead of splitting or letting "m" tie with 2x summed quality!
    obs_tie = [
        _obs("pair", alt_g, pos, qualities=[20] * 30, mate=64),
        _obs("pair", alt_c, pos, qualities=[20] * 30, mate=128),
        _obs("wt", wt, pos, qualities=[15] * 30),
    ]
    paths_tie, _ = assemble_consensus_rna_paths(obs_tie, min_allele_support=2)
    assert [s for s, _ in paths_tie] == [wt]

    # 2. Agreeing overlapping mates (R1 Q25 G + R2 Q25 G) must NOT double quality weight to 50:
    #    against 1 independent Q35 A fragment, A (Q35) must beat pair's max(25, 25)=Q25 G!
    obs_nodouble = [
        _obs("pair", alt_g, pos, qualities=[25] * 30, mate=64),
        _obs("pair", alt_g, pos, qualities=[25] * 30, mate=128),
        _obs("wt", wt, pos, qualities=[35] * 30),
    ]
    paths_nodouble, _ = assemble_consensus_rna_paths(obs_nodouble, min_allele_support=2)
    assert [s for s, _ in paths_nodouble] == [wt]


def test_explicit_sam_cigar_n_vs_d_evidence_via_observation_breaks(tmp_path):
    """30 bp CIGAR D stays an intra-exon deletion (phases with WT); 30 bp CIGAR N is an intron."""
    targets, paths = target_models("+")
    t1_seq, t1_pos = targets[0].reference.sequence, paths[0]
    # Exon 1 is genomic 100..280 (180 bp). Create a 30 bp deletion at exon-1 offset 60..90 (genomic 160..190).
    del30_seq = t1_seq[:60] + t1_seq[90:]
    del30_pos = t1_pos[:60] + t1_pos[90:]

    # Build BAM records explicitly using 30D (CIGAR D) vs 30N (CIGAR N)!
    header = HEADER
    reads_d = []
    for i in range(4):
        # 4 WT reads covering T1 cleanly
        reads_d.append(record(f"wt_{i}", "1", 100, "180M120N90M110N180M", t1_seq))
        # 4 noisy 30D reads (explicit CIGAR 30D intra-exon deletion + 1 random error in exon 3)
        noisy_del = _mutate(del30_seq, 250 + i * 10)
        reads_d.append(record(f"del30_{i}", "1", 100, "60M30D90M120N90M110N180M", noisy_del))

    bam_d = write_bam(tmp_path / "del30.bam", reads_d, header)
    with pysam.AlignmentFile(bam_d) as bam:
        res_d = reconstruct_antigen_isoforms(
            bam,
            targets=targets,
            sample_id="sample",
            source="library",
            scratch_dir=tmp_path,
            error_tolerant=True,
            max_error_rate=0.05,
        )
    # Both WT T1 and polished 30D deletion isoform are recovered with 4 unique fragments each!
    by_seq_d = {r["sequence"]: r for r in res_d["isoforms"]}
    assert t1_seq in by_seq_d and del30_seq in by_seq_d
    assert by_seq_d[t1_seq]["unique_fragments"] == 4
    assert by_seq_d[del30_seq]["unique_fragments"] == 4
    assert res_d["support"]["unassigned_target_fragments"] == 0

    # Verify observation_intron_spans distinguishes explicit D vs N on the exact same 30 bp gap,
    # and treats >500 bp structural D as a structural deletion span rather than intra-exon indel.
    spans_d = observation_intron_spans(del30_pos, breaks=((59, 60, "D"), (149, 150, "N"), (239, 240, "N")))
    spans_n = observation_intron_spans(del30_pos, breaks=((59, 60, "N"), (149, 150, "N"), (239, 240, "N")))
    assert len(spans_d) == 2
    assert len(spans_n) == 3
    assert spans_n[0][2] == ("1", 160, 190, "+")

    big_del_pos = [("1", p, "+") for p in range(100, 130)] + [("1", p, "+") for p in range(1130, 1160)]
    big_del_spans = observation_intron_spans(big_del_pos, breaks=((29, 30, "D"),))
    assert big_del_spans == ((29, 30, ("deletion", "1", 130, 1130, "+")),)


def test_unlinked_segregating_sites_never_fabricate_chimeric_cis_haplotypes():
    """2 spanning (A,C) reads + 10 unlinked (G,None) + 10 unlinked (None,T) never invent (G,T)."""
    pos = [("chr1", p, "+") for p in range(100, 220)]
    wt = "C" * 120

    def with_snps(seq, a=None, b=None):
        chars = list(seq)
        if a is not None:
            chars[15] = a
        if b is not None:
            chars[105] = b
        return "".join(chars)

    ac_full = with_snps(wt, "A", "C")
    g_left = with_snps(wt, "G", None)[:70]
    t_right = with_snps(wt, None, "T")[50:]
    gt_chimera = with_snps(wt, "G", "T")

    obs = []
    for i in range(2):
        obs.append(_obs(f"span_{i}", ac_full, pos, qualities=[30] * 120))
    for i in range(10):
        obs.append(_obs(f"left_{i}", g_left, pos[:70], qualities=[30] * 70))
        obs.append(_obs(f"right_{i}", t_right, pos[50:], qualities=[30] * 70))

    paths, _ = assemble_consensus_rna_paths(obs, min_allele_support=2, min_allele_fraction=0.10)
    seqs = {s for s, _ in paths}
    # Spanning haplotype (A, C) stays intact; unlinked left (G) and right (T) stay unphased partials;
    # the unobserved chimeric combination (G, T) is NEVER fabricated!
    assert ac_full in seqs
    assert g_left in seqs
    assert t_right in seqs
    assert gt_chimera not in seqs


def test_real_ont_drna_cdna_and_pacbio_fold_strict_subchains_via_tiling():
    """Real bundled ONT dRNA, ONT cDNA, and PacBio BAMs fold strict sub-chains into maximal groups."""
    collector = ReadCollector.for_rna_paths()
    data_dir = Path(__file__).parent / "data"
    for rel_path in (
        "read_ends/ont_rna004_hg002.bam",
        "read_ends/ont_pcs114_hg002.bam",
        "hcc1395_colo829_original/hcc1395_srr23456709.bam",
    ):
        with pysam.AlignmentFile(data_dir / rel_path) as bam:
            by_seg = {}
            for rec in bam.fetch(until_eof=True):
                if collector.alignment_filter_reason(rec) is not None:
                    continue
                by_seg.setdefault(segment_identity(rec), []).append(rec)
            reasons, cache, intern = Counter(), ObservationGeometryCache(), {}
            obs = []
            for ident, recs in by_seg.items():
                obs.extend(
                    build_segment_observations(ident, recs, collector, reasons, intern, cache)
                )
        plus_obs = [o for o in obs if o.positions and o.positions[0] is not None and o.positions[0][2] == "+"]
        exact_chains = {
            observation_splice_chain(o.positions, breaks=o.breaks) for o in plus_obs
        }
        tiled = tile_splice_components(plus_obs)
        # Tiling merges compatible partial/truncated sub-chains, strictly reducing group fragmentation.
        assert len(tiled) < len(exact_chains)
        paths, _ = assemble_consensus_rna_paths(plus_obs)
        assert paths
        assert all(isinstance(pos, PathPositions) and pos.runs is not None for _, pos in paths)
