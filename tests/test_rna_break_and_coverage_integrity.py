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

"""Regression tests for break provenance, insertion denominators, and observed coverage (#1118, #1126, #1127, #1128)."""

from __future__ import annotations

from collections import Counter
import pickle

import pytest

from isovar import (
    IsoformTarget,
    ReadCollector,
    assemble_consensus_rna_paths,
    match_consensus_observation,
    write_isoform_fastas,
)
from isovar.dna import reverse_complement_dna
from isovar.fusion import FusionReference
from isovar.read_identity import segment_identity
from isovar.rna_consensus import CandidateMatchIndex, observation_intron_spans
from isovar.rna_observation import ObservationGeometryCache, build_segment_observations
from isovar.rna_path_geometry import PathPositions, reverse_path
from tests.test_antigen_isoforms import reconstruct, target_models
from tests.test_sv_rna import aligned, record


def _sub_base(seq: str, idx: int) -> str:
    alt = "C" if seq[idx] == "A" else "A"
    return seq[:idx] + alt + seq[idx + 1 :]


def _sam_seq_for_strand(transcript_seq: str, strand: str) -> str:
    return transcript_seq if strand == "+" else reverse_complement_dna(transcript_seq)


# ---------------------------------------------------------------------------
# #1128: Preserve raw SAM CIGAR N vs D on RnaObservation.breaks (no 21 bp cutoff)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("gap_len", [10, 19, 20, 21, 30])
@pytest.mark.parametrize("op", ["N", "D"])
def test_build_segment_observations_preserves_raw_cigar_n_vs_d_breaks_1128(strand, gap_len, op):
    """SAM CIGAR N and D must survive verbatim on RnaObservation.breaks regardless of length."""
    flag = 16 if strand == "-" else 0
    seq = "ACGT" * 20
    read = record(f"r_{op}_{gap_len}", "1", 100, f"40M{gap_len}{op}40M", seq, flag=flag)
    obs = build_segment_observations(
        segment_identity(read),
        [read],
        ReadCollector.for_rna_paths(),
        Counter(),
        {},
        ObservationGeometryCache(),
    )
    assert len(obs) == 2
    for o in obs:
        assert o.breaks == ((39, 40, op),)
        spans = observation_intron_spans(o.positions, breaks=o.breaks)
        if op == "N":
            assert len(spans) == 1
            assert spans[0][2][1:3] == (140, 140 + gap_len)
        else:
            assert spans == ()


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("gap_len", [10, 20, 21])
def test_short_cigar_n_retains_skipped_splice_path_while_same_size_d_stays_deletion_1128(
    tmp_path, strand, gap_len
):
    """10N/20N/21N preserve a skipped splice path on both strands; 10D/20D remain intra-exon deletions."""
    targets, pos = target_models(strand)
    s = targets[0].reference.sequence
    flag = 16 if strand == "-" else 0

    if strand == "+":
        ref_start = 100
        wt_cigar = "180M120N90M110N180M"
        skip_cigar = f"75M{gap_len}N{105 - gap_len}M120N90M110N180M"
        del_cigar = f"75M{gap_len}D{105 - gap_len}M120N90M110N180M"
        skip_seq = s[:75] + s[75 + gap_len :]
        wt_sam = s
        skip_sam = skip_seq
    else:
        # On '-' strand, target_models('-') exons are (220,400), (510,600), (720,900)
        # (introns 110N then 120N in genomic order); exon (720,900) is the 5' exon.
        ref_start = 220
        wt_cigar = "180M110N90M120N180M"
        skip_cigar = f"180M110N90M120N{105 - gap_len}M{gap_len}N75M"
        del_cigar = f"180M110N90M120N{105 - gap_len}M{gap_len}D75M"
        skip_seq = s[:75] + s[75 + gap_len :]
        wt_sam = reverse_complement_dna(s)
        skip_sam = reverse_complement_dna(skip_seq)

    reads_n = [record(f"wt{i}", "1", ref_start, wt_cigar, wt_sam, flag=flag) for i in range(8)]
    reads_n.append(record("skip", "1", ref_start, skip_cigar, skip_sam, flag=flag))
    res_n = reconstruct(
        tmp_path / f"n_{strand}_{gap_len}", reads_n, targets[:1], max_error_rate=0.05
    )
    rows_n = sorted((len(x["sequence"]), x["unique_fragments"]) for x in res_n["isoforms"])
    assert rows_n == [(450 - gap_len, 1), (450, 8)]

    # D control: a single intra-exon deletion read within the 5% edit budget (<= 22 bp on 450 bp)
    # is absorbed as an intra-exon deletion rather than spawning a splice junction.
    reads_d = [record(f"wt{i}", "1", ref_start, wt_cigar, wt_sam, flag=flag) for i in range(8)]
    reads_d.append(record("del1", "1", ref_start, del_cigar, skip_sam, flag=flag))
    res_d = reconstruct(
        tmp_path / f"d_{strand}_{gap_len}", reads_d, targets[:1], max_error_rate=0.05
    )
    rows_d = [(len(x["sequence"]), x["unique_fragments"]) for x in res_d["isoforms"]]
    assert rows_d == [(450, 9)]


# ---------------------------------------------------------------------------
# #1118: Carry break kinds through polishing and CandidateMatchIndex (>500D vs >500N)
# ---------------------------------------------------------------------------


def test_path_positions_pickle_and_reverse_preserve_breaks_1118():
    pos = PathPositions(
        [("1", 100, "+"), ("1", 101, "+"), ("1", 703, "+"), ("1", 704, "+")],
        breaks=((1, 2, "D"),),
    )
    restored = pickle.loads(pickle.dumps(pos))
    assert restored == pos
    assert restored.breaks == ((1, 2, "D"),)

    _rev_seq, rev_pos = reverse_path("ACGT", pos)
    assert rev_pos.breaks == ((1, 2, "D"),)
    assert observation_intron_spans(rev_pos) == ((1, 2, ("deletion", "1", 102, 703, "-")),)


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("gap_len", [500, 501])
@pytest.mark.parametrize("op", ["D", "N"])
def test_polished_large_deletion_and_intron_retain_all_noisy_supporting_reads_1118(
    tmp_path, strand, gap_len, op
):
    """Polished 500D, 501D, 500N, and 501N paths retain all 3 noisy reads on both strands."""
    seq = target_models(strand)[0][0].reference.sequence[:180]
    ref_tx_seq = seq[:90] + "C" * gap_len + seq[90:]
    ref = FusionReference(
        "T1", "test", "test:1", "1", strand, ((100, 280 + gap_len),), ref_tx_seq, None, None
    )
    flag = 16 if strand == "-" else 0
    reads = []
    for i in range(50, 53):
        mut_tx = _sub_base(seq, i)
        reads.append(
            record(
                f"r{i}",
                "1",
                100,
                f"90M{gap_len}{op}90M",
                _sam_seq_for_strand(mut_tx, strand),
                flag=flag,
            )
        )
    res = reconstruct(
        tmp_path / f"{strand}_{op}_{gap_len}",
        reads,
        [IsoformTarget("G", "CTA", ref)],
        max_error_rate=0.05,
    )
    (novel,) = [x for x in res["isoforms"] if x["origin"] == "observed_assembly"]
    assert novel["sequence"] == seq
    assert novel["compatible_fragments"] == 3
    assert novel["unique_fragments"] == 3
    assert res["support"]["unassigned_target_fragments"] == 0


@pytest.mark.parametrize("strand", ["+", "-"])
def test_explicit_501d_and_501n_polished_paths_do_not_cross_match_1118(strand):
    """A 501D observation must not match an explicit 501N polished path, and vice versa."""
    seq = target_models(strand)[0][0].reference.sequence[:180]
    flag = 16 if strand == "-" else 0

    def _build_obs(op: str, mut_idx: int):
        r = record(
            f"{op}_{mut_idx}",
            "1",
            100,
            f"90M501{op}90M",
            _sam_seq_for_strand(_sub_base(seq, mut_idx), strand),
            flag=flag,
        )
        obs_pair = build_segment_observations(
            segment_identity(r),
            [r],
            ReadCollector.for_rna_paths(),
            Counter(),
            {},
            ObservationGeometryCache(),
        )
        return next(o for o in obs_pair if o.positions[0][2] == strand)

    d_obs = [_build_obs("D", i) for i in (50, 51, 52)]
    n_obs = [_build_obs("N", i) for i in (50, 51, 52)]

    d_paths, _ = assemble_consensus_rna_paths(d_obs, max_error_rate=0.05)
    n_paths, _ = assemble_consensus_rna_paths(n_obs, max_error_rate=0.05)
    assert len(d_paths) == 1 and len(n_paths) == 1
    d_seq, d_pos = d_paths[0]
    n_seq, n_pos = n_paths[0]
    assert d_pos.breaks == ((89, 90, "D"),)
    assert n_pos.breaks == ((89, 90, "N"),)

    d_idx = CandidateMatchIndex.from_positions(d_pos)
    n_idx = CandidateMatchIndex.from_positions(n_pos)
    assert match_consensus_observation(d_seq, d_pos, d_obs[0], candidate_match_index=d_idx) is not None
    assert match_consensus_observation(n_seq, n_pos, n_obs[0], candidate_match_index=n_idx) is not None
    assert match_consensus_observation(d_seq, d_pos, n_obs[0], candidate_match_index=d_idx) is None
    assert match_consensus_observation(n_seq, n_pos, d_obs[0], candidate_match_index=n_idx) is None


# ---------------------------------------------------------------------------
# #1126: Insertion denominator must count only fragments spanning across (idx, idx+1)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("strand", ["+", "-"])
def test_reads_ending_at_insertion_anchor_do_not_suppress_insertion_1126(tmp_path, strand):
    """Anchor-ending reads never observe the (idx, idx+1) junction and must not dilute a 2/4 insertion."""
    targets, pos = target_models(strand)
    s = targets[0].reference.sequence
    flag = 16 if strand == "-" else 0
    if strand == "+":
        ref_start = 100
        ins_cigar = "90M1I90M120N90M110N180M"
        ins_tx = s[:90] + "G" + s[90:]
    else:
        # On '-' strand, exons are (220,400), (510,600), (720,900) (introns 110N then 120N).
        ref_start = 220
        ins_cigar = "180M110N90M120N90M1I90M"
        ins_tx = s[:90] + "G" + s[90:]

    for n_short in (0, 10):
        reads = [
            record(
                f"ins{i}",
                "1",
                ref_start,
                ins_cigar,
                _sam_seq_for_strand(ins_tx, strand),
                flag=flag,
            )
            for i in range(2)
        ]
        for i in range(2):
            reads += aligned(f"wt{i}", s, pos[0])
        for i in range(n_short):
            reads += aligned(f"end{i}", s[:90], pos[0][:90])

        res = reconstruct(
            tmp_path / f"{strand}_{n_short}", reads, targets[:1], max_error_rate=0.05
        )
        by_len = {len(x["sequence"]): x for x in res["isoforms"]}
        assert set(by_len) == {450, 451}
        assert by_len[450]["unique_fragments"] == 2
        assert by_len[451]["unique_fragments"] == 2
        assert by_len[450]["compatible_fragments"] == 2 + n_short
        assert by_len[451]["compatible_fragments"] == 2 + n_short
        assert res["support"]["unassigned_target_fragments"] == 0


def test_overlapping_and_gapped_mates_counted_once_at_insertion_junction_1126(tmp_path):
    """Overlapping mates spanning an insertion count once; gapped mates ending at anchor count zero."""
    targets, pos = target_models("+")
    s = targets[0].reference.sequence
    ins_tx = s[:90] + "G" + s[90:]

    # 2 insertion fragments + 1 WT fragment + 1 overlapping-mate WT pair spanning anchor (total 4 spanning -> 2/4)
    # + 8 gapped mate pairs whose R1 ends at pos 89 and R2 starts at pos 120 (0 spanning the junction!).
    reads = [
        record(f"ins{i}", "1", 100, "90M1I90M120N90M110N180M", ins_tx)
        for i in range(2)
    ]
    reads += aligned("wt0", s, pos[0])
    # Overlapping WT pair (R1 ends at 89, R2 spans 40..450 -> fragment spans junction ONCE)
    reads += aligned("ov_wt", s[:90], pos[0][:90], flag=65)
    reads += aligned("ov_wt", s[40:], pos[0][40:], flag=129)
    # 8 non-spanning gapped WT pairs (R1 ends at 89, R2 starts at 120 -> NEVER bridges 89->90)
    for i in range(8):
        reads += aligned(f"gap{i}", s[:90], pos[0][:90], flag=65)
        reads += aligned(f"gap{i}", s[120:], pos[0][120:], flag=129)

    res = reconstruct(tmp_path, reads, targets[:1], max_error_rate=0.05)
    by_len = {len(x["sequence"]): x for x in res["isoforms"]}
    assert set(by_len) == {450, 451}
    assert by_len[450]["unique_fragments"] == 2  # wt0 + ov_wt
    assert by_len[451]["unique_fragments"] == 2  # ins0 + ins1
    assert by_len[450]["compatible_fragments"] == 10  # 2 unique + 8 gapped
    assert by_len[451]["compatible_fragments"] == 10  # 2 unique + 8 gapped


# ---------------------------------------------------------------------------
# #1127: Deleted candidate bases must NOT count as observed coverage or whole CDS
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("strand", ["+", "-"])
def test_tolerant_support_excludes_deleted_bases_from_coverage_and_protein_export_1127(
    tmp_path, strand
):
    """A 3D read is compatible with T1 under 5% tolerance but leaves 0 coverage across deleted bases."""
    targets, pos = target_models(strand)
    s = targets[0].reference.sequence
    flag = 16 if strand == "-" else 0

    if strand == "+":
        ref_start = 100
        del_cigar = "75M3D102M120N90M110N180M"
        del_tx = s[:75] + s[78:]
        sub_cigar = "180M120N90M110N180M"
        sub_tx = s[:75] + _sub_base(_sub_base(_sub_base(s, 75), 76), 77)[75:78] + s[78:]
    else:
        ref_start = 220
        del_cigar = "180M110N90M120N102M3D75M"
        del_tx = s[:75] + s[78:]
        sub_cigar = "180M110N90M120N180M"
        sub_tx = s[:75] + _sub_base(_sub_base(_sub_base(s, 75), 76), 77)[75:78] + s[78:]

    # 1. Single 3D read alone: compatible, but deleted bases [75, 78) have depth 0 -> NO protein exported.
    del_read = record(
        "frag", "1", ref_start, del_cigar, _sam_seq_for_strand(del_tx, strand), flag=flag
    )
    res_del = reconstruct(tmp_path / f"del_{strand}", [del_read], targets[:1], max_error_rate=0.05)
    (row_del,) = res_del["isoforms"]
    assert row_del["compatible_fragments"] == 1
    assert row_del["coverage"][74:79] == [1, 0, 0, 0, 1]
    assert row_del["whole_path_segments"] == []
    assert row_del["sequence_status"] == "partially_covered_reference"
    assert row_del["coding"][0]["all_bases_observed"] is False
    assert row_del["coding"][0]["whole_cds_segments"] == []
    prot_fa_del = tmp_path / f"del_{strand}" / "proteins.fa"
    write_isoform_fastas(res_del, tmp_path / f"del_{strand}" / "tx.fa", prot_fa_del)
    assert prot_fa_del.read_text().strip() == ""

    # 2. Control: a second fragment covering [60, 100) fills the 3-base gap -> tiled full coverage,
    #    still whole_path_segments == [] and whole_cds_reads=0.
    patch_reads = aligned("patch", s[60:100], pos[0][60:100])
    res_tiled = reconstruct(
        tmp_path / f"tiled_{strand}", [del_read] + patch_reads, targets[:1], max_error_rate=0.05
    )
    (row_tiled,) = res_tiled["isoforms"]
    assert row_tiled["coverage"][74:79] == [2, 1, 1, 1, 2]
    assert row_tiled["whole_path_segments"] == []
    assert row_tiled["sequence_status"] == "fully_covered_hypothesis"
    assert row_tiled["coding"][0]["all_bases_observed"] is True
    assert row_tiled["coding"][0]["whole_cds_segments"] == []
    prot_fa_tiled = tmp_path / f"tiled_{strand}" / "proteins.fa"
    write_isoform_fastas(res_tiled, tmp_path / f"tiled_{strand}" / "tx.fa", prot_fa_tiled)
    header_tiled = prot_fa_tiled.read_text().splitlines()[0]
    assert "whole_cds_reads=0" in header_tiled

    # 3. Control: a single 3-bp substitution read DOES observe bases [75, 78) -> whole path & whole CDS.
    sub_read = record(
        "sub", "1", ref_start, sub_cigar, _sam_seq_for_strand(sub_tx, strand), flag=flag
    )
    res_sub = reconstruct(tmp_path / f"sub_{strand}", [sub_read], targets[:1], max_error_rate=0.05)
    (row_sub,) = res_sub["isoforms"]
    assert row_sub["coverage"][74:79] == [1, 1, 1, 1, 1]
    assert len(row_sub["whole_path_segments"]) == 1
    assert row_sub["sequence_status"] == "whole_path_observed"
    assert row_sub["coding"][0]["all_bases_observed"] is True
    assert len(row_sub["coding"][0]["whole_cds_segments"]) == 1
    prot_fa_sub = tmp_path / f"sub_{strand}" / "proteins.fa"
    write_isoform_fastas(res_sub, tmp_path / f"sub_{strand}" / "tx.fa", prot_fa_sub)
    header_sub = prot_fa_sub.read_text().splitlines()[0]
    assert "whole_cds_reads=1" in header_sub
