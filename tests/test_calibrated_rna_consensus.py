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

"""Tests for calibrated quality-aware consensus, rare-allele preservation, and hybrid libraries (#1111 PR 3)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pysam
import pytest

from isovar import (
    LibraryCalibration,
    ReadCollector,
    ReadEndProfile,
    assemble_consensus_rna_paths,
    calibrated_base_error_rates,
    calibrated_max_error_rate,
    infer_adapter_profiles_from_alignment,
    is_calibrated_rare_allele,
    parse_max_error_rate,
    reconstruct_antigen_isoforms,
    reconstruct_viral_sequences,
)
from isovar.cli.isovar_isoforms import make_parser as make_isoforms_parser
from isovar.cli.isovar_viral import make_parser as make_viral_parser
from isovar.rna_observation import RnaObservation
from isovar.rna_path_geometry import PathPositions
from tests.test_antigen_isoforms import reconstruct, target_models
from tests.test_sv_rna import HEADER, aligned, write_bam


def _obs(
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


def _mutate(seq: str, idx: int) -> str:
    return seq[:idx] + ("A" if seq[idx] != "A" else "C") + seq[idx + 1 :]


def test_rare_high_quality_allele_preserved_while_noisy_errors_collapse(tmp_path):
    """Codex #3: 18 ref + 2 Q35 alt reads (10% VAF) stay 18/2; noisy ONT 2/20 errors still collapse."""
    targets, paths = target_models("+")
    t1_seq, t1_pos = targets[0].reference.sequence, paths[0]
    alt_seq = _mutate(t1_seq, 120)

    # 1. 18 ref + 2 Q35 alt reads (10% VAF < default 20% min_allele_fraction)
    reads = []
    for i in range(18):
        for r in aligned(f"ref_{i}", t1_seq, t1_pos):
            r.query_qualities = pysam.qualitystring_to_array("D" * len(r.query_sequence))  # Q35
            reads.append(r)
    for i in range(2):
        for r in aligned(f"alt_{i}", alt_seq, t1_pos):
            r.query_qualities = pysam.qualitystring_to_array("D" * len(r.query_sequence))  # Q35
            reads.append(r)

    # Exact mode (default max_error_rate=0.0): 18 ref, 2 alt
    res_exact = reconstruct(tmp_path / "exact", reads, targets, max_error_rate=0.0)
    by_seq_exact = {r["sequence"]: r for r in res_exact["isoforms"]}
    assert by_seq_exact[t1_seq]["unique_fragments"] == 18
    assert by_seq_exact[alt_seq]["unique_fragments"] == 2

    # Consensus mode: preserves the 2 credible Q35 alt reads (18 ref, 2 alt) instead of erasing!
    res_cons = reconstruct(
        tmp_path / "cons",
        reads,
        targets,
        max_error_rate=0.05,
        min_allele_support=2,
        min_allele_fraction=0.20,
    )
    by_seq_cons = {r["sequence"]: r for r in res_cons["isoforms"]}
    assert alt_seq in by_seq_cons
    assert by_seq_cons[t1_seq]["unique_fragments"] == 18
    assert by_seq_cons[alt_seq]["unique_fragments"] == 2

    # 2. Setting max_error_rate=0.0 preserves EVERY observed sequence difference verbatim (even 1/19)!
    one_alt_reads = reads[:18] + reads[18:19]
    res_zero = reconstruct(
        tmp_path / "zero",
        one_alt_reads,
        targets,
        max_error_rate=0.0,
        min_allele_support=2,
        min_allele_fraction=0.20,
    )
    by_seq_zero = {r["sequence"]: r for r in res_zero["isoforms"]}
    assert by_seq_zero[t1_seq]["unique_fragments"] == 18
    assert by_seq_zero[alt_seq]["unique_fragments"] == 1

    # 3. Noisy ONT-calibrated reads (p_rg=0.08): 2/20 random collisions at Q10 cleanly collapse to ref!
    ont_cal = LibraryCalibration(
        empirical_error_rate=0.08,
        aligned_base_error_rate=0.08,
        median_read_length=1200,
        error_rate_source="nm_tag",
    )
    ont_obs = [
        _obs(f"ont_ref_{i}", t1_seq, t1_pos, qualities=[15] * len(t1_seq), group="ont")
        for i in range(18)
    ] + [
        _obs(f"ont_err_{i}", alt_seq, t1_pos, qualities=[10] * len(alt_seq), group="ont")
        for i in range(2)
    ]
    ont_paths, _ = assemble_consensus_rna_paths(
        ont_obs,
        min_allele_support=2,
        min_allele_fraction=0.20,
        calibration_by_read_group={"ont": ont_cal},
    )
    assert [s for s, _ in ont_paths] == [t1_seq]

    # 4. Missing qualities remain conservative while worst-case single-channel calibration
    # preserves 0.1% Illumina rare alleles and suppresses systematic 2% errors at 100x depth.
    assert not is_calibrated_rare_allele(2, 20, 2 * (-np.log10(0.01)))
    assert is_calibrated_rare_allele(2, 20, 2 * (-np.log10(0.001)))
    assert not is_calibrated_rare_allele(8, 100, 8 * (-np.log10(0.02)))


def test_calibrated_error_rates_avoid_double_counting_and_represent_sub_1pct_illumina():
    """Codex #2: independent NM/CIGAR calibration anchors overconfident Q; base_quality source never double-counts."""
    # Independent NM calibration on ONT (p=0.08) anchors optimistic Q35 down to 0.08 while keeping Q7 at 0.20.
    ont_nm_cal = LibraryCalibration(
        empirical_error_rate=0.08,
        aligned_base_error_rate=0.08,
        median_read_length=1500,
        error_rate_source="nm_tag",
    )
    p_ont = calibrated_base_error_rates((35, 7, None), 3, calibration=ont_nm_cal)
    assert p_ont[0] == pytest.approx(0.08)
    assert p_ont[1] == pytest.approx(10.0 ** (-7 / 10.0), rel=1e-4)
    assert p_ont[2] == pytest.approx(0.08)

    # Independent NM calibration on Illumina (p=0.001) represents sub-1% error cleanly.
    ill_nm_cal = LibraryCalibration(
        empirical_error_rate=0.02,
        aligned_base_error_rate=0.001,
        median_read_length=150,
        error_rate_source="nm_tag",
    )
    assert ill_nm_cal.effective_base_error_rate == pytest.approx(0.001)
    assert calibrated_max_error_rate(ill_nm_cal) == pytest.approx(0.01)
    assert calibrated_max_error_rate(ont_nm_cal) == pytest.approx(0.20)
    p_ill = calibrated_base_error_rates((35, 8, None), 3, calibration=ill_nm_cal)
    assert p_ill[0] == pytest.approx(0.001)
    assert p_ill[1] == pytest.approx(10.0 ** (-8 / 10.0), rel=1e-4)
    assert p_ill[2] == pytest.approx(0.001)

    # base_quality source: present per-base qualities use p_phred directly (no double-counting!),
    # while missing qualities fall back to aligned_base_error_rate.
    bq_cal = LibraryCalibration(
        empirical_error_rate=0.02,
        aligned_base_error_rate=0.01,
        median_read_length=150,
        error_rate_source="base_quality",
    )
    p_bq = calibrated_base_error_rates((35, 10, None), 3, calibration=bq_cal)
    assert p_bq[0] == pytest.approx(0.0005)  # clamped Q35 Phred directly, NOT clamped up to 0.01!
    assert p_bq[1] == pytest.approx(0.10)
    assert p_bq[2] == pytest.approx(0.01)  # missing quality uses calibration fallback

    # Real bundled Illumina vs ONT R10 vs ONT R9 calibration check: aligned_base_error_rate separates platforms!
    data_dir = Path(__file__).parent / "data"
    with pysam.AlignmentFile(data_dir / "hcc1395_colo829_original/colo829_srr8615617.bam") as bam:
        ill_rep = infer_adapter_profiles_from_alignment(bam, max_reads=200)
    with pysam.AlignmentFile(data_dir / "read_ends/ont_pcs114_hg002.bam") as bam:
        ont_r10_rep = infer_adapter_profiles_from_alignment(bam, max_reads=200)
    with pysam.AlignmentFile(data_dir / "hcc1395_colo829_original/hcc1395_srr23456710.bam") as bam:
        ont_r9_rep = infer_adapter_profiles_from_alignment(bam, max_reads=200)
    assert ill_rep.calibration.aligned_base_error_rate is not None
    assert ont_r10_rep.calibration.aligned_base_error_rate is not None
    assert ont_r9_rep.calibration.aligned_base_error_rate is not None
    assert ill_rep.calibration.aligned_base_error_rate < 0.005
    assert ont_r10_rep.calibration.aligned_base_error_rate > 0.015
    assert ont_r9_rep.calibration.aligned_base_error_rate > 0.04
    assert ont_r10_rep.calibration.aligned_base_error_rate > 10 * ill_rep.calibration.aligned_base_error_rate


def test_bayesian_llr_consensus_weights_hybrid_high_q_short_vs_noisy_long_reads():
    """1 Q35 Illumina read outvotes 2 noisy Q7 ONT error bases, while 3 Q20 ONT reads beat 1 Q35 error."""
    pos = [("chr1", p, "+") for p in range(100, 130)]
    true_seq = "A" * 30
    err_seq = "A" * 15 + "G" + "A" * 14

    ill_cal = LibraryCalibration(
        empirical_error_rate=0.02, aligned_base_error_rate=0.001, error_rate_source="nm_tag"
    )
    ont_cal = LibraryCalibration(
        empirical_error_rate=0.08, aligned_base_error_rate=0.08, error_rate_source="nm_tag"
    )
    cal_map = {"illumina": ill_cal, "ont": ont_cal}

    # 1 Q35 Illumina (LLR ~3.48) beats 2 noisy Q7 ONT errors (2 * ~0.81 = 1.62)
    obs_ill_wins = [
        _obs("ill1", true_seq, pos, qualities=[35] * 30, group="illumina"),
        _obs("ont1", err_seq, pos, qualities=[7] * 30, group="ont"),
        _obs("ont2", err_seq, pos, qualities=[7] * 30, group="ont"),
    ]
    paths_a, _ = assemble_consensus_rna_paths(
        obs_ill_wins,
        min_allele_support=2,
        calibration_by_read_group=cal_map,
        rare_allele_phred_threshold=None,
    )
    assert [s for s, _ in paths_a] == [true_seq]

    # 3 Q20 PacBio/ONT reads (p=0.02, 3 * ~2.17 = 6.51) still beat 1 Q35 Illumina error (3.48)
    pb_cal = LibraryCalibration(
        empirical_error_rate=0.02, aligned_base_error_rate=0.02, error_rate_source="nm_tag"
    )
    obs_long_wins = [
        _obs("ill_err", err_seq, pos, qualities=[35] * 30, group="illumina"),
        _obs("pb1", true_seq, pos, qualities=[20] * 30, group="pb"),
        _obs("pb2", true_seq, pos, qualities=[20] * 30, group="pb"),
        _obs("pb3", true_seq, pos, qualities=[20] * 30, group="pb"),
    ]
    paths_b, _ = assemble_consensus_rna_paths(
        obs_long_wins,
        min_allele_support=2,
        calibration_by_read_group={"illumina": ill_cal, "pb": pb_cal},
    )
    assert [s for s, _ in paths_b] == [true_seq]


def test_hybrid_short_and_long_read_library_end_to_end_preserves_rare_somatic_allele(tmp_path):
    """Hybrid BAM (Illumina Q35 + noisy ONT full/5'-trunc/3'-trunc + PacBio) runs through one unified path."""
    targets, paths = target_models("+")
    t1_seq, t1_pos = targets[0].reference.sequence, paths[0]
    t2_seq, t2_pos = targets[1].reference.sequence, paths[1]
    somatic_t1_seq = _mutate(t1_seq, 75)  # coding mutation inside Exon 1

    header_dict = HEADER.to_dict()
    header_dict["RG"] = [
        {"ID": "illumina", "SM": "tumor"},
        {"ID": "ont", "SM": "tumor"},
        {"ID": "pacbio", "SM": "tumor"},
    ]
    header = pysam.AlignmentHeader.from_dict(header_dict)

    reads = []
    # 12 noisy ONT reads on T1 (6 full-length, 3 5'-truncated dRNA, 3 3'-truncated cDNA).
    # Keep per-read random errors non-colliding across Exons 2-3 (depth 9) while placing one
    # deliberate 2-read noisy ONT collision at Exon 1 pos 25 (2/11 = 18.2%) to prove noisy
    # ONT collisions still collapse even while the 2/11 Q35 Illumina somatic allele survives.
    used_err_pos: set[int] = {75, 25}

    def _sprinkle_unique_errors(seq_chars: list[str], offset: int, count: int, seed: int) -> None:
        placed = 0
        pos_rel = seed % len(seq_chars)
        while placed < count:
            g_pos = offset + pos_rel
            if g_pos not in used_err_pos:
                used_err_pos.add(g_pos)
                seq_chars[pos_rel] = "G" if seq_chars[pos_rel] != "G" else "T"
                placed += 1
            pos_rel = (pos_rel + 17) % len(seq_chars)

    for i in range(6):
        seq = list(t1_seq)
        _sprinkle_unique_errors(seq, 0, 10, seed=5 + i * 29)
        if i == 0:
            seq[25] = "G" if seq[25] != "G" else "T"
        for r in aligned(f"ont_full_{i}", "".join(seq), t1_pos, group="ont"):
            r.query_qualities = pysam.qualitystring_to_array("0" * len(r.query_sequence))  # Q15
            r.set_tag("NM", 10)
            reads.append(r)
    for i in range(3):
        sub = list(t1_seq[180:])
        _sprinkle_unique_errors(sub, 180, 6, seed=11 + i * 31)
        for r in aligned(f"ont_5t_{i}", "".join(sub), t1_pos[180:], group="ont"):
            r.query_qualities = pysam.qualitystring_to_array("0" * len(r.query_sequence))
            r.set_tag("NM", 6)
            reads.append(r)
    for i in range(3):
        sub = list(t1_seq[:270])
        _sprinkle_unique_errors(sub, 0, 6, seed=13 + i * 37)
        if i == 0:
            sub[25] = "G" if sub[25] != "G" else "T"
        for r in aligned(f"ont_3t_{i}", "".join(sub), t1_pos[:270], group="ont"):
            r.query_qualities = pysam.qualitystring_to_array("0" * len(r.query_sequence))
            r.set_tag("NM", 6)
            reads.append(r)

    # 6 PacBio reads on T2 (1% random errors at distinct positions)
    for i in range(6):
        sub = list(t2_seq)
        for k in range(10 + i * 13, len(sub), 110):
            sub[k] = "G" if sub[k] != "G" else "T"
        for r in aligned(f"pb_t2_{i}", "".join(sub), t2_pos, group="pacbio"):
            r.query_qualities = pysam.qualitystring_to_array("?" * len(r.query_sequence))  # Q30
            r.set_tag("NM", 3)
            reads.append(r)

    # 8 clean Q35 Illumina 150 bp reads covering Exon 1 WT + 2 clean Q35 Illumina reads carrying the
    # rare somatic SNP at pos 75 (only 2 / (6+3+8+2) = 10.5% VAF on Exon 1, covering Exons 1-2!)
    for i in range(8):
        for r in aligned(f"ill_wt_{i}", t1_seq[:150], t1_pos[:150], group="illumina"):
            r.query_qualities = pysam.qualitystring_to_array("D" * len(r.query_sequence))  # Q35
            r.set_tag("NM", 0)
            reads.append(r)
    for i in range(2):
        for r in aligned(f"ill_mut_{i}", somatic_t1_seq[:240], t1_pos[:240], group="illumina"):
            r.query_qualities = pysam.qualitystring_to_array("D" * len(r.query_sequence))  # Q35
            r.set_tag("NM", 1)
            reads.append(r)

    bam_path = write_bam(tmp_path / "hybrid.bam", reads, header)

    # Explicit per-RG calibrated profiles simulating hybrid auto-calibration.
    per_rg_profiles = {
        "illumina": ReadEndProfile(
            name="illumina",
            calibration=LibraryCalibration(
                empirical_error_rate=0.02,
                aligned_base_error_rate=0.001,
                median_read_length=150,
                error_rate_source="nm_tag",
            ),
        ),
        "ont": ReadEndProfile(
            name="ont",
            calibration=LibraryCalibration(
                empirical_error_rate=0.08,
                aligned_base_error_rate=0.04,
                median_read_length=1200,
                error_rate_source="nm_tag",
            ),
        ),
        "pacbio": ReadEndProfile(
            name="pacbio",
            calibration=LibraryCalibration(
                empirical_error_rate=0.02,
                aligned_base_error_rate=0.01,
                median_read_length=900,
                error_rate_source="nm_tag",
            ),
        ),
    }
    collector = ReadCollector.for_rna_paths({"read_end_profile": per_rg_profiles})
    with pysam.AlignmentFile(bam_path) as bam:
        res = reconstruct_antigen_isoforms(
            bam,
            targets=targets,
            sample_id="tumor",
            source="hybrid_pool",
            scratch_dir=tmp_path,
            read_collector=collector,
            max_error_rate="auto",  # per-RG calibrated support tolerance!
            min_allele_support=2,
            min_allele_fraction=0.20,
        )

    assert res["support"]["target_fragments"] == 28
    assert res["support"]["unassigned_target_fragments"] == 0
    by_seq = {r["sequence"]: r for r in res["isoforms"]}
    assert set(by_seq.keys()) == {t1_seq, t2_seq, somatic_t1_seq}
    # T1 WT: 6 full-length + 3 3'-truncated ONT reads are unique; 3 5'-truncated ONT reads
    # (Exons 2-3 only, not covering pos 75) stay honestly ambiguous between T1 WT and somatic_T1!
    assert by_seq[t1_seq]["unique_fragments"] == 9
    assert len(by_seq[t1_seq]["whole_path_segments"]) == 6
    assert by_seq[t1_seq]["compatible_fragments"] == 20  # 9 unique + 3 ont_5t + 8 ill_wt
    # Rare 10.5% VAF somatic T1 mutant: preserved cleanly (0 ONT errors!), tiled from ill_mut + ont_5t
    assert by_seq[somatic_t1_seq]["origin"] == "observed_assembly"
    assert by_seq[somatic_t1_seq]["sequence_status"] == "fully_covered_hypothesis"
    assert by_seq[somatic_t1_seq]["whole_path_segments"] == []
    assert by_seq[somatic_t1_seq]["unique_fragments"] == 2
    assert by_seq[somatic_t1_seq]["compatible_fragments"] == 5  # 2 ill_mut + 3 ont_5t
    # T2: all 6 PacBio reads unique + 8 shared WT Exon-1 Illumina reads
    assert by_seq[t2_seq]["unique_fragments"] == 6
    assert len(by_seq[t2_seq]["whole_path_segments"]) == 6
    assert by_seq[t2_seq]["compatible_fragments"] == 14


def test_auto_read_end_profile_per_rg_calibration_and_cli_auto_max_error_rate(tmp_path):
    """read_end_profile='auto' resolves per-RG calibrations and CLI accepts --max-error-rate auto."""
    parser = make_isoforms_parser()
    base_cli = [
        "reconstruct",
        "--bam",
        "dummy.bam",
        "--gene",
        "PRAME",
        "--sample-id",
        "s1",
        "--genome-fasta",
        "g.fa",
        "--gtf",
        "g.gtf",
        "--annotation-version",
        "112",
        "--output-dir",
        str(tmp_path / "out"),
    ]
    default_args = parser.parse_args(base_cli)
    assert default_args.max_error_rate == 0.0
    auto_args = parser.parse_args(base_cli + ["--max-error-rate", "auto"])
    assert auto_args.max_error_rate is None
    zero_args = parser.parse_args(base_cli + ["--max-error-rate", "0.0"])
    assert zero_args.max_error_rate == 0.0

    viral_parser = make_viral_parser()
    viral_args = viral_parser.parse_args(
        [
            "--bam",
            "dummy.bam",
            "--genome-fasta",
            "g.fa",
            "--sample-id",
            "s1",
            "--output-dir",
            str(tmp_path / "vout"),
            "--max-error-rate",
            "auto",
        ]
    )
    assert viral_args.max_error_rate is None
    assert parse_max_error_rate("auto") is None
    assert parse_max_error_rate(0.0) == 0.0
    assert parse_max_error_rate("0.05") == 0.05
    for bad in (True, -0.01, 0.5, "bogus"):
        with pytest.raises(ValueError):
            parse_max_error_rate(bad)

    # End-to-end auto calibration on a two-RG hybrid BAM (>=10 reads per RG so each RG calibrates independently).
    targets, paths = target_models("+")
    t1_seq, t1_pos = targets[0].reference.sequence, paths[0]
    somatic_t1_seq = _mutate(t1_seq, 75)

    header_dict = HEADER.to_dict()
    header_dict["RG"] = [
        {"ID": "illumina", "SM": "tumor"},
        {"ID": "ont", "SM": "tumor"},
    ]
    header = pysam.AlignmentHeader.from_dict(header_dict)

    reads = []
    # 12 noisy ONT reads (~4% NM error rate) covering full T1
    for i in range(12):
        seq = list(t1_seq)
        for j in range(18):
            idx = (i * 19 + j * 23) % len(seq)
            if idx != 75:
                seq[idx] = "G" if seq[idx] != "G" else "T"
        for r in aligned(f"ont_{i}", "".join(seq), t1_pos, group="ont"):
            r.query_qualities = pysam.qualitystring_to_array("0" * len(r.query_sequence))
            r.set_tag("NM", 18)
            reads.append(r)
    # 10 clean Q35 Illumina reads on Exon 1-2 WT + 2 clean Q35 Illumina reads carrying somatic SNP
    for i in range(10):
        for r in aligned(f"ill_wt_{i}", t1_seq[:240], t1_pos[:240], group="illumina"):
            r.query_qualities = pysam.qualitystring_to_array("D" * len(r.query_sequence))
            r.set_tag("NM", 0)
            reads.append(r)
    for i in range(2):
        for r in aligned(f"ill_mut_{i}", somatic_t1_seq[:240], t1_pos[:240], group="illumina"):
            r.query_qualities = pysam.qualitystring_to_array("D" * len(r.query_sequence))
            r.set_tag("NM", 1)
            reads.append(r)

    bam_path = write_bam(tmp_path / "auto_hybrid.bam", reads, header)
    collector = ReadCollector.for_rna_paths({"read_end_profile": "auto"})
    with pysam.AlignmentFile(bam_path) as bam:
        resolved = collector.resolve_for_alignment(bam)
        by_rg, _default_cal = resolved.calibrations_by_read_group()
        assert "illumina" in by_rg and "ont" in by_rg
        assert by_rg["illumina"].effective_base_error_rate < 0.005
        assert by_rg["ont"].effective_base_error_rate > 0.03
        res = reconstruct_antigen_isoforms(
            bam,
            targets=targets,
            sample_id="tumor",
            source="auto_hybrid",
            scratch_dir=tmp_path,
            read_collector=collector,
            max_error_rate="auto",
            min_allele_support=2,
            min_allele_fraction=0.20,
        )
    assert res["support"]["target_fragments"] == 24
    assert res["support"]["unassigned_target_fragments"] == 0
    by_seq = {r["sequence"]: r for r in res["isoforms"]}
    assert t1_seq in by_seq
    # Somatic allele (2/24 = 8.3% VAF) is preserved even under read_end_profile="auto"!
    all_emitted = set(by_seq.keys()) | {r["sequence"] for r in res["partial_sequences"]}
    assert any(s.startswith(somatic_t1_seq[:240]) for s in all_emitted)

    # Also verify max_error_rate="auto" works WITHOUT read_end_profile="auto" (auto-calibrating
    # directly from the open BAM in reconstruct_antigen_isoforms)!
    with pysam.AlignmentFile(bam_path) as bam:
        res_noprof = reconstruct_antigen_isoforms(
            bam,
            targets=targets,
            sample_id="tumor",
            source="auto_hybrid_noprof",
            scratch_dir=tmp_path,
            max_error_rate="auto",
            min_allele_support=2,
            min_allele_fraction=0.20,
        )
    assert res_noprof["support"]["target_fragments"] == 24
    assert res_noprof["support"]["unassigned_target_fragments"] == 0


def test_unified_viral_consensus_polishes_noisy_long_reads_and_respects_min_overlap(tmp_path):
    """reconstruct_viral_sequences uses the same unified engine (0.0 exact vs 'auto' calibrated)."""
    import gzip

    # 1. Noisy ONT-like viral reads polish cleanly under max_error_rate="auto" without needing read_end_profile.
    viral_seq = ("ATG" + "GCTACGTTAGCC" * 30 + "TAA")[:360]
    fasta = tmp_path / "viral.fa"
    fasta.write_text(f">HPV16\n{viral_seq}\n")
    header = pysam.AlignmentHeader.from_dict(
        {"SQ": [{"SN": "HPV16", "LN": len(viral_seq)}], "RG": [{"ID": "ont", "SM": "tumor"}]}
    )
    reads = []
    for i in range(8):
        chars = list(viral_seq)
        for k in range(10 + i * 11, len(chars), 60):
            chars[k] = "G" if chars[k] != "G" else "T"
        r = pysam.AlignedSegment(header)
        r.query_name = f"ont_v_{i}"
        r.query_sequence = "".join(chars)
        r.query_qualities = pysam.qualitystring_to_array("0" * len(chars))  # Q15
        r.reference_id = 0
        r.reference_start = 0
        r.cigarstring = f"{len(chars)}M"
        r.flag = 0
        r.mapping_quality = 60
        r.set_tag("RG", "ont")
        r.set_tag("NM", 6)
        reads.append(r)

    bam_path = write_bam(tmp_path / "viral_ont.bam", reads, header)
    with pysam.AlignmentFile(bam_path) as bam:
        res_exact = reconstruct_viral_sequences(
            bam,
            genome_fasta=fasta,
            sample_id="tumor",
            source="viral_ont",
            contigs=["HPV16"],
            reference_profile=None,
            scratch_dir=tmp_path,
            reference_cache=tmp_path / "vcache",
            max_error_rate=0.0,
        )
        res_auto = reconstruct_viral_sequences(
            bam,
            genome_fasta=fasta,
            sample_id="tumor",
            source="viral_ont",
            contigs=["HPV16"],
            reference_profile=None,
            scratch_dir=tmp_path,
            reference_cache=tmp_path / "vcache",
            max_error_rate="auto",
        )
    assert len(res_exact["sequences"]) == 8
    assert [row["sequence"] for row in res_auto["sequences"]] == [viral_seq]
    assert res_auto["sequences"][0]["unique_fragments"] == 8
    assert res_auto["support"]["unassigned_target_fragments"] == 0

    # 2. Real SiHa HPV16 slice: max_error_rate=0.0 matches all 7 exact paths; "auto" polishes the
    # single-read low-Q error into 5 clean viral sequences while preserving the target E7 transcript.
    import json

    siha_dir = Path(__file__).parent / "data/viral/siha"
    siha_manifest = json.loads((siha_dir / "manifest.json").read_text())
    siha_fasta = tmp_path / "siha.fa"
    siha_fasta.write_bytes(
        gzip.decompress((siha_dir / siha_manifest["reference_fasta"]["path"]).read_bytes())
    )
    with pysam.AlignmentFile(siha_dir / "original-rna.bam") as bam:
        siha_exact = reconstruct_viral_sequences(
            bam,
            genome_fasta=siha_fasta,
            sample_id="SiHa-1",
            source="siha",
            contigs=["HPV16"],
            reference_profile=None,
            max_discovery_reads=500,
            max_paths=32,
            scratch_dir=tmp_path,
            reference_cache=tmp_path / "scache",
            max_error_rate=0.0,
        )
        siha_auto = reconstruct_viral_sequences(
            bam,
            genome_fasta=siha_fasta,
            sample_id="SiHa-1",
            source="siha",
            contigs=["HPV16"],
            reference_profile=None,
            max_discovery_reads=500,
            max_paths=32,
            scratch_dir=tmp_path,
            reference_cache=tmp_path / "scache",
            max_error_rate="auto",
        )
    # Exact mode retains 6 paths (fragment-level phasing #1121 + shared-core guard #1123 prevent
    # SRR12650977.380150's single-read T>A variant from bridging across T-bearing mates or cloning
    # onto both spliced E6*I and unspliced E6); "auto" polishes to 5 clean paths keeping E7 intact.
    assert len(siha_exact["sequences"]) == 6
    assert len(siha_auto["sequences"]) == 5
    # Target E7 transcript is preserved identically across both exact and calibrated auto modes.
    e7_exact = next(r for r in siha_exact["sequences"] if len(r["sequence"]) == 344)
    e7_auto = next(r for r in siha_auto["sequences"] if len(r["sequence"]) == 344)
    assert e7_exact["sequence"] == e7_auto["sequence"]

    # 3. Single-fragment overlapping paired-end mates tile cleanly into one path.
    pos = [("chr1", p, "+") for p in range(100, 180)]
    seq = "ACGT" * 20
    mate_obs = [
        _obs("pair1", seq[:50], pos[:50], qualities=[35] * 50, mate=64),
        _obs("pair1", seq[30:], pos[30:], qualities=[35] * 50, mate=128),
    ]
    mate_paths, _ = assemble_consensus_rna_paths(mate_obs, min_overlap=15, max_error_rate=0.0)
    assert [s for s, _ in mate_paths] == [seq]


def test_path_positions_cross_process_pickle_recomputes_hash_1120():
    """#1120: Unpickling PathPositions under a different PYTHONHASHSEED matches tuple & fresh PathPositions."""
    import os
    import subprocess
    import sys

    env1 = dict(os.environ, PYTHONHASHSEED="1")
    env2 = dict(os.environ, PYTHONHASHSEED="2")
    dumped = subprocess.run(
        [
            sys.executable,
            "-c",
            "import pickle, sys; from isovar.rna_path_geometry import PathPositions, position_runs; "
            "coords = [('1', 100, '+'), ('1', 101, '+'), ('1', 200, '+')]; "
            "sys.stdout.buffer.write(pickle.dumps(PathPositions(coords, position_runs(coords))))",
        ],
        capture_output=True,
        check=True,
        env=env1,
    ).stdout
    checked = subprocess.run(
        [
            sys.executable,
            "-c",
            "import pickle, sys; from isovar.rna_path_geometry import PathPositions; "
            "p = pickle.loads(sys.stdin.buffer.read()); "
            "t = tuple(p); fresh = PathPositions(t); "
            "assert p == t and p == fresh; "
            "assert hash(p) == hash(t) == hash(fresh); "
            "assert {p: 'hit'}.get(t) == 'hit' and {p: 'hit'}.get(fresh) == 'hit'; "
            "assert p.runs == [(0, 2, '1', 100, 102, '+'), (2, 3, '1', 200, 201, '+')]; "
            "print('OK')",
        ],
        input=dumped,
        capture_output=True,
        check=True,
        env=env2,
    )
    assert checked.stdout.decode().strip() == "OK"


def test_tandem_duplicate_candidate_match_index_matches_self_and_rejects_out_of_order_1131():
    """#1131: CandidateMatchIndex matches exact, noisy, boundary-spanning, and single-copy tandem duplicates."""
    from isovar import CandidateMatchIndex, consensus_path_match

    for strand in ("+", "-"):
        coords = (
            [("1", i, "+") for i in range(100, 150)]
            if strand == "+"
            else [("1", i, "-") for i in range(149, 99, -1)]
        )
        p = coords * 2
        s = "A" * 100
        idx = CandidateMatchIndex.from_positions(p)
        assert idx.has_duplicates
        # Exact & noisy self-match across the repeat boundary
        assert consensus_path_match(s, p, s, p, candidate_match_index=idx) == (0, 100, 0, 100, True)
        assert consensus_path_match(s, p, "C" + s[1:], p, candidate_match_index=idx) == (
            0,
            100,
            1,
            100,
            True,
        )
        # Boundary-spanning sub-query crossing copy1->copy2 junction
        assert consensus_path_match(s, p, s[30:70], p[30:70], candidate_match_index=idx) == (
            30,
            70,
            0,
            40,
            True,
        )
        # Single-copy query succeeds
        assert consensus_path_match(s, p, s[:50], coords, candidate_match_index=idx) is not None
        # 3-copy query overhanging a 2-copy candidate is never falsely marked contained
        m_over = consensus_path_match(s, p, "A" * 150, coords * 3, candidate_match_index=idx)
        assert m_over is None or m_over[4] is False
        # Genuinely out-of-order query (jumping backward mid-copy, not at the repeat boundary) is rejected
        out_of_order_pos = coords[20:40] + coords[10:30]
        assert consensus_path_match(s, p, "A" * 40, out_of_order_pos, candidate_match_index=idx) is None


def test_per_rg_auto_calibration_matches_discovery_and_support_and_cli_auto_calibrates_1119_1130(tmp_path):
    """#1119 & #1130: Single profile vs per-RG map match identically; --max-error-rate auto calibrates without --read-end-profile."""
    from isovar import IsoformTarget
    from isovar.cli.rna_args import read_collector_from_args
    from isovar.fusion import FusionReference
    from tests.test_sv_rna import record

    # 1. #1119: Single profile vs explicit {"a": profile} mapping must produce identical results.
    ref = FusionReference("T1", "test", "test:1", "1", "+", ((100, 200),), "A" * 100, None, None)
    profile = ReadEndProfile(
        name="rg",
        calibration=LibraryCalibration(aligned_base_error_rate=0.001, error_rate_source="nm_tag"),
    )
    results = []
    for i, setting in enumerate([profile, {"a": profile}]):
        collector = ReadCollector.for_rna_paths({"read_end_profile": setting})
        r = reconstruct(
            tmp_path / f"rg_{i}",
            [record("r", "1", 100, "100M", "CCC" + "A" * 97, group="a")],
            [IsoformTarget("G", "CTA", ref)],
            max_error_rate="auto",
            read_collector=collector,
        )
        results.append((len(r["isoforms"]), r["support"]["unassigned_target_fragments"]))
    assert results == [(2, 0), (2, 0)]

    # 2. #1130: CLI --max-error-rate auto calibrates from BAM even without --read-end-profile auto.
    s180 = target_models()[0][0].reference.sequence[:180]
    ref180 = FusionReference("T1", "test", "test:1", "1", "+", ((100, 280),), s180, None, None)
    reads = []
    for i in range(11):
        r = record(f"wt_{i}", "1", 100, "180M", s180, group="a")
        r.query_qualities = pysam.qualitystring_to_array("?" * 180)
        r.set_tag("NM", 0)
        reads.append(r)
    alt180 = (
        s180[:50]
        + "".join("C" if c == "A" else "A" for c in s180[50:53])
        + s180[53:]
    )
    r_mut = record("mut", "1", 100, "180M", alt180, group="a")
    r_mut.query_qualities = pysam.qualitystring_to_array("?" * 180)
    r_mut.set_tag("NM", 3)
    reads.append(r_mut)
    bam_path = write_bam(tmp_path / "auto1130.bam", reads)

    parser = make_isoforms_parser()
    base_cli = [
        "reconstruct",
        "--bam", str(bam_path),
        "--gene", "CTA",
        "--sample-id", "sample",
        "--genome-fasta", "g.fa",
        "--gtf", "g.gtf",
        "--annotation-version", "112",
        "--output-dir", str(tmp_path / "out"),
        "--max-error-rate", "auto",
    ]
    args_default = parser.parse_args(base_cli)
    args_profile = parser.parse_args(base_cli + ["--read-end-profile", "auto"])
    with pysam.AlignmentFile(bam_path) as bam:
        res_default = reconstruct_antigen_isoforms(
            bam,
            targets=[IsoformTarget("G", "CTA", ref180)],
            sample_id="sample",
            source="default_cli",
            scratch_dir=tmp_path,
            read_collector=read_collector_from_args(args_default),
            max_error_rate=args_default.max_error_rate,
        )
        res_profile = reconstruct_antigen_isoforms(
            bam,
            targets=[IsoformTarget("G", "CTA", ref180)],
            sample_id="sample",
            source="profile_cli",
            scratch_dir=tmp_path,
            read_collector=read_collector_from_args(args_profile),
            max_error_rate=args_profile.max_error_rate,
        )
    # Both default collector and --read-end-profile auto resolve RG 'a' to ~0.0005 -> 1% tolerance
    # (so the 3/180 = 1.67% read stays its own observed sequence rather than collapsing at 5% fallback).
    assert res_default["discovery"]["calibrated_error_rates"]["by_read_group"]["a"] == pytest.approx(0.01)
    assert res_default["discovery"]["calibrated_error_rates"]["fallback_used"] is False
    t1_def = next(x for x in res_default["isoforms"] if x["origin"] == "reference_model")
    t1_pro = next(x for x in res_profile["isoforms"] if x["origin"] == "reference_model")
    assert t1_def["compatible_fragments"] == t1_pro["compatible_fragments"] == 11


def test_secondary_placement_cannot_extend_via_central_read_and_min_overlap_enforced_1124_1132(tmp_path):
    """#1124: One placement choice per segment even via central read. #1132: min_overlap enforced within chain."""
    from isovar import IsoformTarget
    from isovar.fusion import FusionReference
    from tests.test_sv_rna import record

    # 1. #1124: alt primary [100..200) + alt secondary [160..260) + central shared [160..200)
    ref = FusionReference("T1", "test", "test:1", "1", "+", ((100, 260),), "ACGT" * 39 + "CCCC", None, None)
    reads_self = [
        record("alt", "1", 100, "100M", "ACGT" * 25),
        record("alt", "1", 160, "100M", "ACGT" * 25, flag=256),
        record("shared", "1", 160, "40M", "ACGT" * 10),
    ]
    res_self = reconstruct(
        tmp_path / "self_ext", reads_self, [IsoformTarget("G", "CTA", ref)], max_error_rate=0.0
    )
    assert [x for x in res_self["isoforms"] if x["origin"] == "observed_assembly"] == []
    assert sorted(len(x["sequence"]) for x in res_self["partial_sequences"]) == [100, 100]
    assert "incompatible_segment_placements_retained_as_alternatives" in res_self["discovery"]["limitations"]

    # Positive control: right-hand read is a genuinely independent fragment -> 160 bp full path!
    reads_indep = [
        record("alt", "1", 100, "100M", "ACGT" * 25),
        record("alt2", "1", 160, "100M", "ACGT" * 25),
        record("shared", "1", 160, "40M", "ACGT" * 10),
    ]
    res_indep = reconstruct(
        tmp_path / "indep_ext", reads_indep, [IsoformTarget("G", "CTA", ref)], max_error_rate=0.0
    )
    novel_indep = [x for x in res_indep["isoforms"] if x["origin"] == "observed_assembly"]
    assert len(novel_indep) == 1 and len(novel_indep[0]["sequence"]) == 160

    # 2. #1132: overlaps of 0, 1, 29, and 30 bases under default min_overlap=30.
    s = target_models()[0][0].reference.sequence[:180]
    ref180 = FusionReference("T1", "test", "test:1", "1", "+", ((100, 280),), s, None, None)
    left = s[:52] + ("C" if s[52] == "A" else "A") + s[53:100]
    for ov in (0, 1, 29, 30):
        r_start = 200 - ov
        r_seq = s[100 - ov :]
        pair_reads = [
            record("left", "1", 100, "100M", left),
            record("right", "1", r_start, f"{len(r_seq)}M", r_seq),
        ]
        r_out = reconstruct(
            tmp_path / f"ov_{ov}",
            pair_reads,
            [IsoformTarget("G", "CTA", ref180)],
            max_error_rate=0.0,
            min_overlap=30,
        )
        novel = [x for x in r_out["isoforms"] if x["origin"] == "observed_assembly"]
        if ov < 30:
            assert novel == []
            assert len(r_out["partial_sequences"]) >= 1
        else:
            assert len(novel) == 1 and len(novel[0]["sequence"]) == 180


def test_concordant_overlapping_mates_and_raw_soft_clips_preserved_at_zero_tolerance_1125_1133(tmp_path):
    """#1125: Concordant overlapping pair preserves shorter mate SNP. #1133: Multi-fragment raw clips retained."""
    from isovar import IsoformTarget
    from isovar.fusion import FusionReference
    from tests.test_sv_rna import record

    # 1. #1125: Both mate orders preserve the 180-base alternate with 1 unique fragment, 0 unassigned, empty whole_path_segments.
    s = target_models()[0][0].reference.sequence[:180]
    ref = FusionReference("T1", "test", "test:1", "1", "+", ((100, 280),), s, None, None)
    alt = s[:50] + ("C" if s[50] == "A" else "A") + s[51:]
    for order_idx, flags in enumerate(((65, 129), (129, 65))):
        reads = [
            record("pair", "1", 100, "100M", alt[:100], flag=flags[0]),
            record("pair", "1", 160, "120M", s[60:], flag=flags[1]),
        ]
        r = reconstruct(
            tmp_path / f"mate_{order_idx}",
            reads,
            [IsoformTarget("G", "CTA", ref)],
            max_error_rate=0.0,
        )
        assert r["support"]["unassigned_target_fragments"] == 0
        novel = [x for x in r["isoforms"] if x["origin"] == "observed_assembly"]
        assert len(novel) == 1
        assert novel[0]["sequence"] == alt
        assert novel[0]["unique_fragments"] == 1
        assert novel[0]["whole_path_segments"] == []

    # 2. #1133: 1, 2, and 3 identical soft-clipped fragments preserve 5' and 3' terminal clips at max_error_rate=0.0.
    targets, _ = target_models("+")
    t1 = targets[0].reference.sequence
    for end_name, cigar, seq in (
        ("5p", "5S180M120N90M110N180M", "GTCAC" + t1),
        ("3p", "180M120N90M110N180M5S", t1 + "TGACT"),
    ):
        for n in (1, 2, 3):
            reads = [record(f"r{i}", "1", 100, cigar, seq) for i in range(n)]
            r = reconstruct(
                tmp_path / f"clip_{end_name}_{n}",
                reads,
                targets[:1],
                read_collector=ReadCollector.for_rna_paths({"soft_clips": "raw"}),
                max_error_rate=0.0,
            )
            assert [len(x["sequence"]) for x in r["partial_sequences"]] == [len(seq)]
            assert r["support"]["unassigned_target_fragments"] == 0
            assert r["partial_sequences"][0]["unique_fragments"] == n
            # Default soft_clips="none" remains unaffected (clips stripped -> matches reference)
            if n == 2 and end_name == "5p":
                r_def = reconstruct(
                    tmp_path / "clip_default",
                    reads,
                    targets[:1],
                    max_error_rate=0.0,
                )
                assert r_def["partial_sequences"] == []
                assert r_def["isoforms"][0]["compatible_fragments"] == 2
