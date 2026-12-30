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
    reconstruct_antigen_isoforms,
)
from isovar.cli.isovar_isoforms import make_parser as make_isoforms_parser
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

    # Exact mode: 18 ref, 2 alt
    res_exact = reconstruct(tmp_path / "exact", reads, targets, error_tolerant=False)
    by_seq_exact = {r["sequence"]: r for r in res_exact["isoforms"]}
    assert by_seq_exact[t1_seq]["unique_fragments"] == 18
    assert by_seq_exact[alt_seq]["unique_fragments"] == 2

    # Consensus mode: preserves the 2 credible Q35 alt reads (18 ref, 2 alt) instead of erasing!
    res_cons = reconstruct(
        tmp_path / "cons",
        reads,
        targets,
        error_tolerant=True,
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
        error_tolerant=True,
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
            error_tolerant=True,
            max_error_rate=None,  # per-RG calibrated support tolerance!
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
        "--error-tolerant",
    ]
    auto_args = parser.parse_args(base_cli + ["--max-error-rate", "auto"])
    assert auto_args.max_error_rate is None
    zero_args = parser.parse_args(base_cli + ["--max-error-rate", "0.0"])
    assert zero_args.max_error_rate == 0.0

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
            error_tolerant=True,
            max_error_rate=None,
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
