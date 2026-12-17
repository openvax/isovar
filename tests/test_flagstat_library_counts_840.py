"""Tests for fast flagstat-backed N_total/N_aligned RPM/FPM across all targets (#840)."""

from __future__ import annotations

import csv
import gzip
from hashlib import md5
import json
from pathlib import Path
import time

import pandas as pd
import pysam
import pytest

from isovar import (
    LibraryCounts,
    RNACandidateSet,
    RNAFeature,
    VariantLibraryCounts,
    candidates_from_result,
    effective_rna_feature_lengths,
    isovar_results_to_dataframe,
    reconstruct_antigen_isoforms,
    reconstruct_candidates,
    reconstruct_viral_sequences,
    run_isovar,
    write_rna_candidates,
)
from isovar.cli import commands
from isovar.cli.isovar_main import isovar_results_dataframe_from_args, make_parser
from isovar.read_collector import ReadCollector
from tests.test_antigen_isoforms import target_models
from tests.test_sv_rna import HEADER, Scenario as SVScenario, aligned, record, write_bam
from tests.test_viral_sequences import read as viral_read
from tests.testing_helpers import data_path, load_bam, load_vcf


def _mapped_record(
    name: str,
    start: int,
    seq: str,
    flag: int,
    *,
    header=HEADER,
    rg: str = "a",
    mapq: int = 60,
) -> pysam.AlignedSegment:
    r = pysam.AlignedSegment(header)
    r.query_name = name
    r.flag = flag
    r.reference_id = 0
    r.reference_start = start
    r.mapping_quality = mapq
    r.cigar = [(0, len(seq))]
    r.query_sequence = seq
    r.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
    r.set_tag("RG", rg)
    return r


def _unmapped_record(name: str, flag: int, *, header=HEADER, rg: str = "a") -> pysam.AlignedSegment:
    r = pysam.AlignedSegment(header)
    r.query_name = name
    r.flag = flag
    r.reference_id = -1
    r.reference_start = -1
    r.mapping_quality = 0
    r.query_sequence = "A" * 10
    r.query_qualities = pysam.qualitystring_to_array("I" * 10)
    r.set_tag("RG", rg)
    return r


def _build_complete_pe_bam(path: Path) -> Path:
    """Build a complete PE BAM with both-mapped, singletons, unmapped, supp, sec, dup, and QC-fail."""
    reads: list[pysam.AlignedSegment] = []
    # 4 both-mapped proper pairs (8 reads, 4 fragments)
    for i in range(4):
        r1 = record(f"both_{i}", "1", 100 + i * 20, "10M", "A" * 10, 65 | 2, mapq=60)
        r1.next_reference_id = r1.reference_id
        r1.next_reference_start = 150 + i * 20
        r1.template_length = 60
        r2 = record(f"both_{i}", "1", 150 + i * 20, "10M", "A" * 10, 129 | 2, mapq=60)
        r2.next_reference_id = r2.reference_id
        r2.next_reference_start = 100 + i * 20
        r2.template_length = -60
        reads.extend([r1, r2])
    # Supplementary & secondary alignments for both_0 (must not double-count!)
    reads.append(record("both_0", "1", 300, "10M", "A" * 10, 65 | 2048, mapq=60))
    reads.append(record("both_0", "1", 400, "10M", "A" * 10, 65 | 256, mapq=60))

    # 2 singleton pairs: R1 mapped (mate unmapped bit 8), R2 unmapped (flag 4 | 129)
    for i in range(2):
        r1 = record(f"sing_{i}", "1", 200 + i * 15, "10M", "A" * 10, 65 | 8, mapq=60)
        r2 = _unmapped_record(f"sing_{i}", 129 | 4)
        reads.extend([r1, r2])

    # 3 both-unmapped pairs (6 unmapped reads, 3 fragments)
    for i in range(3):
        reads.append(_unmapped_record(f"unmap_{i}", 65 | 4 | 8))
        reads.append(_unmapped_record(f"unmap_{i}", 129 | 4 | 8))

    # 1 QC-fail pair (excluded from both flagstat QC-passed reads and ReadCollector)
    reads.append(record("qcfail", "1", 260, "10M", "A" * 10, 65 | 512, mapq=60))
    reads.append(record("qcfail", "1", 280, "10M", "A" * 10, 129 | 512, mapq=60))

    return write_bam(path, reads)


def test_flagstat_matches_exact_dedup_bit_for_bit_pe_and_se_bam_and_cram(tmp_path):
    assert LibraryCounts is VariantLibraryCounts

    # 1. Pure paired-end BAM: 9 QC-pass pairs total (18 primary reads, 9 fragments),
    #    10 primary mapped reads (4*2 both-mapped + 2 singletons), 6 aligned fragments (4 + 2),
    #    8 unmapped reads (2 unmapped mates + 6 both-unmapped).
    pe_bam = _build_complete_pe_bam(tmp_path / "pe.bam")
    fs = LibraryCounts.from_flagstat(pe_bam, "tumor")
    with pysam.AlignmentFile(pe_bam) as handle:
        exact = LibraryCounts.from_alignment(
            handle,
            ReadCollector(min_mapping_quality=0, use_duplicate_reads=True),
            "tumor",
        )
    assert fs.library_layout == "paired"
    assert fs.count_method == "flagstat"
    assert fs.denominator_basis == "total"
    assert (fs.total_reads, fs.total_fragments) == (18, 9)
    assert (fs.reads, fs.fragments) == (18, 9)
    assert (fs.aligned_reads, fs.aligned_fragments) == (10, 6)
    assert (fs.aligned_reads, fs.aligned_fragments) == (exact.reads, exact.fragments)
    assert fs.unmapped_reads == 8
    assert fs.mapping_rate == pytest.approx(10 / 18)
    assert fs.unmapped_records_unavailable is False

    # Round-trip via to_dict / from_dict preserves every denominator and flag.
    restored = LibraryCounts.from_dict(json.loads(json.dumps(fs.to_dict())))
    assert restored == fs

    # 2. Pure paired-end detached CRAM (FASTA deleted after creation!)
    fasta = tmp_path / "ref.fa"
    seq = "ACGT" * 200
    fasta.write_text(f">1\n{seq}\n")
    pysam.faidx(str(fasta))
    cram_hdr = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "1", "LN": len(seq)}],
        "RG": [{"ID": "a", "SM": "tumor"}],
    }
    cram_path = tmp_path / "pe.cram"
    with pysam.AlignmentFile(
        str(cram_path), "wc", header=cram_hdr, reference_filename=str(fasta)
    ) as writer:
        for r in (
            _mapped_record("p1", 10, seq[10:20], 65 | 2, header=writer.header),
            _mapped_record("p1", 40, seq[40:50], 129 | 2, header=writer.header),
            _mapped_record("s1", 60, seq[60:70], 65 | 8, header=writer.header),
            _unmapped_record("s1", 129 | 4, header=writer.header),
            _unmapped_record("u1", 65 | 4 | 8, header=writer.header),
            _unmapped_record("u1", 129 | 4 | 8, header=writer.header),
        ):
            writer.write(r)
    fasta.unlink()
    cram_counts = LibraryCounts.from_flagstat(cram_path, "tumor")
    assert cram_counts.library_layout == "paired"
    assert (cram_counts.total_reads, cram_counts.total_fragments) == (6, 3)
    assert (cram_counts.aligned_reads, cram_counts.aligned_fragments) == (3, 2)
    assert cram_counts.unmapped_reads == 3
    assert cram_counts.unmapped_records_unavailable is False

    # 3. Pure single-end BAM (5 mapped + 2 unmapped + 1 secondary + 1 supp + 1 QC-fail)
    se_reads = [
        record(f"m{i}", "1", 100 + i * 15, "10M", "A" * 10, 0, mapq=60) for i in range(5)
    ] + [
        record("m0", "1", 300, "10M", "A" * 10, 256, mapq=60),
        record("m0", "1", 350, "10M", "A" * 10, 2048, mapq=60),
        _unmapped_record("u0", 4),
        _unmapped_record("u1", 4),
        record("qc", "1", 400, "10M", "A" * 10, 512, mapq=60),
    ]
    se_bam = write_bam(tmp_path / "se.bam", se_reads)
    se_fs = LibraryCounts.from_flagstat(se_bam, "tumor")
    with pysam.AlignmentFile(se_bam) as handle:
        se_exact = LibraryCounts.from_alignment(
            handle, ReadCollector(min_mapping_quality=0, use_duplicate_reads=True), "tumor"
        )
    assert se_fs.library_layout == "single"
    assert (se_fs.total_reads, se_fs.total_fragments) == (7, 7)
    assert (se_fs.aligned_reads, se_fs.aligned_fragments) == (5, 5)
    assert (se_fs.aligned_reads, se_fs.aligned_fragments) == (se_exact.reads, se_exact.fragments)
    assert se_fs.unmapped_reads == 2
    assert se_fs.mapping_rate == pytest.approx(5 / 7)

    # 4. Empty BAM
    empty_bam = write_bam(tmp_path / "empty.bam", [])
    empty_fs = LibraryCounts.from_flagstat(empty_bam, "tumor")
    assert empty_fs.library_layout == "empty"
    assert (empty_fs.total_reads, empty_fs.total_fragments) == (0, 0)
    assert empty_fs.mapping_rate is None
    assert empty_fs.unmapped_records_unavailable is True
    assert empty_fs.normalize_counts(reads=0, fragments=0) == {
        "reads_per_million": None,
        "fragments_per_million": None,
        "aligned_reads_per_million": None,
        "aligned_fragments_per_million": None,
    }


def test_flagstat_safety_checks_and_auto_fallbacks(tmp_path):
    # 1. Incomplete / regional paired-end extract (read1 != read2) is rejected by default
    b16_bam = data_path("data/b16.f10/b16.combined.sorted.bam")
    with pytest.raises(ValueError, match="Incomplete or regional paired-end"):
        LibraryCounts.from_flagstat(b16_bam, "Tumor_B16_F10_0810_127A")

    # allow_incomplete_pairs=True permits explicit opt-in with layout="incomplete_paired"
    approx = LibraryCounts.from_flagstat(
        b16_bam, "Tumor_B16_F10_0810_127A", allow_incomplete_pairs=True
    )
    assert approx.library_layout == "incomplete_paired"
    assert approx.unmapped_records_unavailable is True

    # from_alignment_auto falls back cleanly to exact scan on regional extracts
    with pysam.AlignmentFile(b16_bam) as handle:
        auto_b16 = LibraryCounts.from_alignment_auto(
            handle, ReadCollector(), "Tumor_B16_F10_0810_127A"
        )
    assert auto_b16.count_method == "exact_scan"
    assert auto_b16.denominator_basis == "aligned"

    # 2. Stripped unmapped reads flag unmapped_records_unavailable=True
    stripped_bam = write_bam(
        tmp_path / "stripped.bam",
        [
            record("p1", "1", 100, "10M", "A" * 10, 65 | 2),
            record("p1", "1", 150, "10M", "A" * 10, 129 | 2),
        ],
    )
    stripped = LibraryCounts.from_flagstat(stripped_bam, "tumor")
    assert stripped.unmapped_reads == 0
    assert stripped.unmapped_records_unavailable is True
    assert stripped.mapping_rate == pytest.approx(1.0)

    # 3. Mixed PE+SE BAM rejected by from_flagstat, falls back cleanly in auto mode
    mixed_bam = write_bam(
        tmp_path / "mixed.bam",
        [
            record("p1", "1", 100, "10M", "A" * 10, 65 | 2),
            record("p1", "1", 150, "10M", "A" * 10, 129 | 2),
            record("se1", "1", 200, "10M", "A" * 10, 0),
        ],
    )
    with pytest.raises(ValueError, match="Mixed paired-end and single-end"):
        LibraryCounts.from_flagstat(mixed_bam, "tumor")
    auto_mixed = LibraryCounts.from_alignment_auto(mixed_bam, ReadCollector(), "tumor")
    assert auto_mixed.count_method == "exact_scan"
    assert (auto_mixed.reads, auto_mixed.fragments) == (3, 2)

    # 4. Strict custom MAPQ > 1 triggers exact fallback in auto mode
    pe_bam = _build_complete_pe_bam(tmp_path / "pe_mapq.bam")
    auto_default = LibraryCounts.from_alignment_auto(pe_bam, ReadCollector(), "tumor")
    assert auto_default.count_method == "flagstat"
    auto_strict_mapq = LibraryCounts.from_alignment_auto(
        pe_bam, ReadCollector(min_mapping_quality=20), "tumor"
    )
    assert auto_strict_mapq.count_method == "exact_scan"

    # 5. Mismatched @RG SM still raises immediately in auto mode (never masked by fallback)
    bad_hdr = HEADER.to_dict()
    bad_hdr["RG"] = [{"ID": "a", "SM": "other_sample"}]
    bad_bam = write_bam(tmp_path / "bad_sm.bam", [], header=bad_hdr)
    with pytest.raises(ValueError, match="SM values"):
        LibraryCounts.from_alignment_auto(bad_bam, ReadCollector(), "tumor")


def test_single_library_counts_reused_across_all_target_classes(tmp_path):
    # Compute one flagstat LibraryCounts for a complete paired-end BAM with mapped + unmapped reads
    pe_bam = _build_complete_pe_bam(tmp_path / "shared_lib.bam")
    counts = LibraryCounts.from_flagstat(pe_bam, "tumor")
    assert (counts.total_reads, counts.total_fragments) == (18, 9)
    assert (counts.aligned_reads, counts.aligned_fragments) == (10, 6)

    # 1. Small variants (run_isovar + IsovarResult + DataFrame)
    variants = load_vcf("data/b16.f10/b16.vcf")
    bam = load_bam("data/b16.f10/b16.combined.bam")
    results = run_isovar(variants, bam, library_counts=counts)
    assert all(r.library_counts == counts for r in results)
    # Also verify multiprocessing num_workers=2 preserves library_counts identically
    results_mp = run_isovar(
        variants, data_path("data/b16.f10/b16.combined.sorted.bam"), num_workers=2, library_counts=counts
    )
    assert all(r.library_counts == counts for r in results_mp)
    res_with_alt = next(r for r in results if r.num_alt_fragments > 0)
    assert res_with_alt.alt_reads_per_million == pytest.approx(
        res_with_alt.num_alt_reads * 1e6 / counts.total_reads
    )
    assert res_with_alt.alt_fragments_per_million == pytest.approx(
        res_with_alt.num_alt_fragments * 1e6 / counts.total_fragments
    )
    assert res_with_alt.alt_aligned_reads_per_million == pytest.approx(
        res_with_alt.num_alt_reads * 1e6 / counts.aligned_reads
    )
    assert res_with_alt.alt_aligned_fragments_per_million == pytest.approx(
        res_with_alt.num_alt_fragments * 1e6 / counts.aligned_fragments
    )
    assert res_with_alt.reads_per_million == res_with_alt.alt_reads_per_million
    assert res_with_alt.fragments_per_million == res_with_alt.alt_fragments_per_million
    assert res_with_alt.library_normalized_support["library_counts"]["total_fragments"] == 9

    df = isovar_results_to_dataframe(results)
    assert set(df["library_count_method"]) == {"flagstat"}
    assert set(df["library_denominator_basis"]) == {"total"}
    assert set(df["library_total_fragments"]) == {9}
    assert set(df["library_aligned_fragments"]) == {6}
    assert set(df["library_unmapped_reads"]) == {8}
    assert list(df["alt_fragments_per_million"]) == pytest.approx(
        df["num_alt_fragments"] * 1e6 / 9
    )
    assert list(df["alt_aligned_fragments_per_million"]) == pytest.approx(
        df["num_alt_fragments"] * 1e6 / 6
    )

    # Unified RNACandidateSet automatically inherits library_counts from IsovarResult
    cset_var = candidates_from_result(results, sample_id="tumor", source="shared_lib.bam")
    assert cset_var.metadata["library_counts"]["total_fragments"] == 9
    for cand in cset_var:
        assert cand.rna_support.extra["fragments_per_million"] == pytest.approx(
            cand.rna_support.fragments * 1e6 / 9
        )
        assert cand.rna_support.extra["aligned_fragments_per_million"] == pytest.approx(
            cand.rna_support.fragments * 1e6 / 6
        )

    # 2. Viral sequences + CLI --library-cpm
    hpv_text = gzip.decompress(
        (Path(__file__).parent / "data/viral/hpv16-GDC.fa.gz").read_bytes()
    ).decode()
    hpv_dna = "".join(hpv_text.splitlines()[1:])
    viral_seqs = {"HPV16": hpv_dna, "host": "ACGT" * 250}
    viral_fa = tmp_path / "hpv.fa"
    viral_fa.write_text("".join(f">{k}\n{v}\n" for k, v in viral_seqs.items()))
    viral_hdr = pysam.AlignmentHeader.from_dict(
        dict(
            SQ=[
                dict(SN=n, LN=len(s), M5=md5(s.encode()).hexdigest())
                for n, s in viral_seqs.items()
            ],
            RG=[dict(ID="a", SM="tumor")],
        )
    )
    viral_bam_path = tmp_path / "viral.bam"
    with pysam.AlignmentFile(viral_bam_path, "wb", header=viral_hdr) as writer:
        writer.write(
            viral_read(
                (viral_seqs, viral_fa, viral_hdr),
                "obs_e7",
                "HPV16",
                538,
                sequence=hpv_dna[538:882],
                length=344,
            )
        )
        writer.write(_unmapped_record("unmapped_v", 4, header=viral_hdr))
    viral_counts = LibraryCounts.from_flagstat(viral_bam_path, "tumor")
    assert (viral_counts.total_fragments, viral_counts.aligned_fragments) == (2, 1)
    with pysam.AlignmentFile(viral_bam_path) as vbam:
        viral_res = reconstruct_viral_sequences(
            vbam,
            genome_fasta=viral_fa,
            sample_id="tumor",
            source=str(viral_bam_path),
            contigs=["HPV16"],
            reference_profile=None,
            reference_cache=str(tmp_path / "vcache"),
            scratch_dir=tmp_path,
            library_counts=viral_counts,
        )
    assert viral_res["library_counts"]["total_fragments"] == 2
    assert viral_res["library_counts"]["aligned_fragments"] == 1
    assert viral_res["sequences"][0]["fragments_per_million"] == pytest.approx(500_000.0)
    assert viral_res["sequences"][0]["aligned_fragments_per_million"] == pytest.approx(1_000_000.0)
    assert viral_res["contigs"][0]["fragments_per_million"] == pytest.approx(500_000.0)

    # Viral CLI --library-cpm
    viral_out = tmp_path / "viral_cli_out"
    commands.run(
        [
            "viral-rna",
            "--bam",
            str(viral_bam_path),
            "--genome-fasta",
            str(viral_fa),
            "--sample-id",
            "tumor",
            "--alignment-reference",
            "custom",
            "--contig",
            "HPV16",
            "--reference-cache",
            str(tmp_path / "vcache"),
            "--output-dir",
            str(viral_out),
            "--library-cpm",
            "--log-level",
            "ERROR",
        ]
    )
    viral_json = json.loads((viral_out / "viral.json").read_text())
    assert viral_json["library_counts"]["total_fragments"] == 2
    assert viral_json["sequences"][0]["fragments_per_million"] == pytest.approx(500_000.0)

    # 3. Antigen / CTA isoforms
    targets, paths = target_models("+")
    iso_reads = aligned("full1", targets[0].reference.sequence, paths[0]) + [
        _unmapped_record("unmapped_iso", 4)
    ]
    iso_bam_path = write_bam(tmp_path / "iso.bam", iso_reads)
    iso_counts = LibraryCounts.from_flagstat(iso_bam_path, "tumor")
    assert iso_counts.total_fragments == 2
    assert iso_counts.aligned_fragments == 1
    with pysam.AlignmentFile(iso_bam_path) as ibam:
        iso_res = reconstruct_antigen_isoforms(
            ibam,
            targets=targets,
            sample_id="tumor",
            source=str(iso_bam_path),
            scratch_dir=tmp_path,
            library_counts=iso_counts,
        )
    assert iso_res["library_counts"]["total_fragments"] == 2
    observed_iso = next(r for r in iso_res["isoforms"] if r["supporting_fragments"] == 1)
    assert observed_iso["fragments_per_million"] == pytest.approx(500_000.0)
    assert observed_iso["aligned_fragments_per_million"] == pytest.approx(1_000_000.0)
    observed_group = next(g for g in iso_res["protein_groups"] if g["compatible_fragments"] == 1)
    assert observed_group["compatible_fragments_per_million"] == pytest.approx(500_000.0)
    assert observed_group["compatible_aligned_fragments_per_million"] == pytest.approx(1_000_000.0)

    # 4. Unified rna_candidates JSON + TSV round-trip + CLI --bam flagstat attachment
    cset_iso = candidates_from_result(iso_res)
    assert cset_iso.metadata["library_counts"]["total_fragments"] == 2
    obs_cand = next(c for c in cset_iso if c.rna_support.fragments == 1)
    assert obs_cand.rna_support.extra["fragments_per_million"] == pytest.approx(500_000.0)
    assert obs_cand.rna_support.extra["aligned_fragments_per_million"] == pytest.approx(1_000_000.0)

    out_json = tmp_path / "iso_cands.json"
    written = write_rna_candidates(cset_iso, out_json, write_tsv=True)
    with written["tsv"].open(newline="") as handle:
        tsv_rows = list(csv.DictReader(handle, delimiter="\t"))
    obs_tsv = next(r for r in tsv_rows if r["fragments"] == "1")
    assert float(obs_tsv["fragments_per_million"]) == pytest.approx(500_000.0)
    assert float(obs_tsv["aligned_fragments_per_million"]) == pytest.approx(1_000_000.0)

    # Round-trip JSON retains library_counts and rates
    reloaded = RNACandidateSet.from_dict(json.loads(out_json.read_text()))
    assert reloaded == cset_iso

    # reconstruct_candidates propagates one LibraryCounts across families
    with pysam.AlignmentFile(iso_bam_path) as ibam:
        rc_set = reconstruct_candidates(
            sample_id="tumor",
            source=str(iso_bam_path),
            alignment_file=ibam,
            isoform_targets=targets,
            isoform_kwargs={"scratch_dir": tmp_path},
            library_counts=iso_counts,
        )
    assert rc_set.metadata["library_counts"]["total_fragments"] == 2
    assert any(
        c.rna_support.extra.get("fragments_per_million") == pytest.approx(500_000.0)
        for c in rc_set
    )

    # SV native result -> RNACandidateSet with_library_counts
    sv_scenario = SVScenario()
    sv_bam = write_bam(tmp_path / "sv.bam", sv_scenario.reads())
    sv_res = sv_scenario.run(sv_bam)
    sv_counts = LibraryCounts.from_flagstat(sv_bam, sv_res["sample_id"])
    sv_cset = candidates_from_result(sv_res, library_counts=sv_counts)
    assert sv_cset.metadata["library_counts"]["count_method"] == "flagstat"
    assert any(
        c.rna_support.extra.get("fragments_per_million") is not None for c in sv_cset
    )

    # CLI `isovar rna-candidates --bam ...` attaches flagstat RPM/FPM to recorded JSON
    sv_json = tmp_path / "sv_raw.json"
    sv_json.write_text(json.dumps(sv_res))
    cli_out = tmp_path / "sv_unified.json"
    commands.run(
        [
            "rna-candidates",
            "--input",
            str(sv_json),
            "--bam",
            str(sv_bam),
            "--output",
            str(cli_out),
            "--log-level",
            "ERROR",
        ]
    )
    cli_cset = RNACandidateSet.from_dict(json.loads(cli_out.read_text()))
    assert cli_cset.metadata["library_counts"]["count_method"] == "flagstat"
    assert any(
        c.rna_support.extra.get("fragments_per_million") is not None for c in cli_cset
    )


def test_sampling_profile_estimation_from_library_counts(tmp_path):
    pe_bam = _build_complete_pe_bam(tmp_path / "geom_pe.bam")
    counts = LibraryCounts.from_flagstat(pe_bam, "tumor")
    profile = counts.to_sampling_profile(pe_bam)
    assert profile.denominator_scope == "whole_library"
    assert (profile.library_reads, profile.library_fragments) == (18, 9)
    assert len(profile.geometries) >= 1
    assert all(len(g.segments) == 2 for g in profile.geometries)
    feature = RNAFeature(
        identifier="f1",
        path_id="p1",
        intervals=((10, 11),),
        kind="allele",
        path_length=200,
    )
    lengths = effective_rna_feature_lengths(feature, profile)
    assert lengths["reads"] is not None and lengths["reads"] > 0
    assert lengths["fragments"] is not None and lengths["fragments"] > 0


def test_cli_library_cpm_method_flagstat_and_exact(tmp_path):
    # Complete synthetic PE BAM on isovar run CLI uses fast flagstat by default in --library-cpm-method auto
    pe_bam = _build_complete_pe_bam(tmp_path / "cli_pe.bam")
    vcf = tmp_path / "empty.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##reference=GRCh38\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    )
    parser = make_parser()
    auto_df = isovar_results_dataframe_from_args(
        parser.parse_args(["--vcf", str(vcf), "--bam", str(pe_bam), "--library-cpm", "tumor"])
    )
    assert auto_df.empty
    assert "library_total_fragments" in auto_df.columns
    assert "alt_aligned_fragments_per_million" in auto_df.columns

    # --library-cpm-method flagstat rejects regional extracts cleanly
    from isovar.cli.validation import CommandInputError

    b16_bam = data_path("data/b16.f10/b16.combined.sorted.bam")
    with pytest.raises(CommandInputError, match="Incomplete or regional"):
        isovar_results_dataframe_from_args(
            parser.parse_args(
                [
                    "--vcf",
                    data_path("data/b16.f10/b16.vcf"),
                    "--bam",
                    b16_bam,
                    "--library-cpm",
                    "Tumor_B16_F10_0810_127A",
                    "--library-cpm-method",
                    "flagstat",
                ]
            )
        )


def test_flagstat_speedup_and_exactness_benchmark(tmp_path):
    # 20,000 PE pairs (40,000 primary records): flagstat runs in compiled C with O(1) RAM
    # and should be >10x faster than pure-Python QNAME deduplication while matching bit-for-bit.
    unsorted = tmp_path / "bench_unsorted.bam"
    bam_path = tmp_path / "bench.bam"
    n_pairs = 20_000
    with pysam.AlignmentFile(unsorted, "wb", header=HEADER) as writer:
        for i in range(n_pairs):
            name = f"r{i}"
            if i % 10 != 0:
                r1 = record(name, "1", 100 + (i % 500), "10M", "A" * 10, 65 | 2, mapq=60)
                r2 = record(name, "1", 150 + (i % 500), "10M", "A" * 10, 129 | 2, mapq=60)
                writer.write(r1)
                writer.write(r2)
        for i in range(0, n_pairs, 10):
            name = f"r{i}"
            writer.write(_unmapped_record(name, 65 | 4 | 8))
            writer.write(_unmapped_record(name, 129 | 4 | 8))
    pysam.sort("-o", str(bam_path), str(unsorted))
    pysam.index(str(bam_path))

    t0 = time.perf_counter()
    fs = LibraryCounts.from_flagstat(bam_path, "tumor", threads=2)
    dt_flagstat = time.perf_counter() - t0

    t1 = time.perf_counter()
    with pysam.AlignmentFile(bam_path) as handle:
        exact = LibraryCounts.from_alignment(
            handle,
            ReadCollector(min_mapping_quality=0, use_duplicate_reads=True),
            "tumor",
        )
    dt_exact = time.perf_counter() - t1

    assert (fs.total_reads, fs.total_fragments) == (2 * n_pairs, n_pairs)
    assert (fs.aligned_reads, fs.aligned_fragments) == (exact.reads, exact.fragments)
    assert dt_flagstat < dt_exact
