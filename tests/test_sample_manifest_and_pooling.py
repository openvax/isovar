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

"""Regression tests for explicit multi-BAM sample & technical-library grouping (#91)."""

import csv
import json
from pathlib import Path

import pandas as pd
import pysam
import pytest
from pyensembl import ensembl_grch37
from varcode import Variant

import isovar
from isovar import (
    LibraryInput,
    PooledAlignmentFiles,
    ReadCollector,
    SampleGroup,
    SampleManifest,
    run_isovar,
    run_isovar_samples,
    sample_allele_counts_to_dataframe,
    sample_results_to_dataframe,
    validate_compatible_references,
)
from isovar.cli import isovar_allele_counts, isovar_main
from isovar.read_identity import source_library_ids


def _write_indexed_bam(path: Path, header: dict, specs: list[dict]) -> Path:
    unsorted = path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for spec in specs:
            seg = pysam.AlignedSegment(out.header)
            seg.query_name = spec["qname"]
            seg.query_sequence = spec["seq"]
            seg.flag = spec.get("flag", 0)
            seg.reference_id = spec.get("reference_id", 0)
            seg.reference_start = spec["start"]
            seg.mapping_quality = spec.get("mapq", 60)
            seg.cigartuples = spec.get("cigartuples", [(0, len(spec["seq"]))])
            seg.query_qualities = pysam.qualitystring_to_array("I" * len(spec["seq"]))
            if "next_reference_id" in spec:
                seg.next_reference_id = spec["next_reference_id"]
                seg.next_reference_start = spec["next_reference_start"]
            if "rg" in spec and spec["rg"] is not None:
                seg.set_tag("RG", spec["rg"])
            out.write(seg)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    unsorted.unlink()
    return path


def _tp53_exon_fixture():
    """Return a clean TP53 GRCh37 exon window and two nearby SNVs on the same exon."""
    tx = ensembl_grch37.transcript_by_id("ENST00000269305")
    cds_coords = list(tx.start_codon_positions) + list(tx.stop_codon_positions)
    cds_min, cds_max = min(cds_coords), max(cds_coords)
    # Pick an interior coding exon >120 bp so two SNVs sit comfortably on one read.
    coding_exons = [
        exon for exon in tx.exons
        if exon.end - exon.start >= 120
        and exon.start >= cds_min
        and exon.end <= cds_max
    ]
    exon = coding_exons[0]
    exon_len = exon.end - exon.start + 1
    # Reconstruct forward-strand genomic sequence across the exon from transcript sequence.
    # For minus-strand TP53, reverse-complement the transcript slice for this exon.
    tx_seq = tx.sequence
    offset = 0
    exon_tx_seq = None
    for ex in tx.exons:
        ex_len = ex.end - ex.start + 1
        if ex.id == exon.id:
            exon_tx_seq = tx_seq[offset : offset + ex_len]
            break
        offset += ex_len
    assert exon_tx_seq is not None and len(exon_tx_seq) == exon_len
    comp = str.maketrans("ACGT", "TGCA")
    genomic_seq = exon_tx_seq.translate(comp)[::-1] if tx.strand == "-" else exon_tx_seq

    idx1 = 35
    idx2 = 50
    alt_map = {"A": "G", "G": "A", "C": "T", "T": "C"}
    ref1 = genomic_seq[idx1]
    alt1 = alt_map[ref1]
    ref2 = genomic_seq[idx2]
    alt2 = alt_map[ref2]
    v1 = Variant(tx.contig, exon.start + idx1, ref1, alt1, ensembl_grch37)
    v2 = Variant(tx.contig, exon.start + idx2, ref2, alt2, ensembl_grch37)
    return tx, exon, genomic_seq, idx1, idx2, v1, v2


def _mutate(seq: str, edits: dict[int, str]) -> str:
    chars = list(seq)
    for pos, base in edits.items():
        chars[pos] = base
    return "".join(chars)


def test_separate_samples_never_pool_counts_assemblies_or_phasing(tmp_path):
    """#91: Separate biological samples keep allele counts, assemblies, and phasing isolated."""
    tx, exon, genomic_seq, idx1, idx2, v1, v2 = _tp53_exon_fixture()
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": str(tx.contig), "LN": 81195210}],
    }
    start0 = exon.start - 1

    # Sample T0 (baseline): 2 ref reads at v1, 0 alt reads at v1, 2 alt reads at v2.
    seq_v2_only = _mutate(genomic_seq, {idx2: v2.alt})
    bam_t0 = _write_indexed_bam(
        tmp_path / "t0.bam",
        header,
        [
            {"qname": "r1", "seq": seq_v2_only, "start": start0},
            {"qname": "r2", "seq": seq_v2_only, "start": start0},
        ],
    )
    # Sample T1 (treated): 3 alt reads carrying BOTH v1 and v2 in cis.
    seq_both = _mutate(genomic_seq, {idx1: v1.alt, idx2: v2.alt})
    bam_t1 = _write_indexed_bam(
        tmp_path / "t1.bam",
        header,
        [
            {"qname": "r1", "seq": seq_both, "start": start0},
            {"qname": "r2", "seq": seq_both, "start": start0},
            {"qname": "r3", "seq": seq_both, "start": start0},
        ],
    )

    manifest = SampleManifest.from_separate_samples(
        [bam_t0, bam_t1],
        sample_ids=["T0", "T1"],
        reference_name="GRCh37",
    )
    assert manifest.sample_ids == ("T0", "T1")
    assert all(not g.is_pooled for g in manifest.samples)

    by_sample = run_isovar_samples(
        [v1, v2],
        manifest,
        nc_orf_catalog=False,
        min_shared_fragments_for_phasing=2,
    )
    assert list(by_sample.keys()) == ["T0", "T1"]

    t0_v1, t0_v2 = by_sample["T0"]
    t1_v1, t1_v2 = by_sample["T1"]

    # T0 stays completely uncontaminated by T1's alt reads or phasing!
    assert t0_v1.sample_id == "T0"
    assert t0_v1.num_alt_reads == 0
    assert t0_v1.num_ref_reads == 2
    assert t0_v1.phased_variants_in_supporting_reads == set()
    assert t0_v2.num_alt_reads == 2
    assert t0_v2.phased_variants_in_supporting_reads == set()

    # T1 has its own alt support and cis phasing independently.
    assert t1_v1.sample_id == "T1"
    assert t1_v1.num_alt_reads == 3
    assert v2 in t1_v1.phased_variants_in_supporting_reads
    assert v1 in t1_v2.phased_variants_in_supporting_reads

    # Tidy comparison DataFrame retains stable variant IDs and sample labels.
    df = sample_results_to_dataframe(by_sample)
    assert list(df["sample_id"]) == ["T0", "T0", "T1", "T1"]
    assert list(df["library_ids"]) == ["T0", "T0", "T1", "T1"]
    assert list(df["variant"]) == [
        v1.short_description,
        v2.short_description,
        v1.short_description,
        v2.short_description,
    ]
    assert list(df["num_alt_reads"]) == [0, 2, 3, 3]

    # Single-BAM API remains completely unchanged (no sample_id column added).
    single_results = run_isovar([v1, v2], str(bam_t1), nc_orf_catalog=False)
    single_df = isovar.isovar_results_to_dataframe(single_results)
    assert "sample_id" not in single_df.columns
    assert list(single_df["num_alt_reads"]) == [3, 3]


def test_pooled_technical_libraries_preserve_provenance_and_avoid_qname_collisions(tmp_path):
    """#91: Pooled libraries combine counts/assemblies while scoping QNAMEs & RGs by library."""
    tx, exon, genomic_seq, idx1, idx2, v1, v2 = _tp53_exon_fixture()
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": str(tx.contig), "LN": 81195210}],
        "RG": [{"ID": "RG1", "SM": "P1"}],
    }
    start0 = exon.start - 1

    # Library A has read "shared_qname" (R1, RG1) supporting ONLY v1 (ref at v2).
    # Library B ALSO has read "shared_qname" (R2, RG1) supporting ONLY v2 (ref at v1).
    # Plus both libraries carry a distinct alt read at v1 to test pooled support.
    seq_v1_only = _mutate(genomic_seq, {idx1: v1.alt})
    seq_v2_only = _mutate(genomic_seq, {idx2: v2.alt})
    seq_both = _mutate(genomic_seq, {idx1: v1.alt, idx2: v2.alt})

    bam_a = _write_indexed_bam(
        tmp_path / "libA.bam",
        header,
        [
            {"qname": "shared_qname", "seq": seq_v1_only, "start": start0, "flag": 0x41, "rg": "RG1"},
            {"qname": "libA_cis_1", "seq": seq_both, "start": start0, "rg": "RG1"},
            {"qname": "dup_name", "seq": seq_v1_only, "start": start0, "rg": None},
        ],
    )
    bam_b = _write_indexed_bam(
        tmp_path / "libB.bam",
        header,
        [
            # Same QNAME + same RG1 + complementary mate flag (0x81) as libA's 0x41!
            # Must NEVER merge with libA's read and must NEVER falsely phase v1+v2!
            {"qname": "shared_qname", "seq": seq_v2_only, "start": start0, "flag": 0x81, "rg": "RG1"},
            {"qname": "libB_cis_1", "seq": seq_both, "start": start0, "rg": "RG1"},
            {"qname": "dup_name", "seq": seq_v1_only, "start": start0, "rg": None},
        ],
    )

    manifest = SampleManifest.from_pooled_libraries(
        "patient_1",
        [bam_a, bam_b],
        library_ids=["libA", "libB"],
        reference_name="GRCh37",
    )
    assert manifest.samples[0].is_pooled is True

    by_sample = run_isovar_samples(
        [v1, v2],
        manifest,
        nc_orf_catalog=False,
        min_shared_fragments_for_phasing=2,
    )
    res_v1, res_v2 = by_sample["patient_1"]

    assert res_v1.sample_id == "patient_1"
    assert res_v1.library_ids == ("libA", "libB")

    # v1 alt reads: libA(shared_qname, libA_cis_1, dup_name) + libB(libB_cis_1, dup_name) = 5 distinct reads/fragments!
    # Crucially, "dup_name" in libA and "dup_name" in libB are NOT collapsed!
    assert res_v1.num_alt_reads == 5
    assert res_v1.num_alt_fragments == 5
    # v1 ref reads: libB(shared_qname) = 1.
    assert res_v1.num_ref_reads == 1
    assert res_v1.num_ref_fragments == 1

    # v2 alt reads: libA(libA_cis_1) + libB(shared_qname, libB_cis_1) = 3 distinct reads/fragments!
    assert res_v2.num_alt_reads == 3
    assert res_v2.num_alt_fragments == 3

    # Verify library provenance is preserved on collected reads.
    assert source_library_ids(res_v1.read_evidence.alt_reads) == ("libA", "libB")
    # Confirm "shared_qname" in libA and libB were NOT merged into one mate pair.
    shared_v1_reads = [r for r in res_v1.read_evidence.alt_reads if r.name == "shared_qname"]
    assert len(shared_v1_reads) == 1
    assert shared_v1_reads[0].source_read_count == 1
    assert shared_v1_reads[0].source_alignments[0][0][0] == ("libA", "RG1")

    # Phasing check: libA_cis_1 + libB_cis_1 share v1 & v2 (2 real cis fragments),
    # while "shared_qname" (v1 in libA, v2 in libB) is NOT counted as a shared fragment!
    assert v2 in res_v1.phased_variants_in_supporting_reads
    # With threshold=3, only 2 genuine cis fragments exist -> must NOT phase!
    strict = run_isovar_samples(
        [v1, v2],
        manifest,
        nc_orf_catalog=False,
        min_shared_fragments_for_phasing=3,
    )
    assert strict["patient_1"][0].phased_variants_in_supporting_reads == set()


def test_pooled_germline_evidence_handles_different_contig_orders(tmp_path):
    """#91: Pooled germline phasing works across libraries with different contig header orders."""
    tx, exon, genomic_seq, idx1, idx2, v_somatic, v_germline = _tp53_exon_fixture()
    start0 = exon.start - 1
    seq_cis = _mutate(genomic_seq, {idx1: v_somatic.alt, idx2: v_germline.alt})

    # Lib A puts contig 17 at reference_id=0; Lib B puts contig 17 at reference_id=1.
    header_a = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [
            {"SN": str(tx.contig), "LN": 81195210},
            {"SN": "1", "LN": 249250621},
        ],
    }
    header_b = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [
            {"SN": "1", "LN": 249250621},
            {"SN": str(tx.contig), "LN": 81195210},
        ],
    }
    bam_a = _write_indexed_bam(
        tmp_path / "germ_a.bam",
        header_a,
        [{"qname": "q1", "seq": seq_cis, "start": start0, "reference_id": 0}],
    )
    bam_b = _write_indexed_bam(
        tmp_path / "germ_b.bam",
        header_b,
        [{"qname": "q1", "seq": seq_cis, "start": start0, "reference_id": 1}],
    )

    group = SampleGroup(
        sample_id="P_germ",
        libraries=(
            LibraryInput(sample_id="P_germ", library_id="libA", path=bam_a),
            LibraryInput(sample_id="P_germ", library_id="libB", path=bam_b),
        ),
    )
    results = run_isovar(
        [v_somatic],
        group,
        germline_variants=[v_germline],
        nc_orf_catalog=False,
    )
    assert len(results) == 1
    germline_ev = results[0].germline_read_evidence
    assert v_germline in germline_ev
    assert len(germline_ev[v_germline].alt_reads) == 2
    assert source_library_ids(germline_ev[v_germline].alt_reads) == ("libA", "libB")


def test_reference_compatibility_validation_rejects_mismatches_and_accepts_chr_aliases(tmp_path):
    """#91: Pooling validates declared references and BAM contig lengths."""
    bam_grch37 = _write_indexed_bam(
        tmp_path / "g37.bam",
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "1", "LN": 249250621}]},
        [],
    )
    bam_grch37_chr = _write_indexed_bam(
        tmp_path / "g37_chr.bam",
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 249250621}]},
        [],
    )
    bam_grch38 = _write_indexed_bam(
        tmp_path / "g38.bam",
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 248956422}]},
        [],
    )
    bam_disjoint = _write_indexed_bam(
        tmp_path / "mouse.bam",
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrUn_custom", "LN": 10000}]},
        [],
    )

    # Matching lengths with 1 vs chr1 alias -> allowed!
    with pysam.AlignmentFile(str(bam_grch37)) as a, pysam.AlignmentFile(str(bam_grch37_chr)) as b:
        pooled = PooledAlignmentFiles("S1", [("a", a), ("b", b)])
        assert pooled.library_ids == ("a", "b")

    # GRCh37 vs GRCh38 contig length mismatch -> rejected!
    with pysam.AlignmentFile(str(bam_grch37)) as a, pysam.AlignmentFile(str(bam_grch38)) as b:
        with pytest.raises(ValueError, match="incompatible lengths"):
            PooledAlignmentFiles("S1", [("g37", a), ("g38", b)])

    # Disjoint headers -> rejected!
    with pysam.AlignmentFile(str(bam_grch37)) as a, pysam.AlignmentFile(str(bam_disjoint)) as b:
        with pytest.raises(ValueError, match="no compatible contigs"):
            validate_compatible_references([("human", a), ("other", b)])

    # Conflicting declared reference names -> rejected even before opening BAMs!
    with pytest.raises(ValueError, match="incompatible references"):
        SampleGroup(
            sample_id="S1",
            libraries=(
                LibraryInput("S1", "lib1", path=bam_grch37, reference_name="GRCh37"),
                LibraryInput("S1", "lib2", path=bam_grch37_chr, reference_name="GRCh38"),
            ),
        )

    # Duplicate path pooled twice in one sample -> rejected!
    with pytest.raises(ValueError, match="Duplicate alignment path"):
        SampleGroup(
            sample_id="S1",
            libraries=(
                LibraryInput("S1", "lib1", path=bam_grch37),
                LibraryInput("S1", "lib2", path=bam_grch37),
            ),
        )


def test_sample_manifest_loaders_tsv_csv_json_and_validation(tmp_path):
    """#91: SampleManifest loads TSV, CSV, and JSON manifests with relative paths and strict validation."""
    sub = tmp_path / "bams"
    sub.mkdir()
    b1 = sub / "a.bam"
    b2 = sub / "b.bam"
    b3 = sub / "c.bam"
    for p in (b1, b2, b3):
        p.write_bytes(b"")

    # TSV with mixed separate sample (S1) and pooled technical libraries (S2)
    tsv = tmp_path / "manifest.tsv"
    tsv.write_text(
        "sample_id\tlibrary_id\tbam\treference\n"
        "S1\ts1_lib\tbams/a.bam\tGRCh38\n"
        "S2\ts2_l1\tbams/b.bam\tGRCh38\n"
        "S2\ts2_l2\tbams/c.bam\tGRCh38\n",
        encoding="utf-8",
    )
    m_tsv = SampleManifest.load(tsv)
    assert m_tsv.sample_ids == ("S1", "S2")
    assert m_tsv.samples[0].is_pooled is False
    assert m_tsv.samples[1].is_pooled is True
    assert m_tsv.samples[1].library_ids == ("s2_l1", "s2_l2")
    assert m_tsv.samples[0].libraries[0].path == b1.resolve()

    # Nested JSON manifest
    js = tmp_path / "manifest.json"
    js.write_text(
        json.dumps(
            {
                "samples": [
                    {
                        "sample_id": "S1",
                        "reference": "GRCh38",
                        "libraries": [{"library_id": "l1", "path": "bams/a.bam"}],
                    },
                    {
                        "sample_id": "S2",
                        "reference": "GRCh38",
                        "libraries": [
                            {"library_id": "l1", "path": "bams/b.bam"},
                            {"library_id": "l2", "path": "bams/c.bam"},
                        ],
                    },
                ]
            }
        ),
        encoding="utf-8",
    )
    m_json = SampleManifest.load(js)
    assert m_json.sample_ids == ("S1", "S2")
    assert m_json.samples[1].library_ids == ("l1", "l2")

    # Duplicate CSV headers fail loudly
    dup_csv = tmp_path / "dup.csv"
    dup_csv.write_text("sample_id,sample_id,bam\nS1,S1,bams/a.bam\n", encoding="utf-8")
    with pytest.raises(ValueError, match="duplicate headers"):
        SampleManifest.load(dup_csv)


def test_cli_multi_bam_and_manifest_modes_and_guardrails(tmp_path, capsys):
    """#91: CLI requires explicit grouping for multiple --bam inputs and supports manifests."""
    tx, exon, genomic_seq, idx1, _idx2, v1, _v2 = _tp53_exon_fixture()
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": str(tx.contig), "LN": 81195210}],
    }
    start0 = exon.start - 1
    seq_alt = _mutate(genomic_seq, {idx1: v1.alt})

    bam_a = _write_indexed_bam(
        tmp_path / "sample_a.bam",
        header,
        [{"qname": "same_q", "seq": seq_alt, "start": start0}],
    )
    bam_b = _write_indexed_bam(
        tmp_path / "sample_b.bam",
        header,
        [
            {"qname": "same_q", "seq": seq_alt, "start": start0},
            {"qname": "extra_q", "seq": genomic_seq, "start": start0},
        ],
    )
    vcf = tmp_path / "v1.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"{v1.contig}\t{v1.start}\t.\t{v1.ref}\t{v1.alt}\t.\tPASS\t.\n",
        encoding="utf-8",
    )

    # 1. Multiple --bam WITHOUT grouping flag -> fails loudly (never pools silently)!
    with pytest.raises(SystemExit) as exc:
        isovar_main.run([
            "--vcf", str(vcf),
            "--genome", "GRCh37",
            "--bam", str(bam_a),
            "--bam", str(bam_b),
            "--output", str(tmp_path / "fail.csv"),
        ])
    assert exc.value.code != 0
    assert "explicit grouping policy" in capsys.readouterr().err

    # 2. --rna-multiple-samples keeps biological samples separate
    out_sep = tmp_path / "separate.csv"
    isovar_main.run([
        "--vcf", str(vcf),
        "--genome", "GRCh37",
        "--bam", str(bam_a),
        "--bam", str(bam_b),
        "--rna-multiple-samples",
        "--output", str(out_sep),
    ])
    df_sep = pd.read_csv(out_sep)
    assert list(df_sep["sample_id"]) == ["sample_a", "sample_b"]
    assert list(df_sep["num_alt_reads"]) == [1, 1]
    assert list(df_sep["num_ref_reads"]) == [0, 1]

    # 3. --rna-combine-alignment-files pools technical libraries without QNAME collapse
    out_pool = tmp_path / "pooled.csv"
    isovar_main.run([
        "--vcf", str(vcf),
        "--genome", "GRCh37",
        "--bam", str(bam_a),
        "--bam", str(bam_b),
        "--rna-combine-alignment-files",
        "--pooled-sample-id", "patient_x",
        "--output", str(out_pool),
    ])
    df_pool = pd.read_csv(out_pool)
    assert list(df_pool["sample_id"]) == ["patient_x"]
    assert list(df_pool["library_ids"]) == ["sample_a;sample_b"]
    assert list(df_pool["num_alt_reads"]) == [2]
    assert list(df_pool["num_alt_fragments"]) == [2]
    assert list(df_pool["num_ref_reads"]) == [1]

    # One effective sample identity scopes both the table and the RNA evidence.
    pooled = ["--vcf", str(vcf), "--genome", "GRCh37", "--bam", str(bam_a), "--bam", str(bam_b),
              "--rna-combine-alignment-files", "--sample-id", "patient_x", "-o", str(out_pool),
              "--output-rna-candidates", str(tmp_path / "{sample_id}.json")]
    isovar_main.run(pooled)
    pd.testing.assert_frame_equal(pd.read_csv(out_pool), df_pool)
    exported = json.loads((tmp_path / "patient_x.json").read_text())
    assert exported["sample_id"] == exported["evidence_scope"][0] == "patient_x"
    with pytest.raises(SystemExit):
        isovar_main.run(pooled + ["--pooled-sample-id", "another"])
    assert "conflicts" in capsys.readouterr().err
    assert not (tmp_path / "another.json").exists()
    for grouping in (["--sample-manifest", "missing.tsv"], ["--bam", str(bam_a), "--rna-multiple-samples"]):
        with pytest.raises(SystemExit):
            isovar_main.run(["--vcf", str(vcf), "--sample-id", "global", "-o", str(out_pool)] + grouping)
        assert "--sample-id cannot override" in capsys.readouterr().err

    # 4. --sample-manifest works on both isovar run and isovar allele-counts
    manifest_tsv = tmp_path / "cohort.tsv"
    manifest_tsv.write_text(
        "sample_id\tlibrary_id\tbam\n"
        f"S_A\tlibA\t{bam_a.name}\n"
        f"S_B\tlibB\t{bam_b.name}\n",
        encoding="utf-8",
    )
    out_counts = tmp_path / "counts.csv"
    isovar_allele_counts.run([
        "--vcf", str(vcf),
        "--genome", "GRCh37",
        "--sample-manifest", str(manifest_tsv),
        "--output", str(out_counts),
    ])
    df_counts = pd.read_csv(out_counts)
    assert list(df_counts["sample_id"]) == ["S_A", "S_B"]
    assert list(df_counts["library_ids"]) == ["libA", "libB"]
    assert list(df_counts["num_alt_reads"]) == [1, 1]
    assert list(df_counts["num_ref_reads"]) == [0, 1]

    # Direct Python helper sample_allele_counts_to_dataframe matches
    direct_counts = sample_allele_counts_to_dataframe(
        [v1], SampleManifest.load(manifest_tsv), read_collector=ReadCollector()
    )
    assert list(direct_counts["sample_id"]) == ["S_A", "S_B"]
    assert list(direct_counts["num_alt_reads"]) == [1, 1]


def test_matched_normal_evidence_is_independent_and_optional(tmp_path):
    tx, exon, seq, i, j, v1, v2 = _tp53_exon_fixture()
    header = {"SQ": [{"SN": str(tx.contig), "LN": 81195210}]}

    def library(name, sequences):
        return _write_indexed_bam(tmp_path / name, header, [
            {"qname": f"same{k}", "seq": s, "start": exon.start - 1}
            for k, s in enumerate(sequences)
        ])

    tumor = library("tumor.bam", [_mutate(seq, {i: v1.alt, j: v2.alt})] * 3)
    normal = library("normal.bam", [_mutate(seq, {i: v1.alt}), seq])
    empty = library("empty.bam", [])
    kwargs = dict(variants=[v1, v2], alignment_file=tumor, nc_orf_catalog=None)
    baseline = run_isovar(**kwargs)
    annotated = run_isovar(**kwargs, normal_bam=normal)
    assert [r.normal_rna.status for r in annotated] == ["alt_observed", "ref_observed"]
    assert [r.normal_rna.alt for r in annotated] == [1, 0]
    assert [r.normal_rna.ref for r in annotated] == [1, 2]
    for before, after in zip(baseline, annotated, strict=True):
        assert after.clone().normal_rna == after.normal_rna
        assert before.num_alt_reads == after.num_alt_reads == 3
        assert before.filter_values == after.filter_values
        assert before.phased_variants_in_supporting_reads == after.phased_variants_in_supporting_reads
        assert "num_normal_alt_reads" not in before.to_record()
        assert after.to_record()["num_normal_alt_reads"] == after.normal_rna.alt
    raw = isovar.export_protein_hypotheses(baseline, sample_id="patient", source="tumor")
    saved = isovar.export_protein_hypotheses(annotated, sample_id="patient", source="tumor")
    for event, result in zip(saved["events"], annotated, strict=True):
        assert event.pop("normal_rna") == result.normal_rna.to_record()
    assert raw == saved
    from isovar.protein_hypotheses import protein_hypotheses_tsv_columns

    assert "normal_rna_status" not in protein_hypotheses_tsv_columns(raw)

    for compact in (True, False):
        export = isovar.export_protein_hypotheses(annotated, sample_id="patient", source="tumor", compact=compact)
        path = tmp_path / "control.tsv"
        isovar.write_protein_hypotheses(export, path)
        with path.open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        assert {(row["normal_rna_status"], row["num_normal_alt_reads"]) for row in rows} == {
            ("alt_observed", "1"), ("ref_observed", "0")}
    no_reads = run_isovar(**kwargs, normal_bam=empty)
    assert no_reads[0].normal_rna.status == "no_coverage"
    assert no_reads[0].normal_rna.ref == no_reads[0].normal_rna.alt == 0

    assert "normal_rna" not in baseline[0].to_dict()
    wrong = _write_indexed_bam(tmp_path / "wrong.bam", {
        "SQ": [{"SN": str(tx.contig), "LN": 42}],
    }, [])
    with pytest.raises(ValueError, match="incompatible lengths"):
        run_isovar(**kwargs, normal_bam=wrong)
    unindexed = tmp_path / "unindexed.bam"
    unindexed.write_bytes(normal.read_bytes())
    with pytest.raises(ValueError, match="indexed BAM or CRAM"):
        run_isovar(**kwargs, normal_bam=unindexed)

    alias = tmp_path / "alias.bam"
    alias.hardlink_to(tumor)
    with pytest.raises(ValueError, match="distinct from every tumor"):
        run_isovar(**kwargs, normal_bam=alias)
    with pytest.raises(ValueError, match="requires --normal-bam"):
        run_isovar(**kwargs, normal_cram_reference="unused.fa")


def test_normal_rna_cli_pairs_samples_without_pooling(tmp_path):
    tx, exon, seq, i, _, variant, _ = _tp53_exon_fixture()
    header = {"SQ": [{"SN": str(tx.contig), "LN": 81195210}]}
    alt = _mutate(seq, {i: variant.alt})
    inputs = []
    for sid, control in [("early", alt), ("late", seq)]:
        for name, sequence in [(sid, alt), (sid + ".normal", control)]:
            _write_indexed_bam(tmp_path / (name + ".bam"), header, [
                {"qname": "shared", "seq": sequence, "start": exon.start - 1}
            ])
        inputs += ["--bam", str(tmp_path / (sid + ".bam"))]
    vcf = tmp_path / "case.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                   f"{variant.contig}\t{variant.start}\t.\t{variant.ref}\t{variant.alt}\t.\tPASS\t.\n")
    output = tmp_path / "paired.csv"
    args = ["--vcf", str(vcf), "--genome", "GRCh37", *inputs, "--rna-multiple-samples",
            "--output", str(output), "--normal-bam"]
    with pytest.raises(SystemExit):
        isovar_main.run(args + [str(tmp_path / "early.normal.bam")])
    assert not output.exists()
    isovar_main.run(args + [str(tmp_path / "{sample_id}.normal.bam")])
    frame = pd.read_csv(output)
    assert list(frame["sample_id"]) == ["early", "late"]
    assert list(frame["num_alt_reads"]) == [1, 1]
    assert list(frame["num_normal_alt_reads"]) == [1, 0]
    assert list(frame["normal_rna_source"]) == ["early.normal.bam", "late.normal.bam"]

    # A normal with the same QNAME as both technical tumor libraries stays separate.
    for tumor_args, expected in [(inputs[:2], 1), (inputs + ["--rna-combine-alignment-files"], 2)]:
        isovar_main.run(["--vcf", str(vcf), "--genome", "GRCh37", *tumor_args,
                         "--normal-bam", str(tmp_path / "early.normal.bam"), "--output", str(output)])
        frame = pd.read_csv(output)
        assert list(frame["num_alt_reads"]) == [expected]
        assert list(frame["num_normal_alt_reads"]) == [1]

    from isovar.cli import isovar_protein_hypotheses
    table = tmp_path / "proteins.tsv"
    isovar_protein_hypotheses.run([
        "--vcf", str(vcf), "--genome", "GRCh37", *inputs[:2], "--sample-id", "early",
        "--normal-bam", str(tmp_path / "early.normal.bam"), "--output", str(table)])
    assert not list(tmp_path.glob("proteins.json*"))
    frame = pd.read_csv(table, sep="\t")
    assert set(frame["num_alt_reads"]) == {1}
    assert set(frame["num_normal_alt_reads"]) == {1}
    assert set(frame["normal_rna_status"]) == {"alt_observed"}


def test_manifest_sample_identity_and_per_sample_denominators_enforced(tmp_path):
    """Regression for #934: manifest owns sample/library labels and prevents denominator reuse."""
    from isovar import VariantLibraryCounts
    from isovar.dataframe_helpers import isovar_results_to_dataframe

    tx, exon, seq, i, _, variant, _ = _tp53_exon_fixture()
    header = {"SQ": [{"SN": str(tx.contig), "LN": 81195210}]}
    alt = _mutate(seq, {i: variant.alt})
    bam_a = _write_indexed_bam(
        tmp_path / "a.bam", header, [{"qname": "r1", "seq": alt, "start": exon.start - 1}]
    )
    bam_b = _write_indexed_bam(
        tmp_path / "b.bam",
        header,
        [
            {"qname": "r1", "seq": alt, "start": exon.start - 1},
            {"qname": "r2", "seq": alt, "start": exon.start - 1},
        ],
    )
    manifest = SampleManifest.from_separate_samples([bam_a, bam_b], sample_ids=["A", "B"])
    counts_a = VariantLibraryCounts("A", str(bam_a), "[]", "{}", 10, 10)
    counts_b = VariantLibraryCounts("B", str(bam_b), "[]", "{}", 20, 20)

    # Multi-sample overrides and shared single denominators are rejected.
    with pytest.raises(ValueError, match="sample_id"):
        run_isovar_samples([variant], manifest, sample_id="bogus", nc_orf_catalog=False)
    with pytest.raises(ValueError, match="library_ids"):
        run_isovar_samples([variant], manifest, library_ids="abc", nc_orf_catalog=False)
    with pytest.raises(ValueError, match="library_ids"):
        run_isovar_samples([variant], manifest, library_ids=["A"], nc_orf_catalog=False)
    with pytest.raises(ValueError, match="multiple independent samples"):
        run_isovar_samples([variant], manifest, library_counts=counts_a, nc_orf_catalog=False)
    with pytest.raises(ValueError, match="not present in manifest"):
        run_isovar_samples(
            [variant], manifest, library_counts={"Z": counts_a}, nc_orf_catalog=False
        )
    with pytest.raises(ValueError, match="mismatched sample_id"):
        run_isovar_samples(
            [variant], manifest, library_counts={"B": counts_a}, nc_orf_catalog=False
        )

    # Direct run_isovar rejects conflicting labels, bare string library_ids, and wrong counts.
    with pytest.raises(ValueError, match="conflicts with SampleGroup"):
        run_isovar([variant], manifest.samples[0], sample_id="B", nc_orf_catalog=False)
    with pytest.raises(ValueError, match="not a single string"):
        run_isovar([variant], bam_a, library_ids="abc", nc_orf_catalog=False)
    with pytest.raises(ValueError, match="disagrees with sample_id"):
        run_isovar(
            [variant], manifest.samples[0], library_counts=counts_b, nc_orf_catalog=False
        )

    # Valid per-sample denominator mapping attaches sample-matched columns in sample_results_to_dataframe.
    by_sample = run_isovar_samples(
        [variant],
        manifest,
        library_counts={"A": counts_a, "B": counts_b},
        nc_orf_catalog=False,
    )
    df = sample_results_to_dataframe(by_sample)
    assert list(df["sample_id"]) == ["A", "B"]
    assert list(df["library_sample_id"]) == ["A", "B"]
    assert list(df["library_reads"]) == [10, 20]
    assert list(df["alt_reads_per_million"]) == pytest.approx([1e5, 1e5])

    # Single-sample manifest accepts one matching VariantLibraryCounts and matches single-table export.
    single_manifest = SampleManifest.from_separate_samples([bam_a], sample_ids=["A"])
    with pytest.raises(ValueError, match="disagrees with manifest sample_id"):
        run_isovar_samples([variant], single_manifest, library_counts=counts_b, nc_orf_catalog=False)
    single_by_sample = run_isovar_samples(
        [variant], single_manifest, library_counts=counts_a, nc_orf_catalog=False
    )
    single_sample_df = sample_results_to_dataframe(single_by_sample)
    ordinary_df = isovar_results_to_dataframe(single_by_sample["A"])
    assert single_sample_df["alt_reads_per_million"].iloc[0] == pytest.approx(
        ordinary_df["alt_reads_per_million"].iloc[0]
    )

    # sample_results_to_dataframe rejects mismatched result.sample_id vs mapping key.
    with pytest.raises(ValueError, match="disagrees with mapping sample_id"):
        sample_results_to_dataframe({"B": by_sample["A"]})


def test_protein_hypotheses_resolves_normal_templates_with_requested_sample_id(tmp_path):
    """Regression for #937: --normal-bam and --normal-cram-reference use --sample-id, not 'sample'."""
    from isovar.cli import isovar_protein_hypotheses

    tx, exon, seq, i, _, variant, _ = _tp53_exon_fixture()
    header = {"SQ": [{"SN": str(tx.contig), "LN": 81195210}]}
    alt = _mutate(seq, {i: variant.alt})
    start0 = exon.start - 1

    tumor_bam = _write_indexed_bam(
        tmp_path / "case.bam",
        header,
        [{"qname": "t1", "seq": alt, "start": start0}],
    )
    a_normal = _write_indexed_bam(
        tmp_path / "A.normal.bam",
        header,
        [
            {"qname": "n1", "seq": alt, "start": start0},
            {"qname": "n2", "seq": alt, "start": start0},
        ],
    )
    default_normal = _write_indexed_bam(
        tmp_path / "sample.normal.bam",
        header,
        [{"qname": "s1", "seq": seq, "start": start0}],
    )
    vcf = tmp_path / "case.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"{variant.contig}\t{variant.start}\t.\t{variant.ref}\t{variant.alt}\t.\tPASS\t.\n"
    )
    template = str(tmp_path / "{sample_id}.normal.bam")

    # 1. Both A.normal.bam (2 alt) and sample.normal.bam (1 ref) exist -> picks A.normal.bam.
    json_out = tmp_path / "both.json"
    isovar_protein_hypotheses.run(
        [
            "--sample-id", "A",
            "--vcf", str(vcf),
            "--genome", "GRCh37",
            "--bam", str(tumor_bam),
            "--normal-bam", template,
            "--output", str(json_out),
        ]
    )
    tsv_df = pd.read_csv(tmp_path / "both.tsv", sep="\t")
    assert set(tsv_df["sample_id"]) == {"A"}
    assert set(tsv_df["normal_rna_source"]) == {"A.normal.bam"}
    assert set(tsv_df["num_normal_alt_reads"]) == {2}
    assert set(tsv_df["num_normal_ref_reads"]) == {0}
    exported = json.loads(json_out.read_text())
    assert exported["sample_id"] == "A"
    assert exported["events"][0]["normal_rna"]["normal_rna_source"] == "A.normal.bam"
    assert exported["events"][0]["normal_rna"]["num_normal_alt_reads"] == 2
    assert exported["events"][0]["normal_rna"]["num_normal_ref_reads"] == 0

    # 2. Remove sample.normal.bam so only A.normal.bam remains -> still succeeds.
    default_normal.unlink()
    default_normal.with_suffix(".bam.bai").unlink()
    only_tsv = tmp_path / "only_a.tsv"
    isovar_protein_hypotheses.run(
        [
            "--sample-id", "A",
            "--vcf", str(vcf),
            "--genome", "GRCh37",
            "--bam", str(tumor_bam),
            "--normal-bam", template,
            "--output", str(only_tsv),
        ]
    )
    only_df = pd.read_csv(only_tsv, sep="\t")
    assert set(only_df["normal_rna_source"]) == {"A.normal.bam"}
    assert set(only_df["num_normal_alt_reads"]) == {2}

    # 3. Also verify --normal-cram-reference expands {sample_id} with the requested --sample-id.
    a_ref = tmp_path / "A.ref.fa"
    a_ref.write_text(f">{tx.contig}\nACGT\n")
    cram_out = tmp_path / "with_ref.tsv"
    isovar_protein_hypotheses.run(
        [
            "--sample-id", "A",
            "--vcf", str(vcf),
            "--genome", "GRCh37",
            "--bam", str(tumor_bam),
            "--normal-bam", template,
            "--normal-cram-reference", str(tmp_path / "{sample_id}.ref.fa"),
            "--output", str(cram_out),
        ]
    )
    cram_df = pd.read_csv(cram_out, sep="\t")
    assert set(cram_df["normal_rna_source"]) == {a_normal.name}
    assert set(cram_df["num_normal_alt_reads"]) == {2}


def test_run_isovar_samples_replays_one_shot_germline_iterators_and_preserves_context(tmp_path):
    """Regression for #927: one-shot germline_variants iterators replay for every sample."""
    from varcode import GermlineContext

    tx, exon, seq, idx1, idx2, somatic, germline = _tp53_exon_fixture()
    header = {"SQ": [{"SN": str(tx.contig), "LN": 81195210}]}
    both_seq = _mutate(seq, {idx1: somatic.alt, idx2: germline.alt})
    start0 = exon.start - 1

    bam_a = _write_indexed_bam(
        tmp_path / "a.bam",
        header,
        [
            {"qname": "r1", "seq": both_seq, "start": start0},
            {"qname": "r2", "seq": both_seq, "start": start0},
        ],
    )
    bam_b = _write_indexed_bam(
        tmp_path / "b.bam",
        header,
        [
            {"qname": "r1", "seq": both_seq, "start": start0},
            {"qname": "r2", "seq": both_seq, "start": start0},
        ],
    )

    for order in (["A", "B"], ["B", "A"]):
        bams = [bam_a, bam_b] if order == ["A", "B"] else [bam_b, bam_a]
        manifest = SampleManifest.from_separate_samples(bams, sample_ids=order)
        from_list = run_isovar_samples(
            [somatic],
            manifest,
            germline_variants=[germline],
            nc_orf_catalog=False,
        )
        from_gen = run_isovar_samples(
            [somatic],
            manifest,
            germline_variants=(v for v in [germline]),
            nc_orf_catalog=False,
        )
        from_ctx = run_isovar_samples(
            [somatic],
            manifest,
            germline_variants=GermlineContext.from_variants([germline]),
            nc_orf_catalog=False,
        )
        for sid in order:
            assert germline in from_list[sid][0].germline_read_evidence
            assert germline in from_gen[sid][0].germline_read_evidence
            assert germline in from_ctx[sid][0].germline_read_evidence
            assert (
                from_gen[sid][0].germline_variants_in_top_protein_sequence
                == from_list[sid][0].germline_variants_in_top_protein_sequence
                == from_ctx[sid][0].germline_variants_in_top_protein_sequence
                == {germline}
            )


def test_pooling_rejects_duplicate_physical_bams_and_handles_while_allowing_independent_bams(
    tmp_path,
):
    """Regression for #929: duplicate handles, hardlinks, symlinks, and path+handle cannot double evidence."""
    import os
    from types import SimpleNamespace

    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 100}]}
    # 28M read at 0-based 10 carrying chr1:22 A>T (1-based pos 22 -> read offset 11).
    seq = "A" * 11 + "T" + "A" * 16
    bam_1 = _write_indexed_bam(
        tmp_path / "lib1.bam", header, [{"qname": "r1", "seq": seq, "start": 10}]
    )
    bam_independent = _write_indexed_bam(
        tmp_path / "lib2.bam", header, [{"qname": "r1", "seq": seq, "start": 10}]
    )
    hardlink = tmp_path / "lib1_hard.bam"
    os.link(bam_1, hardlink)
    os.link(bam_1.with_suffix(".bam.bai"), hardlink.with_suffix(".bam.bai"))
    symlink = tmp_path / "lib1_sym.bam"
    symlink.symlink_to(bam_1)
    symlink.with_suffix(".bam.bai").symlink_to(bam_1.with_suffix(".bam.bai"))

    variant = Variant("chr1", 22, "A", "T", normalize_contig_names=False)
    collector = ReadCollector()
    with pysam.AlignmentFile(str(bam_1)) as handle_a:
        single = collector.read_evidence_for_variant(variant, handle_a)
        assert len(single.alt_reads) == 1

        # Same open handle twice -> rejected.
        with pytest.raises(ValueError, match="Duplicate alignment"):
            PooledAlignmentFiles("S", [("L1", handle_a), ("L2", handle_a)])
        with pytest.raises(ValueError, match="Duplicate alignment"):
            SampleManifest.from_pooled_libraries("S", [handle_a, handle_a], library_ids=["L1", "L2"])

        # Two separate handles opened on the same physical file -> rejected.
        with pysam.AlignmentFile(str(bam_1)) as handle_b:
            with pytest.raises(ValueError, match="Duplicate alignment"):
                PooledAlignmentFiles("S", [("L1", handle_a), ("L2", handle_b)])

        # Open handle + path alias (direct, hardlink, symlink) -> rejected.
        for alias in (bam_1, hardlink, symlink):
            with pytest.raises(ValueError, match="Duplicate alignment"):
                SampleManifest.from_pooled_libraries("S", [alias, handle_a], library_ids=["L1", "L2"])
            with pysam.AlignmentFile(str(alias)) as alias_handle:
                with pytest.raises(ValueError, match="Duplicate alignment"):
                    PooledAlignmentFiles("S", [("L1", handle_a), ("L2", alias_handle)])

    # Path-level hardlink and symlink aliases -> rejected before opening.
    for alias in (hardlink, symlink):
        with pytest.raises(ValueError, match="Duplicate alignment"):
            SampleManifest.from_pooled_libraries("S", [bam_1, alias], library_ids=["L1", "L2"])

    # Anonymous/in-memory handle repeated twice -> rejected via handle identity.
    anon = SimpleNamespace(references=("chr1",), lengths=(100,))
    with pytest.raises(ValueError, match="Duplicate alignment handle"):
        PooledAlignmentFiles("S", [("L1", anon), ("L2", anon)])

    # Positive control: two independent physical BAMs legitimately sharing QNAME 'r1'.
    with (
        pysam.AlignmentFile(str(bam_1)) as h1,
        pysam.AlignmentFile(str(bam_independent)) as h2,
    ):
        pooled = PooledAlignmentFiles("S", [("L1", h1), ("L2", h2)])
        ev = collector.read_evidence_for_variant(variant, pooled)
        assert len(ev.alt_reads) == 2


def test_reference_validation_is_order_independent_across_all_permutations(tmp_path):
    """Regression for #928: contig-length conflicts and disjoint headers fail in every permutation."""
    from itertools import permutations
    from types import SimpleNamespace

    bam_a = _write_indexed_bam(
        tmp_path / "a.bam",
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 100}]},
        [],
    )
    bam_b = _write_indexed_bam(
        tmp_path / "b.bam",
        {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": "chr1", "LN": 100}, {"SN": "chr2", "LN": 120}],
        },
        [],
    )
    bam_c_conflict = _write_indexed_bam(
        tmp_path / "c_conflict.bam",
        {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": "chr1", "LN": 100}, {"SN": "chr2", "LN": 125}],
        },
        [],
    )
    bam_c_compat = _write_indexed_bam(
        tmp_path / "c_compat.bam",
        {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": "1", "LN": 100}, {"SN": "2", "LN": 120}, {"SN": "MT", "LN": 16569}],
        },
        [],
    )
    bam_disjoint = _write_indexed_bam(
        tmp_path / "disjoint.bam",
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrUn", "LN": 50}]},
        [],
    )
    empty_header = SimpleNamespace(references=(), lengths=())

    with (
        pysam.AlignmentFile(str(bam_a)) as a,
        pysam.AlignmentFile(str(bam_b)) as b,
        pysam.AlignmentFile(str(bam_c_conflict)) as c_bad,
        pysam.AlignmentFile(str(bam_c_compat)) as c_ok,
        pysam.AlignmentFile(str(bam_disjoint)) as disjoint,
    ):
        # Conflict only between B and C must fail in ALL 6 permutations (even with A first).
        for perm in permutations([("A", a), ("B", b), ("C", c_bad)]):
            with pytest.raises(ValueError, match="incompatible lengths"):
                PooledAlignmentFiles("S", perm)

        # Disjoint library must fail in ALL 6 permutations.
        for perm in permutations([("A", a), ("B", b), ("D", disjoint)]):
            with pytest.raises(ValueError, match="no compatible contigs"):
                validate_compatible_references(perm)

        # Matching subsets, canonical aliases (chr1/1, chr2/2), and empty headers succeed in ALL permutations.
        for perm in permutations([("A", a), ("B", b), ("C", c_ok), ("E", empty_header)]):
            validate_compatible_references(perm)
        for perm in permutations([("A", a), ("B", b), ("C", c_ok)]):
            pooled = PooledAlignmentFiles("S", perm)
            assert len(pooled.libraries) == 3


def test_sample_manifest_normalizes_rows_once_with_stable_per_sample_library_ids(
    tmp_path, capsys
):
    """Regression for #941: CSV, TSV, flat JSON, and nested JSON derive identical per-sample IDs."""
    for sub in ("a", "b"):
        (tmp_path / sub).mkdir()
        (tmp_path / sub / "data.bam").write_bytes(b"")

    csv_one = tmp_path / "one.csv"
    csv_one.write_text("sample_id,path\nA,a/data.bam\n", encoding="utf-8")
    csv_two = tmp_path / "two.csv"
    csv_two.write_text("sample_id,path\nA,a/data.bam\nB,b/data.bam\n", encoding="utf-8")
    tsv_two = tmp_path / "two.tsv"
    tsv_two.write_text("sample_id\tpath\nA\ta/data.bam\nB\tb/data.bam\n", encoding="utf-8")
    flat_json = tmp_path / "flat.json"
    flat_json.write_text(
        json.dumps([{"sample_id": "A", "path": "a/data.bam"}, {"sample_id": "B", "path": "b/data.bam"}]),
        encoding="utf-8",
    )
    nested_json = tmp_path / "nested.json"
    nested_json.write_text(
        json.dumps(
            {
                "samples": [
                    {"sample_id": "A", "libraries": [{"path": "a/data.bam"}]},
                    {"sample_id": "B", "libraries": [{"path": "b/data.bam"}]},
                ]
            }
        ),
        encoding="utf-8",
    )

    m_one = SampleManifest.load(csv_one)
    manifests = [SampleManifest.load(p) for p in (csv_two, tsv_two, flat_json, nested_json)]
    for manifest in manifests:
        assert manifest == manifests[0]
        assert manifest.sample_ids == ("A", "B")
        assert manifest.samples[0].library_ids == ("data",)
        assert manifest.samples[1].library_ids == ("data",)
    # Adding unrelated sample B leaves A's implicit library_id unchanged.
    assert m_one.samples[0].library_ids == manifests[0].samples[0].library_ids == ("data",)

    # Duplicate basenames within the SAME sample still disambiguate consistently across formats.
    same_csv = tmp_path / "same.csv"
    same_csv.write_text("sample_id,path\nA,a/data.bam\nA,b/data.bam\n", encoding="utf-8")
    same_nested = tmp_path / "same.json"
    same_nested.write_text(
        json.dumps({"samples": [{"sample_id": "A", "libraries": [{"path": "a/data.bam"}, {"path": "b/data.bam"}]}]}),
        encoding="utf-8",
    )
    assert SampleManifest.load(same_csv) == SampleManifest.load(same_nested)
    assert SampleManifest.load(same_csv).samples[0].library_ids == ("a_data", "b_data")

    # Explicit library_id overrides implicit stem identically across formats.
    exp_csv = tmp_path / "exp.csv"
    exp_csv.write_text("sample_id,library_id,path\nA,custom_lib,a/data.bam\n", encoding="utf-8")
    exp_json = tmp_path / "exp.json"
    exp_json.write_text(
        json.dumps({"samples": [{"sample_id": "A", "libraries": [{"library_id": "custom_lib", "path": "a/data.bam"}]}]}),
        encoding="utf-8",
    )
    assert SampleManifest.load(exp_csv) == SampleManifest.load(exp_json)
    assert SampleManifest.load(exp_csv).samples[0].library_ids == ("custom_lib",)

    # Malformed nested entry (null library) raises ValueError with sample/entry context and CLI exit 2.
    bad_nested = tmp_path / "bad.json"
    bad_nested.write_text(json.dumps({"samples": [{"sample_id": "S", "libraries": [None]}]}), encoding="utf-8")
    with pytest.raises(ValueError, match="sample 'S' library entry 1"):
        SampleManifest.load(bad_nested)

    vcf = tmp_path / "empty.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    with pytest.raises(SystemExit) as err:
        isovar_main.run(["--vcf", str(vcf), "--genome", "GRCh37", "--sample-manifest", str(bad_nested)])
    assert err.value.code == 2
    assert "sample 'S' library entry 1" in capsys.readouterr().err


def test_sample_results_to_dataframe_preserves_filter_and_sv_columns():
    """#982: sample_results_to_dataframe keeps filter:* and sv_* columns from IsovarResult.to_record()."""
    from isovar import IsovarResult, ReadEvidence, isovar_results_to_dataframe

    variant = Variant("1", 100, "A", "G", normalize_contig_names=False)
    ev = ReadEvidence(
        trimmed_base1_start=100,
        trimmed_ref="A",
        trimmed_alt="G",
        ref_reads=[],
        alt_reads=[],
        other_reads=[],
    )
    res_filtered = IsovarResult(
        variant=variant,
        predicted_effect=None,
        read_evidence=ev,
        sorted_protein_sequences=[],
        filter_values={"min_alt_reads": False, "min_alt_fragments": True},
        sample_id="S1",
        library_ids=("L1",),
    )
    res_sv = IsovarResult(
        variant=variant,
        predicted_effect=None,
        read_evidence=ev,
        sorted_protein_sequences=[],
        filter_values={"min_alt_reads": True, "min_alt_fragments": True},
        sv_rna_result={
            "event_id": "sv_evt_1",
            "status": "reconstructed",
            "candidate_count": 1,
            "direct_support_reads": 4,
            "direct_support_fragments": 3,
        },
        sample_id="S2",
        library_ids=("L2",),
    )
    sample_df = sample_results_to_dataframe({"S1": [res_filtered], "S2": [res_sv]})
    single_df = isovar_results_to_dataframe([res_filtered, res_sv])

    assert "filter:min_alt_reads" in sample_df.columns
    assert "filter:min_alt_fragments" in sample_df.columns
    assert list(sample_df["filter:min_alt_reads"]) == [False, True]
    assert list(sample_df["filter:min_alt_fragments"]) == [True, True]
    for col in single_df.columns:
        assert col in sample_df.columns
    sv_cols = [c for c in single_df.columns if c.startswith("sv_")]
    assert sv_cols
    for col in sv_cols:
        assert sample_df[col].equals(single_df[col])


def test_run_isovar_samples_guards_output_phase_refined_effects(tmp_path):
    """#997: Multi-sample run_isovar_samples never overwrites a shared output_phase_refined_effects path."""
    import gzip
    from varcode import DNAAnnotation, VariantCollection

    tx, exon, genomic_seq, idx1, _idx2, v1, _v2 = _tp53_exon_fixture()
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": str(tx.contig), "LN": 81195210}],
    }
    start0 = exon.start - 1
    seq_alt = _mutate(genomic_seq, {idx1: v1.alt})
    bam_a = _write_indexed_bam(
        tmp_path / "s1.bam", header, [{"qname": "q1", "seq": seq_alt, "start": start0}]
    )
    bam_b = _write_indexed_bam(
        tmp_path / "s2.bam", header, [{"qname": "q2", "seq": genomic_seq, "start": start0}]
    )
    manifest = SampleManifest((
        SampleGroup("S1", (LibraryInput("S1", "L1", path=bam_a),)),
        SampleGroup("S2", (LibraryInput("S2", "L2", path=bam_b),)),
    ))
    vc = VariantCollection([v1])

    shared_out = tmp_path / "shared_refined.json"
    with pytest.raises(ValueError, match="output_phase_refined_effects"):
        run_isovar_samples(
            vc,
            manifest,
            output_phase_refined_effects=shared_out,
            nc_orf_catalog=False,
        )
    assert not shared_out.exists()

    # Template with {sample_id} writes distinct gzipped archives for each sample.
    template_out = str(tmp_path / "refined" / "{sample_id}.effects.json.gz")
    run_isovar_samples(
        vc,
        manifest,
        output_phase_refined_effects=template_out,
        nc_orf_catalog=False,
    )
    for sid in ("S1", "S2"):
        p = tmp_path / "refined" / f"{sid}.effects.json.gz"
        assert p.is_file()
        raw = p.read_bytes()
        assert raw[:2] == b"\x1f\x8b"
        restored = DNAAnnotation.from_json(gzip.decompress(raw))
        assert len(restored.effects) >= 1

    # Explicit per-sample mapping works, and missing sample / input collision fail loudly.
    per_sample = {"S1": tmp_path / "map_s1.json", "S2": tmp_path / "map_s2.json"}
    run_isovar_samples(
        vc,
        manifest,
        output_phase_refined_effects=per_sample,
        nc_orf_catalog=False,
    )
    assert (tmp_path / "map_s1.json").is_file()
    assert (tmp_path / "map_s2.json").is_file()

    with pytest.raises(ValueError, match="not in manifest"):
        run_isovar_samples(
            vc,
            manifest,
            output_phase_refined_effects={"UNKNOWN": tmp_path / "only_unknown.json"},
            nc_orf_catalog=False,
        )

    with pytest.raises(ValueError, match="would overwrite input file"):
        run_isovar_samples(
            vc,
            manifest,
            output_phase_refined_effects={"S1": bam_a, "S2": tmp_path / "safe_s2.json"},
            nc_orf_catalog=False,
        )


def test_output_varcode_effects_never_overwrites_tumor_or_normal_bams(tmp_path):
    """#1015: run_isovar and run_isovar_samples reject output_varcode_effects aliasing any input BAM/index/normal."""
    from varcode import VariantCollection

    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "1", "LN": 1000}]}
    tumor = _write_indexed_bam(tmp_path / "sample.bam", header, [])
    normal = _write_indexed_bam(tmp_path / "normal.bam", header, [])
    tumor_bai = Path(str(tumor) + ".bai")
    hardlink = tmp_path / "hardlink.bam"
    hardlink.hardlink_to(tumor)
    symlink = tmp_path / "symlink.bam"
    symlink.symlink_to(tumor)

    tumor_before = tumor.read_bytes()
    normal_before = normal.read_bytes()
    bai_before = tumor_bai.read_bytes()
    vc = VariantCollection([])

    # Direct run_isovar protects primary BAM, hardlink, symlink, index, normal BAM, and colliding phase output.
    for target in (tumor, hardlink, symlink, tumor_bai, normal):
        with pytest.raises(ValueError, match="would overwrite input file"):
            run_isovar(
                vc,
                tumor,
                normal_bam=normal,
                output_varcode_effects=target,
                nc_orf_catalog=False,
            )
        assert tumor.read_bytes() == tumor_before
        assert normal.read_bytes() == normal_before
        assert tumor_bai.read_bytes() == bai_before

    with pytest.raises(ValueError, match="collides with"):
        run_isovar(
            vc,
            tumor,
            output_varcode_effects=tmp_path / "same.json",
            output_phase_refined_effects=tmp_path / "same.json",
            nc_orf_catalog=False,
        )
    assert not (tmp_path / "same.json").exists()

    # Grouped run_isovar_samples protects tumor BAM, aliases, index, and normal BAM even without phase output.
    group = SampleGroup("S", (LibraryInput("S", "L", path=tumor),))
    manifest = SampleManifest((group,))
    for target in (tumor, hardlink, symlink, tumor_bai, normal):
        with pytest.raises(ValueError, match="would overwrite input file"):
            run_isovar_samples(
                vc,
                manifest,
                normal_bam=normal,
                output_varcode_effects=target,
                nc_orf_catalog=False,
            )
        assert tumor.read_bytes() == tumor_before
        assert normal.read_bytes() == normal_before
        assert tumor_bai.read_bytes() == bai_before

    # Also protects template-resolved normal_bam when both output_varcode_effects and output_phase_refined_effects are supplied.
    s_normal = _write_indexed_bam(tmp_path / "S.normal.bam", header, [])
    s_normal_before = s_normal.read_bytes()
    with pytest.raises(ValueError, match="would overwrite input file"):
        run_isovar_samples(
            vc,
            manifest,
            normal_bam=str(tmp_path / "{sample_id}.normal.bam"),
            output_varcode_effects=s_normal,
            output_phase_refined_effects=tmp_path / "phase.json",
            nc_orf_catalog=False,
        )
    assert s_normal.read_bytes() == s_normal_before
    assert not (tmp_path / "phase.json").exists()


def test_manifest_rejects_repeated_physical_alignment_across_samples(tmp_path):
    """#1016: from_separate_samples and SampleManifest reject duplicate paths, hardlinks, symlinks, and handles."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "1", "LN": 1000}]}
    p = _write_indexed_bam(tmp_path / "sample.bam", header, [])
    hardlink = tmp_path / "visit2.bam"
    hardlink.hardlink_to(p)
    symlink = tmp_path / "alias.bam"
    symlink.symlink_to(p)

    # Repeated path, hardlink, and symlink are all rejected before assigning separate sample IDs.
    for other in (p, hardlink, symlink):
        with pytest.raises(ValueError, match="Duplicate alignment path"):
            SampleManifest.from_separate_samples([p, other])
        with pytest.raises(ValueError, match="Duplicate alignment path"):
            SampleManifest((
                SampleGroup("S1", (LibraryInput("S1", "L1", path=p),)),
                SampleGroup("S2", (LibraryInput("S2", "L2", path=other),)),
            ))

    # Open handle aliasing the same physical file is also rejected.
    with pysam.AlignmentFile(str(p)) as handle:
        with pytest.raises(ValueError, match="Duplicate alignment"):
            SampleManifest.from_separate_samples([p, handle])

    # Manifest file loading rejects assigning hardlinked/identical BAM to two biological samples.
    dup_manifest = tmp_path / "dup_samples.tsv"
    dup_manifest.write_text(f"sample_id\tpath\nS1\t{p.name}\nS2\t{hardlink.name}\n")
    with pytest.raises(ValueError, match="Duplicate alignment path"):
        SampleManifest.load(dup_manifest)

    # Distinct physical files in different directories with identical basenames remain allowed.
    dir_a = tmp_path / "visit1"
    dir_b = tmp_path / "visit2_dir"
    dir_a.mkdir()
    dir_b.mkdir()
    bam_a = _write_indexed_bam(dir_a / "sample.bam", header, [])
    bam_b = _write_indexed_bam(dir_b / "sample.bam", header, [])
    manifest = SampleManifest.from_separate_samples([bam_a, bam_b])
    assert len(manifest.sample_ids) == 2
    assert len(set(manifest.sample_ids)) == 2


def test_run_isovar_samples_shares_vcf_germline_and_dna_effects_across_samples(tmp_path, monkeypatch):
    """#1026: run_isovar_samples parses VCFs/germline and evaluates Varcode DNA effects once across N samples."""
    import varcode
    from pyensembl import ensembl_grch37
    from varcode import GermlineContext, Variant, VariantCollection
    from isovar import dna_annotation as dna_mod

    tx = ensembl_grch37.transcript_by_id("ENST00000269305")
    cds_coords = list(tx.start_codon_positions) + list(tx.stop_codon_positions)
    exon = [
        e for e in tx.exons
        if e.end - e.start >= 120
        and e.start >= min(cds_coords)
        and e.end <= max(cds_coords)
    ][0]
    offset = 0
    exon_tx_seq = ""
    for ex in tx.exons:
        ex_len = ex.end - ex.start + 1
        if ex.id == exon.id:
            exon_tx_seq = tx.sequence[offset : offset + ex_len]
            break
        offset += ex_len
    comp = str.maketrans("ACGT", "TGCA")
    gseq = exon_tx_seq.translate(comp)[::-1] if tx.strand == "-" else exon_tx_seq
    alt_map = {"A": "G", "G": "A", "C": "T", "T": "C"}

    somatic = Variant(tx.contig, exon.start + 15, gseq[15], alt_map[gseq[15]], ensembl_grch37)
    germline = Variant(tx.contig, exon.start + 45, gseq[45], alt_map[gseq[45]], ensembl_grch37)

    somatic_vcf = tmp_path / "somatic.vcf"
    somatic_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##reference=GRCh37\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"{somatic.contig}\t{somatic.start}\t.\t{somatic.ref}\t{somatic.alt}\t.\tPASS\t.\n",
        encoding="utf-8",
    )
    germline_vcf = tmp_path / "germline.vcf"
    germline_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##reference=GRCh37\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"{germline.contig}\t{germline.start}\t.\t{germline.ref}\t{germline.alt}\t.\tPASS\t.\n",
        encoding="utf-8",
    )

    mut_seq = list(gseq)
    mut_seq[15] = somatic.alt
    mut_seq[45] = germline.alt
    mut_str = "".join(mut_seq)

    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": str(tx.contig), "LN": 81195210}],
    }
    bams = []
    for idx, sid in enumerate(("S1", "S2", "S3"), 1):
        recs = [
            {"qname": f"{sid}_r{j}", "seq": mut_str, "start": exon.start - 1}
            for j in range(idx)
        ]
        bams.append(_write_indexed_bam(tmp_path / f"{sid}.bam", header, recs))
    manifest = SampleManifest.from_separate_samples(bams, sample_ids=["S1", "S2", "S3"])

    counts = {"load_vcf": 0, "germline_vcf": 0, "annotate_dna": 0}
    orig_load_vcf = varcode.load_vcf
    orig_from_germline_vcf = GermlineContext.from_germline_vcf
    orig_annotate = dna_mod.annotate_input_dna_effects

    def spy_load_vcf(*args, **kwargs):
        counts["load_vcf"] += 1
        return orig_load_vcf(*args, **kwargs)

    def spy_germline_vcf(cls, *args, **kwargs):
        counts["germline_vcf"] += 1
        return orig_from_germline_vcf.__func__(cls, *args, **kwargs)

    def spy_annotate(*args, **kwargs):
        counts["annotate_dna"] += 1
        return orig_annotate(*args, **kwargs)

    monkeypatch.setattr(varcode, "load_vcf", spy_load_vcf)
    monkeypatch.setattr("isovar.main.load_vcf", spy_load_vcf)
    monkeypatch.setattr(GermlineContext, "from_germline_vcf", classmethod(spy_germline_vcf))
    monkeypatch.setattr(dna_mod, "annotate_input_dna_effects", spy_annotate)

    # 1. output_varcode_effects=None across 3 samples loads VCFs and annotates DNA ONCE (not 3x).
    grouped = run_isovar_samples(
        somatic_vcf,
        manifest,
        germline_variants=germline_vcf,
        nc_orf_catalog=False,
    )
    assert counts["load_vcf"] == 1
    assert counts["germline_vcf"] == 1
    assert counts["annotate_dna"] == 1
    assert [grouped[sid][0].num_alt_reads for sid in ("S1", "S2", "S3")] == [1, 2, 3]
    for sid in ("S1", "S2", "S3"):
        assert germline in grouped[sid][0].germline_read_evidence
        assert grouped[sid][0].predicted_effect is not None

    # 2. With output_varcode_effects set, shared_germline is also reused (still parsed ONCE, not 1+3 times).
    counts["load_vcf"] = 0
    counts["germline_vcf"] = 0
    counts["annotate_dna"] = 0
    out_json = tmp_path / "shared_dna.json"
    grouped_exported = run_isovar_samples(
        somatic_vcf,
        manifest,
        germline_variants=germline_vcf,
        output_varcode_effects=out_json,
        nc_orf_catalog=False,
    )
    assert out_json.is_file()
    assert counts["load_vcf"] == 1
    assert counts["germline_vcf"] == 1
    assert counts["annotate_dna"] == 1
    assert [grouped_exported[sid][0].num_alt_reads for sid in ("S1", "S2", "S3")] == [1, 2, 3]
    # Matches direct per-sample execution.
    direct_s2 = run_isovar(
        VariantCollection([somatic]),
        bams[1],
        germline_variants=[germline],
        nc_orf_catalog=False,
    )
    assert grouped["S2"][0].to_record() == direct_s2[0].to_record()


def test_sample_manifest_grch37_mito_tilde_live_export_and_normal_auto_profile_1062(tmp_path, monkeypatch):
    """#1062: GRCh37 chrM/MT stay distinct, ~ expands in manifests, live_export handles None limit & chr contigs, and normal_bam calibrates auto profile separately."""
    from types import SimpleNamespace
    from varcode import VariantCollection
    from isovar.live_export import (
        IsovarRunConfig,
        _infer_retention_policy_from_results,
        phasing_error_rates_from_metadata,
        serialize_phasing_calibration,
    )
    from isovar.protein_sequence_creator import ProteinSequenceCreator
    from isovar.read_collector import ReadCollector
    from isovar.sample_manifest import normalize_manifest_row, validate_compatible_references

    # 1. GRCh37 BAM headers declaring both chrM (16571) and MT (16569) validate cleanly without false collision.
    b1 = SimpleNamespace(references=("1", "chrM", "MT"), lengths=(249250621, 16571, 16569))
    b2 = SimpleNamespace(references=("chr1", "chrM", "MT"), lengths=(249250621, 16571, 16569))
    validate_compatible_references(
        [("lib1", b1), ("lib2", b2)],
        declared_references={"lib1": "GRCh37", "lib2": "GRCh37"},
    )

    # 2. normalize_manifest_row expands '~' in path and reference_filename instead of joining onto base_dir.
    row = normalize_manifest_row(
        sample_id="S1",
        raw_path="~/tumor.bam",
        base_dir=tmp_path,
        context="test",
        reference_filename="~/ref.fa",
    )
    assert row.path == Path("~/tumor.bam").expanduser()
    assert row.reference_filename == Path("~/ref.fa").expanduser()

    # 3. live_export retention_policy treats max_protein_sequences_per_variant=None as retaining all proteins,
    # and phasing_error_rates_from_metadata preserves chr-prefixed contigs via normalize_contig_names=False.
    cfg = IsovarRunConfig(protein_sequence_creator=ProteinSequenceCreator(max_protein_sequences_per_variant=None))
    assert cfg.retention_policy()["retains_all_protein_sequences"] is True
    inferred = _infer_retention_policy_from_results([
        SimpleNamespace(protein_sequence_settings=cfg.protein_sequence_creator.settings())
    ])
    assert inferred is not None and inferred["retains_all_protein_sequences"] is True

    v_chr = Variant("chr7", 140453136, "A", "T", genome="GRCh37", normalize_contig_names=False, convert_ucsc_contig_names=False)
    cal = serialize_phasing_calibration({v_chr: (0.01, 0.02)})
    restored = phasing_error_rates_from_metadata(cal)
    assert v_chr in restored
    assert next(iter(restored)).contig == "chr7"

    # 4. Matched normal BAM resolves read_end_profile='auto' against normal_alignment rather than reusing tumor profile.
    tx, exon, seq, idx1, _idx2, somatic, _germline = _tp53_exon_fixture()
    header = {"SQ": [{"SN": str(tx.contig), "LN": 81195210}]}
    mut_seq = _mutate(seq, {idx1: somatic.alt})
    tumor_bam = _write_indexed_bam(tmp_path / "tumor.bam", header, [{"qname": "t1", "seq": mut_seq, "start": exon.start - 1}])
    normal_bam = _write_indexed_bam(tmp_path / "normal.bam", header, [{"qname": "n1", "seq": seq, "start": exon.start - 1}])

    resolved_targets = []
    orig_resolve = ReadCollector.resolve_for_alignment

    def spy_resolve(self, aln, *args, **kwargs):
        fname = getattr(aln, "filename", b"")
        if isinstance(fname, bytes):
            fname = fname.decode()
        resolved_targets.append(Path(fname).name)
        return orig_resolve(self, aln, *args, **kwargs)

    monkeypatch.setattr(ReadCollector, "resolve_for_alignment", spy_resolve)
    run_isovar(
        VariantCollection([somatic]),
        tumor_bam,
        normal_bam=normal_bam,
        read_collector=ReadCollector(read_end_profile="auto"),
        nc_orf_catalog=False,
    )
    assert resolved_targets == ["tumor.bam", "normal.bam"]
