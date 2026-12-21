"""Tests for multi-source oriented SV inventory reconciliation (#587)."""

import csv
import json

import pytest

from isovar import (
    SVAdjacency,
    SVSource,
    UnavailableSource,
    reconcile_sv_inventory,
    write_sv_inventory_tsv,
)


def _vcf(tmp_path, name, rows):
    p = tmp_path / name
    p.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        + "\n".join(rows)
        + "\n"
    )
    return p


def test_oriented_adjacency_matches_symmetry_and_rejects_opposite_orientation():
    a = SVAdjacency.canonical("chr1", 1000, "left", "chr10", 5000, "right", event_class="BND")
    b = SVAdjacency.canonical("10", 5005, "right", "1", 998, "left", event_class="BND")
    assert a.matches(b, tolerance_bp=10) == 5

    # Opposite orientation at same coordinates MUST NOT collapse!
    opposite = SVAdjacency.canonical(
        "chr1", 1000, "right", "chr10", 5000, "right", event_class="BND"
    )
    assert a.matches(opposite, tolerance_bp=50) is None

    # Insertion vs non-insertion at identical coordinate MUST NOT collapse!
    ins = SVAdjacency.canonical(
        "chr1", 1000, "left", "chr1", 1001, "right", event_class="INS", inserted_seq="ACGTACGT"
    )
    dele = SVAdjacency.canonical(
        "chr1", 1000, "left", "chr1", 1001, "right", event_class="DEL"
    )
    assert ins.matches(dele, tolerance_bp=50) is None


def test_reconcile_separates_baseline_read_assembly_unresolved_and_unavailable(tmp_path):
    base_vcf = _vcf(
        tmp_path,
        "baseline.vcf",
        [
            "chr1\t2000\tBASE_DEL1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=5000",
            "chr1\t9000\tBASE_UNRES\tN\t<INS>\t.\tPASS\tSVTYPE=INS",  # symbolic unresolved INS
        ],
    )
    read_vcf = _vcf(
        tmp_path,
        "ont_read.vcf",
        [
            "chr1\t2003\tREAD_DEL1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=4998",
            "chr1\t86871328\tREAD_NOVEL_BND\tN\tN]chr10:35830199]\t.\tPASS\tSVTYPE=BND",
            "chr3\t12000\tREAD_OPP_BND\tN\tN[chr6:20000[\t.\tPASS\tSVTYPE=BND",
        ],
    )
    asm_vcf = _vcf(
        tmp_path,
        "hifi_asm.vcf",
        [
            "1\t86871330\tASM_NOVEL_BND\tN\tN]10:35830201]\t.\tPASS\tSVTYPE=BND",
            # Opposite orientation at same coordinates as READ_OPP_BND -> must remain distinct!
            "chr3\t12000\tASM_DIFF_ORIENT\tN\t]chr6:20000]N\t.\tPASS\tSVTYPE=BND",
        ],
    )
    nanomonsv_txt = tmp_path / "nanomonsv.txt"
    nanomonsv_txt.write_text(
        "Chr_1\tPos_1\tDir_1\tChr_2\tPos_2\tDir_2\tInserted_Seq\tSV_ID\tIs_Filter\tSV_Type\n"
        "chr1\t86871328\t+\tchr10\t35830199\t+\t---\tNM_BND\tPASS\tTranslocation\n"
    )

    sources = [
        SVSource(
            source_id="baseline_2022",
            path=base_vcf,
            reference_name="GRCh38",
            evidence_class="dna_benchmark",
            caller="benchmark",
            platform="multi",
            is_baseline=True,
        ),
        SVSource(
            source_id="ont_severus",
            path=read_vcf,
            reference_name="GRCh38",
            evidence_class="dna_read",
            caller="Severus",
            platform="ONT",
        ),
        SVSource(
            source_id="hifi_asm_savana",
            path=asm_vcf,
            reference_name="GRCh38",
            evidence_class="dna_assembly_filtered",
            caller="SAVANA+l+s",
            platform="PacBio_HiFi",
        ),
        SVSource(
            source_id="ont_nanomonsv",
            path=nanomonsv_txt,
            reference_name="GRCh38",
            evidence_class="dna_read",
            caller="nanomonsv",
            platform="ONT",
            format="nanomonsv",
        ),
    ]
    unavail = [
        UnavailableSource(
            source_id="aacr2025_abstract_5056",
            citation="Peng & Chong, AACR 2025 abstract 5056",
            reason="coordinates_not_published",
            reported_count=19,
        )
    ]

    report = reconcile_sv_inventory(sources, tolerance_bp=50, unavailable_sources=unavail)
    assert json.loads(json.dumps(report)) == report
    assert report["schema"] == "isovar.sv_inventory_reconciliation.v1"
    assert len(report["unavailable_sources"]) == 1
    assert report["summary"]["baseline_events"] == 1
    assert report["summary"]["unresolved_source_rows"] == 1

    # READ_NOVEL_BND + ASM_NOVEL_BND + NM_BND reconcile into one novel 3-source event
    novel_bnd = [
        e for e in report["events"] if e["novel_to_baseline"] and e["num_supporting_sources"] == 3
    ]
    assert len(novel_bnd) == 1
    ev = novel_bnd[0]
    assert ev["supporting_sources"] == ["hifi_asm_savana", "ont_nanomonsv", "ont_severus"]
    assert ev["has_dna_read_support"] is True
    assert ev["has_dna_assembly_support"] is True
    assert ev["has_dna_benchmark_support"] is False

    # Opposite orientations at chr3:12000 <-> chr6:20000 MUST remain 2 separate events
    chr3_events = [e for e in report["events"] if e["contig_a"].endswith("3")]
    assert len(chr3_events) == 2

    tsv_path = write_sv_inventory_tsv(report, tmp_path / "inventory.tsv")
    with tsv_path.open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == len(report["events"])


def test_ambiguous_multi_cluster_match_is_explicitly_flagged(tmp_path):
    base_vcf = _vcf(
        tmp_path,
        "two_close_del.vcf",
        [
            "chr1\t1000\tD1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=5000",
            "chr1\t1060\tD2\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=5060",
        ],
    )
    query_vcf = _vcf(
        tmp_path,
        "mid_del.vcf",
        ["chr1\t1030\tQ1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=5030"],
    )
    report = reconcile_sv_inventory(
        [
            SVSource("base", base_vcf, "GRCh38", "dna_benchmark", "bench", "multi", is_baseline=True),
            SVSource("query", query_vcf, "GRCh38", "dna_read", "severus", "ONT"),
        ],
        tolerance_bp=40,
    )
    assert report["summary"]["ambiguous_matches"] == 1
    assert any(e["has_ambiguous_match"] for e in report["events"])


def test_checksum_mismatch_raises(tmp_path):
    p = _vcf(tmp_path, "x.vcf", ["chr1\t1000\tD1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000"])
    with pytest.raises(ValueError, match="Checksum mismatch"):
        SVSource("s", p, "GRCh38", "dna_read", "c", "ONT", sha256="0" * 64)


def test_literal_sequence_resolved_del_and_ins_reconcile_with_symbolic_calls(tmp_path):
    # Sniffles2/Delly/Severus often emit literal ACGTN REF/ALT for large DEL/INS
    seq60 = "ACGT" * 15
    lit_vcf = _vcf(
        tmp_path,
        "literal.vcf",
        [
            f"chr1\t1000\tLIT_DEL\tA{seq60}\tA\t60\tPASS\tSVTYPE=DEL;END=1060",
            f"chr2\t5000\tLIT_INS\tG\tG{seq60}\t60\tPASS\tSVTYPE=INS",
        ],
    )
    sym_vcf = _vcf(
        tmp_path,
        "symbolic.vcf",
        [
            "chr1\t1000\tSYM_DEL\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=1060",
            f"chr2\t5005\tLIT_INS2\tT\tT{seq60}\t60\tPASS\tSVTYPE=INS",
        ],
    )
    report = reconcile_sv_inventory(
        [
            SVSource("lit", lit_vcf, "GRCh38", "dna_read", "Sniffles2", "HiFi"),
            SVSource("sym", sym_vcf, "GRCh38", "dna_assembly_filtered", "Severus", "HiFi"),
        ],
        tolerance_bp=50,
    )
    assert report["summary"]["unresolved_source_rows"] == 0
    assert report["summary"]["total_reconciled_events"] == 2
    assert all(e["num_supporting_sources"] == 2 for e in report["events"])
    ins_ev = next(e for e in report["events"] if e["event_class"] == "INS")
    assert ins_ev["inserted_seq_len"] == 60


def test_collect_path_evidence_handles_cram_without_reset_error(tmp_path):
    """Regression for #811: collect_path_evidence must not crash calling reset() on CRAM."""
    import pysam
    from isovar.sv_rna_assessment import collect_path_evidence

    ref_fa = tmp_path / "ref.fa"
    seq = "ACGT" * 25
    ref_fa.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(ref_fa))

    cram_path = tmp_path / "sample.cram"
    header = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "chr1", "LN": len(seq)}]})
    with pysam.AlignmentFile(str(cram_path), "wc", header=header, reference_filename=str(ref_fa)) as out:
        seg = pysam.AlignedSegment(header)
        seg.query_name = "r1"
        seg.flag = 0
        seg.reference_id = 0
        seg.reference_start = 10
        seg.mapping_quality = 60
        seg.cigarstring = "20M"
        seg.query_sequence = seq[10:30]
        seg.query_qualities = pysam.qualitystring_to_array("I" * 20)
        out.write(seg)

    with pysam.AlignmentFile(str(cram_path), "rc", reference_filename=str(ref_fa)) as cram:
        evidence = collect_path_evidence(cram, references=())
    assert evidence["records_scanned"] == 1
    assert evidence["fragments_scanned"] == 1




def test_inventory_trims_both_flanks_and_keeps_replacement_bases(tmp_path):
    from isovar.sv_inventory import load_sv_source_adjacencies

    seq = "T" * 60
    vcf = _vcf(tmp_path, "flanks.vcf", [
        f"1\t100\tdel\tA{seq}C\tAC\t.\tPASS\t.",
        f"1\t200\tins\tAC\tA{seq}C\t.\tPASS\t.",
        f"1\t300\treplace\tA{seq}C\tAGC\t.\tPASS\t.",
        f"1\t400\tright\tC\t{seq}C\t.\tPASS\t.",
        f"1\t1\tterminal\t{seq}C\tC\t.\tPASS\t.",
    ])
    source = SVSource("lit", vcf, "GRCh38", "dna_read", "Sniffles2", "HiFi")
    deletion, insertion, replacement, right, terminal = [
        row.adjacency for row in load_sv_source_adjacencies(source)
    ]
    assert (deletion.pos_a, deletion.pos_b, deletion.inserted_seq) == (100, 161, "")
    assert (insertion.pos_a, insertion.pos_b, insertion.inserted_seq) == (200, 201, seq)
    assert (replacement.pos_a, replacement.pos_b, replacement.inserted_seq) == (300, 361, "G")
    assert (right.pos_a, right.pos_b, right.inserted_seq) == (399, 400, seq)
    assert terminal is None
