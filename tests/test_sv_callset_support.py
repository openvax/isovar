"""Tests for reusable exon-involved SV call-set annotation and support plots (#550)."""

import csv
import json

import pytest
from pyensembl import Genome

from isovar import (
    SVCall,
    annotate_sv_exons,
    load_sv_tsv,
    load_sv_vcf,
    sv_callset_report,
    write_sv_callset_pdf,
    write_sv_callset_tsv,
)
from isovar.antigen_report import compose
from isovar.evidence_pdf import sv_callset_support_figures


@pytest.fixture
def two_contig_genome(tmp_path):
    """Minimal offline Genome with exons on chr1 (1000-1200, 2000-2200) and chr2 (5000-5200)."""
    gtf = tmp_path / "ref.gtf"
    g1_attrs = (
        'gene_id "G1"; gene_name "GENE1"; transcript_id "T1"; transcript_name "T1"; '
        'gene_biotype "protein_coding"; transcript_biotype "protein_coding";'
    )
    g2_attrs = (
        'gene_id "G2"; gene_name "GENE2"; transcript_id "T2"; transcript_name "T2"; '
        'gene_biotype "protein_coding"; transcript_biotype "protein_coding";'
    )
    rows = [
        ("1", "gene", 1000, 2200, "+", g1_attrs),
        ("1", "transcript", 1000, 2200, "+", g1_attrs),
        ("1", "exon", 1000, 1200, "+", g1_attrs + ' exon_number "1"; exon_id "E1";'),
        ("1", "exon", 2000, 2200, "+", g1_attrs + ' exon_number "2"; exon_id "E2";'),
        ("2", "gene", 5000, 5200, "+", g2_attrs),
        ("2", "transcript", 5000, 5200, "+", g2_attrs),
        ("2", "exon", 5000, 5200, "+", g2_attrs + ' exon_number "1"; exon_id "E3";'),
    ]
    gtf.write_text(
        "".join(
            f"{contig}\ttest\t{feature}\t{start}\t{end}\t.\t{strand}\t.\t{attrs}\n"
            for contig, feature, start, end, strand, attrs in rows
        )
    )
    genome = Genome(
        reference_name="GRCh38",
        annotation_name="test-sv-callset",
        annotation_version=1,
        gtf_path_or_url=str(gtf),
        cache_directory_path=str(tmp_path / "cache"),
    )
    genome.index()
    return genome


def test_exon_involvement_covers_large_deletion_breakpoints_ins_and_missing_partner(two_contig_genome):
    records = [
        # 1. Large exon-crossing deletion: both breakpoints (500 and 3000) are outside exons,
        #    yet its full span crosses E1 (1000-1200) and E2 (2000-2200).
        SVCall("DEL_EXON_CROSSING", "DEL", "chr1", 500, end=3000, call_set_id="setA", reference_name="GRCh38"),
        # 2. Intronic-only deletion between E1 and E2 (1300-1800) -> non-exonic ("false").
        SVCall("DEL_INTRONIC", "DEL", "chr1", 1300, end=1800, call_set_id="setA", reference_name="GRCh38"),
        # 3. Breakpoint-only translocation: chr1:1100 (exon E1) -> chr2:9000 (intergenic) -> "true".
        SVCall(
            "TRA_EXONIC_BP", "TRA", "chr1", 1100, mate_contig="chr2", mate_position=9000,
            call_set_id="setA", reference_name="GRCh38",
        ),
        # 4. Breakpoint-only BND with both endpoints intergenic -> "false".
        SVCall(
            "BND_INTERGENIC", "BND", "chr1", 500, mate_contig="chr2", mate_position=9000,
            call_set_id="setA", reference_name="GRCh38",
        ),
        # 5. Missing partner coordinate on non-exonic local endpoint -> MUST be "unknown" (never "false").
        SVCall(
            "BND_MISSING_PARTNER", "BND", "chr1", 500, mate_contig=None, mate_position=None,
            call_set_id="setA", reference_name="GRCh38",
        ),
        # 6. Missing partner coordinate on EXONIC local endpoint -> "true" with partner "unknown".
        SVCall(
            "BND_EXONIC_LOCAL_MISSING_PARTNER", "BND", "chr1", 1050, mate_contig=None, mate_position=None,
            call_set_id="setA", reference_name="GRCh38",
        ),
        # 7. Insertion abutting exon E2 at 1999 (within default ins_flank=1 of 2000) -> "true".
        SVCall("INS_FLANK_EXON", "INS", "chr1", 1999, call_set_id="setA", reference_name="GRCh38"),
        # 8. Intergenic insertion far from exons -> "false".
        SVCall("INS_INTERGENIC", "INS", "chr1", 4000, call_set_id="setA", reference_name="GRCh38"),
        # 9. Deletion missing END coordinate -> "unknown" when local coordinate is non-exonic.
        SVCall("DEL_MISSING_END", "DEL", "chr1", 500, end=None, call_set_id="setA", reference_name="GRCh38"),
    ]

    annotated = {r["record_id"]: r for r in annotate_sv_exons(records, two_contig_genome)}

    assert annotated["DEL_EXON_CROSSING"]["annotation_mode"] == "full_span"
    assert annotated["DEL_EXON_CROSSING"]["exon_involved"] == "true"
    assert annotated["DEL_EXON_CROSSING"]["overlapping_exon_count"] == 2
    assert annotated["DEL_EXON_CROSSING"]["overlapping_gene_names"] == ["GENE1"]

    assert annotated["DEL_INTRONIC"]["exon_involved"] == "false"
    assert annotated["DEL_INTRONIC"]["overlapping_exon_count"] == 0

    assert annotated["TRA_EXONIC_BP"]["annotation_mode"] == "breakpoints"
    assert annotated["TRA_EXONIC_BP"]["exon_involved"] == "true"
    assert annotated["TRA_EXONIC_BP"]["local_exon_involved"] == "true"
    assert annotated["TRA_EXONIC_BP"]["partner_exon_involved"] == "false"

    assert annotated["BND_INTERGENIC"]["exon_involved"] == "false"
    assert annotated["BND_INTERGENIC"]["local_exon_involved"] == "false"
    assert annotated["BND_INTERGENIC"]["partner_exon_involved"] == "false"

    assert annotated["BND_MISSING_PARTNER"]["exon_involved"] == "unknown"
    assert annotated["BND_MISSING_PARTNER"]["partner_exon_involved"] == "unknown"
    assert "missing_partner_coordinate" in annotated["BND_MISSING_PARTNER"]["unknown_reasons"]

    assert annotated["BND_EXONIC_LOCAL_MISSING_PARTNER"]["exon_involved"] == "true"
    assert annotated["BND_EXONIC_LOCAL_MISSING_PARTNER"]["partner_exon_involved"] == "unknown"
    assert "missing_partner_coordinate" in annotated["BND_EXONIC_LOCAL_MISSING_PARTNER"]["unknown_reasons"]

    assert annotated["INS_FLANK_EXON"]["annotation_mode"] == "insertion_flanks"
    assert annotated["INS_FLANK_EXON"]["exon_involved"] == "true"
    assert annotated["INS_INTERGENIC"]["exon_involved"] == "false"

    assert annotated["DEL_MISSING_END"]["exon_involved"] == "unknown"
    assert "missing_end_coordinate" in annotated["DEL_MISSING_END"]["unknown_reasons"]


def test_join_support_preserves_units_zeros_and_separate_callsets(tmp_path, two_contig_genome):
    pytest.importorskip("reportlab")
    pypdf = pytest.importorskip("pypdf")

    records = [
        SVCall("DEL1", "DEL", "1", 500, end=2500, call_set_id="caller_A", reference_name="GRCh38"),
        SVCall("DUP1", "DUP", "1", 900, end=1500, call_set_id="caller_A", reference_name="GRCh38"),
        SVCall("TRA1", "TRA", "1", 1100, mate_contig="2", mate_position=5100, call_set_id="caller_A", reference_name="GRCh38"),
        SVCall("BND_UNK", "BND", "1", 500, call_set_id="caller_A", reference_name="GRCh38"),
    ]
    annotated = annotate_sv_exons(records, two_contig_genome)

    # Observed RNA junction from sv-rna JSON ONLY for TRA1 (4 validated event-linked fragments),
    # whereas breakpoint-screen reports split-alignment candidates for DEL1 (12), DUP1 (0), TRA1 (7).
    sv_rna_tra1 = dict(
        schema="isovar.sv_rna_candidates.v5",
        sample_id="tumor_1",
        event_id="TRA1",
        paths=[
            dict(
                event_linkage=dict(status="breakpoint_junction"),
                junctions=[
                    dict(relation="breakpoint_junction", direct_support=dict(fragments=4)),
                    dict(relation="annotated_splice", direct_support=dict(fragments=99)),
                ],
            )
        ],
    )
    report = sv_callset_report(
        annotated,
        sample_id="tumor_1",
        call_set_id="caller_A",
        reference_name="GRCh38",
        annotation="test-sv-callset",
        breakpoint_screen_support={"DEL1": 12, "DUP1": 0, "TRA1": 7, "BND_UNK": 0},
        screen_support_unit="split_alignment_candidate_fragments",
        sv_rna_results=[sv_rna_tra1],
    )
    assert json.loads(json.dumps(report)) == report
    assert report["schema"] == "isovar.sv_callset_support.v1"
    assert report["support_units"]["breakpoint_screen"]["equates_to_validated_event_linked_junction"] is False

    # Verify per-record values did NOT conflate screen candidates with validated junctions
    by_id = {r["record_id"]: r for r in report["records"]}
    assert by_id["DEL1"]["breakpoint_screen_support"] == 12
    assert by_id["DEL1"]["validated_event_linked_junction_fragments"] is None  # unmeasured != 0
    assert by_id["DUP1"]["breakpoint_screen_support"] == 0
    assert by_id["TRA1"]["breakpoint_screen_support"] == 7
    assert by_id["TRA1"]["validated_event_linked_junction_fragments"] == 4  # ignores annotated_splice=99

    # Verify class-stratified distributions WITH and WITHOUT zeros
    screen_dist = report["distributions"]["exon_involved_breakpoint_screen"]
    assert screen_dist["unit"] == "split_alignment_candidate_fragments"
    assert screen_dist["values_by_class"] == {"DEL": [12], "DUP": [0], "TRA": [7]}
    assert screen_dist["bins_all_records"]["0"]["DUP"] == 1
    assert "0" not in screen_dist["bins_positive_only"]
    from isovar.evidence_report import read_bin

    assert screen_dist["bins_positive_only"][read_bin(12)]["DEL"] == 1
    assert screen_dist["bins_positive_only"][read_bin(7)]["TRA"] == 1

    val_dist = report["distributions"]["exon_involved_validated_junction"]
    assert val_dist["unit"] == "validated_event_linked_junction_fragments"
    assert val_dist["values_by_class"] == {"TRA": [4]}
    assert val_dist["unmeasured_records"] == 2  # DEL1 + DUP1 unmeasured

    # Paired vector figures: 2 for breakpoint screen (all + positive) + 2 for validated junction
    figs = sv_callset_support_figures(report)
    assert len(figs) == 4
    assert "0" in figs[0].bins and "0" not in figs[1].bins
    assert "split alignment candidate fragments" in figs[0].title
    assert "validated event linked junction fragments" in figs[2].title

    # TSV and standalone PDF exports
    tsv_path = write_sv_callset_tsv(report, tmp_path / "caller_A.tsv")
    with tsv_path.open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 4
    tra_row = next(r for r in rows if r["record_id"] == "TRA1")
    assert tra_row["breakpoint_screen_support"] == "7"
    assert tra_row["validated_event_linked_junction_fragments"] == "4"

    pdf_path = write_sv_callset_pdf(tmp_path / "caller_A.pdf", [report])
    text = " ".join(page.extract_text() for page in pypdf.PdfReader(pdf_path).pages)
    assert "caller_A" in text
    assert "split alignment candidate fragments" in text
    assert "validated event linked junction fragments" in text


def test_vcf_tsv_loaders_and_antigen_report_integration(tmp_path, two_contig_genome):
    pytest.importorskip("reportlab")
    pypdf = pytest.importorskip("pypdf")
    from isovar.cli.isovar_antigen_report import run as run_antigen_report

    vcf = tmp_path / "svs.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t500\tSV_DEL\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2500\n"
        "1\t1100\tSV_BND\tA\tA[2:5100[\t.\tPASS\tSVTYPE=BND\n"
        "1\t500\tSV_UNK_INS\tN\t<INS>\t.\tPASS\tSVTYPE=INS\n"
    )
    vcf_records = load_sv_vcf(vcf, reference_name="GRCh38", call_set_id="vcf_callset")
    assert [r.record_id for r in vcf_records] == ["SV_DEL", "SV_BND", "SV_UNK_INS"]
    assert vcf_records[0].end == 2500
    assert vcf_records[1].mate_contig == "2" and vcf_records[1].mate_position == 5100

    tsv = tmp_path / "svs.tsv"
    tsv.write_text(
        "record_id\tevent_class\tcontig\tstart\tend\tmate_contig\tmate_position\n"
        "T1\tDEL\t1\t500\t2500\t\t\n"
        "T2\tBND\t1\t500\t\t\t\n"
    )
    tsv_records = load_sv_tsv(tsv, reference_name="GRCh38", call_set_id="tsv_callset")
    assert len(tsv_records) == 2
    assert tsv_records[1].mate_contig is None

    rep_a = sv_callset_report(
        annotate_sv_exons(vcf_records, two_contig_genome),
        sample_id="tumor",
        call_set_id="vcf_callset",
        reference_name="GRCh38",
        annotation="test",
        breakpoint_screen_support={"SV_DEL": 3, "SV_BND": 0, "SV_UNK_INS": 0},
    )
    rep_b = sv_callset_report(
        annotate_sv_exons(tsv_records, two_contig_genome),
        sample_id="tumor",
        call_set_id="tsv_callset",
        reference_name="GRCh38",
        annotation="test",
        breakpoint_screen_support={"T1": 15, "T2": 0},
    )
    json_a = tmp_path / "rep_a.json"
    json_b = tmp_path / "rep_b.json"
    json_a.write_text(json.dumps(rep_a))
    json_b.write_text(json.dumps(rep_b))

    inventory = compose("tumor", sv_callsets=[json_a, json_b])
    assert inventory["categories"]["sv_callsets"]["status"] == "assessed"
    assert [r["call_set_id"] for r in inventory["categories"]["sv_callsets"]["records"]] == [
        "vcf_callset",
        "tsv_callset",
    ]

    out_pdf = tmp_path / "antigen.pdf"
    run_antigen_report(
        [
            "--sample-id", "tumor",
            "--output", str(out_pdf),
            "--sv-callset-result", str(json_a),
            "--sv-callset-result", str(json_b),
        ]
    )
    text = " ".join(page.extract_text() for page in pypdf.PdfReader(out_pdf).pages)
    assert "Complete SV call sets: exon-involved RNA support" in text
    assert "vcf_callset" in text and "tsv_callset" in text
