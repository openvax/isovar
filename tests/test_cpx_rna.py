"""A reported CPX interval supplies a search location, never a splice hypothesis."""

from collections import namedtuple
from types import SimpleNamespace

import pandas as pd
import pysam
import pytest
from varcode import StructuralVariant

from isovar import reconstruct_cpx_rna
from isovar.cli import commands
from isovar.dna import reverse_complement_dna
from tests.test_sv_rna import record, write_bam

Exon = namedtuple("Exon", ["start", "end"])
LEFT = Exon(101, 140)
RIGHT = Exon(501, 540)
A = "GTGGTCCAGTTGACCTCG"
B = "CATCCTGAGCCGTGTCAA"
INTERNAL = "CGCGAGGATCGGCTTGACTGCTGCGGAGTA"


def call(strand="+", flanks=(LEFT, RIGHT)):
    contexts = [
        SimpleNamespace(
            flanking_exons=flanks if strand == "+" else flanks[::-1],
            overlapping_exons=(),
            transcript=SimpleNamespace(id=tid, strand=strand))
        for tid in ("tx1", "tx2")]
    return SimpleNamespace(sv_type="CPX", contig="1", junctions=(), exon_contexts=lambda: contexts)


@pytest.mark.parametrize("strand", ["+", "-"])
def test_observed_sequence_is_oriented_and_counted_once_per_fragment(tmp_path, strand):
    reads = [record("same", "1", 122, "18M360N18M", A+B, flag=flag) for flag in (65, 129)]
    reads += [record("second", "1", 122, "18M360N18M", A+B)]
    path = write_bam(tmp_path / "reads.bam", reads)
    with pysam.AlignmentFile(path) as bam:
        result = reconstruct_cpx_rna(bam, call(strand))
    assert result["event_linkage"] == "unresolved"
    product, = result["paths"]
    assert product["transcript_ids"] == ["tx1", "tx2"]
    assert product["sequence"] == (A+B if strand == "+" else reverse_complement_dna(A+B))
    assert product["spanning_fragments"] == 2
    assert product["blocks"][0][3] == (122 if strand == "+" else 500)


def test_overlapping_reads_can_connect_flanks_without_a_spanning_fragment(tmp_path):
    reads = [record("left", "1", 122, "18M160N30M", A+INTERNAL),
             record("right", "1", 300, "30M170N18M", INTERNAL+B)]
    with pysam.AlignmentFile(write_bam(tmp_path / "assembly.bam", reads)) as bam:
        result = reconstruct_cpx_rna(bam, call())
        product, = result["paths"]
        assert product["sequence"] == A+INTERNAL+B
        assert product["spanning_fragments"] == 0
        assert result["event_linkage"] == "unresolved"
        assert reconstruct_cpx_rna(bam, call(), min_overlap=31)["status"] == "no_spanning_path"
        for options, reason in [({"max_query_bases": 47}, "query_base_limit"),
                                ({"max_scanned_records": 1}, "scanned_record_limit")]:
            stopped = reconstruct_cpx_rna(bam, call(), **options)
            assert stopped["status"] == "unassessed"
            assert reason in stopped["limitations"]
            assert not stopped["paths"]


def test_no_exon_pair_or_no_coverage_is_explicit(tmp_path):
    with pysam.AlignmentFile(write_bam(tmp_path / "empty.bam", [])) as bam:
        missing = reconstruct_cpx_rna(bam, call(flanks=(LEFT,)))
        assert missing["status"] == "unassessed"
        assert "no_flanking_exon_pair" in missing["limitations"]
        assert missing["budget"]["scanned_records"] == 0
        assert reconstruct_cpx_rna(bam, call())["status"] == "no_coverage"


def test_distinct_observed_internal_exon_and_ordinary_splice_survive(tmp_path):
    reads = [record("ordinary", "1", 122, "18M360N18M", A+B),
             record("other", "1", 122, "18M160N30M170N18M", A+INTERNAL+B)]
    with pysam.AlignmentFile(write_bam(tmp_path / "alternatives.bam", reads)) as bam:
        result = reconstruct_cpx_rna(bam, call())
        assert {p["sequence"] for p in result["paths"]} == {A+B, A+INTERNAL+B}
        assert all(p["spanning_fragments"] == 1 for p in result["paths"])
        limited = reconstruct_cpx_rna(bam, call(), max_paths=1)
        assert len(limited["paths"]) == 1
        assert "path_limit" in limited["limitations"]


def test_complex_vcf_cli_uses_varcode_outside_exons(tmp_path, monkeypatch):
    vcf = tmp_path / "calls.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">\n'
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t205\tcomplex1\tN\t<DEL/INV>\t.\tPASS\tSVTYPE=DEL/INV;END=254\n")
    monkeypatch.setattr(StructuralVariant, "exon_contexts", lambda self: call().exon_contexts())
    bam = write_bam(tmp_path / "reads.bam", [record("s", "1", 122, "18M360N18M", A+B)])
    table = tmp_path / "out.tsv"
    commands.run(["cpx-rna", "--genome", "GRCh38", "--vcf", str(vcf), "--bam", str(bam),
                  "--output", str(table)])
    row = pd.read_csv(table, sep="\t").iloc[0]
    assert row.record_id == "complex1"
    assert row.sequence == A+B
    assert row.event_linkage == "unresolved"
    assert row.spanning_fragments == 1
