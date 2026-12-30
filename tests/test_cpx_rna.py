"""A reported CPX interval supplies a search location, never a splice hypothesis."""

import gzip
from collections import namedtuple
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pysam
import pytest
from pyensembl import EnsemblRelease, Transcript
from pyensembl.sequence_data import SequenceData
from varcode import ExonBoundary, StructuralVariant

from isovar import reconstruct_cpx_rna
from isovar.cli import commands
from isovar.cpx_rna import cpx_cdna
from isovar.dna import reverse_complement_dna
from isovar.sv_rna_collection import SVSearchBudget
from tests.test_sv_rna import record, write_bam

Exon = namedtuple("Exon", ["start", "end"])
LEFT = Exon(101, 140)
RIGHT = Exon(501, 540)
A = "GTGGTCCAGTTGACCTCG"
B = "CATCCTGAGCCGTGTCAA"
INTERNAL = "CGCGAGGATCGGCTTGACTGCTGCGGAGTA"


def transcript(tid, strand="+", *, internal_start=None, upstream=A):
    tx = Transcript(tid, tid, "1", 101, 540, strand, "lncRNA", "gene", None)
    intervals = [LEFT, RIGHT]
    middle = ""
    if internal_start is not None:
        intervals.insert(1, Exon(internal_start, internal_start + len(INTERNAL) - 1))
        middle = INTERNAL
    sequence = "C" * 22 + upstream + middle + B + "G" * 22
    tx.exon_intervals = intervals if strand == "+" else intervals[::-1]
    tx.sequence = sequence if strand == "+" else reverse_complement_dna(sequence)
    return tx


def call(strand="+", flanks=(LEFT, RIGHT), models=None):
    if models is None:
        models = [transcript("tx1", strand), transcript("tx2", strand)]
    contexts = [
        SimpleNamespace(
            upstream_boundaries=(ExonBoundary(LEFT, 1, LEFT.end, "left") if tx.strand == "+" else
                                 ExonBoundary(RIGHT, 1, RIGHT.start, "right"),),
            downstream_boundaries=(() if len(flanks) < 2 else (
                ExonBoundary(RIGHT, 2, RIGHT.start, "right") if tx.strand == "+" else
                ExonBoundary(LEFT, 2, LEFT.end, "left"),)),
            overlapping_exons=tuple(tx.exon_intervals[1:-1]), transcript=tx)
        for tx in models]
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
    assert product["reference_status"] == "exact_match"
    assert product["reference_match_ids"] == ["tx1", "tx2"]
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
        assert product["reference_status"] == "no_sequence_match"
        assert product["sequence_difference_ids"] == ["tx1", "tx2"]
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
    assert row.reference_status == "exact_match"
    assert row.reference_match_ids == "tx1;tx2"
    assert pd.isna(row.unassessed_reference_ids)


@pytest.mark.parametrize("strand", ["+", "-"])
def test_same_flanks_compete_by_sequence_and_placement(tmp_path, strand):
    models = [
        transcript("included", strand, internal_start=301),
        transcript("shifted", strand, internal_start=351),
        transcript("skipped", strand),
        transcript("opposite", "-" if strand == "+" else "+")]
    reads = [record("skip", "1", 122, "18M360N18M", A+B),
             record("include", "1", 122, "18M160N30M170N18M", A+INTERNAL+B)]
    with pysam.AlignmentFile(write_bam(tmp_path / "isoforms.bam", reads)) as bam:
        result = reconstruct_cpx_rna(bam, call(strand, models=models))
        forward = [p for p in result["paths"] if p["blocks"][0][-1] == strand]
        opposite = [p for p in result["paths"] if p["blocks"][0][-1] != strand]
        assert len(opposite) == 2
        assert all(p["transcript_ids"] == ["opposite"] for p in opposite)
        skipped, included = sorted(forward, key=lambda p: len(p["sequence"]))
        assert skipped["transcript_ids"] == included["transcript_ids"] == ["included", "shifted", "skipped"]
        assert skipped["reference_match_ids"] == ["skipped"]
        assert skipped["sequence_difference_ids"] == ["included", "shifted"]
        assert included["reference_match_ids"] == ["included"]
        assert included["sequence_only_match_ids"] == ["shifted"]
        assert included["sequence_difference_ids"] == ["skipped"]
        assert included["reference_status"] == "exact_match"
        assert result["event_linkage"] == "unresolved"


def test_unplaced_insert_can_only_match_sequence(tmp_path):
    read = record("insert", "1", 122, "18M30I360N18M", A+INTERNAL+B)
    with pysam.AlignmentFile(write_bam(tmp_path / "insert.bam", [read])) as bam:
        result = reconstruct_cpx_rna(bam, call(models=[transcript("included", internal_start=301)]))
    product, = result["paths"]
    assert product["reference_status"] == "sequence_only_match"
    assert product["sequence_only_match_ids"] == ["included"]
    assert not product["reference_match_ids"]
    assert product["spanning_fragments"] == 1


def test_missing_or_ambiguous_reference_keeps_negative_comparison_open(tmp_path):
    models = [transcript("different", upstream="C"+A[1:]), transcript("missing"),
              transcript("uncertain", upstream="N"+A[1:]), transcript("truncated")]
    models[1].sequence = None
    models[-1].sequence = models[-1].sequence[:-1]
    read = record("ordinary", "1", 122, "18M360N18M", A+B)
    with pysam.AlignmentFile(write_bam(tmp_path / "partial.bam", [read])) as bam:
        path, = reconstruct_cpx_rna(bam, call(models=models))["paths"]
    assert path["reference_status"] == "unassessed"
    assert path["unassessed_reference_ids"] == ["missing", "truncated", "uncertain"]
    assert path["sequence_difference_ids"] == ["different"]
    assert not path["reference_match_ids"]


def test_ordinary_znf141_splice_in_public_star_reads(tmp_path, monkeypatch):
    # Nominate an intronic span for this control. No CPX is asserted in NA12878.
    variant = StructuralVariant("4", 340000, "CPX", end=340010, genome=EnsemblRelease.cached(87))
    monkeypatch.setattr(SequenceData, "load_or_create_fasta_dictionary",
                        lambda *a, **kw: pytest.fail("loaded the entire transcriptome"))
    source = Path(__file__).parent / "data/real_rna/illumina_star.sam.gz"
    with pysam.AlignmentFile(str(source), "r") as reads:
        path = write_bam(tmp_path / "star.bam", list(reads), reads.header)
    with pysam.AlignmentFile(path) as bam:
        result = reconstruct_cpx_rna(bam, variant)
        monkeypatch.setattr(pysam, "FastxFile", lambda *a, **kw: pytest.fail("rescanned FASTA"))
        assert reconstruct_cpx_rna(bam, variant) == result
    product, = result["paths"]
    assert product["blocks"][0][2] == "chr4"
    assert product["spanning_fragments"] == 5
    assert product["reference_status"] == "exact_match"
    assert product["reference_match_ids"] == [
        "ENST00000240499", "ENST00000503699", "ENST00000505939", "ENST00000512994"]
    assert product["unassessed_reference_ids"] == ["ENST00000366506"]
    assert result["event_linkage"] == "unresolved"


def test_comparison_timeout_preserves_completed_rna(tmp_path, monkeypatch):
    # Simulate an expensive first access to the local cDNA reference.
    from isovar import sv_rna_collection

    now = 0

    def load_sequence(tx):
        nonlocal now
        now += 2
        return "C" * 22 + A + B + "G" * 22

    variant = call()
    monkeypatch.setattr(sv_rna_collection, "monotonic", lambda: now)
    monkeypatch.setattr(Transcript, "sequence", property(load_sequence))
    read = record("ordinary", "1", 122, "18M360N18M", A+B)
    with pysam.AlignmentFile(write_bam(tmp_path / "timeout.bam", [read])) as bam:
        result = reconstruct_cpx_rna(bam, variant, timeout_seconds=1)
    assert now == 2
    assert result["status"] == "flanks_connected"
    assert "reference_comparison_timeout" in result["limitations"]
    path, = result["paths"]
    assert path["sequence"] == A+B and path["spanning_fragments"] == 1
    assert path["reference_status"] == "unassessed"
    assert path["unassessed_reference_ids"] == ["tx1", "tx2"]


def fasta_model(genome, tid, version=None, strand="+"):
    tx = transcript(tid, strand)
    tx.genome = genome
    tx.transcript_version = version
    del tx.sequence
    return tx


def test_sparse_lookup_agrees_with_transcript_sequence(tmp_path, monkeypatch):
    coding = tmp_path / "cdna.fa.gz"
    with gzip.open(coding, "wt") as f:
        f.write(">ENST1.2 description\nAAC\nC\n>ENST1.10\nTTTT\n>ENST1\nGGGG\n"
                ">ENST2.10\nAAAA\n>ENST2.3\nCCCC\n>ENST3\nGAGA\n"
                ">ENST4.5_PAR_Y|ENSG4.1_PAR_Y|x\nACAC\n>ENST4.5\nCACA\n")
    other = tmp_path / "ncrna.fa"
    other.write_text(">ENST5.3\nGTGT\n>NM_1.2\nCTCT\n")
    data = SequenceData([coding, other])
    monkeypatch.setattr(EnsemblRelease, "transcript_sequences", data)
    genome = EnsemblRelease.cached(87)
    models = [fasta_model(genome, tid, version) for tid, version in [
        ("ENST1", 2), ("ENST2", 4), ("ENST3.7", None), ("ENST4_PAR_Y", 5),
        ("ENST4", None), ("ENST5.2", None), ("ENST5", None), ("NM_1", None),
        ("NM_1.2", None), ("ENST6", None)]]
    found = cpx_cdna(models, SVSearchBudget(100))
    assert found == {tx.id: tx.sequence for tx in models}
    assert list(found.values()) == [
        "AACC", "AAAA", "GAGA", "ACAC", "CACA", None, "GTGT", None, "CTCT", None]
    # A second annotation preference must still resolve against the raw records.
    assert cpx_cdna([fasta_model(genome, "ENST1")], SVSearchBudget(100)) == {"ENST1": "GGGG"}


def test_prefetched_model_is_separate_and_file_changes_invalidate_selection(tmp_path, monkeypatch):
    fasta = tmp_path / "cdna.fa"
    fasta.write_text(">ENST1.1\nAAAA\n>ENST2.1\nCCCC\n")
    monkeypatch.setattr(EnsemblRelease, "transcript_sequences", SequenceData([fasta]))
    genome = EnsemblRelease.cached(87)
    first, second = [fasta_model(genome, tid) for tid in ("ENST1", "ENST2")]
    budget = SVSearchBudget(100)
    assert cpx_cdna([first], budget, iter(["ENST2"])) == {"ENST1": "AAAA"}
    with monkeypatch.context() as m:
        m.setattr(pysam, "FastxFile", lambda *a, **kw: pytest.fail("rescanned FASTA"))
        assert cpx_cdna([second], budget) == {"ENST2": "CCCC"}
    fasta.write_text(">ENST2.1\nGGGG\n")
    assert cpx_cdna([first, second], budget) == {"ENST1": None, "ENST2": "GGGG"}
    fasta.write_text(">ENST1.1\nAAAA\n>ENST1.1\nGGGG\n>ENST2.1\nCCCC\n")
    assert cpx_cdna([first, second], budget) == {"ENST1": None, "ENST2": "CCCC"}


def test_timeout_during_fasta_scan_keeps_reverse_path_and_allows_retry(tmp_path, monkeypatch):
    from isovar import sv_rna_collection

    fasta = tmp_path / "cdna.fa"
    fasta.write_text(">ENST1.1\n" + transcript("ENST1", "-").sequence + "\n")
    monkeypatch.setattr(EnsemblRelease, "transcript_sequences", SequenceData([fasta]))
    model = fasta_model(EnsemblRelease.cached(87), "ENST1", 1, "-")
    variant = call(models=[model])
    read = record("ordinary", "1", 122, "18M360N18M", A+B)
    now = 0
    original = pysam.FastxFile

    def slow_open(*args, **kwargs):
        nonlocal now
        now += 2
        return original(*args, **kwargs)

    monkeypatch.setattr(sv_rna_collection, "monotonic", lambda: now)
    monkeypatch.setattr(pysam, "FastxFile", slow_open)
    with pysam.AlignmentFile(write_bam(tmp_path / "retry.bam", [read])) as bam:
        result = reconstruct_cpx_rna(bam, variant, timeout_seconds=1)
        assert "reference_comparison_timeout" in result["limitations"]
        path, = result["paths"]
        assert path["unassessed_reference_ids"] == ["ENST1"]
        assert path["sequence"] == reverse_complement_dna(A+B)
        retry, = reconstruct_cpx_rna(bam, variant, timeout_seconds=5)["paths"]
        assert retry["reference_match_ids"] == ["ENST1"]
        assert now == 4


def coding_model(tid, strand="+", start=1):
    tx = transcript(tid, strand)
    stop = start + 72
    tx.start_codon_spliced_offsets = list(range(start, start+3))
    tx.stop_codon_spliced_offsets = list(range(stop, stop+3))
    tx.sequence = tx.sequence[:start] + "ATG" + tx.sequence[start+3:stop] + "TAA" + tx.sequence[stop+3:]
    if start == 3 and strand == "+":
        # Keep the alternative reference frame open at codon 15 (TGA -> TGC).
        tx.sequence = tx.sequence[:47] + "C" + tx.sequence[48:]
    return tx


@pytest.mark.parametrize("strand, expected, reference", [
    ("+", "VVQLTSAHPEPCQ", "VVQLTSHPEPCQ"), ("-", "LTRLRMGRGQLDH", "LTRLRMRGQLDH")])
def test_anchored_partial_proteins_keep_alternatives_and_direct_support(tmp_path, strand, expected, reference):
    models = [transcript("no_cds", strand), coding_model("coding", strand), coding_model("other", strand, 3)]
    reads = [record(name, "1", 122, "18M3I360N18M", A+"GCC"+B) for name in ["one", "two"]]
    with pysam.AlignmentFile(write_bam(tmp_path / "frames.bam", reads)) as bam:
        result = reconstruct_cpx_rna(bam, call(models=models))
    path, = result["paths"]
    assert result["event_linkage"] == "unresolved"
    assert path["protein_status"] == "partial_candidate"
    assert path["unresolved_frame_ids"] == ["no_cds"]
    first, other = path["protein_candidates"]
    assert (first["amino_acids"], first["reference_amino_acids"]) == (expected, reference)
    assert first["coding_start"] == 0 and first["coding_end"] == 39
    assert other["coding_start"] == 2 and other["amino_acids"] != expected
    assert path["spanning_fragments"] == 2


def test_ordinary_match_single_fragment_and_changed_anchor_do_not_yield_protein(tmp_path):
    model = coding_model("coding")
    for i, (seq, cigar, n, status) in enumerate([
            (A+B, "18M360N18M", 2, "ordinary_sequence"),
            (A+"GCC"+B, "18M3I360N18M", 1, "insufficient_spanning_fragments"),
            ("A"+A[1:]+B, "18M360N18M", 2, "unresolved_frame"),
            (A+"CAC"+B[3:], "18M360N18M", 2, "unchanged")]):
        reads = [record(str(j), "1", 122, cigar, seq) for j in range(n)]
        with pysam.AlignmentFile(write_bam(tmp_path / f"case{i}.bam", reads)) as bam:
            path, = reconstruct_cpx_rna(bam, call(models=[model]))["paths"]
        assert path["protein_status"] == status
        assert not path["protein_candidates"]


def test_cpx_protein_table_keeps_stop_and_source_path(tmp_path, monkeypatch):
    vcf = tmp_path / "calls.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">\n'
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t205\tcomplex1\tN\t<DEL/INV>\t.\tPASS\tSVTYPE=DEL/INV;END=254\n")
    models = [coding_model("coding"), coding_model("other", start=3)]
    monkeypatch.setattr(StructuralVariant, "exon_contexts", lambda self: call(models=models).exon_contexts())
    reads = [record(name, "1", 122, "18M3I360N18M", A+"TAA"+B) for name in ["one", "two"]]
    bam = write_bam(tmp_path / "stop.bam", reads)
    table = tmp_path / "out.tsv"
    commands.run(["cpx-rna", "--proteins", "--genome", "GRCh38", "--vcf", str(vcf),
                  "--bam", str(bam), "--output", str(table)])
    rows = pd.read_csv(table, sep="\t")
    assert list(rows.transcript_id) == ["coding", "other"]
    assert list(rows.path_number) == [1, 1]
    assert list(rows.spanning_fragments) == [2, 2]
    assert rows.iloc[0].amino_acids == "VVQLTS"
    assert rows.iloc[0].ends_with_stop_codon and rows.iloc[0].coding_end == 18


def test_synthetic_change_after_real_znf141_start(tmp_path, monkeypatch):
    # The last three bases of the left anchor are the real ATG. Insert an
    # alanine codon into synthetic reads at the following splice junction.
    genome = EnsemblRelease.cached(87)
    variant = StructuralVariant("4", 340000, "CPX", end=340010, genome=genome)
    monkeypatch.setattr(SequenceData, "load_or_create_fasta_dictionary",
                        lambda *a, **kw: pytest.fail("translation loaded the entire transcriptome"))
    sequence = "TTCAGAAGTGGGGAAATG" + "GCC" + "GAACTCTTAACATTCAGG"
    header = pysam.AlignmentHeader.from_references(["4"], [190214555])
    reads = [pysam.AlignedSegment.fromstring(
        f"{name}\t0\t4\t337969\t60\t18M3I5795N18M\t*\t0\t0\t{sequence}\t{'I' * len(sequence)}", header)
        for name in ("a", "b")]
    with pysam.AlignmentFile(write_bam(tmp_path / "change.bam", reads, header)) as bam:
        path, = reconstruct_cpx_rna(bam, variant)["paths"]
    assert {c["transcript_id"] for c in path["protein_candidates"]} == {
        "ENST00000240499", "ENST00000505939", "ENST00000512994"}
    for product in path["protein_candidates"]:
        assert product["coding_start"] == 15
        assert product["amino_acids"] == "MAELLTFR"
        assert product["reference_amino_acids"] == "MELLTFR"


def test_cpx_egfr_del_inv_trans_contig_and_intragenic_dup(monkeypatch):
    """#987: DEL/INV internal inversions, trans-contig insertions, and intragenic DUPs are assessed and translated."""
    from isovar.cpx_rna import compare_cpx_paths, compare_cpx_transcript, cpx_translation
    from isovar.sv_rna_collection import SVSearchBudget
    from isovar import sv_rna_reconciliation

    genome = EnsemblRelease.cached(87)
    tx = genome.transcript_by_id("ENST00000275493")  # GRCh38 EGFR-001 (chr7, + strand)
    cdna = tx.sequence
    cdna_by_id = {tx.id: cdna}

    # Pick three coding exons of EGFR-001: exon 3 (index 2), exon 4 (index 3), exon 5 (index 4).
    e3, e4, e5 = tx.exons[2], tx.exons[3], tx.exons[4]
    e3_start = tx.spliced_offset(e3.start)
    e3_end = tx.spliced_offset(e3.end) + 1
    e4_start = tx.spliced_offset(e4.start)
    e5_start = tx.spliced_offset(e5.start)

    seg_e3 = cdna[e3_start:e3_start + 30].upper()
    seg_e4_inv = reverse_complement_dna(cdna[e4_start:e4_start + 30].upper())
    seg_e5 = cdna[e5_start:e5_start + 30].upper()

    # (a) DEL/INV: exon 3 (+) -> inverted exon 4 (-) -> exon 5 (+)
    del_inv_seq = seg_e3 + seg_e4_inv + seg_e5
    del_inv_blocks = [
        [0, 30, "7", e3.start - 1, e3.start - 1 + 30, "+"],
        [30, 60, "7", e4.start - 1, e4.start - 1 + 30, "-"],
        [60, 90, "7", e5.start - 1, e5.start - 1 + 30, "+"],
    ]
    assert compare_cpx_transcript(del_inv_seq, del_inv_blocks, tx, "7", cdna_by_id) == "sequence_difference"
    del_inv_tx = cpx_translation({"sequence": del_inv_seq, "blocks": del_inv_blocks}, tx, cdna)
    assert del_inv_tx is not None
    assert del_inv_tx["amino_acids"] != del_inv_tx["reference_amino_acids"]

    # (b) Trans-contig insertion: exon 3 (chr7 +) -> foreign chr2 segment (+) -> exon 5 (chr7 +)
    foreign_seq = "GCTGCTGCTGCTGCTGCTGCTGCTGCTGCT"
    trans_seq = seg_e3 + foreign_seq + seg_e5
    trans_blocks = [
        [0, 30, "chr7", e3.start - 1, e3.start - 1 + 30, "+"],
        [30, 60, "2", 100000, 100030, "+"],
        [60, 90, "chr7", e5.start - 1, e5.start - 1 + 30, "+"],
    ]
    assert compare_cpx_transcript(trans_seq, trans_blocks, tx, "chr7", cdna_by_id) == "sequence_difference"
    trans_tx = cpx_translation({"sequence": trans_seq, "blocks": trans_blocks}, tx, cdna)
    assert trans_tx is not None
    assert trans_tx["amino_acids"] != trans_tx["reference_amino_acids"]

    # Verify annotate_cpx_paths normalizes host "chr7" -> "7" while preserving foreign contig "2".
    trans_path = {
        "sequence": trans_seq,
        "blocks": trans_blocks,
        "transcript_ids": [tx.id],
        "spanning_fragments": 3,
    }
    captured_positions = []
    orig_peptide_report = sv_rna_reconciliation.peptide_report

    def spy_peptide_report(panel, seq, positions, candidate, lengths):
        captured_positions.append(positions)
        return orig_peptide_report(panel, seq, positions, candidate, lengths)

    monkeypatch.setattr(sv_rna_reconciliation, "peptide_report", spy_peptide_report)
    compare_cpx_paths([trans_path], {"+": {tx.id: tx}}, "chr7", SVSearchBudget(100))
    assert trans_path["reference_status"] == "no_sequence_match"
    assert trans_path["protein_status"] == "partial_candidate"
    assert captured_positions
    assert {p[0] for p in captured_positions[0][:30] if p is not None} == {"7"}
    assert {p[0] for p in captured_positions[0][30:60] if p is not None} == {"2"}
    assert {p[0] for p in captured_positions[0][60:90] if p is not None} == {"7"}

    # (c) Intragenic tandem DUP: exon 5 (+) revisiting earlier exon 3 (+)
    dup_seq = seg_e5 + seg_e3
    dup_blocks = [
        [0, 30, "7", e5.start - 1, e5.start - 1 + 30, "+"],
        [30, 60, "7", e3.start - 1, e3.start - 1 + 30, "+"],
    ]
    assert e3_end < e5_start
    assert compare_cpx_transcript(dup_seq, dup_blocks, tx, "7", cdna_by_id) == "sequence_difference"
    dup_tx = cpx_translation({"sequence": dup_seq, "blocks": dup_blocks}, tx, cdna)
    assert dup_tx is not None
    assert dup_tx["reference_amino_acids"]
    assert dup_tx["amino_acids"] != dup_tx["reference_amino_acids"]


def test_selected_fasta_records_keeps_cdna_and_protein_caches_separate(tmp_path, monkeypatch):
    """#1027: Alternating cDNA and protein FASTA lookups never evict each other from recent_fasta."""
    from isovar import cpx_rna

    cdna_fa = tmp_path / "cdna.fa"
    cdna_fa.write_text(">ENST1.1\nATGAAACCC\n>ENST2.1\nATGGGGTTT\n", encoding="utf-8")
    prot_fa = tmp_path / "prot.fa"
    prot_fa.write_text(">ENSP1.1\nMKP\n>ENSP2.1\nMGF\n", encoding="utf-8")

    opens = []
    orig_fastx = pysam.FastxFile

    def counting_fastx(path, *args, **kwargs):
        opens.append(str(path))
        return orig_fastx(path, *args, **kwargs)

    cpx_rna.recent_fasta.clear()
    monkeypatch.setattr(pysam, "FastxFile", counting_fastx)
    budget = SVSearchBudget(100)

    # Event 1 prefetches ENST1+ENST2 from cDNA, then loads ENSP1 from protein.
    rec_c1, _ = cpx_rna.selected_fasta_records([str(cdna_fa)], ["ENST1"], budget, prefetch_transcript_ids=["ENST2"])
    assert rec_c1["ENST1.1"] == "ATGAAACCC"
    rec_p1, _ = cpx_rna.selected_fasta_records([str(prot_fa)], ["ENSP1"], budget)
    assert rec_p1["ENSP1.1"] == "MKP"

    # Event 2 hits cached cDNA ENST2, then merges ENSP2 into the protein slot without evicting cDNA.
    rec_c2, _ = cpx_rna.selected_fasta_records([str(cdna_fa)], ["ENST2"], budget)
    assert rec_c2["ENST2.1"] == "ATGGGGTTT"
    rec_p2, _ = cpx_rna.selected_fasta_records([str(prot_fa)], ["ENSP2"], budget)
    assert rec_p2["ENSP2.1"] == "MGF"

    # Event 3 hits BOTH cDNA (ENST1) and merged protein (ENSP1) with zero additional FASTA scans.
    rec_c3, _ = cpx_rna.selected_fasta_records([str(cdna_fa)], ["ENST1"], budget)
    rec_p3, _ = cpx_rna.selected_fasta_records([str(prot_fa)], ["ENSP1"], budget)
    assert rec_c3["ENST1.1"] == "ATGAAACCC"
    assert rec_p3["ENSP1.1"] == "MKP"
    assert opens.count(str(cdna_fa)) == 1
    assert opens.count(str(prot_fa)) == 2


def test_compare_cpx_paths_missing_strand_unassessed_and_fasta_cache_rotates_1062(tmp_path, monkeypatch):
    """#1062: compare_cpx_paths marks paths on strands without models 'unassessed'; selected_fasta_records rotates full cache."""
    from isovar import cpx_rna

    # 1. Path on '-' strand when transcripts dict only contains '+' models -> 'unassessed' (no KeyError or false no_sequence_match).
    path = {
        "sequence": "ATGAAACCC",
        "blocks": [[0, 9, "1", 100, 109, "-"]],
        "spanning_fragments": 3,
        "transcript_ids": [],
    }
    timed_out = cpx_rna.compare_cpx_paths([path], {"+": {}}, "1", SVSearchBudget(100))
    assert timed_out is False
    assert path["reference_status"] == "unassessed"
    assert path["protein_status"] == "unassessed"

    # 2. When merged cache exceeds MAX_PREFETCH_IDS, selected_fasta_records rotates in the newer working set instead of freezing.
    fa = tmp_path / "rotate.fa"
    fa.write_text(">ENST1.1\nATGAAA\n>ENST2.1\nATGCCC\n>ENST3.1\nATGGGG\n", encoding="utf-8")
    opens = []
    orig_fastx = pysam.FastxFile

    def counting_fastx(p, *args, **kwargs):
        opens.append(str(p))
        return orig_fastx(p, *args, **kwargs)

    cpx_rna.recent_fasta.clear()
    monkeypatch.setattr(cpx_rna, "MAX_PREFETCH_IDS", 2)
    monkeypatch.setattr(pysam, "FastxFile", counting_fastx)
    budget = SVSearchBudget(100)

    cpx_rna.selected_fasta_records([str(fa)], ["ENST1", "ENST2"], budget)
    assert len(opens) == 1
    # Requesting ENST3 exceeds cap 2 -> rotates cache to {ENST3}.
    cpx_rna.selected_fasta_records([str(fa)], ["ENST3"], budget)
    assert len(opens) == 2
    # Subsequent lookup for ENST3 hits the rotated cache without another FASTA scan!
    recs, _ = cpx_rna.selected_fasta_records([str(fa)], ["ENST3"], budget)
    assert recs["ENST3.1"] == "ATGGGG"
    assert len(opens) == 2
