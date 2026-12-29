"""CIGAR operations, not missing aligned-pair coordinates, define indels."""

import pysam
import pytest

from isovar.allele_read import AlleleRead
from isovar.read_collector import ReadCollector

from .mock_objects import make_pysam_read


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("md", [None, "8"])
@pytest.mark.parametrize("start,end,accepted", [
    (3, 4, True), (104, 105, True),  # last/first exonic SNPs
    (4, 5, False), (103, 104, False), (4, 104, False),
    (3, 105, False), (3, 104, False), (4, 105, False),
    (3, 3, True), (105, 105, True),  # exonic insertion boundaries
    (4, 4, False), (50, 50, False), (104, 104, False),
])
def test_skip_boundaries_in_direct_and_indexed_collection(tmp_path, reverse, md, start, end, accepted):
    read = make_pysam_read("ACGTACGT", "4M100N4M", mdtag=md)
    read.flag = 16 if reverse else 0
    collector = ReadCollector()
    result = collector.locus_read_from_pysam_aligned_segment(read, start, end)
    assert (result is not None) == accepted
    path = tmp_path / "splice.bam"
    with pysam.AlignmentFile(path, "wb", header={"SQ": [{"SN": "chr1", "LN": 1000}]}) as bam:
        bam.write(read)
    pysam.index(str(path))
    with pysam.AlignmentFile(path) as bam:
        assert bool(collector.get_locus_reads(bam, "chr1", start, end)) == accepted


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("cigar,seq,md,position,ref,alt,expected", [
    ("3M100N3M1D3M", "CCCAAACCC", "6^A3", 104, "A", "", (3, 3)),
    ("3M1D3M100N3M", "AAACCCGGG", "3^A6", 1, "A", "", (0, 0)),
    ("3M100N3M1I3M", "CCCAAAACCC", "9", 103, "", "A", (3, 4)),
    ("3M1I3M100N3M", "AAAACCCGGG", "9", 1, "", "A", (1, 2)),
    ("3M100N1D3M", "CCCAAA", "3^A3", 104, "A", "", (3, 3)),
    ("3M1D100N3M", "CCCAAA", "3^A3", 4, "A", "", (3, 3)),
    ("3M1D100N1D3M", "CCCAAA", "3^A0^A3", 105, "A", "", (3, 3)),
    ("3M1D1D3M", "AAACCC", "3^AA3", 1, "AA", "", (0, 0)),
    ("3M1I1I3M", "AAAAACCC", "6", 1, "", "AA", (1, 3)),
    ("2=1X1D3=", "ACGCCC", "2A0^A3", 3, "A", "", (2, 2)),
])
def test_normalization_keeps_real_events_and_query_quality_indices(reverse, cigar, seq, md, position, ref, alt, expected):
    read = make_pysam_read(seq, cigar, mdtag=md)
    read.flag = 16 if reverse else 0
    read.query_qualities = list(range(10, 10 + len(seq)))
    assert ReadCollector._left_aligned_indel_intervals_for_variant(read, position, ref, alt)[0] == expected
    # The raw read is not rewritten when the canonical query split changes.
    assert list(read.query_qualities) == list(range(10, 10 + len(seq)))


@pytest.mark.parametrize("cigar,seq,md,position,ref,alt", [
    ("3M100N3M1D3M", "AAAAAAAAA", "6^A3", 103, "A", ""),
    ("3M100N3M1I3M", "AAAAAAAAAA", "9", 102, "", "A"),
    ("3M1I2M1D3M", "AAAAAACCC", "5^A3", 3, "A", ""),
    ("3M1D2M1I3M", "AAAAAACCC", "3^A5", 3, "", "A"),
    ("3M2S", "AAAAA", "3", 3, "", "AA"),  # S is not I
    ("2S3M", "AAAAA", "3", 1, "", "AA"),
])
def test_normalization_cannot_jump_discontinuities_or_invent_insertions(cigar, seq, md, position, ref, alt):
    read = make_pysam_read(seq, cigar, mdtag=md)
    assert ReadCollector._left_aligned_indel_intervals_for_variant(read, position, ref, alt) is None


@pytest.mark.parametrize("md", [None, "3^A3"])
def test_genuine_deletion_still_extracts_with_or_without_md(md):
    read = make_pysam_read("CCCGGG", "3M1D3M", mdtag=md)
    locus = ReadCollector().locus_read_from_pysam_aligned_segment(
        read, 3, 4, trimmed_base1_start=4, trimmed_ref="A", trimmed_alt="")
    assert AlleleRead.from_locus_read(locus).allele == ""


def test_normalization_does_not_expand_long_introns():
    class NoExpandedPairs:
        def __init__(self, read):
            self.read = read

        def __getattr__(self, name):
            return getattr(self.read, name)

        def get_aligned_pairs(self, *args, **kwargs):
            pytest.fail("Normalization expanded the skipped intron")

    read = NoExpandedPairs(make_pysam_read("CCCAAACCC", "3M10000000N3M1D3M", mdtag="6^A3"))
    assert ReadCollector._left_aligned_indel_intervals_for_variant(read, 10000004, "A", "") == ((3, 3), (6, 6))


def test_normalization_rejects_inconsistent_md_reference_length():
    class InconsistentReference:
        def __init__(self, read):
            self.read = read

        def __getattr__(self, name):
            return getattr(self.read, name)

        def get_reference_sequence(self):
            return "A"  # not the 7 reference bases consumed by M/D

    read = InconsistentReference(make_pysam_read("AAACCC", "3M1D3M", mdtag="3^A3"))
    assert ReadCollector._left_aligned_indel_intervals_for_variant(read, 1, "A", "") is None


def test_normalization_without_query_sequence_is_not_an_exception():
    read = make_pysam_read("AAACCC", "3M1D3M", mdtag="3^A3")
    read.query_sequence = None
    assert ReadCollector._left_aligned_indel_intervals_for_variant(read, 1, "A", "") is None


def test_insertion_left_alignment_stops_at_snv_and_skips_md_without_indel_1061():
    """#1061: Insertion left-shift stops at mismatching query bases and reads lacking I/D skip MD decoding."""
    # Reference is ACA CCC (pos 3 = A), read has SNV A>G at pos 3 + 1bp insertion A after pos 3: ACG A CCC.
    # Shifting the insertion left across G would falsely slice 'G' as inserted 'A'.
    read_snv_ins = make_pysam_read("ACGACCC", "2=1X1I3=", mdtag="2A3")
    assert ReadCollector._left_aligned_indel_intervals_for_variant(read_snv_ins, 2, "", "A") is None
    # The true right-side position (after pos 3) still matches its actual inserted 'A'.
    assert ReadCollector._left_aligned_indel_intervals_for_variant(read_snv_ins, 3, "", "A") == ((3, 4), (3, 4))

    # Reference-supporting read without CIGAR I/D must not invoke get_reference_sequence().
    class NoRefSeqRead:
        def __init__(self, base_read):
            self._base = base_read

        def __getattr__(self, name):
            return getattr(self._base, name)

        def get_reference_sequence(self):
            raise AssertionError("Should skip MD decoding when CIGAR lacks target indel op")

    ref_read = NoRefSeqRead(make_pysam_read("ACACCC", "6M", mdtag="6"))
    assert ReadCollector._left_aligned_indel_intervals_for_variant(ref_read, 1, "A", "") is None
    assert ReadCollector._left_aligned_indel_intervals_for_variant(ref_read, 1, "", "A") is None


def test_indel_left_alignment_without_md_tag_plus_and_minus_strand_1070():
    """#1070: MD-less BAM reads still left-align repeat indels via enclosing single-exon reference."""
    from types import SimpleNamespace
    from isovar.dna import reverse_complement_dna
    from isovar.read_collector import _reference_slice_resolver_for_variant

    # + strand exon [100, 129] (1-based inclusive): 'TAGCTC' + 'GGGGGG' + 'AGAAGAAGGAGG...'
    exon_plus_seq = "TAGCTCGGGGGGAGAAGAAGGAGGAATCAG"
    plus_tx = SimpleNamespace(
        strand="+",
        exons=(SimpleNamespace(start=100, end=129),),
        sequence=exon_plus_seq,
    )
    plus_variant = SimpleNamespace(contig="chr1", transcripts=(plus_tx,))
    plus_resolver = _reference_slice_resolver_for_variant(plus_variant)

    # Insertion 'G' at trimmed_base1_start=105 (0-based 105, between 'C' at 1-based 105 and 6 G's at 106..111).
    # Read has NO MD tag and CIGAR places 1I at the right end of the 6 G's (0-based ref 111): 12M1I6M.
    read_ins_no_md = make_pysam_read("TAGCTCGGGGGGGAGAAGA", "12M1I6M", mdtag=None)
    read_ins_no_md.reference_start = 99
    assert (
        ReadCollector._left_aligned_indel_intervals_for_variant(
            read_ins_no_md, 105, "", "G", indel_reference_resolver=plus_resolver
        )
        == ((6, 7), (12, 13))
    )

    # SNV inside the homopolymer (GGAGGG + 1I) must NOT left-align across the mismatching query base.
    read_snv_no_md = make_pysam_read("TAGCTCGGAGGGGAGAAGA", "12M1I6M", mdtag=None)
    read_snv_no_md.reference_start = 99
    assert (
        ReadCollector._left_aligned_indel_intervals_for_variant(
            read_snv_no_md, 105, "", "G", indel_reference_resolver=plus_resolver
        )
        is None
    )

    # - strand transcript with identical genomic exon [100, 129]: deletion of 'GG' right-aligned at 0-based 109..111.
    minus_tx = SimpleNamespace(
        strand="-",
        exons=(SimpleNamespace(start=100, end=129),),
        sequence=reverse_complement_dna(exon_plus_seq),
    )
    minus_variant = SimpleNamespace(contig="chr1", transcripts=(minus_tx,))
    minus_resolver = _reference_slice_resolver_for_variant(minus_variant)
    assert minus_resolver(105, 111) == "GGGGGG"
    read_del_no_md = make_pysam_read("TAGCTCGGGGAGAAGA", "10M2D6M", mdtag=None)
    read_del_no_md.reference_start = 99
    assert (
        ReadCollector._left_aligned_indel_intervals_for_variant(
            read_del_no_md, 106, "GG", "", indel_reference_resolver=minus_resolver
        )
        == ((6, 6), (10, 10))
    )


def test_b16_klf6_frameshift_recovered_from_mdless_star_bam_1070():
    """#1070: B16 Klf6 p.E107fs (52 right-aligned 1I + 4 microhomology clips) is recovered without MD tags."""
    from varcode import Variant
    from isovar import run_isovar
    from .testing_helpers import data_path

    klf6 = Variant("13", 5864876, "", "G", "GRCm38")
    (result,) = run_isovar([klf6], data_path("data/b16.f10/b16.combined.sorted.bam"))
    assert len(result.read_evidence.alt_reads) >= 50
    assert result.passes_all_filters
    assert result.top_protein_sequence is not None
    assert result.top_protein_sequence.frameshift is True
    assert result.top_protein_sequence.amino_acids == "PCYVSASEIKFDSQEDLWTKFILARGGEEGGIRTEDFF"
