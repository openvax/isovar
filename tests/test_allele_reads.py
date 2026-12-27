# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

from isovar.allele_read import AlleleRead
from isovar.allele_read_helpers import allele_reads_from_locus_reads
from isovar.locus_read import LocusRead
from isovar.read_collector import ReadCollector
from varcode import Variant

from .mock_objects import MockAlignmentFile, make_pysam_read
from .testing_helpers import assert_equal_fields


def make_read_at_locus(prefix, alt, suffix, base_quality=30, name="dummy"):
    dummy_sequence = prefix + alt + suffix
    return LocusRead(
        name="dummy",
        sequence=dummy_sequence,
        reference_positions=list(range(1, len(dummy_sequence) + 1)),
        quality_scores=[base_quality] * len(dummy_sequence),
        read_base0_start_inclusive=len(prefix),
        read_base0_end_exclusive=len(prefix) + len(alt),
        reference_base0_start_inclusive=len(prefix),
        reference_base0_end_exclusive=len(prefix) + len(alt),
    )


def test_allele_read_from_single_read_at_locus_trim_N_nucleotides():
    read_at_locus = make_read_at_locus(prefix="NCCN", alt="A", suffix="TNNA")
    allele_read = AlleleRead.from_locus_read(read_at_locus)
    print(allele_read)
    expected = AlleleRead(prefix="", allele="A", suffix="T", name="dummy")
    assert allele_read == expected


def test_allele_read_from_locus_with_N_in_allele_returns_none():
    # Ambiguous base at the variant locus itself must not become an
    # AlleleRead; callers rely on None to drop the read.
    read_at_locus = make_read_at_locus(prefix="ACGT", alt="N", suffix="ACGT")
    allele_read = AlleleRead.from_locus_read(read_at_locus)
    assert allele_read is None, \
        "Expected None for a read with N at the variant locus, got %s" % (
            allele_read,)


def test_allele_read_from_locus_with_N_inside_multibase_allele_returns_none():
    read_at_locus = make_read_at_locus(prefix="ACGT", alt="ANA", suffix="ACGT")
    allele_read = AlleleRead.from_locus_read(read_at_locus)
    assert allele_read is None, \
        "Expected None for a multi-base allele containing N, got %s" % (
            allele_read,)


def test_allele_read_preserves_compact_splice_path():
    read = make_pysam_read(
        seq="AAAACGGGG",
        cigar="5M100N4M",
        mdtag="9",
        reference_start=100)
    locus_read = ReadCollector().locus_read_from_pysam_aligned_segment(
        read,
        base0_start_inclusive=104,
        base0_end_exclusive=105)

    allele_read = AlleleRead.from_locus_read(locus_read)

    assert allele_read.reference_blocks == ((0, 5, 100, 105), (5, 9, 205, 209))
    assert allele_read.splice_junctions == ((105, 205),)


def test_allele_reads_with_N_at_locus_dropped_from_helpers():
    # allele_reads_from_locus_reads should silently drop reads with N at the
    # variant locus instead of emitting AlleleReads whose allele contains N.
    good = make_read_at_locus(prefix="ACGT", alt="A", suffix="ACGT", name="good")
    bad = make_read_at_locus(prefix="ACGT", alt="N", suffix="ACGT", name="bad")
    allele_reads = allele_reads_from_locus_reads([good, bad])
    assert len(allele_reads) == 1, \
        "Expected 1 AlleleRead after dropping N-containing read, got %d: %s" % (
            len(allele_reads), allele_reads)
    assert "N" not in allele_reads[0].allele, \
        "Surviving AlleleRead should not have N in allele, got '%s'" % (
            allele_reads[0].allele,)


def test_allele_read_insertion():
    """
    Test that read gets assigned to the correct allele when there's an insertion on a reference "chr1" which is assumed to be "ACCTTG"
    and the variant sequence is "ACCTGTG"
    """
    pysam_read_with_insertion = make_pysam_read(
        seq="ACCTGTG", cigar="4M1I2M", mdtag="6"
    )
    pysam_read_without_insertion = make_pysam_read(seq="ACCTTG", cigar="6M", mdtag="6")
    variant = Variant("1", 4, ref="T", alt="TG")
    samfile_with_insertion = MockAlignmentFile(
        references={"chromosome"}, reads=[pysam_read_with_insertion]
    )
    read_creator = ReadCollector()
    reads_with_insertion = read_creator.get_locus_reads(
        samfile_with_insertion, "chromosome", variant.start, variant.start
    )

    assert (
        len(reads_with_insertion) == 1
    ), "Expected to get back one read but instead got %d" % (len(reads_with_insertion),)
    locus_read_with_insertion = reads_with_insertion[0]
    allele_read_with_insertion = AlleleRead.from_locus_read(locus_read_with_insertion)

    samfile_without_insertion = MockAlignmentFile(
        references={"chromosome"}, reads=[pysam_read_without_insertion]
    )
    reads_without_insertion = read_creator.get_locus_reads(
        samfile_without_insertion, "chromosome", variant.start, variant.start
    )

    assert (
        len(reads_without_insertion) == 1
    ), "Expected to get back one read but instead got %d" % (
        len(reads_without_insertion),
    )
    locus_read_without_insertion = reads_without_insertion[0]
    allele_read_without_insertion = AlleleRead.from_locus_read(
        locus_read_without_insertion
    )
    expected_allele_read_with_insertion = AlleleRead(
        source_alignments=((("", "dummy", 0), (0, 0, "4M1I2M", False)),),
        prefix="ACCT",
        allele="G",
        suffix="TG",
        name="dummy",
    )
    expected_allele_read_without_insertion = AlleleRead(
        source_alignments=((("", "dummy", 0), (0, 0, "6M", False)),),
        prefix="ACCT",
        allele="",
        suffix="TG",
        name="dummy",
    )

    assert_equal_fields(allele_read_with_insertion, expected_allele_read_with_insertion)
    assert_equal_fields(
        allele_read_without_insertion, expected_allele_read_without_insertion
    )


if __name__ == "__main__":
    test_allele_read_from_single_read_at_locus_trim_N_nucleotides()
    test_allele_read_insertion()


def test_long_read_sequence_is_derived_once_per_access_and_legacy_state_round_trips():
    import pickle
    from isovar.allele_read import AlleleRead

    read = AlleleRead("AC" * 1000, "G", "T" * 2000, "one", quality_scores=bytes([27]) * 4001)
    assert len(read) == 4001
    assert read.sequence == read.prefix + read.allele + read.suffix
    state = read.__getstate__()
    assert read.sequence not in state.values()
    assert pickle.loads(pickle.dumps(read)) == read
    state.pop("_sequence")
    state["sequence"] = read.sequence
    restored = AlleleRead.__new__(AlleleRead)
    restored.__setstate__(state)
    assert restored == read and hash(restored) == hash(read)
    assert restored.with_compatible_transcript_ids({"T"}).sequence == read.sequence


def test_slice_allele_read_prunes_out_of_bounds_splice_junctions():
    """#990: Slicing an AlleleRead prunes splice junctions outside the retained reference blocks."""
    from isovar.allele_read import AlleleRead
    from isovar.allele_read_helpers import _slice_allele_read

    # 3 blocks of 10 bp each: [100,110), [200,210), [300,310) -> total 30 bp;
    # prefix = 15 bp (10 bp in block 1 + 5 bp in block 2), allele = 1 bp, suffix = 14 bp (4 bp in block 2 + 10 bp in block 3).
    read = AlleleRead(
        prefix="A" * 15,
        allele="G",
        suffix="T" * 14,
        name="spliced_read",
        reference_blocks=((0, 10, 100, 110), (10, 20, 200, 210), (20, 30, 300, 310)),
        splice_junctions=((110, 200), (210, 300)),
    )

    # Trim off the right exon (block 3): only (110, 200) should remain.
    left_two = _slice_allele_read(read, 0, 20)
    assert left_two.reference_blocks == ((0, 10, 100, 110), (10, 20, 200, 210))
    assert left_two.splice_junctions == ((110, 200),)

    # Trim off the left exon (block 1): only (210, 300) should remain.
    right_two = _slice_allele_read(read, 10, 30)
    assert right_two.reference_blocks == ((0, 10, 200, 210), (10, 20, 300, 310))
    assert right_two.splice_junctions == ((210, 300),)

    # Trim off both flanking exons: single retained block has no splice junctions.
    middle_only = _slice_allele_read(read, 10, 20)
    assert middle_only.reference_blocks == ((0, 10, 200, 210),)
    assert middle_only.splice_junctions == ()

    # #1029: Partial trim keeping all 3 blocks preserves all junctions in O(1).
    partial_all = _slice_allele_read(read, 2, 28)
    assert len(partial_all.reference_blocks) == 3
    assert partial_all.splice_junctions == ((110, 200), (210, 300))


def test_merge_locus_read_pair_maps_empty_variant_intervals_at_mate_ends():
    """#1022: Paired-end mate merging maps empty deletion intervals at start=0 or start=len via coordinate keys."""
    from isovar.locus_read import LocusRead
    from isovar.read_merging import merge_locus_read_pair

    # 1. 5' boundary: R1 starts at ref 90 with empty deletion at index 0; R2 adds 5 bp 5' soft-clip.
    r1_seq = "ACGTACGTAC"
    r1_pos = list(range(90, 95)) + list(range(96, 101))
    r1 = LocusRead(
        name="frag1",
        sequence=r1_seq,
        reference_positions=r1_pos,
        quality_scores=[30] * len(r1_seq),
        reference_base0_start_inclusive=89,
        reference_base0_end_exclusive=90,
        read_base0_start_inclusive=0,
        read_base0_end_exclusive=0,
        source_alignments=((("RG1", "frag1", 64), (0, 90, "5M1D5M", False)),),
        is_primary=True,
    )
    r2_seq = "TTTTT" + r1_seq
    r2_pos = [None] * 5 + r1_pos
    r2 = LocusRead(
        name="frag1",
        sequence=r2_seq,
        reference_positions=r2_pos,
        quality_scores=[30] * len(r2_seq),
        reference_base0_start_inclusive=89,
        reference_base0_end_exclusive=90,
        read_base0_start_inclusive=5,
        read_base0_end_exclusive=5,
        source_alignments=((("RG1", "frag1", 128), (0, 90, "5S5M1D5M", False)),),
        is_primary=True,
    )
    merged_5p = merge_locus_read_pair(r1, r2)
    assert merged_5p is not None
    assert merged_5p.sequence == r2_seq
    assert (merged_5p.read_base0_start_inclusive, merged_5p.read_base0_end_exclusive) == (5, 5)

    # 2. 3' boundary: R1 ends immediately before deletion (start=end=len(R1)=5); R2 extends past deletion.
    r1_3p_seq = "ACGTA"
    r1_3p_pos = list(range(90, 95))
    r1_3p = LocusRead(
        name="frag2",
        sequence=r1_3p_seq,
        reference_positions=r1_3p_pos,
        quality_scores=[30] * len(r1_3p_seq),
        reference_base0_start_inclusive=95,
        reference_base0_end_exclusive=96,
        read_base0_start_inclusive=5,
        read_base0_end_exclusive=5,
        source_alignments=((("RG1", "frag2", 64), (0, 90, "5M", False)),),
        is_primary=True,
    )
    r2_3p_seq = "ACGTACGTAC"
    r2_3p_pos = list(range(90, 95)) + list(range(96, 101))
    r2_3p = LocusRead(
        name="frag2",
        sequence=r2_3p_seq,
        reference_positions=r2_3p_pos,
        quality_scores=[30] * len(r2_3p_seq),
        reference_base0_start_inclusive=95,
        reference_base0_end_exclusive=96,
        read_base0_start_inclusive=5,
        read_base0_end_exclusive=5,
        source_alignments=((("RG1", "frag2", 128), (0, 90, "5M1D5M", False)),),
        is_primary=True,
    )
    merged_3p = merge_locus_read_pair(r1_3p, r2_3p)
    assert merged_3p is not None
    assert merged_3p.sequence == r2_3p_seq
    assert (merged_3p.read_base0_start_inclusive, merged_3p.read_base0_end_exclusive) == (5, 5)
