"""End inference is additive; derived trimming must preserve alignment semantics."""

from dataclasses import asdict
from itertools import product
import json
from pathlib import Path

import pysam
import pytest

from isovar import (
    Adapter, AlleleRead, ReadCollector, ReadEndProfile, infer_read_ends,
    read_sequence_view_from_alignment,
)
from isovar.dna import reverse_complement_dna as reverse_complement
from isovar.read_end_inference import adapter_matches, read_end_profiles_from_json
from isovar.cli.rna_args import read_collector_from_args
from isovar.cli.main_args import make_isovar_arg_parser
from .mock_objects import MockAlignmentFile, make_pysam_read


MOTIF = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
BODY = "GCTACGTCGCTG"
PROFILE = ReadEndProfile("test-library", adapters=(Adapter("adapter", MOTIF),))


@pytest.mark.parametrize("observed", [
    MOTIF, MOTIF[:16], MOTIF[:13],
    MOTIF[:8] + "T" + MOTIF[9:],  # substitution
    MOTIF[:8] + "C" + MOTIF[8:],  # insertion
    MOTIF[:8] + MOTIF[9:],        # deletion
    MOTIF[:5] + "T" + MOTIF[6:12] + MOTIF[13:22] + "AC" + MOTIF[22:],  # mixed errors
])
@pytest.mark.parametrize("reverse", [False, True])
def test_noisy_and_partial_adapter_coordinate_mapping(observed, reverse):
    sequence = BODY + observed
    if reverse:
        sequence = reverse_complement(sequence)
    view = infer_read_ends(sequence, profile=PROFILE, reverse=reverse, trim_adapters=True)
    assert view.sequence == (reverse_complement(BODY) if reverse else BODY)
    assert view.original_sequence == sequence
    assert view.sequenced_interval(0, len(BODY)) == (0, len(BODY))
    assert view.annotations[0].kind == "adapter"
    assert view.original_qualities is None


def test_left_adapter_partial_suffix_and_custom_orientation():
    profile = ReadEndProfile("custom", adapters=(Adapter("left", MOTIF, end="left"),))
    assert infer_read_ends(MOTIF[-16:] + BODY, profile=profile, trim_adapters=True).sequence == BODY
    bidirectional = ReadEndProfile("cdna", adapters=PROFILE.adapters, both_orientations=True)
    assert infer_read_ends(reverse_complement(BODY + MOTIF), profile=bidirectional,
                           trim_adapters=True).sequence == reverse_complement(BODY)


def test_short_chance_matches_and_unconfigured_adapter_are_not_trimmed():
    for sequence, profile in ((BODY + MOTIF[:8], PROFILE), (BODY + MOTIF, None)):
        view = infer_read_ends(sequence, profile=profile, trim_adapters=True)
        assert view.sequence == sequence
        assert not view.annotations


@pytest.mark.parametrize("tail", ["A" * 26, "A" * 14 + "C" + "A" * 14])
def test_poly_a_is_heuristic_and_opt_in(tail):
    sequence = BODY + tail
    annotated = infer_read_ends(sequence)
    assert annotated.sequence == sequence
    assert annotated.annotations[0].kind == "poly_a"
    trimmed = infer_read_ends(sequence, trim_poly_a=True)
    assert trimmed.sequence == BODY
    reverse = infer_read_ends(reverse_complement(sequence), trim_poly_a=True)
    assert reverse.sequence == reverse_complement(BODY)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("leading_tail", ["", "A" * 20])
def test_long_tail_cannot_rescue_a_scan_through_the_read_body(reverse, leading_tail):
    sequence = leading_tail + BODY + "A" * 100
    expected = BODY
    if reverse:
        sequence, expected = reverse_complement(sequence), reverse_complement(expected)
    view = infer_read_ends(sequence, trim_poly_a=True)
    assert view.sequence == expected


@pytest.mark.parametrize("reverse", [False, True])
def test_long_tail_preserves_genuine_opposite_soft_clip(reverse):
    sequence = BODY + "A" * 100
    cigar = "6S6M100S"
    if reverse:
        sequence, cigar = reverse_complement(sequence), "100S6M6S"
    read = make_pysam_read(sequence, cigar)
    read.flag = 16 if reverse else 0
    view = read_sequence_view_from_alignment(read, trim_poly_a=True)
    assert view.sequence == (reverse_complement(BODY) if reverse else BODY)


@pytest.mark.parametrize("tail", ["A" * 11 + "C", "A" * 5 + "C" + "A" * 18])
def test_local_tail_support_tolerates_terminal_and_internal_errors(tail):
    assert infer_read_ends(BODY + tail, trim_poly_a=True).sequence == BODY


def test_poly_a_never_trims_inner_mismatch_to_reach_min_length():
    # 11 A's is below the 12-bp default threshold; the preceding biological 'G'
    # must never be consumed as the 12th base to satisfy min_poly_a_length.
    short_right = BODY + "A" * 11
    view_right = infer_read_ends(short_right, trim_poly_a=True)
    assert view_right.sequence == short_right
    assert not view_right.annotations

    short_left = reverse_complement(short_right)
    view_left = infer_read_ends(short_left, trim_poly_a=True)
    assert view_left.sequence == short_left
    assert not view_left.annotations

    # A 12-bp noisy tail whose inner boundary is 'A' still trims cleanly.
    internal_err = BODY + "A" + "C" + "A" * 10
    assert infer_read_ends(internal_err, trim_poly_a=True).sequence == BODY


def test_combined_adapter_and_tail_never_stitches_across_internal_sequence():
    sequence = BODY + "A" * 25 + MOTIF
    assert infer_read_ends(sequence, profile=PROFILE, trim_poly_a=True).sequence == sequence
    assert infer_read_ends(sequence, profile=PROFILE, trim_adapters=True).sequence == BODY + "A" * 25
    view = infer_read_ends(sequence, profile=PROFILE, trim_adapters=True, trim_poly_a=True)
    assert view.sequence == BODY
    assert {a.kind for a in view.annotations} == {"adapter", "poly_a"}


def test_window_saturated_tail_is_annotated_not_partially_trimmed():
    profile = ReadEndProfile(end_window=20)
    view = infer_read_ends(BODY + "A" * 40, profile=profile, trim_poly_a=True)
    assert view.sequence == BODY + "A" * 40
    assert view.annotations[-1].ambiguous


def test_equally_supported_adapter_boundaries_are_not_forced():
    motif = "ACGCTGCATCGT"
    sequence = BODY + motif + "GCGC" + motif
    profile = ReadEndProfile("ambiguous", adapters=(Adapter("repeat", motif),))
    view = infer_read_ends(sequence, profile=profile, trim_adapters=True)
    assert view.sequence == sequence
    assert len(view.annotations) == 2
    assert all(a.ambiguous for a in view.annotations)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("aligned", [False, True])
def test_tied_adapter_starts_at_one_end_preserve_flanking_bases(reverse, aligned):
    sequence = BODY + MOTIF[1:]
    if reverse:
        sequence = reverse_complement(sequence)
    if aligned:
        cigar = f"6M{len(sequence) - 6}S" if not reverse else f"{len(sequence) - 6}S6M"
        read = make_pysam_read(sequence, cigar)
        read.flag = 16 if reverse else 0
        view = read_sequence_view_from_alignment(read, PROFILE, trim_adapters=True)
    else:
        view = infer_read_ends(sequence, profile=PROFILE, reverse=reverse, trim_adapters=True)
    assert view.sequence == sequence
    adapters = [a for a in view.annotations if a.kind == "adapter"]
    assert len(adapters) == 2
    assert all(a.ambiguous and a.errors == 1 for a in adapters)
    assert {a.end if reverse else a.start for a in adapters} == (
        {len(sequence) - 11, len(sequence) - 12} if reverse else {11, 12})


@pytest.mark.parametrize("side", ["left", "right"])
def test_adapter_locations_match_exhaustive_edit_distance(side):
    # Independent, deliberately small oracle checks every substring boundary,
    # including tied starts, tied ends and end-window coordinate offsets.
    def distance(first, second):
        row = list(range(len(second) + 1))
        for i, a in enumerate(first, 1):
            next_row = [i]
            for j, b in enumerate(second, 1):
                next_row.append(min(row[j] + 1, next_row[-1] + 1, row[j - 1] + (a != b)))
            row = next_row
        return row[-1]

    adapter = Adapter("short", "ACGT", side, min_overlap=4, max_error_rate=0.3)
    for letters in product("ACGT", repeat=5):
        sequence = "GC" + "".join(letters) + "CT"
        first, last = (0, 6) if side == "left" else (len(sequence) - 6, len(sequence))
        scores = {(start, end): distance(adapter.sequence, sequence[start:end])
                  for start in range(first, last) for end in range(start + 1, last + 1)}
        best = min(scores.values())
        expected = {span for span, score in scores.items() if score == best and score <= 1}
        observed = {(hit.start, hit.end) for hit in adapter_matches(sequence, adapter, window=6)}
        assert observed == expected, (sequence, side)


def test_adapter_conflict_cannot_enable_tail_trimming_across_it():
    sequence = BODY + "A" * 20 + MOTIF
    read = make_pysam_read(sequence, "38M27S")
    view = read_sequence_view_from_alignment(read, PROFILE, trim_adapters=True, trim_poly_a=True)
    assert view.sequence == sequence


def test_empty_sequences_and_quality_validation():
    assert infer_read_ends("", profile=PROFILE, trim_adapters=True, trim_poly_a=True).sequence == ""
    with pytest.raises(ValueError, match="quality"):
        infer_read_ends("ACGT", qualities=[30])


def test_available_qualities_slice_in_lockstep_and_remain_immutable():
    qualities = list(range(len(BODY) + 20))
    view = infer_read_ends(BODY + "A" * 20, qualities, trim_poly_a=True)
    assert view.qualities == tuple(qualities[:len(BODY)])
    qualities[0] = 99
    assert view.original_qualities[0] == 0


@pytest.mark.parametrize("cigar", ["12M26S", "12M26I", "38M", "12M12I14S"])
def test_tail_trimming_preserves_mapped_and_inserted_bases(cigar):
    read = make_pysam_read(BODY + "A" * 26, cigar)
    before = read.to_dict() if read.header is not None else (read.seq, read.cigarstring, read.qual)
    view = read_sequence_view_from_alignment(read, trim_poly_a=True)
    expected_end = max(len(BODY), read.query_alignment_end)
    assert view.end == expected_end
    assert view.sequence == read.query_sequence[:expected_end]
    assert (read.seq, read.cigarstring, read.qual) == before


@pytest.mark.parametrize("clip", [False, True])
@pytest.mark.parametrize("compact", [False, True])
@pytest.mark.parametrize("gap", ["D", "N"])
def test_collector_slices_all_arrays_once_and_keeps_cigar_allele(clip, compact, gap):
    sequence = "T" * 18 + "ACG" + "TT" + "CG" + "GTACG" + "A" * 18
    read = make_pysam_read(sequence, "18S3M2I2M3%s5M18S" % gap)
    read.query_qualities = None
    collector = ReadCollector(soft_clips="raw" if clip else "none", infer_read_ends=True, trim_poly_a=True)
    locus, = collector.collect_locus_reads_with_optional_compaction(
        MockAlignmentFile(["1"], [read]), "1", 3, 3, compact=compact)
    allele = AlleleRead.from_locus_read(locus)
    assert allele.allele == "TT"
    assert allele.prefix == "ACG" and allele.suffix == "CGGTACG"
    assert len(locus.sequence) == len(locus.quality_scores) == 12
    assert all(q is None for q in locus.quality_scores)
    view = allele.source_read_views[0][1]
    assert view.original_sequence == sequence and view.original_qualities is None
    assert view.original_interval(locus.read_base0_start_inclusive,
                                  locus.read_base0_end_exclusive) == (21, 23)
    assert allele.with_compatible_transcript_ids({"t1"}).source_read_views == allele.source_read_views


def test_terminal_insertion_does_not_become_a_tail_or_empty_allele():
    read = make_pysam_read(BODY + "A" * 26, "12M12I14S")
    collector = ReadCollector(soft_clips="raw", trim_poly_a=True)
    locus = collector.locus_read_from_pysam_aligned_segment(read, 12, 12)
    assert AlleleRead.from_locus_read(locus).allele == "A" * 12
    assert locus.sequence == BODY + "A" * 12


def test_soft_clip_exclusion_and_annotation_use_one_retained_coordinate_map():
    read = make_pysam_read("CGCGG" + BODY + "A" * 20, "5S12M20S")
    collector = ReadCollector(infer_read_ends=True)
    locus = collector.locus_read_from_pysam_aligned_segment(read, 2, 3)
    view = locus.source_read_views[0][1]
    assert view.sequence == locus.sequence == BODY
    assert view.original_interval(locus.read_base0_start_inclusive,
                                  locus.read_base0_end_exclusive) == (7, 8)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("hard_clip", [False, True])
def test_trimmed_supplementary_paths_keep_original_query_intervals(reverse, hard_clip):
    from .test_chimeric_phasing import record, link, results, assert_placement_phasing

    first = record()
    cigar = ("30M30H" if hard_clip else "30M30S") if reverse else ("30H30M" if hard_clip else "30S30M")
    second = record(200, cigar, 2048 | (16 if reverse else 0))
    original = link(first, second)
    before = [r.to_string() for r in original]
    plain = results(original, soft_clips="raw", trim_adapters=False, trim_poly_a=False)
    trimmed = results(original, soft_clips="raw", trim_poly_a=True)
    for a, b in zip(plain, trimmed):
        assert a.alt_reads[0].source_alignment_paths == b.alt_reads[0].source_alignment_paths
        assert a.alt_reads[0].source_alignments == b.alt_reads[0].source_alignments
    assert_placement_phasing(trimmed, 1, {"split"})
    assert [r.to_string() for r in original] == before


def test_adapter_cannot_override_aligned_bases_or_insertions():
    sequence = BODY + MOTIF
    for cigar in (f"{len(sequence)}M", f"12M{len(MOTIF)}I", f"18M{len(MOTIF) - 6}S"):
        read = make_pysam_read(sequence, cigar)
        assert read_sequence_view_from_alignment(read, PROFILE, trim_adapters=True).sequence == sequence


def test_hard_clip_reverse_mapping_and_failed_upstream_estimate():
    read = make_pysam_read("T" * 20 + BODY, "7H20S12M9H")
    read.flag = 16
    read.set_tag("pt", -1)
    view = read_sequence_view_from_alignment(read, trim_poly_a=True)
    assert view.sequence == BODY
    assert view.hard_clips == (7, 9)
    assert view.sequenced_interval(0, 12) == (9, 21)
    assert view.upstream_poly_a_length == -1  # Not a zero-length biological tail.
    with pytest.raises(ValueError):
        view.original_interval(0, 13)


def test_mate_merge_retains_separate_original_views():
    first = make_pysam_read("T" * 18 + "ACCGTG", "18S6M", name="pair")
    second = make_pysam_read("CGTGCC" + "A" * 18, "6M18S", name="pair", reference_start=2)
    first.flag, second.flag = 65, 129
    collector = ReadCollector(soft_clips="raw", infer_read_ends=True, trim_poly_a=True)
    merged, = collector.get_locus_reads(MockAlignmentFile(["1"], [first, second]), "1", 3, 4)
    assert merged.sequence == "ACCGTGCC"
    assert len(merged.source_read_views) == 2
    assert {v.original_sequence for _, v in merged.source_read_views} == {first.seq, second.seq}
    assert len(AlleleRead.from_locus_read(merged).source_read_views) == 2


def test_profiles_are_read_group_and_mate_specific():
    profile = ReadEndProfile("library", adapters=(Adapter("r2", MOTIF, mate=2),))
    collector = ReadCollector(read_end_profile={"known": profile}, trim_adapters=True)
    read = make_pysam_read(BODY + MOTIF, f"12M{len(MOTIF)}S")
    read.set_tag("RG", "known")
    read.flag = 65
    assert collector.read_sequence_view(read).sequence == read.seq
    read.flag = 129
    assert collector.read_sequence_view(read).sequence == BODY
    read.set_tag("RG", "unknown")
    assert collector.read_sequence_view(read).sequence == read.seq


def test_collection_infers_ends_only_after_locus_and_read_filters(monkeypatch):
    retained = [make_pysam_read(BODY, "12M", name=name, mapq=30, reference_start=100)
                for name in ("reference", "alternate")]
    retained[1].query_sequence = "GC" + "A" + BODY[3:]
    retained[1].query_qualities = [30] * len(BODY)
    duplicate = make_pysam_read(BODY, "12M", name="duplicate", mapq=30, reference_start=100)
    duplicate.flag = 1024
    rejected = [duplicate,
                make_pysam_read(BODY, "12M", name="distant", mapq=30, reference_start=300),
                make_pysam_read(BODY, "12M", name="low-mapq", mapq=0, reference_start=100),
                make_pysam_read(BODY, "2M5N10M", name="spliced-out", mapq=30, reference_start=100),
                make_pysam_read(BODY, "2M10S", name="no-allele", mapq=30, reference_start=100)]
    collector = ReadCollector(infer_read_ends=True, use_duplicate_reads=False, min_mapping_quality=20)
    seen, fetches = [], []
    original = collector.read_sequence_view

    def annotate(read):
        seen.append(read.query_name)
        return original(read)

    def fetch(*args):
        fetches.append(args)
        return retained + rejected

    bam = MockAlignmentFile(["1"], [])
    monkeypatch.setattr(bam, "fetch", fetch)
    monkeypatch.setattr(collector, "read_sequence_view", annotate)
    loci = collector.get_locus_reads(bam, "1", 102, 103)
    assert fetches == [("1", 101, 104)]
    assert seen == ["reference", "alternate"]
    assert {locus.name for locus in loci} == set(seen)


def test_cli_profile_roundtrip_and_shared_defaults(tmp_path):
    path = tmp_path / "profile.json"
    path.write_text(json.dumps({"read_groups": {"known": asdict(PROFILE)}}))
    args = make_isovar_arg_parser().parse_args([
        "--bam", "unused", "--read-end-profile", str(path), "--trim-adapters", "--trim-poly-a"])
    collector = read_collector_from_args(args)
    assert collector.read_end_profile == {"known": PROFILE}
    assert collector.trim_adapters and collector.trim_poly_a
    assert read_end_profiles_from_json(path) == collector.read_end_profile
    assert ReadEndProfile.from_dict(asdict(PROFILE)).fingerprint == PROFILE.fingerprint
    assert ReadEndProfile(PROFILE.name, PROFILE.version).fingerprint != PROFILE.fingerprint
    assert infer_read_ends(BODY, profile=PROFILE).profile[-1] == PROFILE.fingerprint
    default_collector = ReadCollector()
    assert default_collector.trim_adapters is True and default_collector.trim_poly_a is True
    no_trim = read_collector_from_args(make_isovar_arg_parser().parse_args([
        "--bam", "unused", "--no-trim-adapters", "--no-trim-poly-a"]))
    assert no_trim.trim_adapters is False and no_trim.trim_poly_a is False


@pytest.mark.parametrize("kwargs", [
    {"sequence": "ACGT", "min_overlap": 12}, {"sequence": "ACGTNNNACGTA"},
    {"sequence": MOTIF, "max_error_rate": float("nan")}, {"sequence": MOTIF, "end": "internal"},
])
def test_invalid_adapter_profile_fails_explicitly(kwargs):
    with pytest.raises(ValueError):
        Adapter("invalid", **kwargs)


def test_actual_sid_records_preserved_and_tails_do_not_trim_mapped_a_bases(tmp_path):
    from tests import sid_data
    members = [n for n in sid_data.members() if n.startswith("read_ends/osteosarc.sam#")]
    assert len(members) == 4
    reads = []
    for i, name in enumerate(members):
        path = sid_data.export(name, tmp_path / ("%d.bam" % i))
        with pysam.AlignmentFile(path) as bam:
            read, = list(bam)
            reads.append(read)
    profile = ReadEndProfile("Illumina-TruSeq-R2", adapters=(
        Adapter("TruSeq-R2", "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT", mate=2),))
    collector = ReadCollector(read_end_profile=profile, trim_adapters=True, trim_poly_a=True)
    for read in reads:
        original = read.to_string()
        view = collector.read_sequence_view(read)
        assert view.original_sequence == read.query_sequence
        assert view.start <= read.query_alignment_start and view.end >= read.query_alignment_end
        if read.query_name.startswith("A01231"):
            assert view.end == 114
            assert view.annotations[0].errors == 1
            assert "AGATCGGAAGAGC" not in view.sequence
        elif read.query_name.startswith("231d"):
            assert view.end == 1002  # 5 aligned A bases are NOT removed.
            assert view.annotations[-1].start == 997
        elif read.query_name.startswith("a81a"):
            assert view.end == 2743  # Unexplained CT is NOT silently trimmed.
        else:
            assert view.original_qualities is None
            assert view.sequence == read.query_sequence
        assert read.to_string() == original


def test_sv_rna_records_the_read_end_profile_fingerprint():
    from isovar import ReadCollector
    profile = ReadEndProfile(name="kit", version="1", adapters=(Adapter("R2", "AGATCGGAAGAGC", mate=2),))
    single = ReadCollector(read_end_profile=profile, trim_adapters=True).collection_parameters()
    assert single["read_end_profile_sha256"] == profile.fingerprint and single["trim_adapters"]
    by_group = ReadCollector(read_end_profile={"rg": profile}).collection_parameters()
    assert by_group["read_end_profile_sha256"] == {"rg": profile.fingerprint}


def test_truseq_raw_mate_protects_real_insert_ends_and_preserves_readthrough():
    import csv

    from isovar import paired_insert_length
    from isovar.adapter_profile_inference import BUILTIN_ADAPTER_CATALOGUE

    adapters = tuple(a for a in BUILTIN_ADAPTER_CATALOGUE if a.name.startswith("illumina_truseq_r"))
    collector = ReadCollector(read_end_profile=ReadEndProfile("TruSeq", adapters=adapters), trim_adapters=True)
    with (Path(__file__).parent / "data/read_ends/truseq_pairs.tsv").open() as f:
        pairs = list(csv.DictReader(f, delimiter="\t"))
    losses = []
    for row in pairs:
        first, second = row["r1"], row["r2"]
        length = int(row["length"])
        for mate, (seq, other) in enumerate(((first, second), (second, first)), 1):
            assert paired_insert_length(seq, other) == length
            single = collector.raw_sequence_view(seq, mate=mate)
            paired = collector.raw_sequence_view(seq, mate=mate, mate_sequence=other)
            assert paired.end == min(length, len(seq))
            assert paired.annotations == single.annotations
            assert collector.raw_sequence_view(seq, mate=mate, mate_sequence="N" * len(other)) == single
            if single.end < paired.end:
                losses.append((row["spot"], mate, paired.end - single.end))
    assert losses == [("@SRR29091014.4787", 1, 11), ("@SRR29091014.19680", 2, 11),
                      ("@SRR29091014.51954", 2, 10)]


def test_mate_overlap_is_unique_exact_and_raw_only():
    from isovar import paired_insert_length

    sequence = BODY * 5
    assert paired_insert_length(sequence, reverse_complement(sequence)) == 60
    assert paired_insert_length(sequence * 2, reverse_complement(sequence)) is None
    assert paired_insert_length("A" * 50, "T" * 50) is None
    assert paired_insert_length(sequence[:49], reverse_complement(sequence[:49])) is None
    assert paired_insert_length(sequence, reverse_complement(sequence[10:])) == 60
    assert paired_insert_length(reverse_complement(sequence[10:]), sequence) == 60
    for options in (dict(mate=0), dict(mate=1, reverse=True), dict(mate=2, soft_clip_bounds=(0, 10)),
                    dict(mate=1, hard_clips=(1, 0))):
        with pytest.raises(ValueError, match="original FASTQ"):
            infer_read_ends(sequence, mate_sequence=sequence, **options)


def test_nextera_xt_truth_panel_explicit_and_auto():
    """#1048: Pinned Illumina Nextera XT (SRR30246354) read-through and negative controls."""
    import csv

    from isovar import (
        BUILTIN_ADAPTER_CATALOGUE,
        SampledRead,
        infer_adapter_profiles_from_reads,
        paired_insert_length,
    )
    from isovar.file_identity import file_sha256

    panel_path = Path(__file__).parent / "data/read_ends/nextera_pairs.tsv"
    assert file_sha256(panel_path) == "bcbeca22f5b2f8f0267b131fd6f2bf1b41cdea5a784bba6754aea6586762482d"
    with panel_path.open() as handle:
        pairs = list(csv.DictReader(handle, delimiter="\t"))
    assert len(pairs) == 60

    sampled = []
    for row in pairs:
        sampled.append(
            SampledRead(
                qname=row["spot"], sequence=row["r1"], mate=1, is_mapped=False, locus_key=f"unmapped:{row['r1'][:20]}"
            )
        )
        sampled.append(
            SampledRead(
                qname=row["spot"], sequence=row["r2"], mate=2, is_mapped=False, locus_key=f"unmapped:{row['r2'][:20]}"
            )
        )
    auto_report = infer_adapter_profiles_from_reads(sampled)
    by_mate = {g.mate: g for g in auto_report.groups}
    assert by_mate[1].status == "supported"
    assert by_mate[2].status == "supported"
    assert [a.name for a in by_mate[1].selected_adapters] == ["illumina_nextera_3p"]
    assert [a.name for a in by_mate[2].selected_adapters] == ["illumina_nextera_3p"]

    explicit_profile = ReadEndProfile(
        "Nextera-XT",
        adapters=tuple(a for a in BUILTIN_ADAPTER_CATALOGUE if a.name == "illumina_nextera_3p"),
    )
    for profile in (explicit_profile, auto_report.read_end_profile):
        collector = ReadCollector(read_end_profile=profile, trim_adapters=True)
        pos = det = exact = over = neg = single_fp = paired_fp = 0
        for row in pairs:
            r1, r2, length = row["r1"], row["r2"], int(row["length"])
            assert paired_insert_length(r1, r2) == length
            for mate, (seq, other) in enumerate(((r1, r2), (r2, r1)), 1):
                single = collector.raw_sequence_view(seq, mate=mate)
                paired = collector.raw_sequence_view(seq, mate=mate, mate_sequence=other)
                if length <= len(seq) - 12:
                    pos += 1
                    det += int(paired.end < len(seq))
                    exact += int(paired.end == length)
                    over += int(paired.end < length)
                    assert single.end == paired.end
                else:
                    neg += 1
                    single_fp += int(single.end < len(seq))
                    paired_fp += int(paired.end < len(seq))
        assert pos == 60 and neg == 60
        assert det == 60 and exact == 60 and over == 0
        assert single_fp == 5 and paired_fp == 0


def test_kapa_hyperprep_truth_panel_explicit_and_auto():
    """#1048: Pinned Illumina KAPA RNA HyperPrep (SRR40335151) read-through and negative controls."""
    import csv

    from isovar import (
        BUILTIN_ADAPTER_CATALOGUE,
        SampledRead,
        infer_adapter_profiles_from_reads,
        paired_insert_length,
    )
    from isovar.file_identity import file_sha256

    panel_path = Path(__file__).parent / "data/read_ends/kapa_pairs.tsv"
    assert file_sha256(panel_path) == "6aadbfea94839174edff6a1477656b8537ab98d05795c6219da343c147eca68b"
    with panel_path.open() as handle:
        pairs = list(csv.DictReader(handle, delimiter="\t"))
    assert len(pairs) == 60

    sampled = []
    for row in pairs:
        sampled.append(
            SampledRead(
                qname=row["spot"], sequence=row["r1"], mate=1, is_mapped=False, locus_key=f"unmapped:{row['r1'][:20]}"
            )
        )
        sampled.append(
            SampledRead(
                qname=row["spot"], sequence=row["r2"], mate=2, is_mapped=False, locus_key=f"unmapped:{row['r2'][:20]}"
            )
        )
    auto_report = infer_adapter_profiles_from_reads(sampled)
    by_mate = {g.mate: g for g in auto_report.groups}
    assert by_mate[1].status == "supported"
    assert by_mate[2].status == "supported"
    assert [a.name for a in by_mate[1].selected_adapters] == ["illumina_truseq_r1_3p"]
    assert [a.name for a in by_mate[2].selected_adapters] == ["illumina_truseq_r2_3p"]

    explicit_profile = ReadEndProfile(
        "KAPA-HyperPrep",
        adapters=tuple(a for a in BUILTIN_ADAPTER_CATALOGUE if a.name.startswith("illumina_truseq_r")),
    )
    for profile in (explicit_profile, auto_report.read_end_profile):
        collector = ReadCollector(read_end_profile=profile, trim_adapters=True)
        pos = det = exact = over = neg = single_fp = paired_fp = 0
        for row in pairs:
            r1, r2, length = row["r1"], row["r2"], int(row["length"])
            assert paired_insert_length(r1, r2) == length
            for mate, (seq, other) in enumerate(((r1, r2), (r2, r1)), 1):
                single = collector.raw_sequence_view(seq, mate=mate)
                paired = collector.raw_sequence_view(seq, mate=mate, mate_sequence=other)
                if length <= len(seq) - 12:
                    pos += 1
                    det += int(paired.end < len(seq))
                    exact += int(paired.end == length)
                    over += int(paired.end < length)
                    assert single.end == paired.end
                else:
                    neg += 1
                    single_fp += int(single.end < len(seq))
                    paired_fp += int(paired.end < len(seq))
        assert pos == 60 and neg == 60
        assert det == 60 and exact == 60 and over == 0
        assert single_fp == 1 and paired_fp == 0


def test_kinnex_v2_mas8_internal_linker_truth_panel():
    """#1048: Real PacBio Kinnex v2 8-fold unsegmented HiFi internal MAS-8 joins vs FLNC ground truth."""
    import gzip

    from isovar import SampledRead, infer_adapter_profiles_from_reads
    from isovar.file_identity import file_sha256

    panel_path = Path(__file__).parent / "data/read_ends/kinnex_v2_mas8.json.gz"
    assert file_sha256(panel_path) == "79384e95a3b0ed7bd728382960effcbf05f4589906c0fe6e5a9c26fb68f5e1f1"
    with gzip.open(panel_path, "rt", encoding="utf-8") as handle:
        panel = json.load(handle)

    mas8 = panel["mas8_primers"]
    arrays = panel["arrays"]
    assert len(arrays) == 20

    # 1. Explicit MAS-8 profile (internal B..H linkers + terminal A/Q adapters)
    adapters = tuple(
        Adapter(
            name=name,
            sequence=seq,
            role="linker",
            placement="internal" if name not in {"A", "Q"} else "terminal",
            end="left" if name == "A" else "right",
            max_error_rate=0.10,
        )
        for name, seq in mas8.items()
    )
    profile = ReadEndProfile("Kinnex-v2-MAS8", adapters=adapters, both_orientations=True)

    joins_total = joins_detected = joins_overtrimmed = flnc_total = flnc_clean = flnc_fp = 0
    for item in arrays:
        hseq = item["sequence"]
        segs = item["flnc_segments"]
        view = infer_read_ends(hseq, profile=profile, trim_adapters=True)
        for prev_seg, next_seg in zip(segs, segs[1:]):
            gap_lo, gap_hi = prev_seg["end"], next_seg["start"]
            assert gap_hi > gap_lo
            joins_total += 1
            in_gap = any(iv[0] >= gap_lo and iv[1] <= gap_hi for iv in view.barrier_intervals)
            joins_detected += int(in_gap)
            if not in_gap and any(iv[0] < gap_hi and iv[1] > gap_lo for iv in view.barrier_intervals):
                joins_overtrimmed += 1
        for seg in segs:
            flnc_total += 1
            p_start, p_end = seg["start"], seg["end"]
            flnc_clean += int(any(lo <= p_start and p_end <= hi for lo, hi in view.usable_intervals))
            flnc_seq = hseq[p_start:p_end]
            if seg["orientation"] == "-":
                flnc_seq = reverse_complement(flnc_seq)
            flnc_view = infer_read_ends(flnc_seq, profile=profile, trim_adapters=True)
            flnc_fp += int(bool(flnc_view.barrier_intervals))

    assert joins_total == 135 and flnc_total == 155
    assert joins_detected == 135
    assert joins_overtrimmed == 0
    assert flnc_clean == 155
    assert flnc_fp == 0

    # 2. Auto-inference on unsegmented HiFi arrays discovers Kinnex 5'/3' primers + MAS-8 A/Q as novel-only
    sampled = [
        SampledRead(qname=item["qname"], sequence=item["sequence"], is_mapped=False, locus_key=f"zmw:{item['zmw']}")
        for item in arrays
    ]
    auto_report = infer_adapter_profiles_from_reads(sampled)
    grp, = auto_report.groups
    assert grp.status == "supported"
    selected_names = {a.name for a in grp.selected_adapters}
    assert selected_names == {"tenx_read1_5p", "pacbio_isoseq_3p"}
    novel_seqs = {cand.sequence for cand in grp.novel_candidates}
    assert any(mas8["A"] in seq or reverse_complement(mas8["A"]) in seq for seq in novel_seqs)
    assert any(mas8["Q"] in seq or reverse_complement(mas8["Q"]) in seq for seq in novel_seqs)


def test_ont_kit14_and_rna004_truth_panels_explicit_and_auto():
    """#1048: Real HG002 ONT SQK-PCS114, SQK-PCB114-24, and SQK-RNA004 panels under explicit and auto profiles."""
    root = Path(__file__).parent / "data/read_ends"
    ont_explicit = ReadEndProfile(
        "ONT-Kit14-cDNA",
        adapters=(
            Adapter("ont_cdna_ssp_5p", "TTTCTGTTGGTGCTGATATTGCT", end="left", min_overlap=10, max_error_rate=0.20, role="primer"),
            Adapter("ont_cdna_vnp_3p", reverse_complement("ACTTGCCTGTCGCTCTATCTTC"), end="right", min_overlap=10, max_error_rate=0.20, role="primer"),
        ),
        both_orientations=True,
    )

    for bam_name in ("ont_pcs114_hg002.bam", "ont_pcb114_hg002.bam"):
        path = root / bam_name
        with pysam.AlignmentFile(path) as bam:
            auto_rc = ReadCollector(read_end_profile="auto").resolve_for_alignment(bam)
        report = auto_rc.adapter_inference_report
        assert report is not None
        assert report.calibration.trim_dark_cycle_poly_g is False
        assert report.calibration.median_read_length >= 1500
        grp, = report.groups
        assert grp.status == "supported"
        assert {a.name for a in grp.selected_adapters} == {"ont_cdna_ssp_5p", "ont_cdna_vnp_3p"}
        # Kit14 flanking/barcode motif is surfaced as labelled-only novel candidate, never auto-trimmed
        assert any("AAGAAAGTTGTCGGTGTCTTTGTG" in c.sequence for c in grp.novel_candidates)

        explicit_rc = ReadCollector(read_end_profile=ont_explicit, trim_adapters=True, trim_poly_a=True)
        explicit_trimmed = auto_trimmed = 0
        with pysam.AlignmentFile(path) as bam:
            for read in bam:
                ev = explicit_rc.read_sequence_view(read)
                av = auto_rc.read_sequence_view(read)
                assert ev.contains_usable_interval(read.query_alignment_start, read.query_alignment_end)
                assert av.contains_usable_interval(read.query_alignment_start, read.query_alignment_end)
                explicit_trimmed += int(ev.start > 0 or ev.end < len(read.query_sequence))
                auto_trimmed += int(av.start > 0 or av.end < len(read.query_sequence))
        assert explicit_trimmed >= 54
        assert auto_trimmed >= 54

    rna004_path = root / "ont_rna004_hg002.bam"
    with pysam.AlignmentFile(rna004_path) as bam:
        rna_auto_rc = ReadCollector(read_end_profile="auto").resolve_for_alignment(bam)
    rna_report = rna_auto_rc.adapter_inference_report
    assert rna_report is not None
    assert rna_report.calibration.trim_dark_cycle_poly_g is False
    assert rna_report.calibration.empirical_error_rate <= 0.04
    rna_grp, = rna_report.groups
    assert rna_grp.status == "no_adapter_detected"
    assert rna_grp.selected_adapters == ()
    assert rna_grp.novel_candidates == ()

    explicit_rna_rc = ReadCollector(read_end_profile=ReadEndProfile("ONT-RNA004", adapters=()), trim_poly_a=True)
    rna_explicit_trimmed = rna_auto_trimmed = rna_body_fp = 0
    with pysam.AlignmentFile(rna004_path) as bam:
        for read in bam:
            ev = explicit_rna_rc.read_sequence_view(read)
            av = rna_auto_rc.read_sequence_view(read)
            assert ev.contains_usable_interval(read.query_alignment_start, read.query_alignment_end)
            assert av.contains_usable_interval(read.query_alignment_start, read.query_alignment_end)
            rna_explicit_trimmed += int(ev.start > 0 or ev.end < len(read.query_sequence))
            rna_auto_trimmed += int(av.start > 0 or av.end < len(read.query_sequence))
            body = read.query_sequence[read.query_alignment_start:read.query_alignment_end]
            auto_prof = rna_auto_rc.profile_for_read_group(read.get_tag("RG") if read.has_tag("RG") else "")
            if auto_prof is not None and infer_read_ends(body, profile=auto_prof, trim_adapters=True).sequence != body:
                rna_body_fp += 1
    assert rna_explicit_trimmed >= 7
    assert rna_auto_trimmed >= 9
    assert rna_body_fp == 0


def test_rejected_terminal_adapter_does_not_mask_outer_polya_tail_1061(tmp_path):
    """#1061: Rejected adapter (genomic conflict or trim_adapters=False) still allows outer soft-clipped poly-A trimming, including with ClipReference."""
    from isovar import ClipReference
    from isovar.file_identity import file_sha256

    # Adapter motif sits inside aligned bases (conflict with soft_clip_bounds), while a 15-bp poly-A tail sits at outer left clip.
    motif = "TTTCTGTTGGTGCTGATATTGCT"
    polya = "A" * 15
    body_left = "CGTACGTACG"
    body_right = "GCTAGCTAGCTAGCTAGC"
    seq = polya + body_left + motif + body_right
    profile = ReadEndProfile(
        "conflict-test",
        adapters=(Adapter("ssp", motif, end="left", min_overlap=12, max_error_rate=0.10, role="primer"),),
    )

    # 1. soft_clip_bounds conflict rejects left adapter -> fallback outer poly-A still trims [0, 15) cleanly.
    view_conflict = infer_read_ends(
        seq,
        profile=profile,
        soft_clip_bounds=(len(polya), len(seq)),
        trim_adapters=True,
        trim_poly_a=True,
    )
    assert (view_conflict.start, view_conflict.end) == (len(polya), len(seq))

    # 2. trim_adapters=False with poly-A at outer end (even without soft_clip_bounds) still trims outer poly-A.
    view_no_adap = infer_read_ends(
        seq,
        profile=profile,
        trim_adapters=False,
        trim_poly_a=True,
    )
    assert view_no_adap.start == len(polya)

    # 3. With ClipReference attached in read_sequence_view_from_alignment: no KeyError on fallback outer poly-A,
    #    and a templated genomic A-run is still protected.
    fasta = tmp_path / "ref.fa"
    contig_seq = ("C" * 100) + ("G" * 50) + body_left + motif + body_right + ("G" * 100)
    fasta.write_text(f">chr1\n{contig_seq}\n")
    pysam.faidx(str(fasta))
    clip_ref = ClipReference(fasta, [polya, motif], name="mini", sha256sum=file_sha256(fasta))
    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": len(contig_seq)}]})
    aln = pysam.AlignedSegment(header)
    aln.query_name = "r1"
    aln.flag = 0
    aln.reference_id = 0
    aln.reference_start = 150
    aln.mapping_quality = 60
    aln.query_sequence = seq
    aln.cigarstring = f"{len(polya)}S{len(seq) - len(polya)}M"
    aln.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
    collector = ReadCollector(read_end_profile=profile, trim_adapters=True, trim_poly_a=True, clip_reference=clip_ref)
    view_with_ref = collector.read_sequence_view(aln)
    assert (view_with_ref.start, view_with_ref.end) == (len(polya), len(seq))
    assert any(a.kind == "poly_a" and a.start == 0 for a in view_with_ref.annotations)
