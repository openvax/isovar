"""Independent reference competition uses unchanged SAM query coordinates."""

from pathlib import Path
from types import SimpleNamespace

import pysam
import pytest

from isovar import Adapter, ClipReference, ReadCollector, ReadEndProfile, clip_queries, screen_terminal_soft_clip
from isovar.dna import reverse_complement_dna
from isovar.file_identity import file_sha256

MOTIF = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
BODY = "GCTACGTCCGCG"
PROFILE = ReadEndProfile("test", adapters=(Adapter("primer", MOTIF),))


def reference(tmp_path, targets, queries, genome=None):
    fasta = tmp_path / "reference.fa"
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in targets.items()))
    pysam.faidx(str(fasta))
    return ClipReference(fasta, queries, name="test.1", sha256sum=file_sha256(fasta), genome=genome)


def alignment(sequence, cigar, reverse=False, start=100):
    header = pysam.AlignmentHeader.from_references(["chr1"], [1000])
    if reverse:
        sequence = reverse_complement_dna(sequence)
    return pysam.AlignedSegment.fromstring(
        f"read\t{16 if reverse else 0}\tchr1\t{start+1}\t60\t{cigar}\t*\t0\t0\t{sequence}\t*", header)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("errors", [0, 1, 2])
def test_terminal_clip_placement_and_unknown_qualities(tmp_path, reverse, errors):
    read = alignment(BODY+MOTIF, "33S12M" if reverse else "12M33S", reverse)
    original = read.to_string()
    base = ReadCollector(read_end_profile=PROFILE, trim_adapters=True)
    assert base.read_sequence_view(read).annotations[0].origin == "reference_unavailable"
    target = "CC"[:errors] + MOTIF[errors:]
    ref = reference(tmp_path, {"partner": BODY+target}, clip_queries([read], base))
    collector = ReadCollector(read_end_profile=PROFILE, trim_adapters=True, clip_reference=ref)
    view = collector.read_sequence_view(read)
    assert view.original_qualities is None and read.to_string() == original
    assert view.annotations[0].origin == ["reference_supported", "alignment_competitor", "no_reference_match"][errors]
    assert len(view.sequence) == (12 if errors == 2 else 45)
    assert collector.sequence_policy_fingerprint != base.sequence_policy_fingerprint
    assert collector.collection_parameters()["clip_reference"]["reference"] == ref.source
    if errors < 2:
        match, = view.genomic_evidence.external_matches
        assert match == (0 if reverse else 12, 33 if reverse else 45, "partner", 12, "-" if reverse else "+", errors)
    if not reverse:
        lo, hi = screen_terminal_soft_clip(BODY+MOTIF, None, 12, 45, side="right", clip_reference=ref)
        assert hi - lo == (0 if errors == 2 else 33)


def test_internal_linker_competition_and_reference_identity(tmp_path):
    profile = ReadEndProfile("linkers", adapters=(Adapter("linker", MOTIF, role="linker", placement="internal"),))
    read = alignment(BODY+MOTIF+BODY, "12M33I12M")
    base = ReadCollector(read_end_profile=profile, trim_adapters=True)
    assert base.read_sequence_view(read).barrier_intervals
    ref = reference(tmp_path, {"partner": "C"+MOTIF[1:]}, clip_queries([read], base))
    protected = ReadCollector(read_end_profile=profile, trim_adapters=True, clip_reference=ref)
    assert not protected.read_sequence_view(read).barrier_intervals
    with pytest.raises(ValueError, match="SHA-256"):
        ClipReference(ref.path, [MOTIF], name="test.1", sha256sum="0"*64)
    ref.path.write_text(">partner\nACTG\n")
    with pytest.raises(ValueError, match="changed"):
        protected.read_sequence_view(read)


@pytest.mark.parametrize("reverse", [False, True])
def test_tail_context_is_placement_specific_and_independent_of_pt(tmp_path, reverse):
    # All three reads have identical SAM sequence. The downstream flanks differ.
    class Annotation:
        reference_name = "GRCh38"

        def transcripts_at_locus(self, contig, position):
            assert contig == "1"
            return [SimpleNamespace(start=20, end=980, strand="-" if reverse else "+")]

    sequence = list("C"*1000)
    starts = [100, 300, 500]
    for start, downstream in zip(starts, ["C"*20, "AAAAAA"+"C"*14, "A"*20]):
        upstream = "C"*15+"AATAAA"+"C"*7+BODY
        context = upstream + downstream
        off = start-20 if reverse else start+len(BODY)-40
        sequence[off:off+60] = reverse_complement_dna(context) if reverse else context
    ref = reference(tmp_path, {"1": "".join(sequence)}, [], Annotation())
    collector = ReadCollector(trim_poly_a=True, clip_reference=ref)
    for start, expected in zip(starts, ["polyadenylation_candidate", "internal_priming_risk", "templated"]):
        read = alignment(BODY+"A"*20, "20S12M" if reverse else "12M20S", reverse, start)
        read.set_tag("pt", -1)
        view = collector.read_sequence_view(read)
        tail, = view.annotations
        assert tail.tail_context == expected
        assert view.upstream_poly_a_status == "estimation_failed"
        assert len(view.sequence) == (32 if expected == "templated" else 12)


def test_real_pacbio_tails_keep_original_queries_on_both_sides(tmp_path):
    source = Path(__file__).parent / "data/real_rna/pacbio_minimap2.sam.gz"
    ref = reference(tmp_path, {"unrelated": BODY}, [])
    collector = ReadCollector(trim_poly_a=True, clip_reference=ref)
    sides = set()
    with pysam.AlignmentFile(source) as bam:
        for read in bam:
            view = collector.read_sequence_view(read)
            assert view.original_sequence == read.query_sequence
            assert view.start <= read.query_alignment_start and view.end >= read.query_alignment_end
            for hit in view.annotations:
                assert hit.tail_context == "reference_unavailable"
                sides.add(hit.side)
    assert sides == {"left", "right"}


def test_checksum_pinned_real_alignment_preservation():
    # Multi-platform alignment preservation check across explicit catalogue,
    # default soft_clips="auto", and read_end_profile="auto" (#838, #1040).
    import csv
    from isovar.adapter_profile_inference import BUILTIN_ADAPTER_CATALOGUE

    root = Path(__file__).parent / "data"
    with (root / "read_ends/regression.tsv").open() as stream:
        panel = list(csv.DictReader(stream, delimiter="\t"))
    challenge = ReadCollector(
        read_end_profile=ReadEndProfile("challenge", adapters=BUILTIN_ADAPTER_CATALOGUE),
        trim_adapters=True,
        trim_poly_a=True,
        soft_clips="auto",
    )
    default_auto = ReadCollector()
    for case in panel:
        path = root / case["file"]
        assert file_sha256(path) == case["sha256"]
        with pysam.AlignmentFile(path) as bam:
            resolved_auto = ReadCollector(read_end_profile="auto").resolve_for_alignment(bam)
        report = resolved_auto.adapter_inference_report
        assert report is not None
        assert ",".join(sorted({g.status for g in report.groups})) == case["auto_profile_status"]
        assert (
            ",".join(sorted({a.name for g in report.groups for a in g.selected_adapters}))
            == case["auto_profile_adapters"]
        )
        assessed = trimmed = conflicts = 0
        default_trimmed = default_conflicts = 0
        auto_trimmed = auto_conflicts = 0
        auto_screened_trimmed = auto_screened_conflicts = 0
        with pysam.AlignmentFile(path) as bam:
            for read in bam:
                if read.is_unmapped or not read.query_sequence:
                    continue
                original = read.to_string()
                view = challenge.read_sequence_view(read)
                lo, hi = default_auto.screened_query_bounds(read)
                auto_view = resolved_auto.read_sequence_view(read)
                alo, ahi = resolved_auto.screened_query_bounds(read)
                assert read.to_string() == original
                assessed += 1
                trimmed += int(
                    view.start > 0 or view.end < len(read.query_sequence) or bool(view.barrier_intervals)
                )
                conflicts += int(
                    not view.contains_usable_interval(read.query_alignment_start, read.query_alignment_end)
                )
                default_trimmed += int(lo > 0 or hi < len(read.query_sequence))
                default_conflicts += int(
                    not (lo <= read.query_alignment_start <= read.query_alignment_end <= hi)
                )
                auto_trimmed += int(
                    auto_view.start > 0
                    or auto_view.end < len(read.query_sequence)
                    or bool(auto_view.barrier_intervals)
                )
                auto_conflicts += int(
                    not auto_view.contains_usable_interval(
                        read.query_alignment_start, read.query_alignment_end
                    )
                )
                auto_screened_trimmed += int(alo > 0 or ahi < len(read.query_sequence))
                auto_screened_conflicts += int(
                    not (alo <= read.query_alignment_start <= read.query_alignment_end <= ahi)
                )
        assert (assessed, trimmed, conflicts) == tuple(
            int(case[field]) for field in ("mapped_queries", "trimmed", "aligned_conflicts")
        )
        assert (default_trimmed, default_conflicts) == (int(case["default_auto_trimmed"]), 0)
        assert (auto_trimmed, auto_conflicts) == (int(case["auto_profile_trimmed"]), 0)
        assert (auto_screened_trimmed, auto_screened_conflicts) == (
            int(case["auto_screened_trimmed"]),
            0,
        )
        assert conflicts == 0


def test_reference_chunk_boundary_and_query_scope(tmp_path):
    # A near hit in the first chunk must not mask the exact, straddling hit.
    first = "C" + MOTIF[1:]
    target = first + "G" * (2**20 - len(first) - 4) + MOTIF
    ref = reference(tmp_path, {"1": target}, [MOTIF])
    assert ref.matches[MOTIF] == ("1", 2**20 - 4, "+", 0)
    collector = ReadCollector(read_end_profile=PROFILE, trim_adapters=True, clip_reference=ref)
    unsearched = alignment(BODY+MOTIF[:8]+"T"+MOTIF[9:], "12M33S")
    hit, = collector.read_sequence_view(unsearched).annotations
    assert hit.origin == "reference_unavailable"


@pytest.mark.parametrize("strand", ["+", "-"])
def test_three_prime_end_after_library_trimming(tmp_path, strand):
    # GRCh38 chr1, contexts ending at 224597152 and 224598772 in COLO829.
    # Use short local coordinates and mirror them to test both strands.
    class Annotation:
        reference_name = "GRCh38"

        def contigs(self):
            return ["1"]

        def transcripts_at_locus(self, contig, position):
            assert contig == "1"
            exons = [SimpleNamespace(start=1, end=30), SimpleNamespace(start=800, end=990)]
            return [SimpleNamespace(strand=strand, exons=exons, start=1, end=990)]

    contexts = [
        "TTGCACTCCAGCCTGGGCAAAAAGAGTGAAGCTCTGTCTCAAAAACAAACAAACAAACAA",
        "ACTGTTAGCATTTTTTAGCAATAAAGTATTTTCAAATTAAGGTTTGTACATTATTATTTT",
    ]
    reverse = strand == "-"
    sequence = list("C" * 1000)
    for start, context in zip([100, 300], contexts):
        offset = start - 20 if reverse else start
        sequence[offset:offset+60] = reverse_complement_dna(context) if reverse else context
    ref = reference(tmp_path, {"chr1": "".join(sequence)}, [], Annotation())
    # A read with no residual tail and no pt tag can end at a priming site.
    read = alignment(contexts[0][:40], "40M", reverse, 100)
    read.flag ^= 16  # SAM orientation need not match transcript strand.
    original = read.to_string()
    site = ref.three_prime_end(read, strand=strand)
    assert site.context == "internal_priming_risk"
    assert site.position == (101 if reverse else 140)
    assert site.intronic and not site.annotated_end
    assert (site.downstream_a_count, site.longest_a_run) == (16, 5)
    assert site.candidate_tail_bases == site.matching_clip_bases == 0
    assert read.to_string() == original
    with pytest.raises(ValueError, match="strand"):
        ref.three_prime_end(read, strand="?")

    read = alignment(contexts[1][:40] + "AAAAAA", "6S40M" if reverse else "40M6S", reverse, 300)
    site = ref.three_prime_end(read, strand=strand)
    assert site.intronic and site.context == "polyadenylation_candidate"
    assert site.signal == "AATAAA" and site.candidate_tail_bases == 6
    assert site.matching_clip_bases == 0
    # A genomic A-run can explain the entire visible clip.
    read = alignment(contexts[0][:40] + "AAAAA", "5S40M" if reverse else "40M5S", reverse, 100)
    site = ref.three_prime_end(read, strand=strand)
    assert site.matching_clip_bases == 5 and site.candidate_tail_bases == 0
    assert site.context == "internal_priming_risk"


def test_three_prime_end_requires_a_known_boundary_and_reference(tmp_path):
    annotation = SimpleNamespace(reference_name="GRCh38", transcripts_at_locus=lambda *args: [])
    ref = reference(tmp_path, {"1": "A" * 1000}, [], annotation)
    for cigar in ("11M1I", "12M2D", "12M1H"):
        site = ref.three_prime_end(alignment(BODY, cigar), strand="+")
        assert site.context == "unassessed" and site.position is None
    site = ref.three_prime_end(alignment(BODY, "12M"), strand="+")
    assert site.context == "unassessed" and site.intronic is None
    site = ref.three_prime_end(alignment(BODY, "12M", start=987), strand="+")
    assert site.context == "reference_unavailable" and site.candidate_tail_bases is None


def test_colo829_short_soft_clipped_tails_do_not_enter_consensus():
    source = Path(__file__).parent / "data/colo829_whole_run/SRR8615617.cnih3_source_candidates.grch38.bam"
    clips = []
    collector = ReadCollector()
    with pysam.AlignmentFile(source) as bam:
        for read in bam:
            if read.reference_end != 224598772:
                continue
            clip = read.query_sequence[read.query_alignment_end:]
            if not clip or clip.strip("A"):
                continue
            assert collector.screened_query_bounds(read) == (0, read.query_alignment_end)
            clips.append(len(clip))
    assert sorted(clips) == [5, 6, 7, 7]


class _PicklableEmptyAnnotation:
    reference_name = "GRCh38"

    def transcripts_at_locus(self, *args):
        return []


def test_clip_reference_reuses_fasta_handle_and_pickles_cleanly_1061(tmp_path):
    """#1061: ClipReference reuses its lazy pysam.FastaFile handle and pickles/unpickles cleanly."""
    import pickle

    ref = reference(tmp_path, {"1": "ACGT" * 250}, [MOTIF], _PicklableEmptyAnnotation())
    read = alignment(BODY, "12M", False, 100)
    site1 = ref.three_prime_end(read, strand="+")
    handle1 = ref._fasta
    assert handle1 is not None and not handle1.closed
    site2 = ref.three_prime_end(read, strand="+")
    assert ref._fasta is handle1
    assert site1 == site2

    restored = pickle.loads(pickle.dumps(ref))
    assert restored._fasta is None
    assert restored.three_prime_end(read, strand="+") == site1
    ref.close()
    restored.close()
