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
    # Catalogue challenge only. Known alignments are not kit truth labels.
    import csv
    from isovar.adapter_profile_inference import BUILTIN_ADAPTER_CATALOGUE

    root = Path(__file__).parent / "data"
    with (root / "read_ends/regression.tsv").open() as stream:
        panel = list(csv.DictReader(stream, delimiter="\t"))
    collector = ReadCollector(read_end_profile=ReadEndProfile("challenge", adapters=BUILTIN_ADAPTER_CATALOGUE),
                              trim_adapters=True, trim_poly_a=True, soft_clip_policy="screened")
    for case in panel:
        path = root / case["file"]
        assert file_sha256(path) == case["sha256"]
        assessed = trimmed = conflicts = 0
        with pysam.AlignmentFile(path) as bam:
            for read in bam:
                if read.is_unmapped or not read.query_sequence:
                    continue
                original = read.to_string()
                view = collector.read_sequence_view(read)
                assert read.to_string() == original
                assessed += 1
                trimmed += int(view.start > 0 or view.end < len(read.query_sequence) or bool(view.barrier_intervals))
                conflicts += int(not view.contains_usable_interval(read.query_alignment_start, read.query_alignment_end))
        assert (assessed, trimmed, conflicts) == tuple(
            int(case[field]) for field in ("mapped_queries", "trimmed", "aligned_conflicts"))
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
