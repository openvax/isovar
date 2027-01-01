"""#305/#306: RNA paths, frames and event linkage for a nominated SV, from BAM records.

Synthetic cases place reads on explicit transcript models; no genome sequence
is needed because reconstruction never reads reference bases. Real cases use
the pinned, unchanged original records of the fusion corpora.
"""
import gzip
import json
import random
import time
from dataclasses import replace
from pathlib import Path

import pysam
import pytest

from isovar import reconstruct_sv_rna
from tests import sid_data
from isovar.cli import commands
from isovar.dna import reverse_complement_dna as reverse_complement
from isovar.fusion import (
    FusionBreakpoint,
    FusionReference,
    fusion_from_dict,
    reconstruct_fusion,
)
from isovar.read_collector import ReadCollector
from isovar.read_end_inference import Adapter, ReadEndProfile
from isovar.rna_observation import ObservationIndex, RnaObservation
from isovar.rna_path_assembly import extend_path_both_directions
from tests.sid_data import restore_records
from isovar.sv_rna import sv_rna_input_from_dict
from tests.data.osteosarc.expansion.references import translate
from tests.testing_helpers import complete_umis, fusion_input

HEADER = pysam.AlignmentHeader.from_dict(dict(
    SQ=[dict(SN="1", LN=20000), dict(SN="2", LN=20000)], RG=[dict(ID="a"), dict(ID="b")]))
STOPS = {"TAA", "TAG", "TGA"}
FUSIONS = Path(__file__).parent / "data/fusions"


def antisense(sequence, placements):
    return reverse_complement(sequence), [(c, p, "-" if s == "+" else "+") for c, p, s in reversed(placements)]


def record(name, contig, start, cigar, sequence, flag=0, group="a", qualities=True, mapq=60):
    read = pysam.AlignedSegment(HEADER)
    read.query_name = name
    read.reference_id = HEADER.get_tid(contig)
    read.reference_start = start
    read.cigarstring = cigar
    read.flag = flag
    read.query_sequence = sequence
    read.query_qualities = [30] * len(sequence) if qualities else None
    read.mapping_quality = mapq
    read.set_tag("RG", group)
    return read


def link(records):
    for read in records:
        read.set_tag("SA", "".join("%s,%d,%s,%s,%d,0;" % (
            other.reference_name, other.reference_start + 1, "-" if other.is_reverse else "+",
            other.cigarstring.replace("H", "S"), other.mapping_quality) for other in records if other is not read))
    return records


def aligned(name, sequence, placements, flag=0, group="a", qualities=True):
    """Records for one segment: a primary and hard-clipped supplementary pieces."""
    pieces = []
    for q, (contig, position, strand) in enumerate(placements):
        if pieces and pieces[-1][0] == (contig, strand):
            pieces[-1][1].append((q, position))
        else:
            pieces.append(((contig, strand), [(q, position)]))
    primary = max(range(len(pieces)), key=lambda k: len(pieces[k][1]))
    n, records = len(sequence), []
    for k, ((contig, strand), bases) in enumerate(pieces):
        q0, q1 = bases[0][0], bases[-1][0] + 1
        reverse = strand == "-"
        genomic = sorted(p for _, p in bases)
        operations = []
        for previous, position in zip([None] + genomic, genomic):
            if previous is not None and position > previous + 1:
                operations.append([position - previous - 1, "N"])
            if operations and operations[-1][1] == "M" and previous == position - 1:
                operations[-1][0] += 1
            else:
                operations.append([1, "M"])
        left, right = (n - q1, q0) if reverse else (q0, n - q1)
        clip = "S" if k == primary else "H"
        cigar = "".join("%d%s" % tuple(op) for op in
                        ([[left, clip]] if left else []) + operations + ([[right, clip]] if right else []))
        stored = reverse_complement(sequence) if reverse else sequence
        if k != primary:
            stored = stored[left:n - right]
        records.append(record(name, contig, genomic[0], cigar, stored,
                              flag | (16 if reverse else 0) | (0 if k == primary else 2048), group, qualities))
    return link(records) if len(records) > 1 else records


def write_bam(path, records, header=HEADER):
    unsorted = str(path) + ".unsorted"
    with pysam.AlignmentFile(unsorted, "wb", header=header) as out:
        for read in records:
            out.write(read)
    pysam.sort("-o", str(path), unsorted)
    pysam.index(str(path))
    return path


class Scenario:
    """Donor D-201 (chr 1, +) exons 1-2 spliced to acceptor A-201 (chr 2) exons 2-3."""

    def __init__(self, acceptor_strand="+", seed=0):
        self.rng = random.Random(seed)
        self.donor_ref, self.donor_positions = self.gene(
            "D-201", "1", "+", [(1000, 1100), (2000, 2150), (3000, 3300)], 20, 150)
        exons = [(5000, 5100), (6000, 6300), (7000, 7400)] if acceptor_strand == "+" else [
            (5000, 5400), (6000, 6300), (7000, 7100)]
        self.acceptor_ref, self.acceptor_positions = self.gene("A-201", "2", acceptor_strand, exons, 30, 200)
        self.sequence = self.donor_ref.sequence[:250] + self.acceptor_ref.sequence[100:]
        self.positions = self.donor_positions[:250] + self.acceptor_positions[100:]
        # DNA breakpoints in donor intron 2 and acceptor intron 1: splicing
        # removes both from the RNA.
        self.donor = FusionBreakpoint("1", 2500, "+")
        self.acceptor = FusionBreakpoint("2", 5500, "+") if acceptor_strand == "+" else FusionBreakpoint("2", 6500, "-")
        # The literal adjacency at the RNA junction.
        self.exact = (FusionBreakpoint("1", 2150, "+"),
                      FusionBreakpoint("2", 6000, "+") if acceptor_strand == "+" else FusionBreakpoint("2", 6300, "-"))

    def random(self, n):
        return "".join(self.rng.choice("ACGT") for _ in range(n))

    def gene(self, name, contig, strand, exons, cds_start, codons):
        coding = "ATG"
        while len(coding) < 3 * codons + 3:
            codon = self.random(3)
            coding += "" if codon in STOPS else codon
        sequence = self.random(cds_start) + coding + "TAA"
        sequence += self.random(sum(b - a for a, b in exons) - len(sequence))
        positions = [(contig, p, strand) for a, b in exons for p in range(a, b)]
        positions = positions[::-1] if strand == "-" else positions
        return FusionReference(name, "test", "synthetic 1", contig, strand, exons, sequence,
                               cds_start, cds_start + len(coding) + 3), positions

    def tile(self, prefix, sequence, positions, length=100, step=10, errors=None, **kwargs):
        """Alternate sense/antisense reads, as from an unstranded library."""
        records = []
        for i, s in enumerate(range(0, len(sequence) - length + 1, step)):
            read = sequence[s:s + length]
            if errors is not None:
                rng, rate = errors
                read = "".join(rng.choice([b for b in "ACGT" if b != x]) if rng.random() < rate else x for x in read)
            read = (read, positions[s:s + length])
            records += aligned("%s%d" % (prefix, i), *(antisense(*read) if i % 2 else read), **kwargs)
        return records

    def reads(self, **kwargs):
        return (self.tile("f", self.sequence, self.positions, **kwargs)
                + self.tile("d", self.donor_ref.sequence, self.donor_positions, step=13)
                + self.tile("a", self.acceptor_ref.sequence, self.acceptor_positions, step=17))

    def run(self, bam, donor=None, acceptor=None, references=None, regions=(), **kwargs):
        with pysam.AlignmentFile(str(bam)) as alignments:
            return reconstruct_sv_rna(
                alignments, event_id="D--A", reference_name="test", donor=donor or self.donor,
                acceptor=acceptor or self.acceptor, regions=regions,
                references=references or [self.donor_ref, self.acceptor_ref], sample_id="sample",
                source=str(bam), event_provenance=dict(caller="synthetic DNA call"), **kwargs)


def spanning(result, relation=None):
    return [j for p in result["paths"] for j in p["junctions"] if relation in (None, j["relation"])]


@pytest.mark.parametrize("deletion", [1, 3])
def test_ordinary_splicing_and_indels_do_not_support_a_duplication(tmp_path, deletion):
    s = Scenario()
    original = s.donor_ref.sequence
    sequence = original[:150] + original[150 + deletion:]
    reads = s.tile("ordinary", original, s.donor_positions)
    reads.append(record("indel", "1", 1000, f"100M900N50M{deletion}D{100-deletion}M850N300M", sequence))
    result = s.run(write_bam(tmp_path / "ordinary.bam", reads),
                   donor=FusionBreakpoint("1", 3200, "+"), acceptor=FusionBreakpoint("1", 1050, "+"),
                   references=[s.donor_ref])
    assert not result["paths"]
    assert not result["competing_annotated_junctions"]


def test_a_small_deletion_at_its_nominated_breakpoints_remains_event_evidence(tmp_path):
    s = Scenario()
    sequence = s.donor_ref.sequence[:50] + s.donor_ref.sequence[53:100]
    read = record("deletion", "1", 1000, "50M3D47M", sequence)
    result = s.run(write_bam(tmp_path / "deletion.bam", [read]),
                   donor=FusionBreakpoint("1", 1050, "+"), acceptor=FusionBreakpoint("1", 1053, "+"),
                   references=[s.donor_ref])
    assert result["status"] == "event_linked_candidates"
    assert any(j["kinds"] == ["D"] for j in spanning(result, "breakpoint_junction"))


@pytest.mark.parametrize("acceptor_strand", ["+", "-"])
def test_reordered_contigs_preserve_reconstruction_and_witnesses(tmp_path, acceptor_strand):
    scenario = Scenario(acceptor_strand)
    reads = scenario.reads()
    path = tmp_path / "rna.bam"
    original = scenario.run(write_bam(path, reads))
    assert original["paths"] and original["status"] == "event_linked_candidates"
    header = HEADER.to_dict()
    header["SQ"].reverse()
    reordered = pysam.AlignmentHeader.from_dict(header)
    remapped = [pysam.AlignedSegment.fromstring(read.to_string(), reordered) for read in reads]
    # Re-encode the records by contig name: changing SQ order without
    # remapping BAM reference IDs would change the alignments themselves.
    assert reads[0].reference_id != remapped[0].reference_id
    result = scenario.run(write_bam(path, remapped, header=reordered))
    assert result == original


@pytest.mark.parametrize("acceptor_strand", ["+", "-"])
def test_spliced_fusion_is_reconstructed_and_translated_in_the_donor_frame(tmp_path, acceptor_strand):
    s = Scenario(acceptor_strand)
    result = s.run(write_bam(tmp_path / "rna.bam", s.reads()))
    assert result["status"] == "event_linked_candidates" and not result["limitations"]
    path, = result["paths"]
    assert path["sequence"] == s.sequence  # Assembled through overlaps, no reference padding.
    assert path["unplaced_intervals"] == []
    junction, = path["junctions"]
    assert junction["query_interval"] == [250, 250] and junction["kinds"] == ["split"]
    assert junction["relation"] == path["event_linkage"]["status"] == "event_compatible_junction"
    assert junction["breakpoint_assignment"] == [350, 500 if acceptor_strand == "+" else 200]
    assert not junction["annotated"] and not junction["forward_splice_geometry"]
    starts = range(0, len(s.sequence) - 99, 10)
    assert junction["direct_support"]["fragments"] == sum(a <= 249 and 250 < a + 100 for a in starts)
    assert not path["event_linkage"]["somatic_causation_proven"]

    assert path["frame_status"] == "translated"
    translation, = path["translations"]
    expected, stop = translate(s.sequence[20:], annotated_start=True)  # Independent NCBI table 1.
    assert (translation["amino_acids"], translation["ends_with_stop_codon"]) == (expected, stop)
    assert translation["translation_start"] == 20 and translation["transcript_ids"] == ["D-201"]
    evidence, = translation["frame_evidence"]
    assert evidence["complete_5prime"] and not evidence["upstream_frame_assumed"]
    assert evidence["departure"] == 250 and evidence["departure_relation"] == "event_compatible_junction"
    assert path["reference_readings"] == ["A-201"]  # The acceptor's own frame is not a novel protein.
    reference_proteins = [translate(r.sequence[r.cds_start:], annotated_start=True)[0]
                          for r in (s.donor_ref, s.acceptor_ref)]
    junction_codon = (250 - 20) // 3
    for peptide in translation["candidate_peptides"]:
        a, b = peptide["protein_interval"]
        assert expected[a:b] == peptide["sequence"] and b > junction_codon
        assert not any(peptide["sequence"] in protein for protein in reference_proteins)
    assert any(a <= junction_codon < b for a, b in (p["protein_interval"] for p in translation["candidate_peptides"]))


@pytest.mark.parametrize("acceptor_strand", ["+", "-"])
@pytest.mark.parametrize("terminal_hard_clips", [False, True])
def test_exon_clipped_cloud_assembles_a_distant_intronic_fusion(
        tmp_path, acceptor_strand, terminal_hard_clips):
    """Two read clouds can bridge an intronic fusion or inversion by sequence."""
    s = Scenario(acceptor_strand)
    clipped = s.sequence[220:280]
    cigar = "5H30M30S5H" if terminal_hard_clips else "30M30S"
    reads = [record(name, "1", 2120, cigar, clipped, mapq=60)
             for name in ("clip1", "clip2")]
    reads += aligned("donor", s.sequence[160:250], s.positions[160:250])
    partner = aligned("partner", s.sequence[250:350], s.positions[250:350])
    partner[0].mapping_quality = 1  # Placement uncertainty is retained for SV assembly.
    reads += partner
    bam = write_bam(tmp_path / "exon-clips.bam", reads)
    collector = ReadCollector(min_mapping_quality=0, soft_clips="raw")
    without = s.run(bam, read_collector=collector, include_regional_candidates=False)
    assert not without["paths"]
    result = s.run(bam, read_collector=collector, include_regional_candidates=False,
                   exon_anchored_clips=True)
    assert result["status"] == "event_linked_candidates"
    assert result["parameters"]["exon_anchored_clips"]
    assert any(p["sequence"] == s.sequence[160:350] for p in result["paths"])
    path = next(p for p in result["paths"] if p["sequence"] == s.sequence[160:350])
    assert path["frame_status"] == "translated"
    assert any("event_compatible_junction" in t["departure_relations"] for t in path["translations"])
    assert any(j["relation"] == "event_compatible_junction" and j["direct_support"]["fragments"] == 0
               for j in path["junctions"])
    assert path["sequence_evidence"]["voting_support"]["fragments"] >= 3


def test_two_exon_clips_bridge_an_unplaced_inserted_or_cryptic_exon(tmp_path):
    """An observed inserted sequence can join read clouds with no shared locus."""
    s = Scenario()
    inserted = "GCC" * 10
    reads = [record(name, "1", 2120, "30M30S", s.sequence[220:250] + inserted)
             for name in ("donor-clip-1", "donor-clip-2")]
    reads += [record(name, "2", 6000, "30S30M", inserted + s.sequence[250:280])
              for name in ("acceptor-clip-1", "acceptor-clip-2")]
    reads += aligned("donor", s.sequence[160:250], s.positions[160:250])
    reads += aligned("acceptor", s.sequence[250:350], s.positions[250:350])
    result = s.run(write_bam(tmp_path / "inserted-clouds.bam", reads),
                   read_collector=ReadCollector(min_mapping_quality=0,
                                                soft_clips="raw"),
                   include_regional_candidates=False, exon_anchored_clips=True)
    assert result["status"] == "event_linked_candidates"
    path, = result["paths"]
    assert path["sequence"] == s.sequence[160:250] + inserted + s.sequence[250:350]
    assert path["frame_status"] == "translated"
    junction, = path["junctions"]
    assert junction["unplaced_bases"] == inserted
    assert junction["direct_support"]["fragments"] == 0


def test_exon_clips_bridge_a_placed_cryptic_exon_without_reference_padding(tmp_path):
    s = Scenario()
    cryptic = s.random(30)
    donor = s.donor_ref.sequence[220:250]
    acceptor = s.acceptor_ref.sequence[100:130]
    reads = [record(name, "1", 2120, "30M30S", donor + cryptic)
             for name in ("donor-clip-1", "donor-clip-2")]
    reads += [record(name, "2", 6000, "30S30M", cryptic + acceptor)
              for name in ("acceptor-clip-1", "acceptor-clip-2")]
    reads += [record("cryptic", "1", 2300, "20S30M20S",
                     donor[-20:] + cryptic + acceptor[:20])]
    result = s.run(write_bam(tmp_path / "cryptic-exon.bam", reads),
                   read_collector=ReadCollector(min_mapping_quality=0,
                                                soft_clips="raw"),
                   include_regional_candidates=False, exon_anchored_clips=True)
    path = next(path for path in result["paths"]
                if path["sequence"] == donor + cryptic + acceptor)
    assert any(block["contig"] == "1" and block["reference_start"] == 2300
               and block["reference_end"] == 2330 for block in path["blocks"])
    assert not path["event_linkage"]["somatic_causation_proven"]


def test_exon_clipped_mode_retains_a_tandem_exon_duplication_join(tmp_path):
    """A repeated reference placement can support a local join, not copy count."""
    s = Scenario()
    sequence = s.donor_ref.sequence[200:250] + s.donor_ref.sequence[100:150]
    reads = []
    for name in ("dup1", "dup2"):
        pieces = [record(name, "1", 2100, "50M50S", sequence),
                  record(name, "1", 2000, "50H50M", sequence[50:], flag=2048)]
        reads.extend(link(pieces))
    result = s.run(write_bam(tmp_path / "tandem-dup.bam", reads),
                   donor=FusionBreakpoint("1", 2150, "+"),
                   acceptor=FusionBreakpoint("1", 2000, "+"),
                   references=[s.donor_ref],
                   read_collector=ReadCollector(min_mapping_quality=0,
                                                soft_clips="raw"),
                   include_regional_candidates=False, exon_anchored_clips=True)
    assert result["status"] == "event_linked_candidates"
    assert any(path["sequence"] == sequence for path in result["paths"])
    joins = spanning(result, "breakpoint_junction")
    assert joins and max(j["direct_support"]["fragments"] for j in joins) == 2
    assert not any(t["translation_observed"] for path in result["paths"]
                   for t in path["translations"])


def test_exon_clipped_ordinary_splice_does_not_become_an_sv_protein(tmp_path):
    s = Scenario()
    reads = [record(name, "1", 2120, "30M30S", s.donor_ref.sequence[220:280])
             for name in ("clip1", "clip2")]
    reads += aligned("donor", s.donor_ref.sequence[160:250], s.donor_positions[160:250])
    reads += aligned("ordinary", s.donor_ref.sequence[250:350], s.donor_positions[250:350])
    result = s.run(write_bam(tmp_path / "ordinary.bam", reads),
                   read_collector=ReadCollector(min_mapping_quality=0, soft_clips="raw"),
                   include_regional_candidates=False, exon_anchored_clips=True)
    assert result["status"] != "event_linked_candidates"
    assert not any(p["translations"] for p in result["paths"])
    assert any(p["sequence"] == s.donor_ref.sequence[160:350] for p in result["paths"])


def test_sequence_bridge_keeps_repeated_partner_placements_separate():
    sequence = "C" * 20 + "A" * 20
    positions = tuple(("1", q, "+") for q in range(20)) + (None,) * 20
    observations = [RnaObservation(
        key=name, identity=("rg", name, 0), records=(name,), sequence="A" * 20 + "T" * 10,
        positions=tuple((contig, q, "+") for q in range(30)), breaks=(),
        reverse_complement=False, query_interval=(0, 30),
        missing_qualities=False, secondary=False)
        for name, contig in (("a", "2"), ("b", "3"))]
    index = ObservationIndex(observations)
    index.sequence_overlaps = True
    paths = list(extend_path_both_directions(sequence, positions, index, 20, (2, 0.1, 0.5), 8, [], set()))
    assert len(paths) == 2
    assert {path[1][20][0] for path in paths} == {"2", "3"}
    assert all(path[0] == sequence + "T" * 10 for path in paths)


def test_exon_clips_require_models_and_soft_clips(tmp_path):
    s = Scenario()
    bam = write_bam(tmp_path / "empty.bam", [])
    with pytest.raises(ValueError, match="reference models and soft_clips"):
        with pysam.AlignmentFile(str(bam)) as alignments:
            reconstruct_sv_rna(
                alignments, event_id="D--A", reference_name="test", donor=s.donor,
                acceptor=s.acceptor, regions=[], references=[], sample_id="sample",
                source=str(bam), event_provenance={"caller": "synthetic"},
                read_collector=ReadCollector(soft_clips="raw"),
                exon_anchored_clips=True)
    with pytest.raises(ValueError, match="reference models and soft_clips"):
        s.run(bam, exon_anchored_clips=True, read_collector=ReadCollector(soft_clips="none"))
    # Default soft_clips="auto" and explicit "raw" both allow exon-anchored clips.
    auto_res = s.run(bam, exon_anchored_clips=True)
    assert auto_res["status"] == "no_candidate_paths"
    dense = s.run(bam, exon_anchored_clips=True, dense_support=True,
                  read_collector=ReadCollector(soft_clips="raw"))
    assert dense['status'] == 'no_candidate_paths'


@pytest.mark.parametrize("gene,call,donor,acceptor,expected", [
    ("SUGT1", "chr13_52688329_chr13_60966095_+-", ("chr13", 52688329, "+"),
     ("chr13", 60966095, "+"), 3),
    ("PKNOX1", "chr21_42975947_chr21_43035721_-+", ("chr21", 43035721, "+"),
     ("chr21", 42975947, "+"), 2),
    ("HNRNPK", "chr9_83969153_chr9_84015113_-+", ("chr9", 83969153, "-"),
     ("chr9", 84015113, "-"), 7),
])
def test_exon_clip_search_replays_hcc1395_original_sv_reads(gene, call, donor, acceptor, expected):
    """Original read support does not imply a coding protein across the SV."""
    root = Path(__file__).parent / "data/hcc1395_sv_junction"
    models = json.loads(gzip.open(root / "ensembl87_models.json.gz", "rt").read())["models"]
    references = [FusionReference(**row) for row in models[gene]]
    bam = root / "SRR23456709.sv_candidates.grch38.bam"
    with pysam.AlignmentFile(str(bam)) as alignments:
        result = reconstruct_sv_rna(
            alignments, event_id=call, reference_name="GRCh38", sample_id="HCC1395",
            source="SRA:SRR23456709", donor=FusionBreakpoint(*donor),
            acceptor=FusionBreakpoint(*acceptor), regions=[], references=references,
            event_provenance={"call_set": "Talsania_2022_S4", "dna_call_id": call},
            read_collector=ReadCollector(min_mapping_quality=20, soft_clips="raw"),
            max_records=5000, max_queries=100, max_paths=20,
            include_regional_candidates=False, exon_anchored_clips=True)
    junctions = [j for path in result["paths"] for j in path["junctions"]
                 if j["relation"] == "breakpoint_junction"]
    assert max(j["direct_support"]["fragments"] for j in junctions) == expected
    assert result["parameters"]["exon_anchored_clips"]
    if gene != "PKNOX1":
        assert any(seed["relation"] == "exon_anchored_clip_partner_unplaced" for seed in result["seeds"])
    assert not any(set(translation["departure_relations"]) &
                   {"breakpoint_junction", "event_compatible_junction"}
                   for path in result["paths"] for translation in path["translations"])


def test_exact_breakpoint_and_observed_junction_homology(tmp_path):
    s = Scenario()
    read = s.sequence[200:300]  # Junction after read base 49.
    records = []
    for name in ("h1", "h2"):
        # Both pieces align read bases 47-49: donor 2147-2149 and acceptor 5997-5999.
        records += link([record(name, "1", 2100, "50M50S", read),
                         record(name, "2", 5997, "47H53M", read[47:], 2048)])
    bam = write_bam(tmp_path / "rna.bam", records)
    for donor, acceptor, expected in [
            (2150, 6000, ("breakpoint_junction", [3, 0])), (2147, 5997, ("breakpoint_junction", [0, 3])),
            (2151, 6000, ("event_compatible_junction", [4, 0]))]:
        result = s.run(bam, FusionBreakpoint("1", donor, "+"), FusionBreakpoint("2", acceptor, "+"))
        path, = result["paths"]
        junction, = path["junctions"]
        assert path["sequence"] == read and junction["query_interval"] == [47, 50]
        assert junction["unplaced_bases"] == read[47:50]  # Placed twice, so by neither piece.
        assert (junction["relation"], junction["breakpoint_assignment"]) == expected
        assert junction["direct_support"]["fragments"] == 2


def test_one_read_is_enough_to_report_an_event_junction(tmp_path):
    s = Scenario()
    records = aligned("only", s.sequence[200:300], s.positions[200:300])
    variant = s.sequence[200:249] + ("A" if s.sequence[249] != "A" else "C") + s.sequence[250:300]
    records += aligned("other", variant, s.positions[200:300])  # A base variant at the junction.
    result = s.run(write_bam(tmp_path / "rna.bam", records), *s.exact)
    assert sorted(p["sequence"] for p in result["paths"]) == sorted([s.sequence[200:300], variant])
    # Both reads make the breakpoint join; a base elsewhere does not split its support.
    assert all(p["junctions"][0]["direct_support"]["fragments"] == 2 for p in result["paths"])
    assert all(p["junctions"][0]["path_support"]["windows"]["junction"]["fragments"] == 1
               for p in result["paths"])
    assert not any(seed.get("minor_variant_of_seeded_junction") for seed in result["seeds"])
    # Against twenty reads, the single-read variant of the same join is pruned.
    records += [r for i in range(20) for r in aligned("m%d" % i, s.sequence[200:300], s.positions[200:300])]
    result = s.run(write_bam(tmp_path / "many.bam", records), *s.exact)
    assert [p["sequence"] for p in result["paths"]] == [s.sequence[200:300]]
    assert [seed.get("minor_variant_of_seeded_junction", False) for seed in result["seeds"]] == [False, True]


def test_sa_tag_without_its_observed_record_creates_no_junction(tmp_path):
    s = Scenario()
    primaries = [r for r in s.tile("f", s.sequence, s.positions) if not r.is_supplementary]
    bam = write_bam(tmp_path / "rna.bam", primaries)
    result = s.run(bam)
    assert result["status"] == "no_candidate_paths" and result["paths"] == []
    assert result["read_path_notes"]["SA_declared_piece_not_linked"] > 0
    # A soft clip at the nominated breakpoint is unplaced sequence, not a partner.
    # Default soft_clips="auto" retains the biological clip; "none" excludes it.
    assert s.run(bam, *s.exact, read_collector=ReadCollector(soft_clips="none"))["paths"] == []
    result = s.run(bam, *s.exact)
    assert result["status"] == "event_linked_candidates"
    assert {p["event_linkage"]["status"] for p in result["paths"]} == {"breakpoint_clip_partner_unplaced"}
    path, = [p for p in result["paths"] if p["junctions"][0]["left"]]
    junction, = path["junctions"]
    assert junction["right"] is None and junction["left"] == ["1", 2149, "+"]
    assert [path["unplaced_intervals"][-1][1]] == [len(path["sequence"])]
    assert path["blocks"][-1]["contig"] == "1"  # No acceptor mapping is invented.
    translation, = path["translations"]
    assert translation["amino_acids"] in translate(s.sequence[20:], annotated_start=True)[0]


@pytest.mark.parametrize("side", ["donor", "acceptor"])
@pytest.mark.parametrize("flag", [0, 16])
def test_breakpoint_soft_clips_inside_terminal_hard_clips(tmp_path, side, flag):
    s = Scenario()
    if side == "donor":
        sequence = s.sequence[200:250] + "T" * 20
        read = record("clip", "1", 2100, "50M20S10H", sequence, flag)
    else:
        sequence = "T" * 20 + s.sequence[250:300]
        read = record("clip", "2", 6000, "10H20S50M", sequence, flag)
    bam = write_bam(tmp_path / "clip.bam", [read])
    assert s.run(bam, *s.exact)["paths"] == []
    assert s.run(bam, *s.exact, read_collector=ReadCollector(soft_clips="none"))["paths"] == []
    assert s.run(bam, *s.exact, read_collector=ReadCollector(soft_clips="raw"))["paths"] == []
    result = s.run(bam, *s.exact, read_collector=ReadCollector(soft_clips="raw", trim_poly_a=False))
    path, = result["paths"]
    assert path["sequence"] == sequence
    junction, = path["junctions"]
    assert junction["relation"] == "breakpoint_clip_partner_unplaced"
    assert junction["direct_support"]["fragments"] == 1
    assert junction["right" if side == "donor" else "left"] is None


def junction_reads(s, step=10, length=100):
    return ["f%d" % i for i, a in enumerate(range(0, len(s.sequence) - length + 1, step))
            if a < s.junction <= a + length - 1]


def test_distant_pieces_and_mates_are_retrieved_but_mates_are_not_joined(tmp_path):
    s = Scenario()
    s.junction = 250
    first = aligned("pair", s.sequence[100:200], s.positions[100:200], flag=1 | 64)
    second = aligned("pair", *antisense(s.sequence[300:400], s.positions[300:400]), flag=1 | 128)
    for read, mate in ((first[0], second[0]), (second[0], first[0])):
        read.next_reference_id, read.next_reference_start = mate.reference_id, mate.reference_start
    bam = write_bam(tmp_path / "rna.bam", first + second + s.tile("f", s.sequence, s.positions))
    # Only donor exons and a narrow breakpoint window are searched: partner
    # records are reached only through observed SA and mate locations.
    result = s.run(bam, references=[s.donor_ref], breakpoint_window=10)
    hops = result["acquisition"]["hop_queries"]
    assert hops and all(h["fetched"] and h["contig"] == "2" for h in hops)
    path, = result["paths"]
    # The retrieved mate overlaps junction reads, so it extends the path to its
    # own end; nothing past it was retrieved. Alone, the pair bridges nothing.
    assert path["sequence"] == s.sequence[:400] and path["blocks"][-1]["contig"] == "2"
    direct = {result["original_records"][rid].split("\t")[0] for key in path["junctions"][0]["direct_observations"]
              for rid in result["observations"][key]["records"]}
    assert direct == set(junction_reads(s))  # The discordant pair is not junction evidence.
    alone = s.run(write_bam(tmp_path / "pair.bam", first + second), references=[s.donor_ref], breakpoint_window=10)
    assert alone["acquisition"]["records"] == 2 and alone["paths"] == []


def test_alternative_placements_and_duplicate_records_add_no_support(tmp_path):
    s = Scenario()
    s.junction = 250
    reads = s.tile("f", s.sequence, s.positions)
    baseline = s.run(write_bam(tmp_path / "base.bam", reads))
    junction, = spanning(baseline)
    assert junction["direct_support"]["fragments"] == len(junction_reads(s))
    primaries = {r.query_name: r for r in reads if not r.is_supplementary}
    # Secondary placements elsewhere are other hypotheses for those segments,
    # never additional supporting pieces.
    secondary = [record(name, "2", 4600, "100M", primaries[name].get_forward_sequence(), 256)
                 for name in junction_reads(s)[:2]]
    other_group = [r.__copy__() for r in reads if r.query_name in junction_reads(s)[:3]]
    for read in other_group:
        read.set_tag("RG", "b")  # The same QNAME in another read group is another fragment.
    result = s.run(write_bam(tmp_path / "alt.bam", reads + reads[:6] + secondary + other_group))
    path, = result["paths"]
    assert path["sequence"] == baseline["paths"][0]["sequence"]
    assert path["junctions"][0]["direct_support"]["fragments"] == junction["direct_support"]["fragments"] + 3
    assert path["sequence_evidence"]["secondary_reads"] == 0
    dropped = s.run(write_bam(tmp_path / "drop.bam", reads + secondary),
                    read_collector=ReadCollector(use_secondary_alignments=False))
    assert dropped["excluded_records"] == {"secondary": 2}
    assert dropped["paths"][0]["sequence"] == path["sequence"]


def test_missing_qualities_are_kept_unless_policy_requires_them(tmp_path):
    s = Scenario()
    bam = write_bam(tmp_path / "rna.bam", s.tile("f", s.sequence, s.positions, qualities=False))
    result = s.run(bam)
    path, = result["paths"]
    assert path["sequence"] == s.sequence and path["sequence_evidence"]["missing_quality_reads"] > 0
    assert all(o["missing_qualities"] for o in result["observations"].values())
    strict = s.run(bam, read_collector=ReadCollector(use_reads_without_base_qualities=False))
    assert strict["paths"] == [] and set(strict["excluded_records"]) == {"qualities_unavailable"}


def test_assembly_extends_beyond_junction_reads_only_when_enabled(tmp_path):
    s = Scenario()
    bam = write_bam(tmp_path / "rna.bam", s.tile("f", s.sequence, s.positions, step=40))
    assembled, = s.run(bam)["paths"]
    direct, = s.run(bam, assemble=False)["paths"]
    assert assembled["sequence"] == s.sequence[:max(range(0, len(s.sequence) - 99, 40)) + 100]
    assert direct["sequence"] in s.sequence and len(direct["sequence"]) < len(s.sequence)
    junction, = direct["junctions"]
    assert junction["linked_interval"] == [0, len(direct["sequence"])]  # Every base co-observed with the join.
    assert assembled["junctions"][0]["linked_interval"][1] < len(s.sequence)
    assert assembled["sequence_evidence"]["assembly_phase"] == "hypothesis_not_proven_long_range_phase"
    assert assembled["reconstruction_scopes"] == ["regional", "seed_spanning"]
    assert direct["reconstruction_scopes"] == ["seed_spanning"]


def test_overlap_extension_still_stops_before_revisiting_a_placement():
    sequence = "ACGTAC"
    positions = tuple(("1", q, "+") for q in range(6))
    observation = RnaObservation(
        key="cycle", identity=("rg", "cycle", 0), records=("cycle",),
        sequence=sequence + sequence, positions=positions + positions, breaks=((5, 6, "split"),),
        reverse_complement=False, query_interval=(0, 12), missing_qualities=False, secondary=False)
    notes = set()
    paths = list(extend_path_both_directions(sequence, positions, ObservationIndex([observation]), 3,
                              (2, 0.1, 0.5), 8, [], notes))
    assert len(paths) == 1 and paths[0][:2] == (sequence, positions)
    assert notes == {"repeated_genomic_position"}
    assert paths[0][3] == {"5prime": "observations_end", "3prime": "repeated_genomic_position"}


def test_deep_noisy_coverage_prunes_error_branches_without_path_explosion(tmp_path):
    s = Scenario()
    errors = (random.Random(5), 0.004)
    reads = (s.tile("f", s.sequence, s.positions, 150, 2, errors)
             + s.tile("d", s.donor_ref.sequence, s.donor_positions, 150, 3, errors)
             + s.tile("a", s.acceptor_ref.sequence, s.acceptor_positions, 150, 3, errors))
    bam = write_bam(tmp_path / "deep.bam", reads)
    started = time.perf_counter()
    result = s.run(bam)
    assert time.perf_counter() - started < 30
    assert "path_limit" not in result["limitations"]
    path, = result["paths"]
    assert path["sequence"] == s.sequence  # Consensus of observed bases, not one read.
    assert result["pruned_branches"]


def variant(s):
    return s.sequence[:600] + ("A" if s.sequence[600] != "A" else "C") + s.sequence[601:]


def test_undistinguished_alternatives_fork_and_strong_ones_prune(tmp_path):
    s = Scenario()
    reads = aligned("x", s.sequence, s.positions) + aligned("y", variant(s), s.positions)
    two = s.run(write_bam(tmp_path / "two.bam", reads))
    assert sorted(p["sequence"] for p in two["paths"]) == sorted([s.sequence, variant(s)])
    assert not two["pruned_branches"]  # One read each: neither can outweigh the other.
    many = [r for i in range(20) for r in aligned("m%d" % i, s.sequence, s.positions)] + reads[2:]
    pruned = s.run(write_bam(tmp_path / "many.bam", many))
    path, = pruned["paths"]
    assert path["sequence"] == s.sequence
    branch, = pruned["pruned_branches"]
    assert branch["fragments"] == 1 and branch["direction"] == "3prime"
    limited = s.run(tmp_path / "two.bam", max_paths=1)
    assert len(limited["paths"]) == 1 and "path_limit" in limited["limitations"]


def test_local_errors_are_resolved_by_majority_but_splice_choices_fork(tmp_path):
    s = Scenario()
    base = s.sequence[:600] + ("A" if s.sequence[600] != "A" else "C") + s.sequence[601:]
    reads = [r for i in range(7) for r in aligned("m%d" % i, s.sequence, s.positions)]
    reads += [r for i in range(3) for r in aligned("v%d" % i, base, s.positions)]  # 30%: like an ONT error.
    bam = write_bam(tmp_path / "local.bam", reads)
    majority = s.run(bam)
    assert [p["sequence"] for p in majority["paths"]] == [s.sequence]
    assert [b["fragments"] for b in majority["pruned_branches"]] == [3]
    both = s.run(bam, min_local_variant_fraction=0.3)
    assert sorted(p["sequence"] for p in both["paths"]) == sorted([s.sequence, base])
    # A different acceptor exon (a splice choice) at the same 30% still forks.
    skipped = s.sequence[:350] + s.sequence[650:]
    reads = [r for i in range(7) for r in aligned("m%d" % i, s.sequence, s.positions)]
    reads += [r for i in range(3) for r in aligned("x%d" % i, skipped, s.positions[:350] + s.positions[650:])]
    forks = s.run(write_bam(tmp_path / "splice.bam", reads))
    assert sorted(p["sequence"] for p in forks["paths"]) == sorted([s.sequence, skipped])


def test_short_cigar_n_gaps_are_deletions_not_introns(tmp_path):
    s = Scenario()
    positions = s.donor_positions[100:160] + s.donor_positions[165:250]  # A 5-base "intron" in exon 2.
    sequence = s.donor_ref.sequence[100:160] + s.donor_ref.sequence[165:250]
    reads = [r for i in range(3) for r in aligned("n%d" % i, sequence, positions)]
    assert reads[0].cigarstring == "60M5N85M"
    result = s.run(write_bam(tmp_path / "rna.bam", reads))
    assert result["status"] == "no_candidate_paths" and result["seeds"] == []


def test_noisy_reads_count_as_direct_support_for_their_own_junction(tmp_path):
    s = Scenario()
    reads = s.tile("f", s.sequence, s.positions, 150, 7, (random.Random(3), 0.06))  # ONT-like 6% errors.
    spans = sum(a < 250 <= a + 149 for a in range(0, len(s.sequence) - 149, 7))
    result = s.run(write_bam(tmp_path / "rna.bam", reads))
    junction, = [j for p in result["paths"] for j in p["junctions"] if j["relation"] == "event_compatible_junction"][:1]
    # Almost no read matches the consensus end to end, but each makes the join.
    assert junction["direct_support"]["fragments"] == junction["direct_support"]["reads"] == spans
    assert result["paths"][0]["sequence_evidence"]["voting_support"]["fragments"] > 0


def test_junction_bases_placed_past_the_breakpoint_are_the_same_adjacency(tmp_path):
    s = Scenario()
    donor, acceptor = s.exact  # Donor exon ends at 2150, acceptor exon starts at 6000.
    exact = (s.sequence[200:300], s.positions[200:300])
    shifted = s.positions[200:250] + [("1", p, "+") for p in (2150, 2151, 2152)] + s.positions[253:300]
    reads = [r for i in range(3) for r in aligned("e%d" % i, *exact)]
    reads += [r for i in range(2) for r in aligned("s%d" % i, exact[0], shifted)]  # Aligner kept 3 homologous bases.
    bam = write_bam(tmp_path / "rna.bam", reads)
    result = s.run(bam, donor, acceptor)
    junctions = {tuple(j["breakpoint_assignment"]): j for p in result["paths"] for j in p["junctions"]}
    assert set(junctions) <= {(0, 0), (-3, 3)} and all(j["relation"] == "breakpoint_junction" for j in junctions.values())
    assert all(j["direct_support"]["fragments"] == 5 for j in junctions.values())
    assert [s["minor_variant_of_seeded_junction"] for s in result["seeds"] if "minor_variant_of_seeded_junction" in s] \
        in ([], [True])
    # Beyond the shift tolerance it is a different, unsupported adjacency.
    narrow = s.run(bam, donor, acceptor, max_breakpoint_shift=2)
    assert {tuple(j["breakpoint_assignment"]) for p in narrow["paths"] for j in p["junctions"]
            if j["relation"] == "breakpoint_junction"} == {(0, 0)}
    assert narrow["paths"][0]["junctions"][0]["direct_support"]["fragments"] == 3


def test_breakpoint_join_between_annotated_splice_sites_is_read_through_ambiguous(tmp_path):
    s = Scenario()
    sequence = s.acceptor_ref.sequence
    positions = [("1", p, "+") for a, b in [(10000, 10100), (11000, 11300), (12000, 12400)] for p in range(a, b)]
    downstream = replace(s.acceptor_ref, transcript_id="B-201", contig="1",
                         exons=((10000, 10100), (11000, 11300), (12000, 12400)))
    fused = s.donor_ref.sequence[:250] + sequence[100:]
    placed = s.donor_positions[:250] + positions[100:]
    bam = write_bam(tmp_path / "rna.bam", s.tile("f", fused, placed))
    references = [s.donor_ref, downstream]
    # D exon 2 (ends 2150) spliced to B exon 2 (starts 11000), downstream on
    # the same strand: read-through splicing makes the same RNA.
    at_sites = s.run(bam, FusionBreakpoint("1", 2150, "+"), FusionBreakpoint("1", 11000, "+"), references=references)
    junction, = at_sites["paths"][0]["junctions"]
    assert junction["relation"] == "splice_ambiguous_event_junction" and junction["breakpoint_assignment"] == [0, 0]
    assert junction["forward_splice_geometry"] and at_sites["status"] == "splice_ambiguous_candidates"
    # Where B's annotated exon starts elsewhere, the join is not an annotated splice.
    moved = replace(downstream, exons=((10000, 10100), (11001, 11300), (12000, 12401)))
    other = s.run(bam, FusionBreakpoint("1", 2150, "+"), FusionBreakpoint("1", 11000, "+"),
                  references=[s.donor_ref, moved])
    assert other["paths"][0]["junctions"][0]["relation"] == "breakpoint_junction"
    assert other["status"] == "event_linked_candidates"


def test_unannotated_joins_near_annotated_ones_are_aligner_wobble(tmp_path):
    s = Scenario()
    for shift, seeded in ((3, False), (8, True)):
        positions = s.donor_positions[:100] + [("1", p + shift, "+") for _, p, _ in s.donor_positions[100:200]]
        reads = [r for i in range(3) for r in aligned("w%d" % i, s.donor_ref.sequence[:200], positions)]
        result = s.run(write_bam(tmp_path / ("w%d.bam" % shift), reads))
        assert bool(result["seeds"]) == seeded
        assert ("join_near_annotated_junction" in result["read_path_notes"]) != seeded


def test_deep_long_read_locus_builds_only_what_paths_need(tmp_path):
    s = Scenario()
    reads = [r for i in range(4000) for r in aligned("d%d" % i, s.donor_ref.sequence, s.donor_positions)]
    reads += [r for i in range(4000) for r in aligned("a%d" % i, s.acceptor_ref.sequence, s.acceptor_positions)]
    reads += [r for i in range(12) for r in aligned("f%d" % i, s.sequence, s.positions)]
    started = time.perf_counter()
    result = s.run(write_bam(tmp_path / "deep.bam", reads), max_records=20000)
    assert time.perf_counter() - started < 60
    path, = result["paths"]
    assert path["sequence"] == s.sequence and path["junctions"][0]["direct_support"]["fragments"] == 12
    counts = result["observation_counts"]
    assert counts["eligible_reads"] == 8012 and counts["built_reads"] < 1000
    assert "extension_segment_limit" in result["limitations"]


def test_lazily_queued_joins_beyond_the_path_budget_are_reported_unexplored(tmp_path):
    s = Scenario()
    skip = s.donor_ref.sequence[:100] + s.donor_ref.sequence[250:]
    skip_positions = s.donor_positions[:100] + s.donor_positions[250:]
    reads = s.tile("f", s.sequence, s.positions) + s.tile("s", skip, skip_positions, step=40)
    result = s.run(write_bam(tmp_path / "rna.bam", reads), max_paths=1)
    assert len(result["paths"]) == 1 and "path_limit" in result["limitations"]
    unexplored, = [row for row in result["seeds"] if row.get("unexplored")]
    assert unexplored["relation"] == "regional_novel_junction" and unexplored["fragments"] == 2
    assert unexplored["left"] == ["1", 1099, "+"] and unexplored["paths"] == []
    # The queued join's reads were never built.
    assert result["observation_counts"]["built_reads"] < result["observation_counts"]["eligible_reads"]


def test_event_scope_preserves_assembly_and_reports_unrelated_seeds(tmp_path):
    s = Scenario()
    skip = s.donor_ref.sequence[:100] + s.donor_ref.sequence[250:]
    skip_positions = s.donor_positions[:100] + s.donor_positions[250:]
    reads = s.tile("f", s.sequence, s.positions) + s.tile("s", skip, skip_positions, step=40)
    bam = write_bam(tmp_path / "rna.bam", reads)
    broad = s.run(bam)
    focused = s.run(bam, include_regional_candidates=False)
    assert focused["parameters"]["include_regional_candidates"] is False
    assert focused["acquisition"] == broad["acquisition"]
    assert focused["competing_annotated_junctions"] == broad["competing_annotated_junctions"]
    expected = [p for p in broad["paths"] if p["event_linkage"]["status"] != "regional_novel_junction"]
    assert focused["paths"] == expected
    skipped, = [r for r in focused["seeds"] if r.get("reason") == "regional_candidate_search_disabled"]
    assert skipped["fragments"] == 2 and skipped["paths"] == [] and skipped["unexplored"]
    assert "path_limit" not in focused["limitations"]
    # The same RNA join is relevant when nominated as an intronic deletion:
    # mature RNA can fit deletion or ordinary splicing, and both stay ambiguous.
    ambiguous = s.run(bam, FusionBreakpoint("1", 1500, "+"), FusionBreakpoint("1", 2600, "+"),
                      include_regional_candidates=False)
    assert any(p["event_linkage"]["status"] == "splice_ambiguous_event_junction" for p in ambiguous["paths"])


def genome_base(s, position):
    """Transcript bases where annotated; a fixed pseudo-random base elsewhere."""
    if not hasattr(s, "bases"):
        s.bases = dict(zip(s.donor_positions, s.donor_ref.sequence))
        s.bases.update(zip(s.acceptor_positions, s.acceptor_ref.sequence))
    return s.bases.get(position) or random.Random("%s:%d" % position[:2]).choice("ACGT")


def breakpoint_read(s, name, d, a, flank=60):
    """A split read placed ``d`` / ``a`` bases from the exact adjacency (negative: past it)."""
    placements = ([("1", p, "+") for p in range(2150 - d - flank, 2150 - d)]
                  + [("2", p, "+") for p in range(6000 + a, 6000 + a + flank)])
    return aligned(name, "".join(genome_base(s, p) for p in placements), placements)


def test_review_regressions_for_adjacency_placements(tmp_path):
    s = Scenario()
    # A single split read at an intronic-breakpoint fusion still seeds a path.
    single = s.reads(step=10000) + aligned("f", s.sequence[200:300], s.positions[200:300])
    result = s.run(write_bam(tmp_path / "single.bam", single))
    assert result["status"] == "event_linked_candidates" and len(result["paths"]) == 1
    # Singleton near-misses are one event, not one path each.
    reads = [r for k, (d, a) in enumerate([(1, 2), (2, 1), (3, 3), (0, 4), (4, 0), (2, 2)])
             for r in breakpoint_read(s, "n%d" % k, d, a)]
    near = s.run(write_bam(tmp_path / "near.bam", reads), *s.exact)
    assert len(near["paths"]) == 1
    # The strongest placement is the reference: a weak exact join and a
    # 3-read near-miss are pruned against 20 reads at (2, 3).
    reads = [r for k in range(20) for r in breakpoint_read(s, "m%d" % k, 2, 3)]
    reads += [r for k in range(3) for r in breakpoint_read(s, "w%d" % k, 4, 4)] + breakpoint_read(s, "x", 0, 0)
    strongest = s.run(write_bam(tmp_path / "strong.bam", reads), *s.exact)
    assert len(strongest["paths"]) == 1
    assert sum(bool(row.get("minor_variant_of_seeded_junction")) for row in strongest["seeds"]) == 2
    # A join with one side just past a breakpoint is a near-miss of the event.
    past = s.run(write_bam(tmp_path / "past.bam", [r for k in range(4) for r in breakpoint_read(s, "p%d" % k, -2, 5)]),
                 *s.exact)
    assert past["status"] == "event_linked_candidates"
    assert past["paths"][0]["junctions"][0]["relation"] == "event_compatible_junction"
    # Reference bases from past both breakpoints are another adjacency.
    both = s.run(write_bam(tmp_path / "both.bam", [r for k in range(3) for r in breakpoint_read(s, "b%d" % k, -10, -10)]),
                 *s.exact)
    assert not any(j["relation"] == "breakpoint_junction" for p in both["paths"] for j in p["junctions"])


def test_breakpoint_join_with_inserted_bases_in_a_same_strand_event(tmp_path):
    s = Scenario()
    placements = [("1", p, "+") for p in range(2050, 2100)] + [("1", p, "+") for p in range(3052, 3102)]
    sequence = "".join(genome_base(s, p) for p in placements[:50]) + "TTT" + "".join(
        genome_base(s, p) for p in placements[50:])
    read = record("ins", "1", 2050, "50M3I952N50M", sequence)
    result = s.run(write_bam(tmp_path / "rna.bam", [read]), FusionBreakpoint("1", 2100, "+"),
                   FusionBreakpoint("1", 3050, "+"))
    junction, = result["paths"][0]["junctions"]
    assert junction["relation"] == "breakpoint_junction" and junction["breakpoint_assignment"] == [0, 2]
    assert junction["unplaced_bases"] == "TTT" and result["status"] == "event_linked_candidates"


def test_read_through_is_a_property_of_the_adjacency_not_of_one_placement(tmp_path):
    s = Scenario()
    positions = [("1", p, "+") for a, b in [(10000, 10100), (11000, 11300), (12000, 12400)] for p in range(a, b)]
    downstream = replace(s.acceptor_ref, transcript_id="B-201", contig="1",
                         exons=((10000, 10100), (11000, 11300), (12000, 12400)))
    exact = s.donor_positions[200:250] + positions[100:150]
    shifted = s.donor_positions[200:250] + [("1", 2150, "+"), ("1", 2151, "+")] + positions[102:150]
    sequence = s.donor_ref.sequence[200:250] + s.acceptor_ref.sequence[100:150]
    reads = [r for k in range(9) for r in aligned("e%d" % k, sequence, exact)]
    reads += [r for k in range(2) for r in aligned("s%d" % k, sequence, shifted)]
    result = s.run(write_bam(tmp_path / "rna.bam", reads), FusionBreakpoint("1", 2150, "+"),
                   FusionBreakpoint("1", 11000, "+"), references=[s.donor_ref, downstream])
    assert result["status"] == "splice_ambiguous_candidates"
    assert not any(j["relation"] == "breakpoint_junction" for p in result["paths"] for j in p["junctions"])


def test_multi_record_reads_share_a_lazily_seeded_join_with_single_records(tmp_path):
    s = Scenario()
    skip = s.donor_ref.sequence[:100] + s.donor_ref.sequence[250:]
    skip_positions = s.donor_positions[:100] + s.donor_positions[250:]
    reads = [r for k in range(3) for r in aligned("s%d" % k, skip[40:200], skip_positions[40:200])]
    reads.append(record("s0", "1", 2600, "40M", skip[300:340], 256))  # A secondary placement of s0.
    result = s.run(write_bam(tmp_path / "rna.bam", reads))
    seeded = [row for row in result["seeds"] if row["relation"] == "regional_novel_junction" and row["paths"]]
    assert [row["fragments"] for row in seeded] == [3] and len(result["paths"]) == 1


def test_extension_cap_keeps_reads_that_can_extend(tmp_path):
    s = Scenario()
    bam = write_bam(tmp_path / "rna.bam", s.tile("f", s.sequence, s.positions, 100, 2))
    for cap in (1000, 5):
        path, = s.run(bam, max_extension_segments=cap)["paths"]
        assert path["sequence"] == s.sequence


def test_one_long_read_does_not_decide_a_path_the_short_reads_contradict(tmp_path):
    s = Scenario()
    skipped = s.sequence[:450] + s.sequence[650:]
    long_read = aligned("long", skipped, s.positions[:450] + s.positions[650:])
    result = s.run(write_bam(tmp_path / "rna.bam", s.tile("f", s.sequence, s.positions, 100, 10) + long_read))
    sequences = [p["sequence"] for p in result["paths"]]
    assert s.sequence in sequences  # The majority isoform, not only the long read's.
    majority = result["paths"][sequences.index(s.sequence)]
    junction = majority["junctions"][0]
    # The long read makes the junction but skips path bases: it adds no linked interval.
    assert junction["linked_interval"][1] <= 350


@pytest.mark.parametrize("long_insertion", ["", "AAA", "TTT"])
def test_linked_interval_requires_the_observed_junction_insertion(tmp_path, long_insertion):
    s = Scenario()
    short_sequence = s.sequence[200:250] + "TTT" + s.sequence[250:300]
    reads = [r for k in range(7) for r in link([
        record("short%d" % k, "1", 2100, "50M3I50S", short_sequence),
        record("short%d" % k, "2", 6000, "53H50M", s.sequence[250:300], 2048)])]
    reads += s.tile("donor", s.donor_ref.sequence, s.donor_positions)
    reads += s.tile("acceptor", s.acceptor_ref.sequence, s.acceptor_positions)
    long_sequence = s.sequence[:250] + long_insertion + s.sequence[250:]
    reads += link([
        record("long", "1", 1000, "100M900N150M" + ("3I" if long_insertion else "") + "700S", long_sequence),
        record("long", "2", 6000, "%dH300M700N400M" % (250 + len(long_insertion)), s.sequence[250:], 2048)])
    result = s.run(write_bam(tmp_path / "insertion.bam", reads), *s.exact)
    path, = [p for p in result["paths"] if p["sequence"] == s.sequence[:250] + "TTT" + s.sequence[250:]]
    junction, = path["junctions"]
    assert junction["direct_support"]["fragments"] == 8  # All eight reads make the join.
    assert junction["linked_interval"] == ([0, 953] if long_insertion == "TTT" else [200, 303])


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("insertion_cigar", ["3I1900N", "1900N3I", "1I1900N2I"])
def test_unbuilt_junction_reads_preserve_inserted_sequence(tmp_path, strand, insertion_cigar):
    s = Scenario()
    sequence = s.donor_ref.sequence[40:100] + "TTT" + s.donor_ref.sequence[250:350]
    reads = [record("ins%03d" % k, "1", 1040, "10H7S60M" + insertion_cigar + "100M5S8H",
                    "G" * 7 + sequence + "C" * 5, flag=16 if k % 2 else 0) for k in range(250)]
    reference = s.donor_ref
    if strand == "-":
        reference = replace(reference, strand="-", sequence=reverse_complement(reference.sequence),
                            cds_start=None, cds_end=None)
    result = s.run(write_bam(tmp_path / "deep-insertion.bam", reads), references=[reference])
    junction, = spanning(result, "regional_novel_junction")
    assert junction["direct_support"]["reads"] == junction["direct_support"]["fragments"] == 250
    assert junction["direct_read_lineage"]["unresolved_reads"] == 250
    assert result["observation_counts"]["built_reads"] == 200
    assert "seed_segment_limit" in result["limitations"]
    assert junction["direct_junction_sequences"] == [["TTT" if strand == "+" else "AAA", 250]]


def test_reads_whose_build_fails_are_not_direct_support(tmp_path):
    s = Scenario()
    skip = s.donor_ref.sequence[:100] + s.donor_ref.sequence[250:]
    skip_positions = s.donor_positions[:100] + s.donor_positions[250:]
    reads = [r for k in range(3) for r in aligned("c%d" % k, skip[40:200], skip_positions[40:200])]
    ambiguous = skip[40:120] + "N" + skip[121:200]
    reads += [r for k in range(4) for r in aligned("n%d" % k, ambiguous, skip_positions[40:200])]
    result = s.run(write_bam(tmp_path / "rna.bam", reads))
    junction, = [j for p in result["paths"] for j in p["junctions"]]
    assert junction["direct_support"]["reads"] == len(junction["direct_observations"]) == 3
    assert result["read_path_notes"]["ambiguous_bases"] == 4


def test_record_and_query_limits_are_reported(tmp_path):
    s = Scenario()
    bam = write_bam(tmp_path / "rna.bam", s.reads())
    assert "record_limit" in s.run(bam, max_records=5)["limitations"]
    assert "query_limit" in s.run(bam, max_queries=1)["limitations"]


def test_novel_noncoding_continuation_is_translated_in_the_donor_frame(tmp_path):
    s = Scenario()
    tail = s.random(400)
    sequence = s.donor_ref.sequence[:250] + tail
    positions = s.donor_positions[:250] + [("2", 12000 + i, "+") for i in range(400)]
    bam = write_bam(tmp_path / "rna.bam", s.tile("f", sequence, positions))
    result = s.run(bam, s.exact[0], FusionBreakpoint("2", 12000, "+"), references=[s.donor_ref])
    assert result["reference_models"] == [dict(
        transcript_id="D-201", annotation="synthetic 1", contig="1", strand="+",
        sequence_sha256=__import__("hashlib").sha256(s.donor_ref.sequence.encode()).hexdigest())]
    path, = result["paths"]
    assert path["sequence"] == sequence and path["event_linkage"]["status"] == "breakpoint_junction"
    translation, = path["translations"]
    assert (translation["amino_acids"], translation["ends_with_stop_codon"]) == translate(
        sequence[20:], annotated_start=True)
    assert result["acquisition"]["searched_regions"][-1] == ["2", 11000, 13000]


def test_unattributed_junctions_need_support_and_annotation_competes(tmp_path):
    s = Scenario()
    skip = s.donor_ref.sequence[:100] + s.donor_ref.sequence[250:]
    skip_positions = s.donor_positions[:100] + s.donor_positions[250:]
    one = s.run(write_bam(tmp_path / "one.bam", aligned("s0", skip[:200], skip_positions[:200])))
    assert one["status"] == "no_candidate_paths"
    two = s.run(write_bam(tmp_path / "two.bam", s.tile("s", skip, skip_positions, step=40)))
    assert two["status"] == "regional_candidates_only"
    path, = two["paths"]
    assert path["event_linkage"]["status"] == "regional_novel_junction"
    translation, = path["translations"]  # Exon 2 skipping is in frame: 50 codons removed.
    assert translation["amino_acids"] == translate(skip[20:], annotated_start=True)[0]
    assert translation["departure_relations"] == ["regional_novel_junction"]
    # The same exon skip across a nominated deletion is also ordinary splicing
    # of an annotated isoform: it competes, and is not a candidate.
    isoform = FusionReference("D-202", "test", "synthetic 1", "1", "+", [(1000, 1100), (3000, 3300)],
                              skip, 20, s.donor_ref.cds_end - 150)
    result = s.run(tmp_path / "two.bam", FusionBreakpoint("1", 1500, "+"), FusionBreakpoint("1", 2600, "+"),
                   references=[s.donor_ref, isoform, s.acceptor_ref])
    assert result["status"] == "no_candidate_paths"
    competing, = result["competing_annotated_junctions"]
    assert competing["left"] == ["1", 1099, "+"] and competing["right"] == ["1", 3000, "+"]
    unannotated = s.run(tmp_path / "two.bam", FusionBreakpoint("1", 1500, "+"), FusionBreakpoint("1", 2600, "+"))
    assert unannotated["status"] == "splice_ambiguous_candidates"
    assert unannotated["paths"][0]["event_linkage"]["status"] == "splice_ambiguous_event_junction"


def test_inputs_and_parameters_are_validated(tmp_path):
    s = Scenario()
    bam = write_bam(tmp_path / "rna.bam", [])
    with pytest.raises(ValueError, match="provenance"):
        reconstruct_sv_rna(None, event_id="e", reference_name="test", donor=s.donor, acceptor=s.acceptor,
                           regions=[], references=[s.donor_ref], sample_id="s", source="x", event_provenance={})
    for options in [dict(max_paths=0), dict(min_anchor_bases=2), dict(min_alternative_fraction=1.5),
                    dict(peptide_lengths=[]), dict(min_orf_amino_acids=0), dict(max_orf_candidates=0),
                    dict(include_regional_candidates="false")]:
        with pytest.raises(ValueError):
            s.run(bam, **options)
    with pytest.raises(ValueError, match="interval"):
        s.run(bam, regions=[("3", 0, 10)])
    with pytest.raises(ValueError, match="versioned"):
        s.run(bam, references=[replace(s.donor_ref, reference_name="other")])


def test_cli_writes_the_api_result(tmp_path):
    s = Scenario()
    bam = write_bam(tmp_path / "rna.bam", s.tile("f", s.sequence, s.positions))
    data = dict(event_id="D--A", reference_name="test", sample_id="sample",
                donor=vars(s.donor), acceptor=vars(s.acceptor), regions=[["1", 2400, 2600]],
                references=[vars(r) for r in (s.donor_ref, s.acceptor_ref)],
                event_provenance=dict(caller="synthetic DNA call"))
    (tmp_path / "event.json").write_text(json.dumps(data))
    output = tmp_path / "result.json"
    commands.run(["sv-rna", "--bam", str(bam), "--input", str(tmp_path / "event.json"),
                  "--output", str(output), "--orf-output-prefix", str(tmp_path / "orfs"),
                  "--no-assembly", "--event-only", "--min-orf-amino-acids", "5", "--max-orf-candidates", "2"])
    result = json.loads(output.read_text())
    with pysam.AlignmentFile(str(bam)) as alignments:
        expected = reconstruct_sv_rna(alignments, source=str(bam), assemble=False,
                                      include_regional_candidates=False,
                                      min_orf_amino_acids=5, max_orf_candidates=2,
                                      **sv_rna_input_from_dict(json.loads(json.dumps(data))))
    assert result == json.loads(json.dumps(expected))
    assert result["parameters"]["assemble"] is False and result["status"] == "event_linked_candidates"
    assert result["schema"] == "isovar.sv_rna_candidates.v5"
    assert result["parameters"]["read_collection"] == dict(
        min_mapping_quality=1, use_duplicate_reads=False, use_secondary_alignments=True,
        soft_clips="auto", use_reads_without_base_qualities=True, merge_overlapping_fragments=True,
        infer_read_ends=False, trim_adapters=True, trim_poly_a=True, read_end_profile_sha256=None,
        custom_read_filter=False)
    assert all(set(p["end_reasons"]) == {"5prime", "3prime"} and all(p["end_reasons"].values())
               for p in result["paths"])
    from isovar import export_sv_rna_orfs
    assert json.loads((tmp_path / "orfs.json").read_text()) == export_sv_rna_orfs(result)
    assert (tmp_path / "orfs.tsv").is_file()
    assert (tmp_path / "orfs.protein.fasta").is_file()
    assert (tmp_path / "orfs.nucleotide.fasta").is_file()


def corpus_bam(tmp_path, name, directory="coding-corpus"):
    data = restore_records(json.loads(gzip.decompress((FUSIONS / directory / (name + ".input.json.gz")).read_bytes())))
    contigs = sorted({r["contig"] for r in data["references"]} | {data["fusion"]["donor"]["contig"],
                                                                   data["fusion"]["acceptor"]["contig"]})
    header = pysam.AlignmentHeader.from_dict(dict(SQ=[dict(SN=c, LN=300000000) for c in contigs]))
    sams = sorted({s for r in data["original_records"] for s in (r["sam"], r.get("partner_sam")) if s})
    unsorted, path = tmp_path / (name + ".unsorted"), tmp_path / (name + ".bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for sam in sams:
            out.write(pysam.AlignedSegment.fromstring(sam, header))
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    fusion = data["fusion"]
    inputs = sv_rna_input_from_dict(dict(
        event_id=name, reference_name=fusion["reference_name"], sample_id=fusion["provenance"]["sample_id"],
        donor=fusion["donor"], acceptor=fusion["acceptor"], references=data["references"],
        event_provenance=dict(fixture=name, caller=fusion["provenance"].get("caller", "osteosarc catalogue"))))
    return data, path, inputs


def run_corpus(path, inputs, **kwargs):
    with pysam.AlignmentFile(str(path)) as bam:
        return reconstruct_sv_rna(bam, source=path.name, **inputs, **kwargs)


def test_original_short_reads_reproduce_the_validated_atp5mg_kmt2a_translation(tmp_path):
    data, bam, inputs = corpus_bam(tmp_path, "ATP5MG--KMT2A")
    supplied, = reconstruct_fusion(*fusion_from_dict(fusion_input(data)))["paths"][0]["translations"]
    result = run_corpus(bam, inputs)
    path, = result["paths"]
    junction, = path["junctions"]
    # Exactly at the nominated breakpoint, but also an annotated ATP5MG exon
    # end spliced to an annotated KMT2A exon start downstream on the same
    # strand: read-through splicing makes the same RNA.
    assert junction["relation"] == "splice_ambiguous_event_junction" and junction["breakpoint_assignment"] == [0, 0]
    assert junction["forward_splice_geometry"] and result["status"] == "splice_ambiguous_candidates"
    assert junction["kinds"] == ["N"] and junction["direct_support"]["fragments"] == 2  # STAR's CIGAR N, not SA.
    assert data["fusion"]["sequence"] in path["sequence"]
    translation, = path["translations"]
    assert translation["amino_acids"] == supplied["amino_acids"] == "MAQFVRNLVEKTPALVNG"
    assert translation["ends_with_stop_codon"] and translation["transcript_ids"] == supplied["transcript_ids"]
    assert all(e["complete_5prime"] for e in translation["frame_evidence"])
    # Noncoding donor isoforms share the anchor, as in the supplied result.
    assert path["frame_status"] == "ambiguous" and translation["competing_noncoding_models"]
    peptides = {p["sequence"] for p in translation["candidate_peptides"]}
    assert {p["sequence"] for p in supplied["candidate_peptides"]} <= peptides
    assert ({sam.split("\t")[0] for sam in result["original_records"].values()}
            == {r["sam"].split("\t")[0] for r in data["original_records"]})

    # Soft-clipped read-through adapter makes a second, technical path when
    # adapter trimming is disabled (soft_clips="raw", trim_adapters=False);
    # both default trimming and an explicit TruSeq profile trim it cleanly.
    clipped = run_corpus(bam, inputs, read_collector=ReadCollector(soft_clips="raw", trim_adapters=False))
    assert len(clipped["paths"]) == 2
    profile = ReadEndProfile("TruSeq", "1", (Adapter("TruSeq", "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"),))
    trimmed = run_corpus(bam, inputs, read_collector=ReadCollector(
        soft_clips="raw", read_end_profile=profile, trim_adapters=True))
    assert [p["sequence"] for p in trimmed["paths"]] == [path["sequence"]]


def test_sa_only_long_reads_do_not_become_a_placed_bcr_abl1_junction(tmp_path):
    data, bam, inputs = corpus_bam(tmp_path, "BCR--ABL1")
    supplied, = reconstruct_fusion(*fusion_from_dict(fusion_input(data)))["paths"][0]["translations"]
    # Without soft clips, primaries whose SA partners were not acquired yield no candidate paths.
    none_result = run_corpus(bam, inputs, read_collector=ReadCollector(soft_clips="none"))
    assert none_result["status"] == "no_candidate_paths"
    assert none_result["read_path_notes"]["SA_declared_piece_not_linked"] == 2
    # Under both default soft_clips="auto" and "raw", the breakpoint clips stay unplaced
    # (never fabricated as a placed SA partner) while recovering the fusion peptide candidates.
    for mode in ("auto", "raw"):
        clipped = run_corpus(bam, inputs, read_collector=ReadCollector(soft_clips=mode))
        assert clipped["read_path_notes"]["SA_declared_piece_not_linked"] == 2
        assert clipped["status"] == "event_linked_candidates" and len(clipped["paths"]) == 2  # One per CCS read.
        assert {p["event_linkage"]["status"] for p in clipped["paths"]} == {"breakpoint_clip_partner_unplaced"}
        peptides = {p["sequence"] for path in clipped["paths"] for t in path["translations"]
                    for p in t["candidate_peptides"] if "breakpoint_clip_partner_unplaced" in t["departure_relations"]}
        assert {p["sequence"] for p in supplied["candidate_peptides"]} <= peptides
        assert any(supplied["amino_acids"] in t["amino_acids"] for p in clipped["paths"] for t in p["translations"])


@pytest.mark.parametrize("name,fragments,frame_statuses", [
    ("PARD3B--CDKN2B-AS1-CDKN2B-T1", 2, {"no_gene_anchor"}),
    ("FOXO3--STRADA-CCDC47-T1", 5, {"no_gene_anchor"}),
    # Removing incidental splice/indel departures can leave noncoding anchor
    # models unresolved; they do not become an event-linked coding frame.
    ("TPST1--CRCP-T1", 61, {"reference_protein_only", "ambiguous", "unresolved"}),
])
def test_original_ont_split_reads_recover_the_junction_without_a_coding_frame(tmp_path, name, fragments,
                                                                                frame_statuses):
    data, bam, inputs = corpus_bam(tmp_path, name, "corpus")
    started = time.perf_counter()
    result = run_corpus(bam, inputs)
    assert time.perf_counter() - started < 30
    window = data["fusion"]
    event = [p for p in result["paths"] if p["event_linkage"]["status"] == "breakpoint_junction"]
    assert event and all(window["sequence"] in p["sequence"] for p in event[:1])
    # Unplaced junction bases are the supplied untemplated insertion plus
    # homology the supplied window assigned to one partner.
    junction = next(j for j in event[0]["junctions"] if j["relation"] == "breakpoint_junction")
    assert (len(junction["unplaced_bases"]) - sum(junction["breakpoint_assignment"])
            == window["junction_end"] - window["junction_start"])
    seeds = [s for s in result["seeds"] if s["relation"] == "breakpoint_junction"]
    assert sum(s["fragments"] for s in seeds) >= fragments
    # The supplied analysis found no coding donor frame; neither does this.
    assert {p["frame_status"] for p in event} <= frame_statuses
    assert not any("breakpoint_junction" in t["departure_relations"] for p in event for t in p["translations"])
    if name == "TPST1--CRCP-T1":
        assert not any(j['forward_splice_geometry'] and j['relation'] != 'regional_novel_junction'
                       for p in result['paths'] for j in p['junctions'])
        assert not any(c['amino_acids'].startswith('MWQWTKRTQHRRAQLAPAFHEVRRP')
                       for p in result['paths'] for c in p['exploratory_orfs']['candidates'])


LONG_READ = FUSIONS / "long-read"
LONG_READ_ENTRIES = {(e["event"], e["source"]): e for e in json.loads((LONG_READ / "manifest.json").read_text())}


def long_read_run(tmp_path, event, source):
    entry = LONG_READ_ENTRIES[event, source]
    raw = sid_data.path("fusions/long-read/" + entry["file"]).read_bytes()
    lines = gzip.decompress(raw).decode().splitlines()
    header = pysam.AlignmentHeader.from_text("".join(line + "\n" for line in lines if line.startswith("@")))
    unsorted, path = tmp_path / "unsorted.bam", tmp_path / "long-read.bam"
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for line in lines:
            if not line.startswith("@"):
                out.write(pysam.AlignedSegment.fromstring(line, header))
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    data = restore_records(json.loads(gzip.decompress((FUSIONS / entry["input"]).read_bytes())))
    fusion = data["fusion"]
    inputs = sv_rna_input_from_dict(dict(
        event_id=event, reference_name="GRCh38", sample_id="Sid-T1", donor=fusion["donor"],
        acceptor=fusion["acceptor"], references=data["references"], event_provenance=dict(fixture=entry["file"])))
    with pysam.AlignmentFile(str(path)) as bam:
        return reconstruct_sv_rna(bam, source=entry["url"], **inputs)


def adjacency_junction(result):
    return max((j for p in result["paths"] for j in p["junctions"] if j["relation"] == "breakpoint_junction"),
               key=lambda j: j["direct_support"]["fragments"])


def test_pacbio_places_homologous_junction_bases_past_the_catalogue_breakpoint(tmp_path):
    result = long_read_run(tmp_path, "TPST1--CRCP", "PacBio-T1")
    junction = adjacency_junction(result)
    # pbmm2 assigns all 8 homologous bases to CRCP; ONT reads leave them unplaced.
    assert junction["breakpoint_assignment"] == [3, -3] and junction["unplaced_bases"] == ""
    assert junction["direct_support"]["fragments"] == 20
    windows = [j["path_support"]["windows"] for j in spanning(result, "breakpoint_junction")]
    assert {row["junction"]["fragments"] for row in windows} == {18}
    assert sorted(row["downstream"]["fragments"] for row in windows) == [2, 2, 15]
    assert complete_umis(junction["direct_support"]) is None
    assert junction["direct_support"]["label_statuses"] == {"unresolved_xm": 20}
    assert result["status"] == "event_linked_candidates"
    assert not any(j['forward_splice_geometry'] and j['relation'] != 'regional_novel_junction'
                   for p in result['paths'] for j in p['junctions'])
    assert not any(c['amino_acids'].startswith(('MPILRF', 'MESRSVTQ'))
                   for p in result['paths'] for c in p['exploratory_orfs']['candidates'])


def test_noisy_ont_reads_count_as_direct_junction_support(tmp_path):
    result = long_read_run(tmp_path, "FOXO3--STRADA-CCDC47", "ONT-T1-tagged")
    junction = adjacency_junction(result)
    # v1.20.0 counted 0: no read matched the assembled consensus end to end.
    assert junction["direct_support"]["fragments"] == 12 and complete_umis(junction["direct_support"]) is None
    assert junction["direct_support"]["umis"] == 8
    assert junction["direct_support"]["unknown_library_reads"] == 12
    assert junction["direct_junction_sequences"][0] == ["GGA", 12]
    assert junction["direct_read_lineage"]["statuses"] == {"unknown_producer": 12}


def test_regional_extensions_preserve_directly_witnessed_junction_orf(tmp_path):
    result = long_read_run(tmp_path, "FOXO3--STRADA-CCDC47", "ONT-T1-tagged")
    candidates = [c for p in result["paths"] for c in p["exploratory_orfs"]["candidates"]
                  if c["amino_acids"] == "MPLLYGYSVIEIYRRSNGTQP"]
    assert candidates
    assert {c["full_interval_support"]["fragments"] for c in candidates} == {9}
    # Alternative paths must not inflate support for the same original RNA.
    witnesses = {w["observation"] for c in candidates for w in c["full_interval_support"]["witnesses"]}
    assert len({tuple(result["observations"][w]["identity"][:2]) for w in witnesses}) == 9
    assert adjacency_junction(result)["direct_support"]["fragments"] == 12
    assert all(not c["initiation_observed"] and not c["translation_observed"] for c in candidates)


def test_long_reads_show_the_atp5mg_kmt2a_join_is_read_through_ambiguous(tmp_path):
    result = long_read_run(tmp_path, "ATP5MG--KMT2A", "PacBio-T1")
    junction, = [j for p in result["paths"] for j in p["junctions"]
                 if j["relation"] == "splice_ambiguous_event_junction" and j["breakpoint_assignment"] == [0, 0]][:1]
    assert junction["forward_splice_geometry"] and junction["direct_support"]["fragments"] == 5
    assert complete_umis(junction["direct_support"]) is None
    assert junction["direct_support"]["label_statuses"] == {"unresolved_xm": 5}
    assert result["status"] == "splice_ambiguous_candidates"


def kinnex_sv3(tmp_path, dense, name, query_bases):
    from isovar import SVSearchBudget

    data = Path(__file__).parent / "data" / "colo829_whole_run"
    with gzip.open(data / "ensembl87_cnih3_models.json.gz") as handle:
        references = [FusionReference(**model) for model in json.load(handle)["models"]]
    subset = data / name
    index = str(tmp_path / "subset.bai")
    pysam.index("-o", index, str(subset))
    budget = None if dense else SVSearchBudget(flank=10000, max_query_bases=query_bases)
    with pysam.AlignmentFile(subset, index_filename=index) as bam:
        result = reconstruct_sv_rna(
            bam, event_id="COLO829_SOMATIC_SV3_DEL", reference_name="GRCh38",
            donor=FusionBreakpoint("chr1", 224595102, "+"), acceptor=FusionBreakpoint("chr1", 224598323, "+"),
            regions=[], references=references, sample_id="COLO829", source="SMAFI23EHXSO",
            event_provenance={"vcf": "colo829-sv-grch38.vcf"}, include_regional_candidates=False,
            read_collector=ReadCollector(soft_clips="raw"), budget=budget, dense_support=dense)
    if budget is not None:
        assert budget.query_bases == query_bases
        assert budget.read_groups == result["observation_counts"]["built_reads"]
    return result


@pytest.mark.parametrize("dense", [False, True])
def test_colo829_kinnex_discovers_four_sv3_witnesses(tmp_path, dense):
    """Six original FLNC records, including two non-extending annotated splices."""
    result = kinnex_sv3(tmp_path, dense, "SMAFI23EHXSO.sv3.bam", 16749)
    assert result["status"] == "splice_ambiguous_candidates"
    if not dense:
        assert result["observation_counts"]["built_reads"] == 4
    assert len(result["paths"]) == 2
    for path in result["paths"]:
        assert not path["translations"]
        join, = path["junctions"]
        assert join["breakpoint_assignment"] == [5, -4]
        assert join["direct_support"]["fragments"] == 4
        assert join["path_support"]["windows"] == {"junction": {"unassessed": "unplaced_flank"}}
        assert "event_local_support" not in path
        assert {result["observations"][key]["identity"][1].split("/")[1]
                for key in join["direct_observations"]} == {"36836605", "133366050", "159716678", "231344363"}


@pytest.mark.parametrize("dense", [False, True])
def test_colo829_sv3_links_two_original_fragments_without_transferring_a_frame(tmp_path, dense):
    from isovar import RNACandidateSet, candidates_from_result, sv_path_rows

    name = "SMAFI23EHXSO.sv3-splice.bam"
    with pysam.AlignmentFile(Path(__file__).parent / "data" / "colo829_whole_run" / name) as subset:
        records = list(subset)
    result = kinnex_sv3(tmp_path, dense, name, sum(r.query_length for r in records))
    path, = [p for p in result["paths"] if p["sequence_evidence"].get("splice_overlaps")]
    link, = path["sequence_evidence"]["splice_overlaps"]
    assert link["scope"] == "bounded_discovery"
    assert link["side"] == "upstream" and link["splice"] == 227
    assert link["overlap_interval"] == [1198, 2285]
    assert link["junction_interval"] == [7103, 7103]
    assert "ENST00000471578" in link["transcript_ids"]
    upstream, direct = [next(r for r in records if r.query_name == result["observations"][link[k]]["identity"][1])
                        for k in ("splice_observation", "junction_observation")]
    assert upstream.query_sequence[-1087:] == direct.query_sequence[:1087]
    assert path["sequence"][:7551] == upstream.query_sequence + direct.query_sequence[1087:]
    assert "TTTGCCCTGTTGTCAGGCCTATAGTAGAACTTCTTTTGGAGTTGCTTCTTATGGA" in direct.query_sequence
    row, = [r for r in sv_path_rows(result) if r["upstream_overlap_bases"]]
    assert row["upstream_splice_read"] == upstream.query_name
    assert row["upstream_junction_read"] == direct.query_name
    assert row["upstream_overlap_bases"] == 1087 and row["direct_fragments"] == 4
    saved = candidates_from_result(result).to_dict()
    replay = RNACandidateSet.from_dict(json.loads(json.dumps(saved)))
    assert row in replay.sv_path_rows
    assert row["upstream_unassessed"] == "unplaced_flank" and row["upstream_fragments"] is None
    assert row["relation"] == "splice_ambiguous_event_junction"
    assert path["frame_status"] == "unresolved" and not path["translations"]


@pytest.mark.parametrize("strand", ["+", "-"])
def test_two_fragment_splice_overlap_is_distinct_from_single_read_support(tmp_path, strand):
    s = Scenario(strand)
    records = (aligned("first", s.sequence[:185], s.positions[:185])
               + aligned("middle", s.sequence[150:450], s.positions[150:450])
               + aligned("last", *antisense(s.sequence[400:], s.positions[400:])))
    result = s.run(write_bam(tmp_path / "tiles.bam", records))
    path, = result["paths"]
    up, down = path["sequence_evidence"]["splice_overlaps"]
    assert up["overlap_interval"] == [150, 185] and down["overlap_interval"] == [400, 450]
    assert up["transcript_ids"] == ["D-201"] and down["transcript_ids"] == ["A-201"]
    assert up["junction_observation"] == down["junction_observation"]
    junction, = path["junctions"]
    assert all(junction["path_support"]["windows"][name]["fragments"] == 0
               for name in ("upstream", "downstream", "both"))
    assert path["translations"]


@pytest.mark.parametrize("case", ["mates", "deletion", "model_mismatch", "third_read_needed"])
def test_splice_overlap_rejects_unsupported_links(tmp_path, case):
    s = Scenario()
    first = aligned("first", s.sequence[:185], s.positions[:185], flag=65 if case == "mates" else 0)
    second = aligned("first" if case == "mates" else "second", s.sequence[150:450], s.positions[150:450],
                     flag=129 if case == "mates" else 0)
    donor = s.donor_ref
    if case == "deletion":
        first[0].cigarstring = first[0].cigarstring.replace("N", "D")
    if case == "model_mismatch":
        dna = donor.sequence
        donor = replace(donor, sequence=dna[:100] + ("C" if dna[100] == "A" else "A") + dna[101:])
    if case == "third_read_needed":
        # A third read permits assembly, but only 29 bases link the endpoints.
        first = aligned("first", s.sequence[:179], s.positions[:179])
        first += aligned("bridge", s.sequence[120:220], s.positions[120:220])
    result = s.run(write_bam(tmp_path / "negative.bam", first + second), references=[donor, s.acceptor_ref])
    path, = result["paths"]
    assert path["sequence"] == s.sequence[:450]
    assert "splice_overlaps" not in path["sequence_evidence"]


@pytest.mark.parametrize("dense", [False, True])
def test_ambiguous_join_counts_only_direct_reads_spanning_the_exact_window(tmp_path, dense):
    from isovar import SVSearchBudget, sv_path_rows

    s = Scenario()
    seq = s.random(80)
    # The two reads overlap by 32 bases, enough to assemble the path.
    # Neither covers the full 18 bases on each side of the skip.
    records = [record("left", "1", 1955, "40M1001N16M", seq[:56]),
               record("right", "1", 1979, "16M1001N40M", seq[24:])]
    for full in (0, 1):
        if full:
            records.append(record("spanning", "1", 1955, "40M1001N40M", seq))
        result = s.run(write_bam(tmp_path / f"skip-{full}.bam", records),
                       FusionBreakpoint("1", 2000, "+"), FusionBreakpoint("1", 3000, "+"),
                       dense_support=dense, budget=None if dense else SVSearchBudget(flank=1000),
                       include_regional_candidates=False)
        assert result["status"] == "splice_ambiguous_candidates"
        path, join = sv_path_rows(result)
        assert path["sequence"] == seq
        assert join["relation"] == "splice_ambiguous_event_junction"
        assert join["support_scope"] == ("complete_input_direct_junction_observations" if dense
                                          else "built_direct_observations")
        assert join["direct_fragments"] == 2 + full
        assert join["junction_fragments"] == full and join["junction_unassessed"] is None
        assert join["upstream_fragments"] == join["upstream_unassessed"] == ""
        if full:
            assert result["observations"][join["junction_observation"]]["identity"][1] == "spanning"
        else:
            assert join["junction_observation"] is None


def test_colo829_sv3_bounded_discovery_keeps_placed_join(tmp_path):
    """The selected-site alignments support the junction but do not supply its frame."""
    from isovar import SVSearchBudget, assess_sv_rna_junction

    data = Path(__file__).parent / "data" / "colo829_whole_run"
    with gzip.open(data / "ensembl87_cnih3_models.json.gz") as handle:
        references = [FusionReference(**model) for model in json.load(handle)["models"]]
    with pysam.AlignmentFile(str(data / "SRR8615617.cnih3_source_candidates.grch38.bam")) as bam:
        result = reconstruct_sv_rna(
            bam, event_id="COLO829_SOMATIC_SV3_DEL", reference_name="GRCh38",
            donor=FusionBreakpoint("chr1", 224595102, "+"),
            acceptor=FusionBreakpoint("chr1", 224598323, "+"),
            regions=[], references=references, sample_id="COLO829", source="SRR8615617",
            event_provenance={"vcf": "colo829-sv-grch38.vcf"},
            read_collector=ReadCollector(soft_clips="raw"),
            budget=SVSearchBudget(flank=10000, timeout_seconds=180), max_paths=1)
    path, = result["paths"]
    assert path["event_linkage"]["status"] == "breakpoint_junction"
    junction, = path["junctions"]
    assert junction["unplaced_bases"] == "CTATAGTAGAACTTCTTTT"
    assert junction["direct_support"]["fragments"] == 3
    assert set(junction["path_support"]["windows"]) == {"junction"}
    assert path["frame_status"] == "no_gene_anchor"
    assert not path["translations"]

    # Two of the six original records carry annotated splices, including
    # one matching only an outer flank. Neither supplies the join.
    subset = data / "SMAFI23EHXSO.sv3.bam"
    index = str(tmp_path / "subset.bai")
    pysam.index("-o", index, str(subset))
    with pysam.AlignmentFile(subset, index_filename=index) as bam:
        for flank in (1000, 10000):
            check = assess_sv_rna_junction(
                result, bam, references, source="SMAFI23EHXSO", path_id=path["path_id"], junction_index=0,
                junction_flank=150, anchor_bases=100, budget=SVSearchBudget(flank=flank, max_query_bases=17000))
            assert check["budget"]["query_bases"] == 16749 < check["scanned_query_bases"]
            assert len(check["window_sequence"]) == 319
            assert check["sequence_fragments"] == check["both_anchor_fragments"] == 4
            assert check["regional_annotated_splice_fragments"] == 2
            assert check["exact_placement_fragments"] == check["exon_linked_fragments"] == 0
            assert check["annotated_skip_fragments"] == 0
            rows = check["witnesses"]
            assert len(rows) == 4  # The disjoint 1 kb queries can fetch a record twice.
            assert {r["window_skips"] for r in rows} == {"224595097-224598319"}
            assert {r["query_name"].split("/")[1] for r in rows} == {
                "36836605", "133366050", "159716678", "231344363"}
            assert all(r["source"] == "SMAFI23EHXSO" and r["path_source"] == "SRR8615617" for r in rows)
    assert junction["direct_support"]["fragments"] == 3 and not path["translations"]


@pytest.mark.parametrize("dense", [False, True])
@pytest.mark.parametrize("strand", ["+", "-"])
def test_exact_splice_chain_requires_one_observation(tmp_path, monkeypatch, dense, strand):
    from isovar import sv_rna_stream

    # Force a batch boundary between templates, including in the recount.
    monkeypatch.setattr(sv_rna_stream, "SUPPORT_BATCH_BASES", 1)
    s = Scenario(strand)
    records = (aligned("left", s.sequence[:330], s.positions[:330])
               + aligned("right", s.sequence[190:], s.positions[190:]))
    for full in (0, 1):
        if full:
            records += aligned("spanning", *antisense(s.sequence, s.positions))
        result = s.run(write_bam(tmp_path / f"splice-{full}.bam", records), dense_support=dense)
        path, = result["paths"]
        junction, = path["junctions"]
        row = junction["path_support"]
        assert row["scope"] == ("complete_input_direct_junction_observations" if dense else "built_direct_observations")
        assert (row["upstream_splice"], row["downstream_splice"]) == (100, 550)
        windows = row["windows"]
        assert {k: v["fragments"] for k, v in windows.items()} == dict(
            junction=2 + full, upstream=1 + full, downstream=1 + full, both=full)
        assert windows["both"]["query_interval"] == [82, 568]
        example = windows["both"]["example_observation"]
        if full:
            assert example in junction["direct_observations"]
            assert result["observations"][example]["identity"][1] == "spanning"
        else:
            assert example is None


@pytest.mark.parametrize("strand", ["+", "-"])
def test_dense_recount_includes_pure_insertions(tmp_path, strand):
    s = Scenario()
    bp = FusionBreakpoint("1", 2100, strand)
    seq = s.sequence[150:200] + "GACAT" + s.sequence[200:250]
    records = [record(str(i), "1", 2050, "50M5I50M", seq) for i in range(3)]
    records += [record("other", "1", 2010, "50M5I50M", seq)]
    bam = write_bam(tmp_path / "ins.bam", records)
    for dense in (False, True):
        result = s.run(bam, bp, bp, dense_support=dense)
        junction, = spanning(result, "breakpoint_junction")
        assert junction["kinds"] == ["I"]
        assert junction["direct_support"]["fragments"] == 3
        assert junction["path_support"]["windows"]["junction"]["fragments"] == 3
        assert junction["unplaced_bases"] == ("GACAT" if strand == "+" else "ATGTC")


@pytest.mark.parametrize("dense", [False, True])
def test_mates_and_duplicate_placements_do_not_phase_the_two_splices(tmp_path, dense):
    s = Scenario()
    first = aligned("pair", s.sequence[:330], s.positions[:330], flag=65)
    second = aligned("pair", s.sequence[190:], s.positions[190:], flag=129)
    bam = write_bam(tmp_path / "pair.bam", second + first + first, header=HEADER)
    result = s.run(bam, dense_support=dense)
    junction, = spanning(result, "event_compatible_junction")
    windows = junction["path_support"]["windows"]
    assert {k: v["fragments"] for k, v in windows.items()} == dict(junction=1, upstream=1, downstream=1, both=0)


def test_deletion_matching_annotated_exons_does_not_supply_splice_evidence(tmp_path):
    s = Scenario()
    records = aligned("deletion", s.sequence, s.positions)
    for read in records:
        if read.reference_name == "1":
            read.cigarstring = read.cigarstring.replace("N", "D")
    result = s.run(write_bam(tmp_path / "deletion.bam", link(records)))
    junction, = spanning(result, "event_compatible_junction")
    windows = junction["path_support"]["windows"]
    assert windows["junction"]["fragments"] == windows["downstream"]["fragments"] == 1
    assert windows["upstream"]["fragments"] == windows["both"]["fragments"] == 0


@pytest.mark.parametrize("strand", ["+", "-"])
def test_bounded_splice_priority_keeps_nearby_skip_ambiguous(tmp_path, strand):
    from isovar import SVSearchBudget

    # Position shifts of +5 and -4 mimic SV3. Both sites are near the
    # nomination but cannot place the literal adjacency on its diagonal.
    nearby = [record(f"near{i}", "1", 1955, "40M1001N40M", "ACGT" * 20) for i in range(4)]
    distant = [record(f"far{i}", "1", 1760, "40M1400N40M", "GATC" * 20) for i in range(12)]
    bam_path = write_bam(tmp_path / "skips.bam", nearby + distant)
    first, second = (2000, 3000) if strand == "+" else (3000, 2000)
    with pysam.AlignmentFile(bam_path) as bam:
        result = reconstruct_sv_rna(
            bam, event_id="del", reference_name="test", donor=FusionBreakpoint("1", first, strand),
            acceptor=FusionBreakpoint("1", second, strand), regions=[], references=[], sample_id="test",
            source="long", event_provenance={"caller": "test"}, max_paths=1,
            budget=SVSearchBudget(flank=1000), assemble=False)
    path, = result["paths"]
    join, = path["junctions"]
    assert join["relation"] == "splice_ambiguous_event_junction"
    assert join["direct_support"]["fragments"] == 4
    assert sorted(join["breakpoint_assignment"]) == [-4, 5]
    assert not path["translations"]
    assert any(s.get("unexplored") and s["fragments"] == 12 for s in result["seeds"])

@pytest.mark.parametrize("strand", ["+", "-"])
def test_seed_index_matches_exhaustive_search_with_repeats_and_unplaced_bases(strand):
    from isovar.sv_rna import _SeedSearchState
    from isovar.sv_rna_event import contains_seed

    state = _SeedSearchState()
    coords = tuple(("1", i, strand) for i in range(250, 270))
    if strand == "-":
        coords = coords[::-1]
    paths = [
        ("ACGT" * 5, coords),
        ("ACGT" * 10, coords + coords),
        ("GG" + "ACGT" * 5, (None, None) + coords),
        ("ACGT" * 5, tuple(("2", i, strand) for i in range(20))),
    ]
    for path in paths:
        state.paths[path] = ([], set())
        state.reconstruction_scopes[path].add("regional")
        state.end_reasons[path].add(("3prime", "observations_end"))
        state.index_path(path)
    for core in [
        ("ACGT", coords[:4]), ("ACGT", (None,) + coords[1:4]), ("ACGT", (None,) * 4),
        ("ACGT", coords[5:9]), ("GTAC", coords[-2:] + coords[:2]), ("GGAC", (None, None) + coords[:2]),
    ]:
        assert list(state.containing_paths(core)) == [p for p in paths if contains_seed(p, core)]
    state.remove_path(paths[1])
    assert list(state.containing_paths(("GTAC", coords[-2:] + coords[:2]))) == []


def test_identical_junction_reads_avoid_second_extension_and_retain_support(tmp_path, monkeypatch):
    from isovar import sv_rna

    scenario = Scenario()
    reads = [r for i in range(3)
             for r in aligned(f"same{i}", scenario.sequence[200:300], scenario.positions[200:300])]
    original = sv_rna.extend_path_both_directions
    calls = []

    def track(*args, **kwargs):
        calls.append(type(args[2]))
        return original(*args, **kwargs)

    monkeypatch.setattr(sv_rna, "extend_path_both_directions", track)
    result = scenario.run(write_bam(tmp_path / "same.bam", reads), *scenario.exact)
    path, = result["paths"]
    assert path["sequence"] == scenario.sequence[200:300]
    assert path["reconstruction_scopes"] == ["regional", "seed_spanning"]
    assert path["junctions"][0]["direct_support"]["fragments"] == 3
    assert calls == [sv_rna.SvObservationStore]


def test_deep_long_read_extension_limits_preserve_direct_counts(tmp_path):
    from isovar import SVSearchBudget

    scenario = Scenario()
    reads = [record(f"long{k}", "1", 1040, "60M1900N1440M", "ACGT" * 375) for k in range(15)]
    result = scenario.run(
        write_bam(tmp_path / "deep.bam", reads), references=[scenario.donor_ref],
        budget=SVSearchBudget(flank=10000, max_query_bases=30000),
        max_paths=5, max_extension_segments=10,
    )
    assert result["parameters"]["effective_max_extension_segments"] == 4
    assert "long_read_segment_limit" in result["limitations"]
    assert "seed_segment_limit" in result["limitations"]
    join, = spanning(result, "regional_novel_junction")
    assert join["direct_support"]["fragments"] == 15
    assert result["observation_counts"]["built_reads"] < 15


def test_long_read_regional_seed_limit_records_unexplored_joins(tmp_path):
    from isovar import SVSearchBudget

    scenario = Scenario()
    reads = [
        record(f"regional{i}-{k}", "1", 1040, f"60M{1900 + i}N1440M", "ACGT" * 375)
        for i in range(6) for k in range(3)
    ]
    result = scenario.run(
        write_bam(tmp_path / "regional.bam", reads), references=[scenario.donor_ref],
        budget=SVSearchBudget(flank=10000, max_query_bases=12000),
        max_paths=10, max_extension_segments=10, assemble=False,
    )
    assert "regional_seed_base_limit" in result["limitations"]
    unexplored = [s for s in result["seeds"] if s.get("unexplored")]
    assert len(unexplored) == 2
    assert all(s["reason"] == "regional_seed_base_limit" and s["fragments"] == 3 for s in unexplored)
    assert result["observation_counts"]["built_reads"] == 8
