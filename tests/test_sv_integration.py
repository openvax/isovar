# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Integration tests for unified SV-RNA reconstruction in run_isovar and protein-sequences (#795)."""

from types import SimpleNamespace

import pandas as pd
import pysam
import pytest
from varcode import StructuralVariant

from isovar import (
    ProteinSequenceCreator,
    ReadCollector,
    isovar_results_to_dataframe,
    run_isovar,
)
from isovar.cli import commands
from isovar.dataframe_helpers import protein_sequences_generator_to_dataframe
from isovar.sv_integration import load_sv_source_records, sv_protein_sequences_generator
from tests.test_sv_rna import aligned, link
from tests.testing_helpers import data_path


# Donor exon on contig "1" [1000, 1030): 30 bp = 10 codons (M A E G S K V L R P)
# Acceptor exon on contig "2" [2000, 2027): 27 bp = 8 novel codons + TAA stop (F W D Y I N Q K *)
DONOR_DNA = "ATGGCAGAAGGTTCTAAAGTTCTTCGTCCT"
ACCEPTOR_DNA = "TTTTGGGATTATATTAATCAGAAATAA"
EXPECTED_CHIMERIC_AA = "MAEGSKVLRPFWDYINQK"


def _make_fake_genome(contig_donor="1", contig_acceptor="2"):
    class FakeGene:
        def __init__(self, gid, name):
            self.id = gid
            self.name = name
            self.transcripts = []
            self.is_protein_coding = True
            self.biotype = "protein_coding"

        def __lt__(self, other):
            return self.id < other.id

        def __eq__(self, other):
            return isinstance(other, FakeGene) and self.id == other.id

        def __hash__(self):
            return hash(self.id)

    class FakeTranscript:
        def __init__(self, tid, name, gene, contig, start_1, end_1, seq):
            self.id = tid
            self.name = name
            self.gene = gene
            self.gene_id = gene.id
            self.gene_name = gene.name
            self.contig = contig
            self.strand = "+"
            self.on_backward_strand = False
            self.exons = [SimpleNamespace(start=start_1, end=end_1)]
            self.sequence = seq
            self.contains_start_codon = True
            self.contains_stop_codon = True
            self.start_codon_complete = True
            self.stop_codon_complete = True
            self.first_start_codon_spliced_offset = 0
            self.last_stop_codon_spliced_offset = len(seq) - 1
            self.start_codon_positions = [start_1, start_1 + 1, start_1 + 2]
            self.stop_codon_positions = [end_1 - 2, end_1 - 1, end_1]
            self.is_protein_coding = True

        def __lt__(self, other):
            return self.id < other.id

        def __eq__(self, other):
            return isinstance(other, FakeTranscript) and self.id == other.id

        def __hash__(self):
            return hash(self.id)

    donor_gene = FakeGene("ENSG_DONOR1", "DONOR1")
    donor_tx = FakeTranscript(
        "ENST_DONOR1",
        "DONOR1-201",
        donor_gene,
        contig_donor,
        1001,
        1039,
        DONOR_DNA + "GCCGCTTAA",
    )
    donor_gene.transcripts.append(donor_tx)

    acceptor_gene = FakeGene("ENSG_ACC2", "ACC2")
    acceptor_tx = FakeTranscript(
        "ENST_ACC2",
        "ACC2-201",
        acceptor_gene,
        contig_acceptor,
        2001,
        2027,
        ACCEPTOR_DNA,
    )
    acceptor_gene.transcripts.append(acceptor_tx)

    genes_by_contig = {contig_donor: [donor_gene], contig_acceptor: [acceptor_gene]}
    tx_by_id = {donor_tx.id: donor_tx, acceptor_tx.id: acceptor_tx}

    class FakeGenome:
        reference_name = "GRCh38"
        release = 115
        species = SimpleNamespace(latin_name="homo_sapiens")
        fasta = None

        def contigs(self):
            return [contig_donor, contig_acceptor]

        def genes_at_locus(self, contig, start, end=None):
            return genes_by_contig.get(contig, [])

        def transcripts_at_locus(self, contig, start, end=None):
            return [t for g in genes_by_contig.get(contig, []) for t in g.transcripts]

        def transcript_by_id(self, tid):
            return tx_by_id[tid]

    return FakeGenome()


def _write_chimeric_bam(tmp_path, *, contig_donor="1", contig_acceptor="2", n_reads=3):
    header = pysam.AlignmentHeader.from_dict(
        dict(
            SQ=[dict(SN=contig_donor, LN=20000), dict(SN=contig_acceptor, LN=20000)],
            RG=[dict(ID="a")],
        )
    )
    fusion_seq = DONOR_DNA + ACCEPTOR_DNA
    placements = (
        [(contig_donor, 1000 + i, "+") for i in range(len(DONOR_DNA))]
        + [(contig_acceptor, 2000 + i, "+") for i in range(len(ACCEPTOR_DNA))]
    )
    unsorted = tmp_path / "sv_unsorted.bam"
    bam_path = tmp_path / "sv_sorted.bam"
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for i in range(n_reads):
            recs = link(aligned(f"fus_read_{i}", fusion_seq, placements))
            for r in recs:
                # Re-bind to this BAM header if contig names use chr prefix
                seg = pysam.AlignedSegment(header)
                seg.query_name = r.query_name
                seg.reference_id = header.get_tid(
                    contig_donor if r.reference_name == "1" else contig_acceptor
                )
                seg.reference_start = r.reference_start
                seg.cigarstring = r.cigarstring
                seg.flag = r.flag
                seg.query_sequence = r.query_sequence
                seg.query_qualities = r.query_qualities
                seg.mapping_quality = r.mapping_quality
                seg.set_tag("RG", "a")
                sa = r.get_tag("SA")
                if contig_donor != "1":
                    sa = sa.replace("1,", f"{contig_donor},").replace("2,", f"{contig_acceptor},")
                seg.set_tag("SA", sa)
                out.write(seg)
    pysam.sort("-o", str(bam_path), str(unsorted))
    pysam.index(str(bam_path))
    return bam_path


def _write_sv_vcf(
    tmp_path,
    *,
    contig_donor="1",
    contig_acceptor="2",
    name="sv.vcf",
    reference_header=None,
):
    vcf_path = tmp_path / name
    ref_line = f"##reference={reference_header}\n" if reference_header else ""
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        f"{ref_line}"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"{contig_donor}\t1030\tBND_DONOR1_ACC2\tT\tT[{contig_acceptor}:2001[\t.\tPASS\tSVTYPE=BND\n"
    )
    return vcf_path


def test_run_isovar_with_sv_vcf_produces_unified_isovar_result(tmp_path, monkeypatch):
    bam_path = _write_chimeric_bam(tmp_path)
    sv_vcf = _write_sv_vcf(tmp_path)
    genome = _make_fake_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])

    results = run_isovar(
        variants=(),
        alignment_file=str(bam_path),
        sv_variants=str(sv_vcf),
        sv_genome=genome,
        read_collector=ReadCollector(soft_clips="raw"),
        protein_sequence_creator=ProteinSequenceCreator(),
        nc_orf_catalog=None,
    )
    assert len(results) == 1
    res = results[0]
    assert getattr(res.variant, "is_structural", False) is True
    assert res.sv_rna_result is not None
    assert res.sv_rna_result["event_id"] == "BND_DONOR1_ACC2"
    assert res.num_alt_reads == 3
    assert res.num_alt_fragments == 3
    assert res.top_protein_sequence is not None
    assert res.top_protein_sequence.amino_acids == EXPECTED_CHIMERIC_AA
    assert res.top_protein_sequence.ends_with_stop_codon is True
    assert res.top_protein_sequence.mutation_start_idx == 10
    assert res.top_protein_sequence.mutation_end_idx == len(EXPECTED_CHIMERIC_AA)
    assert res.top_protein_sequence.gene_names == ["DONOR1"]
    assert res.top_protein_sequence.transcript_ids == ["ENST_DONOR1"]
    from isovar import RNACandidateSet, candidates_from_result
    native = candidates_from_result(res, sample_id="sample", source=str(bam_path))
    assert any(c.amino_acids == EXPECTED_CHIMERIC_AA for c in native)
    assert RNACandidateSet.from_dict(native.to_dict()) == native

    df = isovar_results_to_dataframe(results)
    assert len(df) == 1
    assert df.loc[0, "protein_sequence"] == EXPECTED_CHIMERIC_AA
    assert df.loc[0, "protein_sequence_gene_names"] == "DONOR1"
    assert df.loc[0, "num_alt_reads"] == 3
    assert df.loc[0, "num_alt_fragments"] == 3


def test_sv_contig_alias_adaptation_chr_vcf_against_non_chr_bam(tmp_path, monkeypatch):
    bam_path = _write_chimeric_bam(tmp_path, contig_donor="1", contig_acceptor="2")
    sv_vcf = _write_sv_vcf(tmp_path, contig_donor="chr1", contig_acceptor="chr2")
    genome = _make_fake_genome(contig_donor="1", contig_acceptor="2")
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])

    results = run_isovar(
        variants=(),
        alignment_file=str(bam_path),
        sv_variants=sv_vcf,
        sv_genome=genome,
        read_collector=ReadCollector(soft_clips="raw"),
        nc_orf_catalog=None,
    )
    assert len(results) == 1
    assert results[0].top_protein_sequence is not None
    assert results[0].top_protein_sequence.amino_acids == EXPECTED_CHIMERIC_AA


def test_sv_variants_accepts_bare_structural_variant_and_exploratory_orfs(tmp_path, monkeypatch):
    bam_path = _write_chimeric_bam(tmp_path)
    genome = _make_fake_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    sv = StructuralVariant(
        "1",
        1030,
        "BND",
        ref="T",
        alt="T[2:2001[",
        genome=genome,
    )

    with pysam.AlignmentFile(str(bam_path)) as bam:
        pairs = list(
            sv_protein_sequences_generator(
                [sv],
                bam,
                genome=genome,
                read_collector=ReadCollector(soft_clips="raw"),
                protein_sequence_creator=ProteinSequenceCreator(max_protein_sequences_per_variant=0),
                sv_options={"include_exploratory_orfs": True},
            )
        )
    assert len(pairs) == 1
    _variant, prots = pairs[0]
    assert any(p.amino_acids == EXPECTED_CHIMERIC_AA for p in prots)

    df = protein_sequences_generator_to_dataframe(pairs)
    assert EXPECTED_CHIMERIC_AA in set(df["amino_acids"])
    assert (df["num_supporting_fragments"] >= 3).any()


def test_load_sv_source_records_rejects_non_sv_object():
    with pytest.raises(ValueError, match="structural variants"):
        load_sv_source_records([object()], reference_name="GRCh38")


def test_run_isovar_auto_partitions_structural_variants_from_variants(tmp_path, monkeypatch, caplog):
    """#830: run_isovar(variants=...) auto-partitions StructuralVariant objects into run_sv_variants."""
    from varcode import Variant, VariantCollection, load_vcf

    bam_path = _write_chimeric_bam(tmp_path)
    sv_vcf = _write_sv_vcf(tmp_path)
    genome = _make_fake_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])

    # 1. VariantCollection loaded from SV VCF preserves VCF record ID as event_id
    loaded_svs = load_vcf(str(sv_vcf), genome=genome, parse_structural_variants=True)
    results = run_isovar(
        variants=loaded_svs,
        alignment_file=str(bam_path),
        read_collector=ReadCollector(soft_clips="raw"),
        protein_sequence_creator=ProteinSequenceCreator(),
        nc_orf_catalog=None,
    )
    assert len(results) == 1
    assert getattr(results[0].variant, "is_structural", False) is True
    assert results[0].sv_rna_result["event_id"] == "BND_DONOR1_ACC2"
    assert results[0].top_protein_sequence is not None
    assert results[0].top_protein_sequence.amino_acids == EXPECTED_CHIMERIC_AA

    # 2. Mixed small Variant + StructuralVariant + opaque unresolved <BND> skips unresolved SV with warning
    snv = Variant("1", 1010, "G", "A", genome=genome, normalize_contig_names=False)
    sv = loaded_svs[0]
    unresolved_bnd = StructuralVariant("1", 1050, "BND", ref="A", alt="<BND>", genome=genome)
    caplog.set_level("WARNING", logger="isovar")
    mixed = run_isovar(
        variants=VariantCollection([snv, sv, unresolved_bnd]),
        alignment_file=str(bam_path),
        read_collector=ReadCollector(soft_clips="raw"),
        protein_sequence_creator=ProteinSequenceCreator(),
        nc_orf_catalog=None,
    )
    assert len(mixed) == 2
    assert mixed[0].variant == snv
    assert getattr(mixed[1].variant, "is_structural", False) is True
    assert mixed[1].top_protein_sequence.amino_acids == EXPECTED_CHIMERIC_AA
    assert "Skipping unresolved structural variant" in caplog.text

    # 3. Path-like variants input parses structural variants directly
    monkeypatch.setattr("varcode.reference.infer_genome", lambda name: (genome, False))
    monkeypatch.setattr("varcode.vcf.infer_genome", lambda name: (genome, False))
    sv_vcf_with_ref = _write_sv_vcf(tmp_path, name="sv_ref.vcf", reference_header="GRCh38")
    from_path = run_isovar(
        variants=sv_vcf_with_ref,
        alignment_file=str(bam_path),
        read_collector=ReadCollector(soft_clips="raw"),
        nc_orf_catalog=None,
    )
    assert len(from_path) == 1
    assert from_path[0].sv_rna_result["event_id"] == "BND_DONOR1_ACC2"
    assert from_path[0].top_protein_sequence.amino_acids == EXPECTED_CHIMERIC_AA


def test_cli_run_and_protein_sequences_with_sv_in_vcf_standalone_and_combined(tmp_path, monkeypatch):
    bam_path = _write_chimeric_bam(tmp_path)
    sv_vcf = _write_sv_vcf(tmp_path)
    genome = _make_fake_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    monkeypatch.setattr("varcode.reference.infer_genome", lambda name: (genome, False))
    monkeypatch.setattr("varcode.vcf.infer_genome", lambda name: (genome, False))

    # 1. Standalone `isovar run --vcf <sv.vcf> ...`
    run_out = tmp_path / "sv_run.csv"
    commands.run([
        "run",
        "--vcf", str(sv_vcf),
        "--genome", "GRCh38",
        "--bam", str(bam_path),
        "--soft-clips", "raw",
        "--output", str(run_out),
        "--log-level", "ERROR",
    ])
    df_run = pd.read_csv(run_out)
    assert len(df_run) == 1
    assert df_run.loc[0, "protein_sequence"] == EXPECTED_CHIMERIC_AA
    assert df_run.loc[0, "num_alt_fragments"] == 3

    # 2. Standalone `isovar protein-sequences --vcf <sv.vcf> ...`
    prot_out = tmp_path / "sv_proteins.csv"
    commands.run([
        "protein-sequences",
        "--vcf", str(sv_vcf),
        "--genome", "GRCh38",
        "--bam", str(bam_path),
        "--soft-clips", "raw",
        "--output", str(prot_out),
        "--log-level", "ERROR",
    ])
    df_prot = pd.read_csv(prot_out)
    assert len(df_prot) == 1
    assert df_prot.loc[0, "amino_acids"] == EXPECTED_CHIMERIC_AA
    assert df_prot.loc[0, "gene_names"] == "DONOR1"
    assert df_prot.loc[0, "num_supporting_fragments"] == 3


def test_cli_run_combined_small_variants_and_sv_via_repeatable_vcf(tmp_path, monkeypatch):
    """Repeatable `--vcf` (b16 small variants + SV VCF) emits both in one unified DataFrame."""
    sv_vcf = _write_sv_vcf(tmp_path, reference_header="GRCm38")
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    out_csv = tmp_path / "combined_run.csv"
    commands.run([
        "run",
        "--vcf", data_path("data/b16.f10/b16.vcf"),
        "--vcf", str(sv_vcf),
        "--bam", data_path("data/b16.f10/b16.combined.sorted.bam"),
        "--output", str(out_csv),
        "--log-level", "ERROR",
    ])
    df = pd.read_csv(out_csv)
    # 4 B16 small variants (3 expressed: chr13 Klf6 fs, chr9, chrX) + 1 SV record
    assert len(df) == 5
    assert df["passes_all_filters"].iloc[:4].sum() == 3


def test_cli_sv_vcf_flag_is_retired_and_headerless_sv_vcf_requires_genome(tmp_path, capsys):
    sv_vcf = _write_sv_vcf(tmp_path)
    out_csv = tmp_path / "err.csv"
    with pytest.raises(SystemExit) as err:
        commands.run([
            "run",
            "--sv-vcf", str(sv_vcf),
            "--bam", data_path("data/b16.f10/b16.combined.sorted.bam"),
            "--output", str(out_csv),
            "--log-level", "ERROR",
        ])
    assert err.value.code == 2
    assert "--sv-vcf" in capsys.readouterr().err

    with pytest.raises(SystemExit) as err:
        commands.run([
            "run",
            "--vcf", str(sv_vcf),
            "--bam", data_path("data/b16.f10/b16.combined.sorted.bam"),
            "--output", str(out_csv),
            "--log-level", "ERROR",
        ])
    assert err.value.code == 2
    assert "--genome" in capsys.readouterr().err


def _make_single_contig_multi_exon_genome():
    """Single-contig gene with 2 exons for DEL/DUP/CNV/INS tests.

    Exon 1: 1-based [1001, 1030] (0-based [1000, 1030)): DONOR_DNA (10 codons: MAEGSKVLRP)
    Exon 2: 1-based [1201, 1230] (0-based [1200, 1230)): 10 codons (A A A G G G S S S *)
    Exon 3: 1-based [1401, 1427] (0-based [1400, 1427)): ACCEPTOR_DNA (FWDYINQK*)
    """
    exon1 = DONOR_DNA  # 30 bp: MAEGSKVLRP
    exon2 = "GCTGCTGCTGGTGGTGGTTCTTCTTCTGCC"  # 30 bp: AAAGGGSSSA
    exon3 = ACCEPTOR_DNA  # 27 bp: FWDYINQK*
    full_seq = exon1 + exon2 + exon3

    class FakeGene:
        def __init__(self, gid, name):
            self.id = gid
            self.name = name
            self.transcripts = []
            self.is_protein_coding = True
            self.biotype = "protein_coding"

        def __lt__(self, other):
            return self.id < other.id

        def __eq__(self, other):
            return isinstance(other, FakeGene) and self.id == other.id

        def __hash__(self):
            return hash(self.id)

    class FakeTranscript:
        def __init__(self, gene):
            self.id = "ENST_MULTI1"
            self.name = "MULTI1-201"
            self.gene = gene
            self.gene_id = gene.id
            self.gene_name = gene.name
            self.contig = "1"
            self.start = 1001
            self.end = 1427
            self.strand = "+"
            self.on_backward_strand = False
            self.exons = [
                SimpleNamespace(start=1001, end=1030),
                SimpleNamespace(start=1201, end=1230),
                SimpleNamespace(start=1401, end=1427),
            ]
            self.exon_intervals = [(1001, 1030), (1201, 1230), (1401, 1427)]
            self.sequence = full_seq
            self.coding_sequence = full_seq
            self.protein_sequence = "MAEGSKVLRPAAAGGGSSSAFWDYINQK"
            self.complete = True
            self.contains_start_codon = True
            self.contains_stop_codon = True
            self.start_codon_complete = True
            self.stop_codon_complete = True
            self.first_start_codon_spliced_offset = 0
            self.last_stop_codon_spliced_offset = len(full_seq) - 1
            self.start_codon_spliced_offsets = [0, 1, 2]
            self.stop_codon_spliced_offsets = [len(full_seq) - 3, len(full_seq) - 2, len(full_seq) - 1]
            self.start_codon_positions = [1001, 1002, 1003]
            self.stop_codon_positions = [1425, 1426, 1427]
            self.is_protein_coding = True

        def spliced_offset(self, position):
            offset = 0
            for ex in self.exons:
                if ex.start <= position <= ex.end:
                    return offset + (position - ex.start)
                offset += ex.end - ex.start + 1
            raise ValueError(f"Position {position} outside exons")

        def __lt__(self, other):
            return self.id < other.id

        def __eq__(self, other):
            return isinstance(other, FakeTranscript) and self.id == other.id

        def __hash__(self):
            return hash(self.id)

    gene = FakeGene("ENSG_MULTI1", "MULTI1")
    tx = FakeTranscript(gene)
    gene.transcripts.append(tx)

    class FakeGenome:
        reference_name = "GRCh38"
        release = 115
        species = SimpleNamespace(latin_name="homo_sapiens")
        fasta = None

        def contigs(self):
            return ["1"]

        def genes_at_locus(self, contig, start, end=None):
            return [gene] if contig == "1" else []

        def gene_ids_at_locus(self, contig, start, end=None):
            return [gene.id] if contig == "1" else []

        def transcripts_at_locus(self, contig, start, end=None):
            return [tx] if contig == "1" else []

        def transcript_ids_at_locus(self, contig, start, end=None):
            return [tx.id] if contig == "1" else []

        def transcript_by_id(self, tid):
            return tx

    return FakeGenome(), exon1, exon2, exon3


def _write_bam_from_segments(tmp_path, name, contigs, build_records):
    header = pysam.AlignmentHeader.from_dict(
        dict(
            SQ=[dict(SN=c, LN=20000) for c in contigs],
            RG=[dict(ID="a")],
        )
    )
    unsorted = tmp_path / f"{name}_unsorted.bam"
    bam_path = tmp_path / f"{name}_sorted.bam"
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for seg in build_records(header):
            out.write(seg)
    pysam.sort("-o", str(bam_path), str(unsorted))
    pysam.index(str(bam_path))
    return bam_path


def test_resolve_sv_adjacencies_covers_ct_strands_cnv_ins_and_single_breakends():
    from isovar.sv_source_preparation import resolve_sv_adjacencies

    # Delly CT orientation mappings
    for ct, expected_sides in [
        ("3to5", ("left", "right")),
        ("5to3", ("right", "left")),
        ("3to3", ("left", "left")),
        ("5to5", ("right", "right")),
    ]:
        sv = StructuralVariant(
            "1", 1030, "BND", ref="T", alt="<TRA>",
            mate_contig="2", mate_start=2001,
            info={"connection_type": ct}, genome="GRCh38",
        )
        geom = resolve_sv_adjacencies(sv)
        assert geom.is_actionable
        assert len(geom.junctions) == 1
        assert (geom.junctions[0][0].keeps, geom.junctions[0][1].keeps) == expected_sides
        assert geom.limitations == ()

    # Sniffles/LUMPY STRANDS orientation mappings (including :count suffix)
    for strands, expected_sides in [
        ("+-", ("left", "right")),
        ("-+:7", ("right", "left")),
        ("++", ("left", "left")),
        ("--", ("right", "right")),
    ]:
        sv = StructuralVariant(
            "1", 1030, "BND", ref="T", alt="<TRA>",
            mate_contig="2", mate_start=2001, genome="GRCh38",
        )
        geom = resolve_sv_adjacencies(sv, vcf_info={"STRANDS": strands})
        assert len(geom.junctions) == 1
        assert (geom.junctions[0][0].keeps, geom.junctions[0][1].keeps) == expected_sides

    # Unoriented <TRA> expands all 4 kept-side pairs with explicit limitation
    unoriented_tra = StructuralVariant(
        "1", 1030, "BND", ref="T", alt="<TRA>",
        mate_contig="2", mate_start=2001, genome="GRCh38",
    )
    geom_un = resolve_sv_adjacencies(unoriented_tra)
    assert len(geom_un.junctions) == 4
    assert "unoriented_breakend_all_orientations_evaluated" in geom_un.limitations

    # CNV variants: CN0/CN1 -> DEL, CN3 -> DUP hypothesis, CN2 -> skipped, untyped CNV -> DEL + DUP
    cn0 = StructuralVariant("1", 1030, "CNV", end=1400, alt="<CN0>", info={"copy_number": 0}, genome="GRCh38")
    assert resolve_sv_adjacencies(cn0).junctions[0][0].keeps == "left"
    assert resolve_sv_adjacencies(cn0).junctions[0][1].keeps == "right"

    cn2 = StructuralVariant("1", 1030, "CNV", end=1400, alt="<CN2>", info={"copy_number": 2}, genome="GRCh38")
    assert not resolve_sv_adjacencies(cn2).is_actionable

    cn3 = StructuralVariant("1", 1030, "CNV", end=1400, alt="<CN3>", info={"copy_number": 3}, genome="GRCh38")
    geom_cn3 = resolve_sv_adjacencies(cn3)
    assert len(geom_cn3.junctions) == 1
    assert (geom_cn3.junctions[0][0].keeps, geom_cn3.junctions[0][1].keeps) == ("right", "left")
    assert "cnv_gain_tandem_duplication_hypothesis" in geom_cn3.limitations

    cnv_untyped = StructuralVariant("1", 1030, "CNV", end=1400, alt="<CNV>", genome="GRCh38")
    geom_cnv = resolve_sv_adjacencies(cnv_untyped)
    assert len(geom_cnv.junctions) == 2
    assert "untyped_cnv_deletion_and_tandem_duplication_hypotheses" in geom_cnv.limitations

    # Single breakends
    sb_left = StructuralVariant("1", 1030, "BND", ref="T", alt="T.", genome="GRCh38")
    geom_sb = resolve_sv_adjacencies(sb_left)
    assert geom_sb.is_actionable
    assert len(geom_sb.single_breakends) == 1
    assert geom_sb.single_breakends[0].keeps == "left"

    sb_right = StructuralVariant("1", 1030, "BND", ref="T", alt=".ACGTT", genome="GRCh38")
    assert resolve_sv_adjacencies(sb_right).single_breakends[0].keeps == "right"

    # Opaque <BND> without mate or single-breakend alt remains non-actionable
    opaque_bnd = StructuralVariant("1", 1030, "BND", ref="T", alt="<BND>", genome="GRCh38")
    assert not resolve_sv_adjacencies(opaque_bnd).is_actionable


def test_symbolic_tra_delly_ct_sniffles_strands_and_unoriented(tmp_path, monkeypatch):
    """Delly <TRA> (CT=3to5), Sniffles <TRA> (STRANDS=+-), and unoriented <TRA> all reconstruct."""
    from varcode import load_vcf

    bam_path = _write_chimeric_bam(tmp_path)
    genome = _make_fake_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])

    tra_cases = [
        ("DELLY_CT", "1\t1030\tDELLY_CT\tT\t<TRA>\t.\tPASS\tSVTYPE=TRA;CHR2=2;END=2001;CT=3to5\n", False),
        ("SNIFFLES_STRANDS", "1\t1030\tSNIFFLES_STRANDS\tT\t<TRA>\t.\tPASS\tSVTYPE=TRA;CHR2=2;POS2=2001;STRANDS=+-\n", False),
        ("UNORIENTED_TRA", "1\t1030\tUNORIENTED_TRA\tT\t<TRA>\t.\tPASS\tSVTYPE=TRA;CHR2=2;END=2001\n", True),
    ]
    for eid, row, expect_unoriented_limitation in tra_cases:
        vcf = tmp_path / f"{eid.lower()}.vcf"
        vcf.write_text(
            "##fileformat=VCFv4.2\n"
            "##reference=GRCh38\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            f"{row}"
        )
        loaded = load_vcf(str(vcf), genome=genome, parse_structural_variants=True)
        results = run_isovar(
            variants=loaded,
            alignment_file=str(bam_path),
            nc_orf_catalog=None,
        )
        assert len(results) == 1
        res = results[0]
        assert res.sv_rna_result["event_id"] == eid
        assert res.top_protein_sequence is not None
        assert res.top_protein_sequence.amino_acids == EXPECTED_CHIMERIC_AA
        assert res.num_alt_fragments == 3
        has_lim = "unoriented_breakend_all_orientations_evaluated" in res.sv_rna_result["limitations"]
        assert has_lim is expect_unoriented_limitation

        # Also verify passing the VCF path directly via sv_variants= recovers the row cleanly
        via_path = run_isovar(
            variants=(),
            alignment_file=str(bam_path),
            sv_variants=str(vcf),
            sv_genome=genome,
            nc_orf_catalog=None,
        )
        assert len(via_path) == 1
        assert via_path[0].top_protein_sequence.amino_acids == EXPECTED_CHIMERIC_AA


def test_symbolic_ins_sequence_resolved_and_rna_discovered(tmp_path, monkeypatch):
    """Both <INS> with SVINSSEQ/INSSEQ and sequence-unresolved <INS> reconstruct mutant protein."""
    from varcode import load_vcf

    genome, exon1, exon2, _exon3 = _make_single_contig_multi_exon_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    # Insert 9 bp ("TTTTGGGAT" -> FWD) after 1-based pos 1021 (7 codons = 21 bp >= SV_MIN_ANCHOR_BASES=18)
    inserted = "TTTTGGGAT"
    # Full exon1 (30bp) with 9bp inserted after offset 21 (1-based 1021): MAEGSKV + FWD + LRP
    seq_cigar_ins = exon1[:21] + inserted + exon1[21:]

    def make_cigar_ins_reads(header):
        segs = []
        for i in range(3):
            seg = pysam.AlignedSegment(header)
            seg.query_name = f"ins_cigar_{i}"
            seg.reference_id = header.get_tid("1")
            seg.reference_start = 1000
            seg.cigarstring = f"21M{len(inserted)}I9M"
            seg.flag = 0
            seg.query_sequence = seq_cigar_ins
            seg.query_qualities = pysam.qualitystring_to_array("I" * len(seq_cigar_ins))
            seg.mapping_quality = 60
            seg.set_tag("RG", "a")
            segs.append(seg)
        return segs

    bam_cigar = _write_bam_from_segments(tmp_path, "ins_cigar", ["1"], make_cigar_ins_reads)

    # 1. Sequence-resolved <INS> with SVINSSEQ -> literal insertion pipeline
    vcf_resolved = tmp_path / "ins_resolved.vcf"
    vcf_resolved.write_text(
        "##fileformat=VCFv4.2\n"
        "##reference=GRCh38\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"1\t1021\tMANTA_INS_SEQ\tT\t<INS>\t.\tPASS\tSVTYPE=INS;SVINSSEQ={inserted}\n"
    )
    loaded_res = load_vcf(str(vcf_resolved), genome=genome, parse_structural_variants=True)
    res_list = run_isovar(variants=loaded_res, alignment_file=str(bam_cigar), nc_orf_catalog=None)
    assert len(res_list) == 1
    r_seq = res_list[0]
    assert getattr(r_seq.variant, "is_structural", False) is True
    assert r_seq.sv_rna_result["event_id"] == "MANTA_INS_SEQ"
    assert r_seq.sv_rna_result["resolution_mode"] == "literal_alt_assembly"
    assert r_seq.top_protein_sequence is not None
    assert r_seq.top_protein_sequence.amino_acids == "MAEGSKVFWDLRP"
    assert r_seq.num_alt_fragments == 3

    # 2. Sequence-unresolved <INS> (no SVINSSEQ/INSSEQ) -> RNA CIGAR I discovery!
    vcf_unres = tmp_path / "ins_unres.vcf"
    vcf_unres.write_text(
        "##fileformat=VCFv4.2\n"
        "##reference=GRCh38\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t1021\tSNIFFLES_INS_NOSEQ\tT\t<INS:ME:ALU>\t.\tPASS\tSVTYPE=INS\n"
    )
    loaded_unres = load_vcf(str(vcf_unres), genome=genome, parse_structural_variants=True)
    unres_list = run_isovar(variants=loaded_unres, alignment_file=str(bam_cigar), nc_orf_catalog=None)
    assert len(unres_list) == 1
    r_unres = unres_list[0]
    assert r_unres.sv_rna_result["event_id"] == "SNIFFLES_INS_NOSEQ"
    assert "unresolved_insertion_sequence_rna_discovery" in r_unres.sv_rna_result["limitations"]
    assert r_unres.top_protein_sequence is not None
    assert r_unres.top_protein_sequence.amino_acids == "MAEGSKVFWDLRP"
    assert r_unres.num_alt_fragments == 3

    # 3. Sequence-unresolved <INS> witnessed ONLY by breakpoint soft-clipped short reads (default ReadCollector!)
    clip_seq = DONOR_DNA + ACCEPTOR_DNA  # 30M aligned to exon1 [1000,1030) + 27S inserted novel stop-bearing tail
    def make_ins_clip_reads(header):
        segs = []
        for i in range(3):
            seg = pysam.AlignedSegment(header)
            seg.query_name = f"ins_clip_{i}"
            seg.reference_id = header.get_tid("1")
            seg.reference_start = 1000
            seg.cigarstring = f"{len(DONOR_DNA)}M{len(ACCEPTOR_DNA)}S"
            seg.flag = 0
            seg.query_sequence = clip_seq
            seg.query_qualities = pysam.qualitystring_to_array("I" * len(clip_seq))
            seg.mapping_quality = 60
            seg.set_tag("RG", "a")
            segs.append(seg)
        return segs

    bam_clip = _write_bam_from_segments(tmp_path, "ins_clip", ["1"], make_ins_clip_reads)
    ins_clip_sv = StructuralVariant("1", 1030, "INS", ref="T", alt="<INS>", genome=genome)
    clip_results = run_isovar(variants=[ins_clip_sv], alignment_file=str(bam_clip), nc_orf_catalog=None)
    assert len(clip_results) == 1
    assert clip_results[0].top_protein_sequence is not None
    assert clip_results[0].top_protein_sequence.amino_acids == EXPECTED_CHIMERIC_AA
    assert clip_results[0].num_alt_fragments == 3

    # Explicit soft_clips="none" is strictly honored!
    dropped_results = run_isovar(
        variants=[ins_clip_sv],
        alignment_file=str(bam_clip),
        read_collector=ReadCollector(soft_clips="none"),
        nc_orf_catalog=None,
    )
    assert len(dropped_results) == 1
    assert dropped_results[0].top_protein_sequence is None


def test_single_breakend_reconstructs_both_clipped_and_sa_discovered_partners(tmp_path, monkeypatch):
    """GRIDSS/Severus single breakend (T.) reconstructs soft-clipped novel sequence AND SA:-discovered partners."""
    genome = _make_fake_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    single_bnd = StructuralVariant("1", 1030, "BND", ref="T", alt="T.", genome=genome)

    # 1. Chimeric SA: split reads discover the unknown chr2 partner directly from RNA
    bam_sa = _write_chimeric_bam(tmp_path)
    res_sa = run_isovar(variants=[single_bnd], alignment_file=str(bam_sa), nc_orf_catalog=None)
    assert len(res_sa) == 1
    assert res_sa[0].top_protein_sequence is not None
    assert res_sa[0].top_protein_sequence.amino_acids == EXPECTED_CHIMERIC_AA
    assert res_sa[0].num_alt_fragments == 3
    assert "single_breakend_partner_unplaced" in res_sa[0].sv_rna_result["limitations"]

    # 2. Breakpoint soft-clipped reads (unplaced viral/novel sequence, no SA:) reconstruct under default ReadCollector
    novel_seq = DONOR_DNA + ACCEPTOR_DNA
    def make_clip_reads(header):
        segs = []
        for i in range(3):
            seg = pysam.AlignedSegment(header)
            seg.query_name = f"sb_clip_{i}"
            seg.reference_id = header.get_tid("1")
            seg.reference_start = 1000
            seg.cigarstring = f"{len(DONOR_DNA)}M{len(ACCEPTOR_DNA)}S"
            seg.flag = 0
            seg.query_sequence = novel_seq
            seg.query_qualities = pysam.qualitystring_to_array("I" * len(novel_seq))
            seg.mapping_quality = 60
            seg.set_tag("RG", "a")
            segs.append(seg)
        return segs

    bam_clip = _write_bam_from_segments(tmp_path, "sb_clip", ["1", "2"], make_clip_reads)
    res_clip = run_isovar(variants=[single_bnd], alignment_file=str(bam_clip), nc_orf_catalog=None)
    assert len(res_clip) == 1
    assert res_clip[0].top_protein_sequence is not None
    assert res_clip[0].top_protein_sequence.amino_acids == EXPECTED_CHIMERIC_AA
    assert res_clip[0].num_alt_fragments == 3


def test_cnv_loss_gain_untyped_and_neutral_cn2(tmp_path, monkeypatch, caplog):
    """<CN0>/<CN1> deletion, <CN3> tandem dup, and untyped <CNV> reconstruct; <CN2> is skipped."""
    genome, exon1, exon2, exon3 = _make_single_contig_multi_exon_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])

    # 1. Exon-2 deletion spanning 1-based [1031, 1400]: joins exon1 end (1030) to exon3 start (1401)
    # Breakpoints: start=1030 (keeps left -> 1030), end=1400 (end+1=1401 keeps right -> 1401).
    # Wait:exon1->exon3 splice join across deletion is at exact breakpoint diagonal!
    # Make breakpoints inside exon1 (1024) and inside exon3 (1407) so it's unambiguously not an annotated splice:
    # Delete 1-based [1025, 1406] (start=1024, end=1406): keeps exon1[:24] (MAEGSKVL) + exon3[6:] (DYINQK*)
    del_seq = exon1[:24] + exon3[6:]
    def make_del_reads(header):
        segs = []
        for i in range(3):
            seg = pysam.AlignedSegment(header)
            seg.query_name = f"cn0_del_{i}"
            seg.reference_id = header.get_tid("1")
            seg.reference_start = 1000
            # 24M covering [1000,1024), 382D skipping [1024,1406), 21M covering [1406,1427)
            seg.cigarstring = f"24M{1406 - 1024}D{len(exon3) - 6}M"
            seg.flag = 0
            seg.query_sequence = del_seq
            seg.query_qualities = pysam.qualitystring_to_array("I" * len(del_seq))
            seg.mapping_quality = 60
            seg.set_tag("RG", "a")
            segs.append(seg)
        return segs

    bam_del = _write_bam_from_segments(tmp_path, "cnv_del", ["1"], make_del_reads)
    cn0 = StructuralVariant("1", 1024, "CNV", end=1406, ref="N", alt="<CN0>", info={"copy_number": 0}, genome=genome)
    cn1 = StructuralVariant("1", 1024, "CNV", end=1406, ref="N", alt="<CN1>", info={"copy_number": 1}, genome=genome)
    cn2 = StructuralVariant("1", 1024, "CNV", end=1406, ref="N", alt="<CN2>", info={"copy_number": 2}, genome=genome)
    untyped_cnv = StructuralVariant("1", 1024, "CNV", end=1406, ref="N", alt="<CNV>", genome=genome)

    caplog.set_level("WARNING", logger="isovar")
    del_results = run_isovar(
        variants=[cn0, cn1, cn2, untyped_cnv],
        alignment_file=str(bam_del),
        nc_orf_catalog=None,
    )
    # CN2 is skipped with warning; CN0, CN1, and untyped CNV all reconstruct!
    assert len(del_results) == 3
    assert "Skipping unresolved structural variant" in caplog.text
    for res in del_results:
        assert res.top_protein_sequence is not None
        assert res.top_protein_sequence.amino_acids == "MAEGSKVLDYINQK"
        assert res.num_alt_fragments == 3

    # 2. <CN3> tandem duplication of exon1+exon2: 1-based start=1000, end=1230 ->
    # tandem junction joins 1-based end=1230 (keeps left -> exon2 end) back to start+1=1001 (keeps right -> exon1 start)!
    # Chimeric back-spliced read: exon2 [1200,1230) -> exon1 [1000,1030) via SA: split alignment!
    dup_seq = exon2 + exon1  # 30 bp exon2 (AAAGGGSSSA) + 30 bp exon1 (MAEGSKVLRP)
    def make_dup_reads(header):
        segs = []
        for i in range(3):
            prim = pysam.AlignedSegment(header)
            prim.query_name = f"cn3_dup_{i}"
            prim.reference_id = header.get_tid("1")
            prim.reference_start = 1200
            prim.cigarstring = f"{len(exon2)}M{len(exon1)}S"
            prim.flag = 0
            prim.query_sequence = dup_seq
            prim.query_qualities = pysam.qualitystring_to_array("I" * len(dup_seq))
            prim.mapping_quality = 60
            prim.set_tag("RG", "a")
            prim.set_tag("SA", f"1,1001,+,{len(exon2)}S{len(exon1)}M,60,0;")

            supp = pysam.AlignedSegment(header)
            supp.query_name = f"cn3_dup_{i}"
            supp.reference_id = header.get_tid("1")
            supp.reference_start = 1000
            supp.cigarstring = f"{len(exon2)}H{len(exon1)}M"
            supp.flag = 2048
            supp.query_sequence = exon1
            supp.query_qualities = pysam.qualitystring_to_array("I" * len(exon1))
            supp.mapping_quality = 60
            supp.set_tag("RG", "a")
            supp.set_tag("SA", f"1,1201,+,{len(exon2)}M{len(exon1)}S,60,0;")

            segs.extend([prim, supp])
        return segs

    bam_dup = _write_bam_from_segments(tmp_path, "cnv_dup", ["1"], make_dup_reads)
    cn3 = StructuralVariant("1", 1000, "CNV", end=1230, ref="N", alt="<CN3>", info={"copy_number": 3}, genome=genome)
    dup_results = run_isovar(variants=[cn3], alignment_file=str(bam_dup), nc_orf_catalog=None)
    assert len(dup_results) == 1
    assert dup_results[0].top_protein_sequence is not None
    assert dup_results[0].top_protein_sequence.amino_acids == "AAAGGGSSSAMAEGSKVLRP"
    assert dup_results[0].num_alt_fragments == 3
    assert "cnv_gain_tandem_duplication_hypothesis" in dup_results[0].sv_rna_result["limitations"]


@pytest.mark.parametrize("sv_type", ["DEL", "DUP", "literal"])
def test_megabase_sv_integrated_fetch_stays_near_breakpoints(tmp_path, monkeypatch, sv_type):
    genome, *_ = _make_single_contig_multi_exon_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    tx = genome.transcript_by_id("ENST_MULTI1")
    tx.exons[1] = SimpleNamespace(start=1_000_001, end=1_000_030)
    tx.exons[2] = SimpleNamespace(start=2_631_401, end=2_631_427)
    if sv_type == "literal":
        from varcode import Variant
        sv = Variant("1", 1025, "C" * (2_631_406 - 1024), "", genome)
    else:
        sv = StructuralVariant("1", 1024, sv_type, end=2_631_406, ref="N", alt=f"<{sv_type}>", genome=genome)
    path = tmp_path / "megabase.bam"
    header = pysam.AlignmentHeader.from_dict(dict(SQ=[dict(SN="1", LN=3_000_000)]))
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for pos in (1000, 1_000_000, 2_631_400):
            read = pysam.AlignedSegment(header)
            read.query_name = f"at-{pos}"
            read.reference_id = 0
            read.reference_start = pos
            read.cigarstring = "30M"
            read.query_sequence = "G" * 30
            read.mapping_quality = 60
            if pos == 1000:
                read.set_tag("SA", "1,1000001,+,30M,60,0;")
            out.write(read)
    pysam.index(str(path))
    queries = []

    class RecordingBam:
        def __getattr__(self, name):
            return getattr(bam, name)

        def fetch(self, contig, start, end, **kwargs):
            queries.append((contig, start, end))
            return bam.fetch(contig, start, end, **kwargs)

    with pysam.AlignmentFile(str(path)) as bam:
        result, = run_isovar([sv], RecordingBam(), nc_orf_catalog=None)
    assert result.sv_rna_result["views"]
    assert queries
    assert all(end <= 11_025 or start >= 2_621_405 for _, start, end in queries)
    assert all(view["acquisition"]["records"] == 2 for view in result.sv_rna_result["views"])


def test_reciprocal_sv_views_share_segment_builds_but_not_evidence_counts(tmp_path, monkeypatch):
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    result, = run_isovar(
        variants=(), alignment_file=str(_write_chimeric_bam(tmp_path)),
        sv_variants=_write_sv_vcf(tmp_path), sv_genome=_make_fake_genome(),
        sv_options={"max_read_groups": 3}, nc_orf_catalog=None, source="library",
    )
    summary = result.sv_rna_result
    assert [v["observation_counts"]["built_reads"] for v in summary["views"]] == [3, 3]
    from isovar import RNACandidateSet, candidates_from_result, sv_path_rows

    replay = candidates_from_result(result, sample_id="sample", source="library")
    assert RNACandidateSet.from_dict(replay.to_dict()) == replay
    assert replay.sv_path_rows == tuple(
        row for view in summary["views"] for row in sv_path_rows(view) if row["row_type"] == "junction"
    )
    assert summary["budget"]["read_groups"] == 3
    # Six primary/supplementary records scanned once; Tier-1 OEA reuses the completed search (#1027).
    assert summary["budget"]["scanned_records"] == 6
    assert result.num_alt_fragments == result.num_alt_reads == 3
    assert result.top_protein_sequence.amino_acids == EXPECTED_CHIMERIC_AA


@pytest.mark.parametrize("options,reason", [
    ({"max_scanned_records": 1}, "scanned_record_limit"),
    ({"max_scanned_records": 6, "rescue_unmapped_tail": True}, "scanned_record_limit"),
    ({"max_read_groups": 2}, "read_group_limit"),
    ({"max_query_bases": 1}, "query_base_limit"),
    ({"timeout_seconds": 1}, "timeout"),
])
def test_sv_budget_shared_by_views_never_returns_partial_protein(tmp_path, monkeypatch, options, reason):
    from isovar import sv_rna_collection

    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    if reason == "timeout":
        ticks = iter([10.0, 12.0])
        monkeypatch.setattr(sv_rna_collection, "monotonic", lambda: next(ticks, 12.0))
    bam_path = _write_chimeric_bam(tmp_path)
    if options.get("rescue_unmapped_tail"):
        unsorted = tmp_path / "with_tail.unsorted.bam"
        with pysam.AlignmentFile(str(bam_path), "rb") as src:
            with pysam.AlignmentFile(str(unsorted), "wb", header=src.header) as dst:
                for rec in src:
                    dst.write(rec)
                tail_seg = pysam.AlignedSegment(src.header)
                tail_seg.query_name = "tail_extra"
                tail_seg.flag = 4
                tail_seg.reference_id = -1
                tail_seg.reference_start = -1
                tail_seg.query_sequence = "ACGT" * 15
                tail_seg.query_qualities = pysam.qualitystring_to_array("I" * 60)
                dst.write(tail_seg)
        bam_path = tmp_path / "with_tail.bam"
        pysam.sort("-o", str(bam_path), str(unsorted))
        pysam.index(str(bam_path))
    genome = _make_fake_genome()
    next_sv = StructuralVariant("1", 15000, "DEL", end=16000, ref="N", alt="<DEL>", genome=genome)
    stopped, following = run_isovar(
        variants=(), alignment_file=str(bam_path), sv_variants=[_write_sv_vcf(tmp_path), next_sv],
        sv_genome=genome, sv_options=options, nc_orf_catalog=None,
        filter_flags=[], filter_thresholds={},
    )
    assert stopped.sv_rna_result["status"] == "unassessed"
    assert stopped.sv_rna_result["budget_exceeded"] == reason
    assert stopped.top_protein_sequence is None
    assert not stopped.passes_all_filters
    assert not stopped.filter_values["sv_rna_within_budget"]
    assert stopped.num_alt_reads == 0
    if options.get("rescue_unmapped_tail"):
        # The reciprocal views completed, then unmapped-tail rescue exceeded the
        # scan limit. Discard even the already translated split reads.
        assert stopped.sv_rna_result["budget"]["read_groups"] == 3
    assert following.sv_rna_result["views"]
    assert following.passes_all_filters
    assert following.filter_values["sv_rna_within_budget"]
    frame = isovar_results_to_dataframe([stopped, following])
    assert frame.loc[0, "sv_rna_budget_exceeded"] == reason
    assert pd.isna(frame.loc[1, "sv_rna_budget_exceeded"])


def test_cli_sv_search_limits():
    from isovar.cli.protein_sequence_args import make_protein_sequences_arg_parser, sv_kwargs_from_args

    args = make_protein_sequences_arg_parser().parse_args([
        "--vcf", "foo.vcf", "--bam", "test.bam", "--include-sv-exploratory-orfs",
        "--sv-max-scanned-records", "52", "--sv-max-read-groups", "20",
        "--sv-max-query-bases", "10000", "--sv-timeout-seconds", "45",
    ])
    assert sv_kwargs_from_args(args) == dict(sv_options=dict(
        max_scanned_records=52, max_read_groups=20, max_query_bases=10000,
        timeout_seconds=45, include_exploratory_orfs=True))


def test_retained_unannotated_sv_does_not_block_mixed_export(tmp_path, monkeypatch):
    from pyensembl import cached_release

    genome = cached_release(87)
    scaffold = "chr17_KI270730v1_random"
    path = tmp_path / "mixed.bam"
    with pysam.AlignmentFile(str(path), "wb", header=dict(
            SQ=[dict(SN=name, LN=10000) for name in ("chr1", scaffold)])):
        pass
    pysam.index(str(path))
    calls = [
        StructuralVariant(c, 120, "INS", ref="N", alt="ACGTACGT", genome=genome)
        for c in ("chr1", scaffold)
    ]
    results = run_isovar(calls, str(path), sv_genome=genome, nc_orf_catalog=None)
    frame = isovar_results_to_dataframe(results)
    assert list(frame["chr"]) == [r.variant.original_contig for r in results]
    assert list(frame["sv_annotation_status"]) == ["available", "unavailable_contig"]
    assert frame.loc[1, "sv_event_id"] == results[1].sv_rna_result["event_id"]
    assert frame.loc[0, "num_overlapping_genes"] == 0
    for column in ("overlapping_gene_names", "overlapping_gene_ids",
                   "overlapping_coding_gene_names", "overlapping_coding_gene_ids",
                   "num_overlapping_genes", "num_overlapping_coding_genes",
                   "num_overlapping_transcripts", "num_overlapping_coding_transcripts"):
        assert pd.isna(frame.loc[1, column])
    assert list(frame["num_alt_reads"]) == [0, 0]

    def broken_lookup(*args, **kwargs):
        raise ValueError("annotation database error")

    monkeypatch.setattr(type(results[0]), "overlapping_genes", broken_lookup)
    with pytest.raises(ValueError, match="annotation database error"):
        results[0].to_record()


def test_sv_cap_preserves_annotated_departure_phases_in_rank_order():
    from isovar.protein_sequence_helpers import distinct_reading_frame_protein_sequences
    from isovar.sv_integration import limit_sv_proteins

    def protein(*phases):
        translation = SimpleNamespace(
            is_sv_translation=True, reading_frame_keys=[("1-forward", phase, 1) for phase in phases])
        return SimpleNamespace(contains_mutation=True, translations=[translation])

    first, redundant, second = protein(0), protein(0), protein(1)
    ranked = [first, redundant, second]
    assert limit_sv_proteins(ranked, 1) == [first, second]
    assert limit_sv_proteins(ranked, 2) == [first, second]
    assert limit_sv_proteins(ranked, 0) == ranked
    unknown, both = protein(), protein(0, 1)
    assert distinct_reading_frame_protein_sequences([unknown, both, *ranked]) == [unknown, both]


def test_sv_review_requires_direct_counts_on_changed_coding_path(tmp_path, monkeypatch):
    from copy import deepcopy

    from varcode.effects import Unresolved

    from isovar import sv_candidates_for_review

    genome = _make_fake_genome()
    tx = genome.transcript_by_id("ENST_DONOR1")
    tx.protein_sequence = "MAEGSKVLRPAA"
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    result, = run_isovar(
        variants=(), sv_genome=genome, alignment_file=str(_write_chimeric_bam(tmp_path)),
        sv_variants=str(_write_sv_vcf(tmp_path)), nc_orf_catalog=None)
    assert not sv_candidates_for_review(result)  # Missing prediction.
    assert not sv_candidates_for_review(result.clone_with_updates(
        predicted_effect=SimpleNamespace(modifies_protein_sequence=False)))
    # First-class RNA-resolved coding status is independent of DNA prediction gaps.
    assert result.has_rna_resolved_protein_change is True
    assert result.rna_resolved_coding_status == "rna_confirmed_protein_change"

    result = result.clone_with_updates(predicted_effect=Unresolved(
        result.variant, tx, "structural_transcript", "No complete spliced sequence is available"))
    view = next(v for v in result.sv_rna_result["views"] if any(p["translations"] for p in v["paths"]))
    path = next(p for p in view["paths"] if p["translations"])
    # The same three fragments can occur in multiple paths. A regional
    # readthrough in front of them cannot inherit the coding join's support.
    regional = deepcopy(path)
    regional["path_id"] = "regional"
    regional["junctions"][0]["relation"] = "regional_retained_intron"
    regional["translations"][0]["frame_evidence"][0]["departure_relation"] = "regional_retained_intron"
    repeated = deepcopy(path)
    repeated["path_id"] = "other-context"
    view["paths"] = [regional, path, repeated]
    before = dict(result.filter_values)
    candidates = sv_candidates_for_review(result)
    assert [c.origin["path_id"] for c in candidates] == [path["path_id"], "other-context"]
    assert [c.origin["path_id"] for c in result.rna_resolved_coding_candidates] == [
        path["path_id"],
        "other-context",
    ]
    assert all(c.rna_support.fragments == 3 and c.amino_acids == EXPECTED_CHIMERIC_AA for c in candidates)
    assert dict(result.filter_values) == before and not result.passes_all_filters
    assert result.has_protein_changing_predicted_effect is None
    assert result.has_rna_resolved_protein_change is True
    assert result.rna_resolved_coding_status == "rna_confirmed_protein_change"
    tx.protein_sequence = EXPECTED_CHIMERIC_AA
    assert not sv_candidates_for_review(result)
    assert result.has_rna_resolved_protein_change is False
    assert result.rna_resolved_coding_status == "no_confirmed_coding_change"
    tx.protein_sequence = "MAEGSKVLRPAA"
    result.sv_rna_result["junction_thresholds"] = {"min_num_alt_reads": 4}
    assert not sv_candidates_for_review(result)
    assert result.has_rna_resolved_protein_change is False
    result.sv_rna_result["junction_thresholds"] = {}
    for p in [path, repeated]:
        p["junctions"][0]["direct_support"]["fragments"] = 1
    assert result.num_alt_fragments == 3
    assert not sv_candidates_for_review(result)
    assert result.has_rna_resolved_protein_change is False
    result.sv_rna_result["budget_exceeded"] = "timeout"
    assert result.rna_resolved_coding_status == "unassessed"
    assert isovar_results_to_dataframe([result])["sv_rna_coding_status"].tolist() == ["unassessed"]


def test_run_cli_reports_rna_resolved_coding_status_and_respects_minima(tmp_path, monkeypatch):
    from varcode.effects import EffectCollection, Unresolved

    genome = _make_fake_genome()
    tx = genome.transcript_by_id("ENST_DONOR1")
    tx.protein_sequence = "MAEGSKVLRPAA"
    monkeypatch.setattr(StructuralVariant, "effects", lambda v: EffectCollection([
        Unresolved(v, tx, "structural_transcript", "Unresolved join")]))
    monkeypatch.setattr("varcode.reference.infer_genome", lambda name: (genome, False))
    monkeypatch.setattr("varcode.vcf.infer_genome", lambda name: (genome, False))
    table = tmp_path / "run_sv.tsv"
    args = ["run", "--genome", "GRCh38", "--vcf", str(_write_sv_vcf(tmp_path)),
            "--bam", str(_write_chimeric_bam(tmp_path)), "--output", str(table), "--log-level", "ERROR"]
    commands.run(args)
    df = pd.read_csv(table, sep="\t")
    assert df["has_rna_resolved_protein_change"].tolist() == [True]
    assert df["sv_rna_coding_status"].tolist() == ["rna_confirmed_protein_change"]
    assert df["num_alt_fragments"].tolist() == [3]
    assert df["protein_sequence"].tolist() == [EXPECTED_CHIMERIC_AA]
    assert df["filter:has_protein_changing_predicted_effect"].tolist() == [False]
    assert df["passes_all_filters"].tolist() == [False]
    commands.run(args + ["--min-alt-rna-fragments", "4"])
    df_strict = pd.read_csv(table, sep="\t")
    assert df_strict["has_rna_resolved_protein_change"].tolist() == [False]
    assert df_strict["sv_rna_coding_status"].tolist() == ["no_confirmed_coding_change"]


def _indel_bam(tmp_path, cigar, sequence):
    def records(header):
        for i in range(3):
            read = pysam.AlignedSegment(header)
            read.query_name = f"molecule{i}"
            read.reference_id = 0
            read.reference_start = 1000
            read.cigarstring = cigar
            read.query_sequence = sequence
            read.query_qualities = pysam.qualitystring_to_array("I" * len(sequence))
            read.mapping_quality = 60
            read.set_tag("RG", "a")
            yield read

    return _write_bam_from_segments(tmp_path, "indel", ["1"], records)


@pytest.mark.parametrize("op,length", [("D", 10), ("D", 500), ("I", 100)])
def test_local_indel_equivalence(tmp_path, monkeypatch, op, length):
    from varcode import Variant
    from isovar.variant_helpers import reconstruction_inputs

    genome, first, _, last = _make_single_contig_multi_exon_genome()
    tx = genome.transcript_by_id("ENST_MULTI1")
    ref, alt = ("C" * length, "") if op == "D" else ("", "C" * length)
    tx.sequence = tx.coding_sequence = first + ref + last
    tx.end = 1000 + len(tx.sequence)
    tx.exons = [SimpleNamespace(start=1001, end=tx.end)]
    tx.start_codon_positions = [1001, 1002, 1003]
    tx.stop_codon_positions = [tx.end - 2, tx.end - 1, tx.end]
    tx.coding_sequence_position_ranges = [(1001, tx.end)]
    tx.exon_intervals = [(1001, tx.end)]
    tx.last_stop_codon_spliced_offset = len(tx.sequence) - 1
    tx.stop_codon_spliced_offsets = list(range(len(tx.sequence) - 3, len(tx.sequence)))
    monkeypatch.setattr(StructuralVariant, "effects", lambda *args, **kwargs: [])
    literal = Variant("1", 1030, first[-1] + ref, first[-1] + alt, genome)
    symbolic = StructuralVariant("1", 1030, "DEL" if ref else "INS", end=1030 + len(ref),
                                 alt_assembly=alt or None, genome=genome)
    local, junctions = reconstruction_inputs([literal, symbolic])
    assert local == (literal,)
    assert junctions == (literal, symbolic)
    bam = _indel_bam(tmp_path, f"30M{length}{op}27M", first + alt + last)
    a, = run_isovar([literal], str(bam), nc_orf_catalog=None)
    b, = run_isovar([symbolic], str(bam), nc_orf_catalog=None)
    assert a.variant is literal and b.variant.is_structural
    assert b.sv_rna_result["resolution_mode"] == "literal_alt_assembly"
    assert a.num_alt_fragments == b.num_alt_fragments == 3
    assert a.top_protein_sequence.amino_acids == b.top_protein_sequence.amino_acids
    assert a.read_evidence.trimmed_ref == b.read_evidence.trimmed_ref == ref
    assert a.read_evidence.trimmed_alt == b.read_evidence.trimmed_alt == alt
    # Combined literal + symbolic deduplicates to one result.
    combined = run_isovar([literal, symbolic], str(bam), nc_orf_catalog=None)
    assert len(combined) == 1 and combined[0].variant == literal
    from isovar.rna_candidates import candidates_from_result
    for r in (a, b):
        candidates = candidates_from_result(r, sample_id="sample", source="library")
        assert a.top_protein_sequence.amino_acids in {c.amino_acids for c in candidates}


@pytest.mark.parametrize("cigar", ["24M382D21M", "30M170N30M", "24M382N21M"])
def test_indel_junction_equivalence(tmp_path, monkeypatch, cigar):
    from varcode import load_vcf

    genome, first, middle, last = _make_single_contig_multi_exon_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda *args, **kwargs: [])
    annotated = cigar == "30M170N30M"
    seq = first + middle if annotated else first[:24] + last[6:]
    start, end = (1030, 1200) if annotated else (1024, 1406)
    ref = "C" * 170 if annotated else first[24:] + "C" * 170 + middle + "C" * 170 + last[:6]
    anchor = first[start - 1001]
    vcf = tmp_path / "pair.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n##reference=GRCh38\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"1\t{start}\tlit\t{anchor}{ref}\t{anchor}\t.\tPASS\t.\n"
        f"1\t{start}\tsym\t{anchor}\t<DEL>\t.\tPASS\tSVTYPE=DEL;END={end}\n"
    )
    calls = load_vcf(str(vcf), genome=genome, parse_structural_variants=True)
    lit_call = next(v for v in calls if not getattr(v, "is_structural", False))
    sym_call = next(v for v in calls if getattr(v, "is_structural", False))
    bam = _indel_bam(tmp_path, cigar, seq)
    a, = run_isovar([lit_call], str(bam), nc_orf_catalog=None)
    b, = run_isovar([sym_call], str(bam), nc_orf_catalog=None)
    assert a.variant.ref == ref and b.variant.is_structural
    assert a.num_alt_fragments == b.num_alt_fragments
    if "N" in cigar:
        for result in (a, b):
            views = result.sv_rna_result["views"]
            assert views
            if not annotated:
                assert {j["relation"] for v in views for p in v["paths"] for j in p["junctions"]} == {
                    "splice_ambiguous_event_junction"
                }
        assert a.sv_rna_within_budget is True
        assert "sv_rna_within_budget" not in a.filter_values  # unchanged local evidence
        assert b.filter_values["sv_rna_within_budget"] is True
        assert not a.num_alt_fragments
        assert a.top_protein_sequence is b.top_protein_sequence is None
    else:
        assert a.num_alt_fragments == 3
        assert a.top_protein_sequence.amino_acids == b.top_protein_sequence.amino_acids == "MAEGSKVLDYINQK"
        assert len(run_isovar(calls, str(bam), nc_orf_catalog=None)) == 1
        monkeypatch.setattr("varcode.reference.infer_genome", lambda name: (genome, False))
        monkeypatch.setattr("varcode.vcf.infer_genome", lambda name: (genome, False))
        for command, column in [("run", "protein_sequence"), ("protein-sequences", "amino_acids")]:
            output = tmp_path / f"{command}.csv"
            commands.run([command, "--vcf", str(vcf), "--genome", "GRCh38", "--bam", str(bam),
                          "--output", str(output), "--log-level", "ERROR"])
            assert pd.read_csv(output)[column].tolist() == ["MAEGSKVLDYINQK"]
        stopped, = run_isovar([a.variant], str(bam), nc_orf_catalog=None, sv_options={"max_scanned_records": 1})
        assert stopped.sv_rna_result["status"] == "unassessed"
        assert stopped.num_alt_fragments == 0 and stopped.top_protein_sequence is None


@pytest.mark.parametrize("kwargs", [
    dict(ci_start=(-1, 2)), dict(ci_end=(-10, 5)), dict(info={"imprecise": True}),
    dict(alt_assembly="GG"), dict(end=51_030),
])
def test_unavailable_local_allele_never_queries_deleted_sequence(monkeypatch, kwargs):
    from varcode import ContigResolver
    from isovar.sv_source_preparation import resolve_sv_adjacencies
    from isovar.variant_nomination import local_allele_for_nomination, wrap_structural_variant

    genome, *_ = _make_single_contig_multi_exon_genome()
    opts = {"end": 1050, **kwargs}
    call = StructuralVariant("1", 1030, "DEL", genome=genome, **opts)
    resolver = ContigResolver(genome.contigs(), reference_name=genome.reference_name)
    monkeypatch.setattr("isovar.variant_helpers.reference_range", lambda *args: pytest.fail("unexpected REF lookup"))
    record = wrap_structural_variant(call, 1)
    assert local_allele_for_nomination(record, resolve_sv_adjacencies(call), genome, resolver, {}) is None


@pytest.mark.parametrize("clip", ["A" * 5, "A" * 6, "A" * 24, "T" * 24, "AAAC" + "A" * 16, "A" * 12 + "C" + "A" * 10])
def test_default_sv_discovery_cannot_translate_a_tail_alone(tmp_path, monkeypatch, clip):
    genome, *_ = _make_single_contig_multi_exon_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    variant = StructuralVariant("1", 1030, "INS", ref="T", alt="<INS>", genome=genome)

    def reads(header):
        for i in range(3):
            seq = DONOR_DNA + clip
            yield pysam.AlignedSegment.fromstring(
                f"r{i}\t0\t1\t1001\t60\t30M{len(clip)}S\t*\t0\t0\t{seq}\t{'I' * len(seq)}\tRG:Z:a", header)

    bam = _write_bam_from_segments(tmp_path, "tail", ["1"], reads)
    collector = ReadCollector()
    kwargs = dict(variants=[variant], alignment_file=str(bam), nc_orf_catalog=None)
    result, = run_isovar(**kwargs, read_collector=collector)
    assert collector.soft_clips == "auto"
    assert result.num_alt_fragments == 0 and result.top_protein_sequence is None
    assert any(v["read_path_notes"].get("poly_a_or_t_clip_screened") == 3 for v in result.sv_rna_result["views"])
    for view in result.sv_rna_result["views"]:
        policy = view["parameters"]["read_collection"]
        assert policy["soft_clips"] == "auto"
        assert policy["trim_adapters"] is True
        assert policy["trim_poly_a"] is True
        assert "use_soft_clipped_bases" not in policy
        assert "include_screened_soft_clips" not in view["parameters"]
        replay_collector = ReadCollector.from_dict(
            {k: v for k, v in policy.items() if k not in ("read_end_profile_sha256", "custom_read_filter")}
        )
        assert replay_collector.soft_clips == "auto"
    raw_trimmed, = run_isovar(**kwargs, read_collector=ReadCollector(soft_clips="raw"))
    assert raw_trimmed.num_alt_fragments == 0 and raw_trimmed.top_protein_sequence is None
    raw_untouched, = run_isovar(**kwargs, read_collector=ReadCollector(soft_clips="raw", trim_poly_a=False))
    assert raw_untouched.num_alt_fragments == 3 and raw_untouched.top_protein_sequence is not None


def test_reciprocal_placement_preserves_genomic_a_rich_sequence():
    from collections import Counter
    from isovar.read_identity import segment_identity
    from isovar.rna_observation import build_segment_observations

    bases = DONOR_DNA + "A" * 24
    reads = aligned("linked", bases, [("1", 1000+i, "+") for i in range(30)] +
                    [("2", 2000+i, "+") for i in range(24)])
    collector = ReadCollector()
    observations = build_segment_observations(
        segment_identity(reads[0]),
        reads,
        collector,
        Counter(),
        {},
    )
    assert collector.soft_clips == "auto"
    assert any(o.sequence == bases and all(o.positions) for o in observations)


def test_run_isovar_samples_and_manifest_cli_preserve_vcf_ids_and_info(tmp_path, monkeypatch):
    """Regression for #924: VariantCollection metadata survives run_isovar_samples and manifest CLI."""
    import shutil
    from varcode import load_vcf
    from isovar import SampleManifest, run_isovar_samples
    from isovar.variant_nomination import extract_vcf_record_ids, extract_vcf_record_info

    bam_a = _write_chimeric_bam(tmp_path)
    bam_b = tmp_path / "sv_sorted_b.bam"
    shutil.copy2(bam_a, bam_b)
    shutil.copy2(bam_a.with_suffix(".bam.bai"), bam_b.with_suffix(".bam.bai"))
    sv_vcf = tmp_path / "sv_with_info.vcf"
    sv_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##reference=GRCh38\n"
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n"
        "##INFO=<ID=MATEID,Number=.,Type=String,Description=\"Mate breakend ID\">\n"
        "##INFO=<ID=CUSTOM_TAG,Number=1,Type=String,Description=\"Record metadata\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t1030\tBND_DONOR1_ACC2\tT\tT[2:2001[\t.\tPASS\tSVTYPE=BND;MATEID=BND_ACC2;CUSTOM_TAG=keep_me\n"
    )
    genome = _make_fake_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    monkeypatch.setattr("varcode.reference.infer_genome", lambda name: (genome, False))
    monkeypatch.setattr("varcode.vcf.infer_genome", lambda name: (genome, False))

    loaded_svs = load_vcf(str(sv_vcf), genome=genome, parse_structural_variants=True)
    assert extract_vcf_record_ids(loaded_svs) == {loaded_svs[0]: "BND_DONOR1_ACC2"}
    assert extract_vcf_record_info(loaded_svs)[loaded_svs[0]]["CUSTOM_TAG"] == "keep_me"

    seen_infos = []
    from isovar import main as main_mod

    orig_nominate = main_mod.nominate_variants

    def spy_nominate(variants, *args, **kwargs):
        noms, g = orig_nominate(variants, *args, **kwargs)
        seen_infos.append([dict(n.vcf_info) for n in noms])
        return noms, g

    monkeypatch.setattr(main_mod, "nominate_variants", spy_nominate)
    opts = dict(
        read_collector=ReadCollector(soft_clips="raw"),
        protein_sequence_creator=ProteinSequenceCreator(),
        nc_orf_catalog=None,
    )

    direct = run_isovar(loaded_svs, str(bam_a), **opts)
    one_sample = run_isovar_samples(
        loaded_svs,
        SampleManifest.from_separate_samples([bam_a], sample_ids=["A"]),
        **opts,
    )
    two_sample = run_isovar_samples(
        loaded_svs,
        SampleManifest.from_separate_samples([bam_a, bam_b], sample_ids=["A", "B"]),
        **opts,
    )

    assert direct[0].sv_rna_result["event_id"] == "BND_DONOR1_ACC2"
    assert one_sample["A"][0].sv_rna_result["event_id"] == "BND_DONOR1_ACC2"
    assert two_sample["A"][0].sv_rna_result["event_id"] == "BND_DONOR1_ACC2"
    assert two_sample["B"][0].sv_rna_result["event_id"] == "BND_DONOR1_ACC2"
    assert len(seen_infos) == 4
    for info_list in seen_infos:
        assert info_list[0].get("CUSTOM_TAG") == "keep_me"
        assert info_list[0].get("MATEID") == ["BND_ACC2"]

    # Manifest-based CLI preserves the VCF record ID in the unified run table too.
    manifest_tsv = tmp_path / "samples.tsv"
    manifest_tsv.write_text(f"sample_id\tpath\nA\t{bam_a.name}\nB\t{bam_b.name}\n")
    manifest_out = tmp_path / "manifest_sv_run.csv"
    commands.run(
        [
            "run",
            "--vcf", str(sv_vcf),
            "--genome", "GRCh38",
            "--sample-manifest", str(manifest_tsv),
            "--soft-clips", "raw",
            "--output", str(manifest_out),
            "--log-level", "ERROR",
        ]
    )
    manifest_df = pd.read_csv(manifest_out)
    assert list(manifest_df["sample_id"]) == ["A", "B"]
    assert list(manifest_df["sv_event_id"]) == ["BND_DONOR1_ACC2", "BND_DONOR1_ACC2"]


def test_run_isovar_samples_replays_one_shot_sv_and_variant_iterators(tmp_path, monkeypatch):
    """Regression for #927: one-shot iterators passed to run_isovar_samples replay for every sample."""
    import shutil
    from varcode import load_vcf
    from isovar import SampleManifest, run_isovar_samples

    bam_a = _write_chimeric_bam(tmp_path)
    bam_b = tmp_path / "sv_sorted_b.bam"
    shutil.copy2(bam_a, bam_b)
    shutil.copy2(bam_a.with_suffix(".bam.bai"), bam_b.with_suffix(".bam.bai"))
    sv_vcf = _write_sv_vcf(tmp_path)
    genome = _make_fake_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])

    loaded_svs = load_vcf(str(sv_vcf), genome=genome, parse_structural_variants=True)
    opts = dict(
        read_collector=ReadCollector(soft_clips="raw"),
        protein_sequence_creator=ProteinSequenceCreator(),
        sv_genome=genome,
        nc_orf_catalog=None,
    )

    for order in (["A", "B"], ["B", "A"]):
        bams = [bam_a, bam_b] if order == ["A", "B"] else [bam_b, bam_a]
        manifest = SampleManifest.from_separate_samples(bams, sample_ids=order)

        from_list = run_isovar_samples([], manifest, sv_variants=list(loaded_svs), **opts)
        from_iter = run_isovar_samples([], manifest, sv_variants=iter(loaded_svs), **opts)
        from_primary_iter = run_isovar_samples(iter(loaded_svs), manifest, **opts)

        assert list(from_iter.keys()) == order
        assert {sid: len(res) for sid, res in from_iter.items()} == {"A": 1, "B": 1}
        assert {sid: len(res) for sid, res in from_primary_iter.items()} == {"A": 1, "B": 1}
        for sid in order:
            assert (
                from_iter[sid][0].top_protein_sequence.amino_acids
                == from_list[sid][0].top_protein_sequence.amino_acids
                == EXPECTED_CHIMERIC_AA
            )
            assert (
                from_primary_iter[sid][0].top_protein_sequence.amino_acids
                == EXPECTED_CHIMERIC_AA
            )

    # Scalar VCF path input to sv_variants stays intact across all samples.
    manifest_ab = SampleManifest.from_separate_samples([bam_a, bam_b], sample_ids=["A", "B"])
    from_path = run_isovar_samples([], manifest_ab, sv_variants=sv_vcf, **opts)
    assert {sid: len(res) for sid, res in from_path.items()} == {"A": 1, "B": 1}
    assert all(res[0].sv_rna_result["event_id"] == "BND_DONOR1_ACC2" for res in from_path.values())


class PicklableTestExon:
    def __init__(self, start, end):
        self.start = start
        self.end = end


class PicklableTestSpecies:
    latin_name = "homo_sapiens"


class PicklableTestGene:
    def __init__(self, gid, name):
        self.id = gid
        self.name = name
        self.transcripts = []
        self.is_protein_coding = True
        self.biotype = "protein_coding"

    def __lt__(self, other):
        return self.id < other.id

    def __eq__(self, other):
        return isinstance(other, PicklableTestGene) and self.id == other.id

    def __hash__(self):
        return hash(self.id)


class PicklableTestTranscript:
    def __init__(self, tid, name, gene, contig, start_1, end_1, seq):
        self.id = tid
        self.name = name
        self.gene = gene
        self.gene_id = gene.id
        self.gene_name = gene.name
        self.contig = contig
        self.strand = "+"
        self.on_backward_strand = False
        self.exons = [PicklableTestExon(start_1, end_1)]
        self.sequence = seq
        self.contains_start_codon = True
        self.contains_stop_codon = True
        self.start_codon_complete = True
        self.stop_codon_complete = True
        self.first_start_codon_spliced_offset = 0
        self.last_stop_codon_spliced_offset = len(seq) - 1
        self.start_codon_positions = [start_1, start_1 + 1, start_1 + 2]
        self.stop_codon_positions = [end_1 - 2, end_1 - 1, end_1]
        self.is_protein_coding = True

    def __lt__(self, other):
        return self.id < other.id

    def __eq__(self, other):
        return isinstance(other, PicklableTestTranscript) and self.id == other.id

    def __hash__(self):
        return hash(self.id)


class PicklableTestGenome:
    reference_name = "GRCh38"
    release = 115
    species = PicklableTestSpecies()
    fasta = None

    def __init__(self, contig_donor="1", contig_acceptor="2"):
        self.contig_donor = contig_donor
        self.contig_acceptor = contig_acceptor
        donor_gene = PicklableTestGene("ENSG_DONOR1", "DONOR1")
        donor_tx = PicklableTestTranscript(
            "ENST_DONOR1",
            "DONOR1-201",
            donor_gene,
            contig_donor,
            1001,
            1039,
            DONOR_DNA + "GCCGCTTAA",
        )
        donor_gene.transcripts.append(donor_tx)

        acceptor_gene = PicklableTestGene("ENSG_ACC2", "ACC2")
        acceptor_tx = PicklableTestTranscript(
            "ENST_ACC2",
            "ACC2-201",
            acceptor_gene,
            contig_acceptor,
            2001,
            2027,
            ACCEPTOR_DNA,
        )
        acceptor_gene.transcripts.append(acceptor_tx)

        self.genes_by_contig = {contig_donor: [donor_gene], contig_acceptor: [acceptor_gene]}
        self.tx_by_id = {donor_tx.id: donor_tx, acceptor_tx.id: acceptor_tx}

    def contigs(self):
        return [self.contig_donor, self.contig_acceptor]

    def genes_at_locus(self, contig, start, end=None):
        return self.genes_by_contig.get(contig, [])

    def gene_ids_at_locus(self, contig, start, end=None):
        end = start if end is None else end
        return [
            g.id
            for g in self.genes_by_contig.get(contig, [])
            if any(t.exons[0].start <= end and t.exons[-1].end >= start for t in g.transcripts)
        ]

    def transcripts_at_locus(self, contig, start, end=None):
        return [t for g in self.genes_by_contig.get(contig, []) for t in g.transcripts]

    def transcript_ids_at_locus(self, contig, start, end=None):
        end = start if end is None else end
        return [
            t.id
            for g in self.genes_by_contig.get(contig, [])
            for t in g.transcripts
            if t.exons[0].start <= end and t.exons[-1].end >= start
        ]

    def transcript_by_id(self, tid):
        return self.tx_by_id[tid]


def test_variant_nomination_pickle_roundtrip():
    """Regression for #972: VariantNomination roundtrips cleanly across spawn workers."""
    import pickle
    from types import MappingProxyType
    from isovar.variant_nomination import VariantNomination

    sv = StructuralVariant(
        contig="1",
        start=1030,
        end=1030,
        sv_type="BND",
        mate_contig="2",
        mate_start=2001,
        genome="GRCh38",
    )
    nomination = VariantNomination.from_variant(
        sv,
        record_id="BND_PICKLE",
        vcf_info={"SVTYPE": "BND", "MATEID": "BND_PICKLE_M"},
    )
    restored = pickle.loads(pickle.dumps(nomination))
    assert restored == nomination
    assert isinstance(restored.vcf_info, MappingProxyType)
    assert dict(restored.vcf_info) == {"SVTYPE": "BND", "MATEID": "BND_PICKLE_M"}


def test_parallel_sv_reconstruction_matches_serial(tmp_path, monkeypatch, caplog):
    """Regression for #972: num_workers > 1 executes SV RNA reconstruction in parallel with exact parity."""
    import logging
    from isovar import nomination_runner
    from isovar.sv_integration import run_sv_variants

    real_pool_cls = nomination_runner.ProcessPoolExecutor
    pool_invocations = []

    def tracking_pool(*args, **kwargs):
        pool_invocations.append(kwargs.get("max_workers"))
        return real_pool_cls(*args, **kwargs)

    monkeypatch.setattr(nomination_runner, "ProcessPoolExecutor", tracking_pool)

    bam_path = _write_chimeric_bam(tmp_path)
    sv_vcf = tmp_path / "multi_sv.vcf"
    sv_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t5000\tDEL_UNEXPRESSED\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=5500\n"
        "1\t1030\tBND_DONOR1_ACC2\tT\tT[2:2001[\t.\tPASS\tSVTYPE=BND\n"
        "2\t8000\tBND_UNEXPRESSED\tC\tC[1:9000[\t.\tPASS\tSVTYPE=BND\n"
    )
    genome = PicklableTestGenome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    # Small in-memory fixture needs negligible RAM; allow 2 workers on 7 GiB CI runners.
    monkeypatch.setattr("isovar.main.adaptive_worker_budget", lambda requested: requested)
    monkeypatch.setattr("isovar.nomination_runner.adaptive_worker_budget", lambda requested: requested)

    opts = dict(
        read_collector=ReadCollector(soft_clips="raw"),
        protein_sequence_creator=ProteinSequenceCreator(),
        nc_orf_catalog=None,
    )
    serial = run_isovar(
        variants=(),
        alignment_file=str(bam_path),
        sv_variants=str(sv_vcf),
        sv_genome=genome,
        num_workers=1,
        **opts,
    )
    assert pool_invocations == []

    with caplog.at_level(logging.WARNING, logger="isovar"):
        parallel = run_isovar(
            variants=(),
            alignment_file=str(bam_path),
            sv_variants=str(sv_vcf),
            sv_genome=genome,
            num_workers=2,
            **opts,
        )

    assert pool_invocations == [2]
    assert "Falling back to num_workers=1" not in caplog.text
    assert len(parallel) == len(serial) == 3
    assert [r.sv_rna_result["event_id"] for r in parallel] == [
        "DEL_UNEXPRESSED",
        "BND_DONOR1_ACC2",
        "BND_UNEXPRESSED",
    ]
    for s_res, p_res in zip(serial, parallel):
        assert p_res.sv_rna_result["event_id"] == s_res.sv_rna_result["event_id"]
        assert p_res.num_alt_reads == s_res.num_alt_reads
        assert p_res.num_alt_fragments == s_res.num_alt_fragments
        assert p_res.filter_values == s_res.filter_values
        assert (
            None if p_res.top_protein_sequence is None else p_res.top_protein_sequence.amino_acids
        ) == (
            None if s_res.top_protein_sequence is None else s_res.top_protein_sequence.amino_acids
        )

    assert parallel[1].top_protein_sequence is not None
    assert parallel[1].top_protein_sequence.amino_acids == EXPECTED_CHIMERIC_AA
    assert parallel[1].num_alt_reads == 3

    direct_parallel = run_sv_variants(
        str(sv_vcf),
        str(bam_path),
        genome=genome,
        read_collector=ReadCollector(soft_clips="raw"),
        protein_sequence_creator=ProteinSequenceCreator(),
        num_workers=2,
    )
    assert pool_invocations == [2, 2]
    assert [r.sv_rna_result["event_id"] for r in direct_parallel] == [
        "DEL_UNEXPRESSED",
        "BND_DONOR1_ACC2",
        "BND_UNEXPRESSED",
    ]
    assert direct_parallel[1].top_protein_sequence.amino_acids == EXPECTED_CHIMERIC_AA


def test_parallel_sv_reconstruction_falls_back_on_unpicklable_genome(tmp_path, monkeypatch, caplog):
    """Regression for #972: unpicklable test/custom genomes fall back cleanly to serial."""
    import logging

    bam_path = _write_chimeric_bam(tmp_path)
    sv_vcf = tmp_path / "two_sv.vcf"
    sv_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t1030\tBND_DONOR1_ACC2\tT\tT[2:2001[\t.\tPASS\tSVTYPE=BND\n"
        "1\t5000\tDEL_UNEXPRESSED\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=5500\n"
    )
    genome = _make_fake_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    monkeypatch.setattr("isovar.main.adaptive_worker_budget", lambda requested: requested)
    monkeypatch.setattr("isovar.nomination_runner.adaptive_worker_budget", lambda requested: requested)

    opts = dict(
        read_collector=ReadCollector(soft_clips="raw"),
        protein_sequence_creator=ProteinSequenceCreator(),
        nc_orf_catalog=None,
    )
    serial = run_isovar(
        variants=(),
        alignment_file=str(bam_path),
        sv_variants=str(sv_vcf),
        sv_genome=genome,
        num_workers=1,
        **opts,
    )
    with caplog.at_level(logging.WARNING, logger="isovar"):
        fallback = run_isovar(
            variants=(),
            alignment_file=str(bam_path),
            sv_variants=str(sv_vcf),
            sv_genome=genome,
            num_workers=2,
            **opts,
        )
    assert "Falling back to num_workers=1 for SV RNA reconstruction" in caplog.text
    assert len(fallback) == len(serial) == 2
    assert fallback[0].top_protein_sequence.amino_acids == EXPECTED_CHIMERIC_AA
    assert fallback[1].top_protein_sequence is None


def test_parallel_sv_reconstruction_pickles_used_read_collector(tmp_path, monkeypatch, caplog):
    """Regression for #999: ReadCollector used on a pysam BAM stays picklable for SV worker pools."""
    import logging
    import pickle
    import pysam
    from isovar import nomination_runner

    real_pool_cls = nomination_runner.ProcessPoolExecutor
    pool_invocations = []

    def tracking_pool(*args, **kwargs):
        pool_invocations.append(kwargs.get("max_workers"))
        return real_pool_cls(*args, **kwargs)

    monkeypatch.setattr(nomination_runner, "ProcessPoolExecutor", tracking_pool)

    bam_path = _write_chimeric_bam(tmp_path)
    sv_vcf = tmp_path / "used_collector_sv.vcf"
    sv_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t1030\tBND_DONOR1_ACC2\tT\tT[2:2001[\t.\tPASS\tSVTYPE=BND\n"
        "1\t5000\tDEL_UNEXPRESSED\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=5500\n"
    )
    genome = PicklableTestGenome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    monkeypatch.setattr("isovar.main.adaptive_worker_budget", lambda requested: requested)
    monkeypatch.setattr("isovar.nomination_runner.adaptive_worker_budget", lambda requested: requested)

    collector = ReadCollector(soft_clips="raw", match_mitochondrion_by_length=True)
    # Simulate Phase 1 SNV collection populating AlignmentContigCache with a pysam.AlignmentHeader.
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        resolution = collector.resolve_contig(bam, "1")
        assert resolution.resolved_name == "1"
    assert len(collector._contig_cache._indexes) == 1

    restored = pickle.loads(pickle.dumps(collector))
    assert restored._contig_cache._mitochondrion_by_length is True
    assert len(restored._contig_cache._indexes) == 0

    with caplog.at_level(logging.WARNING, logger="isovar"):
        results = run_isovar(
            variants=(),
            alignment_file=str(bam_path),
            sv_variants=str(sv_vcf),
            sv_genome=genome,
            read_collector=collector,
            protein_sequence_creator=ProteinSequenceCreator(),
            nc_orf_catalog=None,
            num_workers=2,
        )

    assert pool_invocations == [2]
    assert "Falling back to num_workers=1" not in caplog.text
    assert [r.sv_rna_result["event_id"] for r in results] == [
        "BND_DONOR1_ACC2",
        "DEL_UNEXPRESSED",
    ]
    assert results[0].top_protein_sequence.amino_acids == EXPECTED_CHIMERIC_AA


def test_reciprocal_bnd_pair_reconstructed_once_and_adapted_to_mate_1068(tmp_path, monkeypatch):
    """Reciprocal MATEID-linked BND breakend pairs must be reconstructed once (#1068)."""
    from isovar import sv_integration

    bam_path = _write_chimeric_bam(tmp_path)
    sv_vcf = tmp_path / "reciprocal_bnd.vcf"
    sv_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">\n'
        '##INFO=<ID=MATEID,Number=.,Type=String,Description="Mate breakend ID">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t1030\ttx_severus_BND428_1\tT\tT[2:2001[\t.\tPASS\tSVTYPE=BND;MATEID=tx_severus_BND428_2\n"
        "2\t2001\ttx_severus_BND428_2\tA\t]1:1030]A\t.\tPASS\tSVTYPE=BND;MATEID=tx_severus_BND428_1\n"
    )
    genome = _make_fake_genome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])

    real_reconstruct = sv_integration.reconstruct_nomination
    calls = []

    def counting_reconstruct(nomination, *args, **kwargs):
        calls.append(nomination.record_id)
        return real_reconstruct(nomination, *args, **kwargs)

    monkeypatch.setattr(sv_integration, "reconstruct_nomination", counting_reconstruct)

    results = run_isovar(
        variants=(),
        alignment_file=str(bam_path),
        sv_variants=str(sv_vcf),
        sv_genome=genome,
        read_collector=ReadCollector(soft_clips="raw"),
        protein_sequence_creator=ProteinSequenceCreator(),
        nc_orf_catalog=None,
    )

    assert calls == ["tx_severus_BND428_1"]
    assert len(results) == 2
    assert [r.sv_rna_result["event_id"] for r in results] == [
        "tx_severus_BND428_1",
        "tx_severus_BND428_2",
    ]
    for r in results:
        assert r.top_protein_sequence is not None
        assert r.top_protein_sequence.amino_acids == EXPECTED_CHIMERIC_AA
        assert r.num_alt_fragments == 3
    # Mate's views and SVTranslation provenance are remapped onto the mate's own event/view IDs.
    mate_views = results[1].sv_rna_result["views"]
    assert [v["event_id"] for v in mate_views] == [
        "tx_severus_BND428_2:1-forward",
        "tx_severus_BND428_2:1-reverse",
    ]
    assert [v["event_provenance"]["record_id"] for v in mate_views] == [
        "tx_severus_BND428_2",
        "tx_severus_BND428_2",
    ]
    mate_trs = results[1].top_protein_sequence.translations
    assert all(tr.event_id == "tx_severus_BND428_2" for tr in mate_trs)
    # In BND428_1 the fusion is 1-forward (chr1 -> chr2); in BND428_2 it is 1-reverse.
    assert {tr.view_id for tr in results[0].top_protein_sequence.translations} == {"1-forward"}
    assert {tr.view_id for tr in mate_trs} == {"1-reverse"}


def test_mixed_small_and_sv_run_reuses_single_worker_pool_1069(tmp_path, monkeypatch):
    """Mixed small-variant + SV runs must reuse the warm run_isovar worker pool (#1069)."""
    from varcode import Variant
    from isovar import main as isovar_main
    from isovar import nomination_runner

    real_main_pool = isovar_main.ProcessPoolExecutor
    real_sv_pool = nomination_runner.ProcessPoolExecutor
    main_pools = []
    sv_pools = []
    submitted = []

    def track_main_pool(*args, **kwargs):
        main_pools.append(kwargs.get("max_workers"))
        executor = real_main_pool(*args, **kwargs)
        submit = executor.submit

        def track_submit(fn, task):
            if fn is nomination_runner.worker_reconstruct_nomination_task:
                kind, payload = task
                submitted.append(payload[1].record_id if kind == "junction" else kind)
            return submit(fn, task)

        executor.submit = track_submit
        return executor

    def track_sv_pool(*args, **kwargs):
        sv_pools.append(kwargs.get("max_workers"))
        return real_sv_pool(*args, **kwargs)

    monkeypatch.setattr(isovar_main, "ProcessPoolExecutor", track_main_pool)
    monkeypatch.setattr(nomination_runner, "ProcessPoolExecutor", track_sv_pool)
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    monkeypatch.setattr("isovar.main.adaptive_worker_budget", lambda requested: requested)
    monkeypatch.setattr("isovar.nomination_runner.adaptive_worker_budget", lambda requested: requested)

    bam_path = _write_chimeric_bam(tmp_path)
    sv_vcf = tmp_path / "mixed_sv.vcf"
    sv_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t1030\tBND_DONOR1_ACC2\tT\tT[2:2001[\t.\tPASS\tSVTYPE=BND\n"
        "1\t5000\tDEL_UNEXPRESSED\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=5500\n"
    )
    genome = PicklableTestGenome()
    small_variants = [
        Variant("1", 5010, "A", "G", genome=genome, normalize_contig_names=False, convert_ucsc_contig_names=False),
        Variant("2", 5020, "C", "T", genome=genome, normalize_contig_names=False, convert_ucsc_contig_names=False),
    ]
    common = dict(
        variants=small_variants,
        alignment_file=str(bam_path),
        sv_variants=str(sv_vcf),
        sv_genome=genome,
        read_collector=ReadCollector(soft_clips="raw"),
        protein_sequence_creator=ProteinSequenceCreator(),
        nc_orf_catalog=None,
    )
    serial = run_isovar(num_workers=1, **common)
    parallel = run_isovar(num_workers=2, **common)

    assert main_pools == [2]
    assert sv_pools == []
    assert submitted[:2] == ["BND_DONOR1_ACC2", "local"]
    assert submitted.count("BND_DONOR1_ACC2") == 1
    assert len(parallel) == len(serial) == 4
    # Zero-read small variants must retain lazy filter_values after rebind_unpickled_genome (#1074).
    for small_res in parallel[:2]:
        assert getattr(small_res.filter_values, "_pending", None)
    assert [r.sv_rna_result["event_id"] for r in parallel[2:]] == [
        "BND_DONOR1_ACC2",
        "DEL_UNEXPRESSED",
    ]
    assert parallel[2].top_protein_sequence.amino_acids == EXPECTED_CHIMERIC_AA
    assert parallel[3].top_protein_sequence is None


def test_long_read_deletion_avoids_query_base_limit_on_normal_spliced_reads_1068(tmp_path, monkeypatch):
    """Normal reference-spliced soft-clipped long reads must not trip query_base_limit (#1068)."""
    import random

    rng = random.Random(314)
    sense_codons = [
        a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"
        if a + b + c not in ("TAA", "TAG", "TGA")
    ]
    # 10 coding exons x 210 bp = 2,100 bp transcript (~2.1 kb PacBio Kinnex reads).
    exons = tuple((10000 + i * 600, 10000 + i * 600 + 210) for i in range(10))
    full_cdna = (
        "ACGT" * 7 + "AC"
        + "ATG" + "".join(rng.choices(sense_codons, k=(2100 - 66) // 3)) + "TAA"
        + "TGCA" * 7 + "TG"
    )
    exon_seqs = [full_cdna[i * 210:(i + 1) * 210] for i in range(10)]
    intron_seq = "".join(rng.choices("ACGT", k=390))

    def cigar_for(exs, lc=12, rc=12):
        ops = [(4, lc)] if lc else []
        for idx, (a, b) in enumerate(exs):
            if idx > 0:
                ops.append((3, a - exs[idx - 1][1]))
            ops.append((0, b - a))
        if rc:
            ops.append((4, rc))
        return ops

    def make_segments(header):
        clip = "ACGTTGCATGCA"
        # 5 deletion-spanning reads skipping exons 4 and 5 (bp inside introns 3 and 5).
        del_exons = exons[:4] + exons[6:]
        del_seq = clip + "".join(exon_seqs[:4] + exon_seqs[6:]) + clip
        for i in range(5):
            r = pysam.AlignedSegment(header)
            r.query_name = f"del_{i}"
            r.reference_id = 0
            r.reference_start = del_exons[0][0]
            r.cigartuples = cigar_for(del_exons)
            r.query_sequence = del_seq
            r.query_qualities = pysam.qualitystring_to_array("I" * len(del_seq))
            r.mapping_quality = 60
            yield r
        # 120 normal reference-spliced soft-clipped Kinnex reads (~255,000 bp total).
        norm_seq = clip + full_cdna + clip
        for i in range(120):
            r = pysam.AlignedSegment(header)
            r.query_name = f"norm_{i}"
            r.reference_id = 0
            r.reference_start = exons[0][0]
            r.cigartuples = cigar_for(exons)
            r.query_sequence = norm_seq
            r.query_qualities = pysam.qualitystring_to_array("I" * len(norm_seq))
            r.mapping_quality = 60
            yield r
        # 2 retained-intron reads at exon 1 so store.retained_introns is populated.
        ri_exons = exons[:1] + ((exons[1][0], exons[2][1]),) + exons[3:]
        ri_seq = clip + exon_seqs[0] + exon_seqs[1] + intron_seq + "".join(exon_seqs[2:]) + clip
        for i in range(2):
            r = pysam.AlignedSegment(header)
            r.query_name = f"ri_{i}"
            r.reference_id = 0
            r.reference_start = ri_exons[0][0]
            r.cigartuples = cigar_for(ri_exons)
            r.query_sequence = ri_seq
            r.query_qualities = pysam.qualitystring_to_array("I" * len(ri_seq))
            r.mapping_quality = 60
            yield r

    bam_path = _write_bam_from_segments(tmp_path, "kinnex_del", ["1"], make_segments)
    tx = SimpleNamespace(
        id="ENST_KINNEX_DEL",
        name="ENST_KINNEX_DEL",
        contig="1",
        strand="+",
        exons=[SimpleNamespace(start=a + 1, end=b) for a, b in exons],
        sequence=full_cdna,
        contains_start_codon=True,
        contains_stop_codon=True,
        start_codon_complete=True,
        stop_codon_complete=True,
        first_start_codon_spliced_offset=30,
        last_stop_codon_spliced_offset=2069,
    )
    gene = SimpleNamespace(name="KINNEXG", start=exons[0][0] + 1, end=exons[-1][1], transcripts=[tx])

    class KinnexGenome:
        reference_name = "GRCh38"
        release = 110

        def contigs(self):
            return ["1"]

        def genes_at_locus(self, contig, start, end):
            return [gene] if contig == "1" and gene.start <= end and gene.end >= start else []

        def transcript_by_id(self, tid):
            if tid == tx.id:
                return tx
            raise KeyError(tid)

    genome = KinnexGenome()
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    sv = StructuralVariant(
        contig="1",
        start=exons[3][1] + 150,
        end=exons[5][1] + 150,
        sv_type="DEL",
        genome="GRCh38",
        normalize_contig_names=False,
        convert_ucsc_contig_names=False,
    )
    # 50,000 query-base budget fits the 5 deletion + 2 RI reads (~14 kb) easily,
    # but would immediately abort with query_base_limit if the 120 normal reads (~255 kb) were built.
    results = run_isovar(
        variants=(),
        alignment_file=str(bam_path),
        sv_variants=[sv],
        sv_genome=genome,
        read_collector=ReadCollector(),
        protein_sequence_creator=ProteinSequenceCreator(),
        nc_orf_catalog=None,
        sv_options={"max_query_bases": 50000},
    )
    assert len(results) == 1
    res = results[0]
    assert res.sv_rna_result.get("status") != "unassessed"
    assert res.sv_rna_result["budget"]["read_groups"] <= 10
    assert res.sv_rna_result["budget"]["query_bases"] < 25000
    assert res.top_protein_sequence is not None


def test_annotated_sv_translations_immediate_junction_stop_and_top_sv_effect_1062(monkeypatch):
    """#1062: Immediate junction stop does not clamp onto WT residue; top_sv_effect honors dna_annotation_options & literal precomputed effects."""
    from isovar.dna_annotation import DNAAnnotationOptions
    from isovar.read_evidence import ReadEvidence
    from isovar.sv_integration import annotated_sv_translations, run_nomination_junctions, top_sv_effect
    from isovar.variant_nomination import VariantNomination

    # 1. Immediate junction stop at codon boundary: t_start=0, len(aa)=4 ("MAAA", 12 nt),
    # departure at nt 12 creates TAA stop -> raw_mut_start == 4 == len(aa) -> contains_mutation=False, no WT clamping.
    path = {
        "path_id": "p1",
        "sequence": "ATGGCTGCTGCTTAA",
        "translations": [
            {
                "amino_acids": "MAAA",
                "translation_start": 0,
                "translation_end": 15,
                "ends_with_stop_codon": True,
                "departure_relations": ["breakpoint_junction"],
                "frame_evidence": [{"departure": 12, "departure_relation": "breakpoint_junction"}],
                "transcript_ids": [],
            }
        ],
    }
    sv_trs = list(annotated_sv_translations(path, [], "ev1", "v1", None, include_retained_introns=False))
    assert len(sv_trs) == 1
    assert sv_trs[0].mutation_start_idx == 4
    assert sv_trs[0].mutation_end_idx == 4
    assert sv_trs[0].contains_mutation is False

    # 2. top_sv_effect propagates exceptions when raise_on_error=True instead of swallowing them.
    class _BrokenSV:
        def effects(self):
            raise RuntimeError("boom")

    assert top_sv_effect(_BrokenSV()) is None
    with pytest.raises(RuntimeError, match="boom"):
        top_sv_effect(_BrokenSV(), dna_annotation_options=DNAAnnotationOptions(raise_on_error=True))

    # 3. run_nomination_junctions queries precomputed_effects with nomination.variant (literal Variant) on from_literal=True.
    literal_var = SimpleNamespace(contig="1", start=100, ref="A" * 60, alt="A", is_deletion=True)
    sv_var = SimpleNamespace(sv_type="DEL", contig="1", start=100, end=159)
    nomination = VariantNomination(record_id="lit_del", variant=literal_var, local_variant=literal_var, from_literal=True)
    seen_lookup_variants = []

    class _Precomputed:
        def effects_for_variant(self, v):
            seen_lookup_variants.append(v)

            class _EC(list):
                def top_priority_effect(self):
                    return self[0]

            return _EC(["PRECOMPUTED_LITERAL_EFFECT"]) if v is literal_var else _EC()

    monkeypatch.setattr(
        "isovar.sv_integration.iter_nomination_reconstructions",
        lambda *_a, **_kw: iter([(nomination, sv_var, ReadEvidence(100, "A" * 60, "A", (), (), ()), [], {}, ProteinSequenceCreator())]),
    )
    results = run_nomination_junctions(
        [nomination],
        alignment_file=None,
        genome=None,
        precomputed_effects=_Precomputed(),
    )
    assert seen_lookup_variants == [literal_var]
    assert results[0].predicted_effect == "PRECOMPUTED_LITERAL_EFFECT"


def test_pooled_multi_library_supports_all_sv_types(tmp_path, monkeypatch):
    """#1085 PR A: Pooled multi-library BAMs work across BND, INV, DUP, INS, and DEL."""
    from isovar.dna import reverse_complement_dna
    from isovar.read_identity import source_library_ids
    from isovar.sample_manifest import PooledAlignmentFiles

    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])

    # 1. Pooled multi-contig BND (chr1 -> chr2) across two libraries sharing QNAMEs.
    bnd_genome = _make_fake_genome()
    (tmp_path / "bnd_a").mkdir()
    (tmp_path / "bnd_b").mkdir()
    bnd_a = _write_chimeric_bam(tmp_path / "bnd_a", n_reads=2)
    bnd_b = _write_chimeric_bam(tmp_path / "bnd_b", n_reads=3)
    bnd_sv = StructuralVariant(
        "1", 1030, "BND", ref="T", alt="T[2:2001[",
        mate_contig="2", mate_start=2001, genome=bnd_genome,
    )
    with pysam.AlignmentFile(str(bnd_a), "rb") as fa, pysam.AlignmentFile(str(bnd_b), "rb") as fb:
        pool = PooledAlignmentFiles("tumor", [("libA", fa), ("libB", fb)])
        bnd_res, = run_isovar([bnd_sv], pool, nc_orf_catalog=None)
    assert bnd_res.top_protein_sequence is not None
    assert bnd_res.top_protein_sequence.amino_acids == EXPECTED_CHIMERIC_AA
    assert bnd_res.num_alt_fragments == 5
    assert source_library_ids(bnd_res.read_evidence.alt_reads) == ("libA", "libB")

    # 2. Pooled tandem DUP (<DUP:TANDEM>) across two libraries.
    genome, exon1, exon2, exon3 = _make_single_contig_multi_exon_genome()
    dup_seq = exon2 + exon1

    def make_dup_reads(n_reads):
        def _builder(header):
            segs = []
            for i in range(n_reads):
                prim = pysam.AlignedSegment(header)
                prim.query_name = f"dup_{i}"
                prim.reference_id = header.get_tid("1")
                prim.reference_start = 1200
                prim.cigarstring = f"{len(exon2)}M{len(exon1)}S"
                prim.flag = 0
                prim.query_sequence = dup_seq
                prim.query_qualities = pysam.qualitystring_to_array("I" * len(dup_seq))
                prim.mapping_quality = 60
                prim.set_tag("RG", "rg")
                prim.set_tag("SA", f"1,1001,+,{len(exon2)}S{len(exon1)}M,60,0;")

                supp = pysam.AlignedSegment(header)
                supp.query_name = f"dup_{i}"
                supp.reference_id = header.get_tid("1")
                supp.reference_start = 1000
                supp.cigarstring = f"{len(exon2)}H{len(exon1)}M"
                supp.flag = 2048
                supp.query_sequence = exon1
                supp.query_qualities = pysam.qualitystring_to_array("I" * len(exon1))
                supp.mapping_quality = 60
                supp.set_tag("RG", "rg")
                supp.set_tag("SA", f"1,1201,+,{len(exon2)}M{len(exon1)}S,60,0;")
                segs.extend([prim, supp])
            return segs

        return _builder

    dup_a = _write_bam_from_segments(tmp_path, "dup_a", ["1"], make_dup_reads(2))
    dup_b = _write_bam_from_segments(tmp_path, "dup_b", ["1"], make_dup_reads(2))
    dup_sv = StructuralVariant("1", 1000, "DUP", end=1230, ref="N", alt="<DUP:TANDEM>", genome=genome)
    with pysam.AlignmentFile(str(dup_a), "rb") as fa, pysam.AlignmentFile(str(dup_b), "rb") as fb:
        pool = PooledAlignmentFiles("tumor", [("libA", fa), ("libB", fb)])
        dup_res, = run_isovar([dup_sv], pool, nc_orf_catalog=None)
    assert dup_res.top_protein_sequence is not None
    assert dup_res.top_protein_sequence.amino_acids == "AAAGGGSSSAMAEGSKVLRP"
    assert dup_res.num_alt_fragments == 4
    assert source_library_ids(dup_res.read_evidence.alt_reads) == ("libA", "libB")

    # 3. Pooled INV (<INV>) across two libraries (keeping_left junction 1:1030 -> 1:1230 reverse).
    inv_seq = exon1 + reverse_complement_dna(exon2)

    def make_inv_reads(n_reads):
        def _builder(header):
            segs = []
            for i in range(n_reads):
                prim = pysam.AlignedSegment(header)
                prim.query_name = f"inv_{i}"
                prim.reference_id = header.get_tid("1")
                prim.reference_start = 1000
                prim.cigarstring = f"{len(exon1)}M{len(exon2)}S"
                prim.flag = 0
                prim.query_sequence = inv_seq
                prim.query_qualities = pysam.qualitystring_to_array("I" * len(inv_seq))
                prim.mapping_quality = 60
                prim.set_tag("RG", "rg")
                prim.set_tag("SA", f"1,1201,-,{len(exon2)}M{len(exon1)}S,60,0;")

                supp = pysam.AlignedSegment(header)
                supp.query_name = f"inv_{i}"
                supp.reference_id = header.get_tid("1")
                supp.reference_start = 1200
                supp.cigarstring = f"{len(exon2)}M{len(exon1)}H"
                supp.flag = 2048 | 16
                supp.query_sequence = exon2
                supp.query_qualities = pysam.qualitystring_to_array("I" * len(exon2))
                supp.mapping_quality = 60
                supp.set_tag("RG", "rg")
                supp.set_tag("SA", f"1,1001,+,{len(exon1)}M{len(exon2)}S,60,0;")
                segs.extend([prim, supp])
            return segs

        return _builder

    inv_a = _write_bam_from_segments(tmp_path, "inv_a", ["1"], make_inv_reads(2))
    inv_b = _write_bam_from_segments(tmp_path, "inv_b", ["1"], make_inv_reads(2))
    inv_sv = StructuralVariant("1", 1030, "INV", end=1230, ref="N", alt="<INV>", genome=genome)
    with pysam.AlignmentFile(str(inv_a), "rb") as fa, pysam.AlignmentFile(str(inv_b), "rb") as fb:
        pool = PooledAlignmentFiles("tumor", [("libA", fa), ("libB", fb)])
        inv_res, = run_isovar([inv_sv], pool, nc_orf_catalog=None)
    assert inv_res.top_protein_sequence is not None
    assert inv_res.num_alt_fragments == 4
    assert source_library_ids(inv_res.read_evidence.alt_reads) == ("libA", "libB")

    # 4. Pooled INS (<INS> with INSSEQ rescued via OEA across two libraries) + unresolved <INS> via CIGAR I.
    tx = genome.transcript_by_id("ENST_MULTI1")
    tx.start_codon_positions = [1001, 1002, 1003]
    tx.stop_codon_positions = [1425, 1426, 1427]
    ins_seq = "GCTTGGGAT" * 4
    mut_tx_span = (exon1 + exon2 + exon3)[:15] + ins_seq + (exon1 + exon2 + exon3)[15:]

    def make_oea_ins_reads(n_reads):
        def _builder(header):
            segs = []
            for i in range(n_reads):
                r1 = pysam.AlignedSegment(header)
                r1.query_name = f"ins_oea_{i}"
                r1.flag = 65 | 8
                r1.reference_id = header.get_tid("1")
                r1.reference_start = 1000
                r1.next_reference_id = header.get_tid("1")
                r1.next_reference_start = 1000
                r1.cigarstring = "12M"
                r1.query_sequence = exon1[:12]
                r1.query_qualities = pysam.qualitystring_to_array("I" * 12)
                r1.mapping_quality = 60
                r1.set_tag("RG", "rg")

                r2 = pysam.AlignedSegment(header)
                r2.query_name = f"ins_oea_{i}"
                r2.flag = 129 | 4
                r2.reference_id = header.get_tid("1")
                r2.reference_start = 1000
                r2.next_reference_id = header.get_tid("1")
                r2.next_reference_start = 1000
                r2.query_sequence = mut_tx_span
                r2.query_qualities = pysam.qualitystring_to_array("I" * len(mut_tx_span))
                r2.mapping_quality = 0
                r2.set_tag("RG", "rg")
                segs.extend([r1, r2])
            return segs

        return _builder

    ins_a = _write_bam_from_segments(tmp_path, "ins_a", ["1"], make_oea_ins_reads(2))
    ins_b = _write_bam_from_segments(tmp_path, "ins_b", ["1"], make_oea_ins_reads(2))
    ins_sv = StructuralVariant(
        "1", 1015, "INS", ref="", alt="<INS>", info={"INSSEQ": ins_seq}, genome=genome
    )
    with pysam.AlignmentFile(str(ins_a), "rb") as fa, pysam.AlignmentFile(str(ins_b), "rb") as fb:
        pool = PooledAlignmentFiles("tumor", [("libA", fa), ("libB", fb)])
        ins_res, = run_isovar([ins_sv], pool, nc_orf_catalog=None)
    assert ins_res.top_protein_sequence is not None
    assert "AWDAWDAWDAWD" in ins_res.top_protein_sequence.amino_acids
    assert ins_res.num_alt_fragments == 4
    assert source_library_ids(ins_res.read_evidence.alt_reads) == ("libA", "libB")

    # 5. Pooled sequence-unresolved <INS> (RNA CIGAR I discovery on junction route) + pooled DEL.
    inserted_small = "TTTTGGGAT"
    seq_cigar_ins = exon1[:21] + inserted_small + exon1[21:]

    def make_cigar_ins_reads(n_reads):
        def _builder(header):
            segs = []
            for i in range(n_reads):
                seg = pysam.AlignedSegment(header)
                seg.query_name = f"cigar_ins_{i}"
                seg.reference_id = header.get_tid("1")
                seg.reference_start = 1000
                seg.cigarstring = f"21M{len(inserted_small)}I9M"
                seg.flag = 0
                seg.query_sequence = seq_cigar_ins
                seg.query_qualities = pysam.qualitystring_to_array("I" * len(seq_cigar_ins))
                seg.mapping_quality = 60
                seg.set_tag("RG", "rg")
                segs.append(seg)
            return segs

        return _builder

    unres_a = _write_bam_from_segments(tmp_path, "unres_a", ["1"], make_cigar_ins_reads(2))
    unres_b = _write_bam_from_segments(tmp_path, "unres_b", ["1"], make_cigar_ins_reads(2))
    unres_ins_sv = StructuralVariant("1", 1021, "INS", ref="T", alt="<INS:ME:ALU>", genome=genome)
    with pysam.AlignmentFile(str(unres_a), "rb") as fa, pysam.AlignmentFile(str(unres_b), "rb") as fb:
        pool = PooledAlignmentFiles("tumor", [("libA", fa), ("libB", fb)])
        unres_res, = run_isovar([unres_ins_sv], pool, nc_orf_catalog=None)
    assert unres_res.top_protein_sequence is not None
    assert unres_res.top_protein_sequence.amino_acids == "MAEGSKVFWDLRP"
    assert unres_res.num_alt_fragments == 4
    assert source_library_ids(unres_res.read_evidence.alt_reads) == ("libA", "libB")

    del_seq = exon1[:24] + exon3[6:]

    def make_del_reads(n_reads):
        def _builder(header):
            segs = []
            for i in range(n_reads):
                seg = pysam.AlignedSegment(header)
                seg.query_name = f"del_{i}"
                seg.reference_id = header.get_tid("1")
                seg.reference_start = 1000
                seg.cigarstring = "24M382D21M"
                seg.flag = 0
                seg.query_sequence = del_seq
                seg.query_qualities = pysam.qualitystring_to_array("I" * len(del_seq))
                seg.mapping_quality = 60
                seg.set_tag("RG", "rg")
                segs.append(seg)
            return segs

        return _builder

    del_a = _write_bam_from_segments(tmp_path, "del_a", ["1"], make_del_reads(2))
    del_b = _write_bam_from_segments(tmp_path, "del_b", ["1"], make_del_reads(2))
    del_sv = StructuralVariant("1", 1024, "DEL", end=1406, ref="N", alt="<DEL>", genome=genome)
    with pysam.AlignmentFile(str(del_a), "rb") as fa, pysam.AlignmentFile(str(del_b), "rb") as fb:
        pool = PooledAlignmentFiles("tumor", [("libA", fa), ("libB", fb)])
        del_res, = run_isovar([del_sv], pool, nc_orf_catalog=None)
    assert del_res.top_protein_sequence is not None
    assert del_res.top_protein_sequence.amino_acids == "MAEGSKVLDYINQK"
    assert del_res.num_alt_fragments == 4
    assert source_library_ids(del_res.read_evidence.alt_reads) == ("libA", "libB")
