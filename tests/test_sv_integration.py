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
        read_collector=ReadCollector(use_soft_clipped_bases=True),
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
        read_collector=ReadCollector(use_soft_clipped_bases=True),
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
                read_collector=ReadCollector(use_soft_clipped_bases=True),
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
        read_collector=ReadCollector(use_soft_clipped_bases=True),
        protein_sequence_creator=ProteinSequenceCreator(),
        nc_orf_catalog=None,
    )
    assert len(results) == 1
    assert getattr(results[0].variant, "is_structural", False) is True
    assert results[0].sv_rna_result["event_id"] == "BND_DONOR1_ACC2"
    assert results[0].top_protein_sequence is not None
    assert results[0].top_protein_sequence.amino_acids == EXPECTED_CHIMERIC_AA

    # 2. Mixed small Variant + StructuralVariant + unresolved <INS> skips unresolved SV with warning
    snv = Variant("1", 1010, "G", "A", genome=genome, normalize_contig_names=False)
    sv = loaded_svs[0]
    unresolved_ins = StructuralVariant("1", 1050, "INS", ref="A", alt="<INS>", genome=genome)
    caplog.set_level("WARNING", logger="isovar")
    mixed = run_isovar(
        variants=VariantCollection([snv, sv, unresolved_ins]),
        alignment_file=str(bam_path),
        read_collector=ReadCollector(use_soft_clipped_bases=True),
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
        read_collector=ReadCollector(use_soft_clipped_bases=True),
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
        "--use-soft-clipped-bases",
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
        "--use-soft-clipped-bases",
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
    # 4 B16 small variants + 1 SV record in one unified output table
    assert len(df) == 5
    assert df["passes_all_filters"].iloc[:4].sum() == 2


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
