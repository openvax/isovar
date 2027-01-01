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

"""Tests for first-class RNA-resolved SV coding status and --sv-review retirement (#1085 PR D)."""

from copy import deepcopy
from types import SimpleNamespace

import pandas as pd
import pysam
import pytest
from varcode import StructuralVariant, Variant
from varcode.effects import EffectCollection, NoncodingTranscript, Unresolved

from isovar import (
    RNACandidateSet,
    breakpoint_transcripts_for_variant,
    candidates_from_result,
    load_rna_candidates,
    rna_resolved_sv_coding_candidates,
    rna_resolved_sv_coding_status,
    run_isovar,
)
from isovar.cli import commands
from tests.test_sv_integration import (
    DONOR_DNA,
    EXPECTED_CHIMERIC_AA,
    _make_fake_genome,
    _write_chimeric_bam,
    _write_sv_vcf,
)


def _write_labeled_chimeric_bam(tmp_path, sample_id="tumor"):
    """Write a complete single-end chimeric BAM with @RG SM matching ``sample_id``."""
    base_bam = _write_chimeric_bam(tmp_path)
    labeled_unsorted = tmp_path / "labeled_unsorted.bam"
    labeled_bam = tmp_path / "labeled_sorted.bam"
    with pysam.AlignmentFile(str(base_bam), "rb") as src:
        header = src.header.to_dict()
        header["RG"] = [{"ID": "rg1", "SM": sample_id, "LB": "lib1"}]
        with pysam.AlignmentFile(str(labeled_unsorted), "wb", header=header) as dst:
            for rec in src:
                rec.set_tag("RG", "rg1")
                dst.write(rec)
    pysam.sort("-o", str(labeled_bam), str(labeled_unsorted))
    pysam.index(str(labeled_bam))
    return labeled_bam


def test_reciprocal_bnd_mates_evaluate_rna_resolved_coding_symmetrically(tmp_path, monkeypatch):
    """Reciprocal breakend mates receive identical RNA-resolved coding status even when
    DNA-only effects are asymmetric (Unresolved vs NoncodingTranscript)."""
    genome = _make_fake_genome()
    donor_tx = genome.transcript_by_id("ENST_DONOR1")
    donor_tx.protein_sequence = "MAEGSKVLRPAA"
    donor_tx.complete = True
    donor_tx.start_codon_spliced_offsets = [0, 1, 2]
    donor_tx.coding_sequence = donor_tx.sequence
    acceptor_tx = genome.transcript_by_id("ENST_ACC2")
    acceptor_tx.is_protein_coding = False
    acceptor_tx.protein_sequence = None

    # Make genome.transcripts_at_locus respect contig strictly so BND_2 on contig "2"
    # only sees acceptor_tx via variant.transcripts, and MUST use breakpoint_transcripts_for_variant
    # to resolve donor_tx on contig "1" symmetrically.
    def strict_tx_at_locus(contig, start, end=None):
        return [
            tx
            for tx in (donor_tx, acceptor_tx)
            if tx.contig == contig and tx.exons[0].start <= (end or start) and tx.exons[0].end >= start
        ]

    monkeypatch.setattr(genome, "transcripts_at_locus", strict_tx_at_locus)

    bnd1 = StructuralVariant(
        "1", 1030, "BND", ref="T", alt="T[2:2001[",
        mate_contig="2", mate_start=2001, genome=genome,
    )
    bnd2 = StructuralVariant(
        "2", 2001, "BND", ref="T", alt="]1:1030]T",
        mate_contig="1", mate_start=1030, genome=genome,
    )

    assert set(breakpoint_transcripts_for_variant(bnd1)) == {"ENST_DONOR1", "ENST_ACC2"}
    assert set(breakpoint_transcripts_for_variant(bnd2)) == {"ENST_DONOR1", "ENST_ACC2"}

    # Reproduce real COLO829 Exp 5 asymmetry: mate 1 gets Unresolved (dna_changes=None),
    # mate 2 gets NoncodingTranscript (dna_changes=False).
    def asymmetric_effects(variant):
        if variant.contig == "1":
            return EffectCollection([
                Unresolved(variant, donor_tx, "structural_transcript", "TranslocationToIntergenic")
            ])
        return EffectCollection([NoncodingTranscript(variant, acceptor_tx)])

    monkeypatch.setattr(StructuralVariant, "effects", asymmetric_effects)
    bam = _write_chimeric_bam(tmp_path)

    res1, = run_isovar(variants=(), sv_variants=[bnd1], sv_genome=genome, alignment_file=str(bam), nc_orf_catalog=None)
    res2, = run_isovar(variants=(), sv_variants=[bnd2], sv_genome=genome, alignment_file=str(bam), nc_orf_catalog=None)

    assert res1.has_protein_changing_predicted_effect is None
    assert res2.has_protein_changing_predicted_effect is False

    # First-class RNA-resolved coding status is symmetric across both reciprocal mates.
    assert res1.has_rna_resolved_protein_change is True
    assert res2.has_rna_resolved_protein_change is True
    assert res1.rna_resolved_coding_status == "rna_confirmed_protein_change"
    assert res2.rna_resolved_coding_status == "rna_confirmed_protein_change"
    assert rna_resolved_sv_coding_status(res1) == rna_resolved_sv_coding_status(res2)
    cands1 = rna_resolved_sv_coding_candidates(res1)
    cands2 = rna_resolved_sv_coding_candidates(res2)
    assert len(cands1) == len(cands2) == 1
    assert cands1[0].amino_acids == cands2[0].amino_acids == EXPECTED_CHIMERIC_AA
    assert cands1[0].rna_support.fragments == cands2[0].rna_support.fragments == 3
    assert res1.to_record()["has_rna_resolved_protein_change"] is True
    assert res2.to_record()["has_rna_resolved_protein_change"] is True
    assert res1.to_record()["sv_rna_coding_status"] == "rna_confirmed_protein_change"
    assert res2.to_record()["sv_rna_coding_status"] == "rna_confirmed_protein_change"

    # RNACandidateSet propagates rna_resolved_coding_change onto adapted SV candidates.
    cset = candidates_from_result([res2])
    assert isinstance(cset, RNACandidateSet)
    assert any(c.origin.get("rna_resolved_coding_change") is True for c in cset)


def test_regional_retained_intron_never_confirms_rna_coding_change_or_bypasses_filters(
    tmp_path, monkeypatch
):
    """Exp 5 Guardrail #1: regional_retained_intron paths never satisfy
    has_rna_resolved_protein_change and never bypass DNA protein-change filters."""
    genome = _make_fake_genome()
    donor_tx = genome.transcript_by_id("ENST_DONOR1")
    donor_tx.protein_sequence = "MAEGSKVLRPAA"
    donor_tx.complete = True
    donor_tx.start_codon_spliced_offsets = [0, 1, 2]
    donor_tx.coding_sequence = donor_tx.sequence
    monkeypatch.setattr(
        StructuralVariant,
        "effects",
        lambda self: EffectCollection([
            Unresolved(self, donor_tx, "structural_transcript", "Unresolved join")
        ]),
    )
    result, = run_isovar(
        variants=(),
        sv_genome=genome,
        alignment_file=str(_write_chimeric_bam(tmp_path)),
        sv_variants=str(_write_sv_vcf(tmp_path)),
        nc_orf_catalog=None,
    )
    assert result.has_rna_resolved_protein_change is True

    # Mutate all direct-adjacency paths into regional_retained_intron (as on COLO829 BNDs).
    retained_summary = deepcopy(result.sv_rna_result)
    for view in retained_summary["views"]:
        for path in view["paths"]:
            for junction in path.get("junctions", ()):
                junction["relation"] = "regional_retained_intron"
            for tr in path.get("translations", ()):
                for fe in tr.get("frame_evidence", ()):
                    fe["departure_relation"] = "regional_retained_intron"

    retained_result = result.clone_with_updates(sv_rna_result=retained_summary)
    assert retained_result.has_rna_resolved_protein_change is False
    assert retained_result.rna_resolved_coding_status == "no_confirmed_coding_change"
    assert retained_result.rna_resolved_coding_candidates == ()
    assert retained_result.has_protein_changing_predicted_effect is None
    assert retained_result.passes_all_filters is False
    assert retained_result.to_record()["has_rna_resolved_protein_change"] is False
    assert retained_result.to_record()["sv_rna_coding_status"] == "no_confirmed_coding_change"

    cset = candidates_from_result([retained_result])
    assert len(cset) > 0
    assert all(c.origin.get("rna_resolved_coding_change") is False for c in cset)


def test_rna_resolved_coding_properties_never_trigger_deferred_predicted_effect(tmp_path, monkeypatch):
    """Evaluating has_rna_resolved_protein_change and rna_resolved_coding_status must not
    invoke a deferred Varcode predicted_effect loader."""
    genome = _make_fake_genome()
    donor_tx = genome.transcript_by_id("ENST_DONOR1")
    donor_tx.protein_sequence = "MAEGSKVLRPAA"
    donor_tx.complete = True
    donor_tx.start_codon_spliced_offsets = [0, 1, 2]
    donor_tx.coding_sequence = donor_tx.sequence
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    result, = run_isovar(
        variants=(),
        sv_genome=genome,
        alignment_file=str(_write_chimeric_bam(tmp_path)),
        sv_variants=str(_write_sv_vcf(tmp_path)),
        nc_orf_catalog=None,
    )
    called = []

    def fail_loader():
        called.append(True)
        raise AssertionError("deferred predicted_effect loader should not be invoked")

    deferred = result.clone_with_updates(predicted_effect=None, _predicted_effect_loader=fail_loader)
    assert deferred.has_rna_resolved_protein_change is True
    assert deferred.rna_resolved_coding_status == "rna_confirmed_protein_change"
    assert not called


def test_isovar_run_library_cpm_works_uniformly_on_svs_and_small_variants_and_sv_review_retired(
    tmp_path, monkeypatch
):
    """--library-cpm works uniformly on standard isovar run output for both small variants
    and SVs (including --output-rna-candidates), and --sv-review is retired."""
    # Confirm --sv-review is retired from the CLI parser.
    run_parser = commands.load_subcommand_parser("run")
    all_flags = {opt for action in run_parser._actions for opt in action.option_strings}
    assert "--sv-review" not in all_flags
    with pytest.raises(SystemExit):
        run_parser.parse_args(["--sv-review", "--vcf", "a.vcf", "--bam", "a.bam"])

    genome = _make_fake_genome()
    donor_tx = genome.transcript_by_id("ENST_DONOR1")
    donor_tx.protein_sequence = "MAEGSKVLRPAA"
    donor_tx.complete = True
    donor_tx.start_codon_spliced_offsets = [0, 1, 2]
    donor_tx.coding_sequence = donor_tx.sequence
    monkeypatch.setattr(
        StructuralVariant,
        "effects",
        lambda v, **kw: EffectCollection([Unresolved(v, donor_tx, "structural_transcript", "Unresolved join")]),
    )
    monkeypatch.setattr(
        Variant,
        "effects",
        lambda v, **kw: EffectCollection([SimpleNamespace(
            short_description="p.A2A",
            modifies_protein_sequence=False,
            original_protein_sequence=donor_tx.protein_sequence,
            mutant_protein_sequence=donor_tx.protein_sequence,
            transcript=donor_tx,
            transcript_id=donor_tx.id,
            transcript_name=donor_tx.name,
            gene_id=donor_tx.gene_id,
            gene_name=donor_tx.gene_name,
        )]),
    )
    monkeypatch.setattr("varcode.reference.infer_genome", lambda name: (genome, False))
    monkeypatch.setattr("varcode.vcf.infer_genome", lambda name: (genome, False))

    bam = _write_labeled_chimeric_bam(tmp_path, sample_id="tumor")
    # Combined VCF with both a small SNV on donor exon and the BND fusion.
    snv_ref = DONOR_DNA[5]
    snv_alt = "C" if snv_ref != "C" else "G"
    combined_vcf = tmp_path / "combined.vcf"
    combined_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">\n'
        '##INFO=<ID=MATEID,Number=.,Type=String,Description="Mate ID">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"1\t1006\tSNV_DONOR\t{snv_ref}\t{snv_alt}\t.\tPASS\t.\n"
        "1\t1030\tBND_DONOR1_ACC2\tT\tT[2:2001[\t.\tPASS\tSVTYPE=BND;MATEID=BND_ACC2\n"
    )
    out_tsv = tmp_path / "unified_cpm.tsv"
    out_cands = tmp_path / "unified_cands.json"
    commands.run([
        "run",
        "--genome", "GRCh38",
        "--vcf", str(combined_vcf),
        "--bam", str(bam),
        "--sample-id", "tumor",
        "--library-cpm",
        "--output", str(out_tsv),
        "--output-rna-candidates", str(out_cands),
        "--log-level", "ERROR",
    ])

    df = pd.read_csv(out_tsv, sep="\t")
    assert len(df) == 2
    assert "alt_reads_per_million" in df.columns
    assert "alt_fragments_per_million" in df.columns
    assert "has_rna_resolved_protein_change" in df.columns
    assert "sv_rna_coding_status" in df.columns

    snv_row = df.iloc[0]
    sv_row = df.iloc[1]
    assert bool(snv_row["has_rna_resolved_protein_change"]) is False
    assert pd.isna(snv_row["sv_rna_coding_status"])
    assert bool(sv_row["has_rna_resolved_protein_change"]) is True
    assert sv_row["sv_rna_coding_status"] == "rna_confirmed_protein_change"
    assert sv_row["sv_event_id"] == "BND_DONOR1_ACC2"
    assert sv_row["alt_fragments_per_million"] > 0
    assert sv_row["library_sample_id"] == "tumor"

    loaded = load_rna_candidates(out_cands)
    assert loaded.metadata.get("library_counts", {}).get("sample_id") == "tumor"
    sv_cands = [c for c in loaded if c.kind == "sv"]
    assert sv_cands and any(c.origin.get("rna_resolved_coding_change") is True for c in sv_cands)
