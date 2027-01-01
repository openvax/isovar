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

"""Small variant fetch policy and result provenance."""

import json

import pysam
import pytest
from pyensembl import EnsemblRelease
from varcode import Variant, load_vcf

from isovar import (
    IsovarRunConfig,
    ReadCollector,
    candidates_from_result,
    export_protein_hypotheses,
    load_rna_candidates,
    rna_fetch_skip_reasons,
    run_isovar,
)
from isovar.live_export import build_live_candidate_set
from isovar.protein_hypotheses import protein_hypotheses_tsv_columns, protein_hypotheses_tsv_rows
from tests.testing_helpers import data_path


BAM = data_path("data/b16.f10/b16.combined.sorted.bam")
VCF = data_path("data/b16.f10/b16.vcf")


@pytest.mark.parametrize("value", ["false", "true", 0, 1, None])
def test_fetch_policy_rejects_non_booleans_before_coercion(value):
    with pytest.raises(TypeError, match="skip_non_coding_bam_fetch"):
        IsovarRunConfig(skip_non_coding_bam_fetch=value)
    with pytest.raises(TypeError, match="skip_non_coding_bam_fetch"):
        rna_fetch_skip_reasons([], None, skip_non_coding_bam_fetch=value)
    with pytest.raises(TypeError, match="skip_non_coding_bam_fetch"):
        run_isovar([], BAM, skip_non_coding_bam_fetch=value)


def test_exports_distinguish_unassessed_loci_from_measured_zero(tmp_path):
    coding = next(v for v in load_vcf(VCF) if v.contig == "4")
    genome = coding.genome
    gene, = genome.gene_ids_at_locus("4", coding.start)
    intergenic = Variant("4", 101, "A", "T", genome=genome)
    config = IsovarRunConfig(skip_non_coding_bam_fetch=True)
    skipped = run_isovar(
        [intergenic, coding], BAM, gene_tpm={gene: 0}, **config.to_run_isovar_kwargs()
    )
    measured, = run_isovar(
        [intergenic], BAM, **IsovarRunConfig(skip_non_coding_bam_fetch=False).to_run_isovar_kwargs()
    )
    assert measured.num_total_reads == 0 and measured.rna_assessment is not None
    reasons = ["non_coding", "zero_expression"]
    scope = dict(sample_id="B16", source="rna")
    for compact in (False, True):
        export = export_protein_hypotheses(skipped, compact=compact, **scope)
        events = json.loads(json.dumps(export))["events"]
        assert [e["rna_fetch_skip_reason"] for e in events] == reasons
        assert "rna_fetch_skip_reason" in protein_hypotheses_tsv_columns(export)
        rows = list(protein_hypotheses_tsv_rows(export))
        assert [r["rna_fetch_skip_reason"] for r in rows] == reasons
        assert all(r["num_total_reads"] == r["num_alt_fragments"] == "" for r in rows)

    candidates = build_live_candidate_set(skipped, config=config, **scope)
    path = tmp_path / "skipped.json"
    path.write_text(json.dumps(candidates.to_dict()))
    outcomes = load_rna_candidates(path).unresolved
    assert [row["rna_fetch_skip_reason"] for row in outcomes] == reasons
    assert all(row["reason"] == "rna_fetch_skipped" and row["allele_support"] is None for row in outcomes)
    control, = build_live_candidate_set([measured], **scope).unresolved
    assert control["reason"] == "no_reconstructed_protein_hypotheses"
    assert control["allele_support"]["total"]["reads"] == 0
    assert "rna_fetch_skip_reason" not in control


def test_skipped_protein_export_does_not_refetch_for_cell_labels():
    class NoFetch(pysam.AlignmentFile):
        def fetch(self, *args, **kwargs):
            raise AssertionError("unexpected fetch for skipped locus")

    variant = Variant("4", 101, "A", "T", genome=load_vcf(VCF)[0].genome)
    skipped = run_isovar([variant], BAM, skip_non_coding_bam_fetch=True)
    with NoFetch(BAM) as bam:
        export = export_protein_hypotheses(
            skipped, sample_id="B16", source="rna", cell_umi_alignment_file=bam
        )
    assert export["events"][0]["rna_fetch_skip_reason"] == "non_coding"
    export["events"][0]["allele_support"]["total"].update(reads=1, fragments=1)
    with pytest.raises(ValueError, match="rna_fetch_skip_reason"):
        candidates_from_result(export)


@pytest.mark.parametrize("workers", [1, 2])
def test_skip_outside_coding_blocks_keeps_order_and_dna(workers, monkeypatch):
    monkeypatch.setattr("isovar.main.adaptive_worker_budget", lambda requested: requested)
    coding = list(load_vcf(VCF))
    genome = coding[0].genome
    other = Variant("4", 101, "A", "T", genome=genome)
    variants = [coding[2], other, coding[0], coding[1]]
    results = run_isovar(
        variants, BAM, skip_non_coding_bam_fetch=True, sample_id="B16",
        num_workers=workers, retain_varcode_effects=True,
    )
    assert [r.variant for r in results] == variants
    assert [r.rna_fetch_skip_reason for r in results] == [None, "non_coding", None, None]
    assert all(r.num_total_reads for r in (results[0], results[2], results[3]))
    skipped = results[1]
    assert skipped.num_total_reads == 0 and skipped.rna_assessment is None
    assert skipped.varcode_effects and skipped.predicted_effect is not None
    assert skipped.sample_id == "B16"
    assert not skipped.passes_all_filters
    assert skipped.clone().to_record()["rna_fetch_skip_reason"] == "non_coding"


def test_no_fetch_or_indel_rescue_even_when_every_locus_skipped():
    class NoFetch(ReadCollector):
        def read_evidence_and_activity_generator(self, **kwargs):
            raise AssertionError("unexpected locus collection")

    class NoAlignment:
        def fetch(self, *args, **kwargs):
            raise AssertionError("unexpected BAM fetch")

    genome = load_vcf(VCF)[0].genome
    variant = Variant("4", 101, "A", "A" + "T" * 50, genome=genome)
    result, = run_isovar(
        [variant], NoAlignment(), skip_non_coding_bam_fetch=True,
        sv_options={"rescue_unmapped_tail": True}, read_collector=NoFetch(),
    )
    assert result.rna_fetch_skip_reason == "non_coding"
    assert result.sv_rna_result is None


def test_expression_filter_requires_explicit_zero_and_is_off_by_default():
    variants = list(load_vcf(VCF))
    variant = next(v for v in variants if v.contig == "4")
    gene, = variant.genome.gene_ids_at_locus("4", variant.start)
    for values in (None, {"other": 0}, {gene: 0.1}):
        result, = run_isovar([variant], BAM, gene_tpm=values)
        assert result.num_total_reads > 0
        assert result.rna_fetch_skip_reason is None
    result, = run_isovar([variant], BAM, gene_tpm={gene: 0})
    assert result.rna_fetch_skip_reason == "zero_expression"
    assert result.num_total_reads == 0
    with pytest.raises(ValueError, match="gene_tpm"):
        run_isovar([variant], BAM, gene_tpm={gene: float("nan")})


def test_coding_boundaries_retain_insertions_and_crossing_deletions():
    genome = load_vcf(VCF)[0].genome
    # Use the actual boundary of a GRCm38 coding block.
    start, _, gene = min(genome.db.query(["start", "end", "gene_id"], "seqname", "4", "CDS"))
    insertion = Variant("4", start - 1, "C", "CG", genome=genome)
    crossing = Variant("4", start - 2, "GAT", "", genome=genome)
    assert not rna_fetch_skip_reasons([insertion, crossing], genome, skip_non_coding_bam_fetch=True)
    assert not rna_fetch_skip_reasons([insertion, crossing], genome, gene_tpm={gene: 1})


def test_enabled_ncorf_retains_colo829_dorfs():
    variant = Variant("17", 58089866, "G", "A", genome=EnsemblRelease.cached(87))
    bam = data_path("data/colo829_whole_run/SRR8615617.all_sites.grch38.bam")
    result, = run_isovar([variant], bam, skip_non_coding_bam_fetch=True)
    assert result.rna_fetch_skip_reason is None
    assert any(c["orf_id"] == "c17norep133" for c in result.nc_orf_protein_candidates)
    disabled, = run_isovar([variant], bam, nc_orf_catalog=False, skip_non_coding_bam_fetch=True)
    assert disabled.rna_fetch_skip_reason == "non_coding"


def test_cli_marks_skips_in_result_table(tmp_path):
    from isovar.cli.isovar_main import make_parser
    from isovar.cli.main_args import run_isovar_from_parsed_args

    vcf = tmp_path / "intergenic.vcf"
    vcf.write_text("##reference=mm10\n#chr\tpos\tid\tref\talt\tqual\tfilter\tinfo\n"
                   "chr4\t101\t.\tA\tT\t.\t.\t.\n")
    args = make_parser().parse_args(["--vcf", str(vcf), "--bam", BAM, "--skip-non-coding-bam-fetch"])
    result, = run_isovar_from_parsed_args(args)
    assert result.to_record()["rna_fetch_skip_reason"] == "non_coding"
