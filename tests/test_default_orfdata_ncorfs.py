"""Tests for default bundled ORFdata ncORF/uORF screening across run_isovar, cohort, and evidence-report."""

import gzip
import json
from pathlib import Path
from types import SimpleNamespace

from pyensembl import EnsemblRelease
from varcode import Variant

from isovar import resolve_nc_orf_catalog, run_isovar
from isovar.cli.isovar_evidence_report import make_parser as make_evidence_report_parser
from isovar.cohort import run_small_variant_source
from isovar.sv_rna_audit import write_json

from .testing_helpers import data_path


def test_resolve_nc_orf_catalog_auto_matches_grch38_and_skips_other_builds():
    grch38 = EnsemblRelease.cached(87)
    cat, idx = resolve_nc_orf_catalog("bundled", genome=grch38)
    assert cat is not None and idx is not None
    assert cat.genome_build == "GRCh38"
    assert len(cat.records) > 0

    # Non-GRCh38 or non-human genomes gracefully skip bundled human GRCh38 catalog
    grch37 = SimpleNamespace(reference_name="GRCh37", species="homo_sapiens")
    assert resolve_nc_orf_catalog("bundled", genome=grch37) == (None, None)

    mouse = SimpleNamespace(reference_name="GRCm39", species="mus_musculus")
    assert resolve_nc_orf_catalog("bundled", genome=mouse) == (None, None)

    # Explicit opt-out values
    for opt_out in (None, False, "none"):
        assert resolve_nc_orf_catalog(opt_out, genome=grch38) == (None, None)


def test_run_isovar_screens_bundled_orfdata_ncorfs_by_default():
    """COLO829 DYNLL2 dORF (chr17:58089866 G>A) is reconstructed automatically by run_isovar."""
    genome = EnsemblRelease.cached(87)
    variant = Variant("17", 58089866, "G", "A", genome=genome)
    bam = data_path("data/colo829_whole_run/SRR8615617.all_sites.grch38.bam")

    results = run_isovar([variant], bam)
    assert len(results) == 1
    res = results[0]
    assert res.nc_orf_result is not None
    assert res.nc_orf_result["status"] == "assessed"
    assert res.nc_orf_result["overlapping_models"] >= 1
    cands = res.nc_orf_protein_candidates
    assert len(cands) >= 1
    assert any("PSLEALRCVCLWCV" in c["protein_sequence"] for c in cands)
    assert any(c["orf_id"] == "c17norep133" for c in cands)

    # Explicit opt-out skips ncORF assessment
    disabled = run_isovar([variant], bam, nc_orf_catalog=False)
    assert disabled[0].nc_orf_result is None
    assert disabled[0].nc_orf_protein_candidates == ()


def test_cohort_run_small_variant_source_uses_bundled_ncorf_catalog_by_default(tmp_path):
    bam = Path(data_path("data/colo829_whole_run/SRR8615617.all_sites.grch38.bam"))
    calls = tmp_path / "calls.json"
    write_json(calls, [dict(contig="17", start=58089866, ref="G", alt="A")])
    source = dict(sample_id="COLO829", source_id="original", bam="bam")
    files = dict(calls=calls, bam=bam)

    # Default (nc_orf_catalog omitted) -> auto-assesses bundled GRCh38 ncORFs
    out_default = tmp_path / "default_out"
    receipt = run_small_variant_source(
        dict(variants="calls", ensembl_release=87),
        source,
        files,
        out_default,
    )
    with gzip.open(out_default / receipt["results"], "rt") as stream:
        (row,) = [json.loads(line) for line in stream]
    assert row["nc_orfs"]["status"] == "assessed"
    assert row["nc_orfs"]["overlapping_models"] >= 1
    assert row["nc_orfs"]["result"] is not None

    # Explicit opt-out (nc_orf_catalog=None) -> not_assessed
    out_disabled = tmp_path / "disabled_out"
    receipt_off = run_small_variant_source(
        dict(variants="calls", ensembl_release=87, nc_orf_catalog=None),
        source,
        files,
        out_disabled,
    )
    with gzip.open(out_disabled / receipt_off["results"], "rt") as stream:
        (row_off,) = [json.loads(line) for line in stream]
    assert row_off["nc_orfs"]["status"] == "not_assessed"


def test_evidence_report_cli_uses_shared_nc_orf_catalog_flag(tmp_path):
    """#1082: evidence-report uses add_nc_orf_catalog_arg / nc_orf_catalog_from_args."""
    import pytest

    from isovar.cli import isovar_evidence_report
    from isovar.cli.main_args import nc_orf_catalog_from_args

    evidence_report_parser = make_evidence_report_parser()
    option_strings = {
        opt for action in evidence_report_parser._actions for opt in action.option_strings
    }
    assert "--nc-orf-catalog" in option_strings
    assert "--no-nc-orf-catalog" not in option_strings

    base_args = ["--vcf", "a.vcf", "--bam", "a.bam", "--sample-id", "S1", "--output", "out.pdf"]
    parsed_default = evidence_report_parser.parse_args(base_args)
    assert parsed_default.nc_orf_catalog == "bundled"
    assert nc_orf_catalog_from_args(parsed_default) == "bundled"

    for opt_out in ("none", "NONE", "false", "off", "disabled", ""):
        parsed_off = evidence_report_parser.parse_args([*base_args, "--nc-orf-catalog", opt_out])
        assert nc_orf_catalog_from_args(parsed_off) is None

    custom_path = str(tmp_path / "custom.json.gz")
    parsed_custom = evidence_report_parser.parse_args([*base_args, "--nc-orf-catalog", custom_path])
    assert nc_orf_catalog_from_args(parsed_custom) == custom_path

    # Nonexistent custom catalog path fails early via CommandInputError (exit 2).
    with pytest.raises(SystemExit) as exc_info:
        isovar_evidence_report.run(
            [
                "--vcf",
                str(tmp_path / "missing.vcf"),
                "--bam",
                str(tmp_path / "missing.bam"),
                "--sample-id",
                "S1",
                "--output",
                str(tmp_path / "out.pdf"),
                "--nc-orf-catalog",
                custom_path,
            ]
        )
    assert exc_info.value.code == 2


def test_bind_nc_orf_record_cross_annotation_release_same_assembly():
    """Pinned Ensembl-107 catalog records bind on other GRCh38 Ensembl releases (#781)."""
    from dataclasses import replace

    import orfdata
    from isovar.ncorf_catalog import bind_nc_orf_record

    cat, _ = resolve_nc_orf_catalog("bundled", genome=EnsemblRelease.cached(87))
    rec = cat.get("c17norep133")
    pinned_107 = orfdata.ReferenceContext(
        taxon_id=9606,
        species="homo_sapiens",
        genome_build="GRCh38",
        annotation_name="ensembl",
        annotation_version="107",
    )
    rec_107 = replace(rec, reference_context=pinned_107)

    # Strict bind against Ensembl 87 fails on annotation release mismatch,
    # while bind_nc_orf_record verifies identical coding path + protein and succeeds.
    g87 = EnsemblRelease.cached(87)
    tx87 = g87.transcript_by_id(rec_107.transcript_id.split(".")[0])
    try:
        rec_107.bind(tx87)
        raised = False
    except ValueError:
        raised = True
    assert raised is True

    bound = bind_nc_orf_record(rec_107, g87)
    assert bound.orf_id == "c17norep133"
    assert bound.context.annotation_version == "87"
    assert bound.protein_sequence == rec.protein_sequence

    # Different assembly must still be rejected.
    pinned_37 = replace(pinned_107, genome_build="GRCh37")
    rec_37 = replace(rec, reference_context=pinned_37, genome_build="GRCh37")
    try:
        bind_nc_orf_record(rec_37, g87)
        assert False, "Expected ValueError for cross-assembly bind"
    except ValueError:
        pass


def test_assess_variant_nc_orfs_handles_trimmed_insertions_symmetrically():
    """#975: Trimmed insertions query both flanking bases for ncORF overlap, matching padded VCF insertions."""
    from isovar import ProteinSequenceCreator, ReadEvidence
    from isovar.evidence_report import catalog_coding_index
    from isovar.ncorf_catalog import assess_variant_nc_orfs

    record = SimpleNamespace(
        orf_id="orf_right_flank",
        contig="1",
        coding_blocks=((200, 230),),
        transcript_id="ENST_DUMMY",
        source_ids=("src1",),
    )
    catalog = SimpleNamespace(get=lambda key: record)
    index = catalog_coding_index([record])
    creator = ProteinSequenceCreator()

    v_padded = Variant("1", 199, "A", "AT", normalize_contig_names=False)
    v_trimmed = Variant("1", 199, "", "T", normalize_contig_names=False)
    empty_ev = ReadEvidence(
        trimmed_base1_start=199,
        trimmed_ref="",
        trimmed_alt="T",
        ref_reads=[],
        alt_reads=[],
        other_reads=[],
    )

    res_padded = assess_variant_nc_orfs(v_padded, empty_ev, catalog, index, creator)
    res_trimmed = assess_variant_nc_orfs(v_trimmed, empty_ev, catalog, index, creator)
    assert res_padded == res_trimmed == dict(
        status="no_alt_reads",
        overlapping_models=1,
        bound_models=None,
        unresolved_models=[],
        result=None,
    )


def test_nc_orf_catalog_opt_out_values_are_consistent():
    """#989: Every nc_orf_catalog opt-out spelling disables loading consistently across modules."""
    from isovar.dna_annotation import rna_nc_orf_catalog_scope
    from isovar.ncorf_catalog import is_nc_orf_catalog_disabled, resolve_nc_orf_catalog

    for opt_out in (None, False, "", "none", "NONE", " off ", "false", "disabled"):
        assert is_nc_orf_catalog_disabled(opt_out) is True
        assert resolve_nc_orf_catalog(opt_out) == (None, None)

    for enabled in (True, "default", "orfdata", "/tmp/custom_catalog.json"):
        assert is_nc_orf_catalog_disabled(enabled) is False

    g102 = EnsemblRelease(102, species="mouse")
    scope_false = rna_nc_orf_catalog_scope(False, g102)
    assert scope_false["status"] == "disabled"
    assert scope_false["requested"] is None
    for opt_out in (None, "", "none", "off", "false", "disabled"):
        assert rna_nc_orf_catalog_scope(opt_out, g102) == scope_false
