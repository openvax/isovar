"""RNA support for competing starts is path-specific and cannot establish translation."""

import csv
from io import StringIO
from pathlib import Path

import pysam
import pytest

from isovar import (
    assess_sv_rna_paths,
    rna_initiation_evidence,
    run_sv_rna_audit,
    write_rna_initiation_tsv,
)
from tests.test_sv_rna import kinnex_sv3
from tests.test_sv_rna_audit import manifest_fixture


def test_kinnex_sv3_support_is_shared_across_starts_and_paths(tmp_path):
    name = "SMAFI23EHXSO.sv3.bam"
    result = kinnex_sv3(tmp_path, False, name, 16749)
    subset = Path(__file__).parent / "data" / "colo829_whole_run" / name
    with pysam.AlignmentFile(str(subset), index_filename=str(tmp_path / "subset.bai")) as bam:
        assessment = assess_sv_rna_paths(result, bam, [])

    # All measurements after assessment use retained matches, with the BAM closed.
    shared = set()
    for path in assessment["paths"]:
        first, second = rna_initiation_evidence(path)
        assert second["start"] - first["start"] == 13
        assert first["context_203nt_fragments"] == second["context_203nt_fragments"]
        assert [s["initiation_efficiency"]["efficiency"] for s in (first, second)] == [101, 82]
        assert [len(s["through_stop_fragments"]) for s in (first, second)] == [4, 3]
        for site in (first, second):
            assert site["codon_fragments"] == site["context_11nt_fragments"] == site["context_203nt_fragments"]
            shared.update(site["codon_fragments"])
            join, = site["junctions"]
            assert join["crosses"] and join["relation"] == "splice_ambiguous_event_junction"
            assert join["with_start"] == site["codon_fragments"]
            assert not site["initiation_observed"] and not site["translation_observed"]
    assert {name.split("/")[1] for _, name in shared} == {"36836605", "133366050", "159716678", "231344363"}

    stream = StringIO()
    snapshot = dict(event_id=result["event_id"], source_id=result["source"], view_id="forward",
                    status=result["status"], reconstruction=result, assessment=assessment)
    write_rna_initiation_tsv([snapshot], stream)
    rows = list(csv.DictReader(StringIO(stream.getvalue()), delimiter="\t"))
    assert len(rows) == 4 and len({r["path_id"] for r in rows}) == 2
    assert {(r["amino_acid_count"], r["context_203nt_fragments"], r["through_stop_fragments"],
             r["start_to_junction_fragments"]) for r in rows} == {("37", "4", "4", "4"), ("162", "4", "3", "4")}
    assert all(r["translation_observed"] == "False" for r in rows)


def test_disjoint_matches_and_alternative_placements_never_create_a_witness():
    def match(group, mate, interval):
        return dict(fragment_id=[group, "same"], mate=mate, path_interval=interval)

    matches = [match("a", 1, [0, 11]), match("a", 1, [0, 11]),
               match("a", 1, [10, 15]), match("a", 2, [10, 15]),
               match("b", 1, [0, 15])]
    path = dict(path_id="joined", sequence="AAAAAAATGAAATAA", exact_matches=matches,
                junctions=[dict(junction_index=0, relation="breakpoint_junction", query_interval=[11, 11],
                                exact_sequence_support=dict(interval=[10, 13],
                                                            complete_fragments=[["a", "same"], ["b", "same"]]))])
    site, = rna_initiation_evidence(path, [(6, 12), (6, 12)])
    assert site["codon_fragments"] == [("a", "same"), ("b", "same")]
    assert site["through_stop_fragments"] == [("b", "same")]
    join, = site["junctions"]
    assert join["fragments"] == site["codon_fragments"]
    assert join["with_start"] == [("b", "same")]
    assert site["context_203nt_fragments"] is None
    assert site["start_positions"] == (None, None, None)


def test_unavailable_context_is_different_from_an_observed_window_with_no_matches():
    path = dict(path_id="fragment", sequence="CTGCCCATGAA", exact_matches=[])
    first, second = rna_initiation_evidence(path, [(0, None), (6, None)])
    assert first["codon"] == "CTG" and first["initiation_efficiency"] is None
    assert first["context_11nt_fragments"] is None
    assert second["context_11nt_fragments"] == []
    assert second["observed_end"] == 9
    assert second["through_stop_fragments"] is None
    with pytest.raises(ValueError, match="exact_matches"):
        list(rna_initiation_evidence(dict(path_id="missing", sequence="ATG"), [(0, None)]))


def test_different_isoforms_and_genetic_codes_keep_their_own_stop():
    path = dict(path_id="a", sequence="ATGTGATAA", exact_matches=[],
                blocks=[(0, 9, "1", 110, 119, "-")])
    standard, = rna_initiation_evidence(path, [(0, 3)])
    mitochondrial, = rna_initiation_evidence(path, [(0, 6)], translation_table=2)
    assert standard["observed_end"] == 6 and mitochondrial["observed_end"] == 9
    assert standard["start_positions"] == (("1", 118, "-"), ("1", 117, "-"), ("1", 116, "-"))
    skipped = dict(path, path_id="b", sequence="ATGCCCTAA")
    changed, = rna_initiation_evidence(skipped, [(0, 6)])
    assert changed["path_id"] == "b" and changed["observed_end"] == 9
    for sites in ([(0, None)], [(0, 6)], [(0, 3), (0, 6)], [(8, None)], [(3, 3)]):
        with pytest.raises(ValueError):
            list(rna_initiation_evidence(path, sites))


def test_sv_audit_adds_only_an_opt_in_table_on_verified_resume(tmp_path):
    manifest, _ = manifest_fixture(tmp_path)
    out = tmp_path / "audit"
    report = run_sv_rna_audit(manifest, out)
    table = out / "report.initiation.tsv"
    assert not table.exists()
    from isovar.cli.commands import run
    run(["sv-audit", "--manifest", str(manifest), "--output-dir", str(out), "--resume", "--initiation-tsv"])
    assert run_sv_rna_audit(manifest, out, resume=True) == report
    with table.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    normal, = [r for r in rows if r["source_id"] == "normal"]
    assert normal["status"] == "unassessed" and not normal["codon_fragments"]
    tumor = [r for r in rows if r["source_id"] == "tumor"]
    assert any(r["start"] == "20" for r in tumor)
    assert len(tumor) == len({(r["path_id"], r["start"]) for r in tumor})
    assert "rank" not in tumor[0]
    run(["sv-audit", "--manifest", str(manifest), "--output-dir", str(out), "--resume", "--initiation-tsv", "ranked"])
    with table.open() as stream:
        ranked = list(csv.DictReader(stream, delimiter="\t"))
    assert any(r["site_status"] == "ranked" and r["rank"] == "1" for r in ranked)
    assert any(r["site_status"] == "unassessed" and not r["rank"] for r in ranked)
    assert run_sv_rna_audit(manifest, out, resume=True) == report


def test_mlh1_start_loss_keeps_both_complete_alternatives_and_a_partial_path():
    # Parsons et al., Fig 3A. GFP favored c.103 over c.89.
    # https://pmc.ncbi.nlm.nih.gov/articles/PMC4041856/
    from pyensembl import cached_release

    transcript = cached_release(87).transcript_by_id("ENST00000231790")
    cds = min(transcript.start_codon_spliced_offsets)
    sequence = transcript.sequence
    assert sequence[cds:cds + 3] == "ATG"
    altered = sequence[:cds] + "G" + sequence[cds + 1:]
    first, second = cds + 88, cds + 102
    matches = [dict(fragment_id=["a", "both_starts"], mate=0, path_interval=[first - 10, second + 10]),
               dict(fragment_id=["a", "second_only"], mate=0, path_interval=[second - 6, second + 10])]
    path = dict(path_id="MLH1", sequence=altered, exact_matches=matches)
    a, b = rna_initiation_evidence(path, [(second, second + 722 * 3), (first, first + 5 * 3)])
    assert a["stop"] > b["start"]
    assert [s["initiation_efficiency"]["efficiency"] for s in (a, b)] == [51, 92]
    assert [len(s["codon_fragments"]) for s in (a, b)] == [1, 2]
    assert a["through_stop_fragments"] == [("a", "both_starts")]
    assert b["through_stop_fragments"] == []
    clipped = dict(path, path_id="partial", sequence=altered[:second + 10])
    partial, = rna_initiation_evidence(clipped, [(second, None)])
    assert partial["through_stop_fragments"] is None
    assert partial["context_203nt_fragments"] is None
    assert partial["context_11nt_fragments"] == b["context_11nt_fragments"]


def test_partial_annotated_frame_never_becomes_a_start_or_erases_budget_limits():
    path = dict(path_id="clipped", sequence="ATGTAA", exact_matches=[],
                proteins=[dict(candidate=dict(translation_start=0, complete_5prime=False))])
    assert list(rna_initiation_evidence(path)) == []
    native = dict(path_id="clipped", exploratory_orfs=dict(candidate_limit_reached=True))
    snapshot = dict(event_id="join", source_id="tumor", view_id="forward", status="limited",
                    assessment=dict(paths=[path], parameters=dict(min_path_match=20), limitations=["max_paths"]),
                    reconstruction=dict(paths=[native]))
    stream = StringIO()
    write_rna_initiation_tsv([snapshot], stream)
    row, = csv.DictReader(StringIO(stream.getvalue()), delimiter="\t")
    assert row["status"] == "limited" and row["site_status"] == "no_retained_start"
    assert row["candidate_limit_reached"] == "True" and row["limitations"] == "max_paths"
    assert row["codon_fragments"] == ""
