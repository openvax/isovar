"""The catalogue audit must preserve its denominator and evidence semantics."""

from copy import deepcopy
import gzip
import json
from pathlib import Path
import shutil
from types import SimpleNamespace

import osteosarc
import pytest
import pysam

from examples.sid_sv_audit.inventory import (
    classify_source, fusion_breakends, geometry, nominations, oriented_breakpoints,
    load_inventory,
)
from examples.sid_sv_audit.report import coverage
from examples.sid_sv_audit.reconstruct import reconstruct_one, summarize
from isovar import sid_data

from examples.sid_sv_audit import acquisition, inventory, reconstruct, report
from examples.sid_sv_audit.inventory import digest, identity, read_json, write_json


def fake_subset(bam, receipt):
    path = bam.parent / "receipt.json"
    write_json(path, receipt)
    return osteosarc.ReadSubset(bam, Path(str(bam) + ".bai"), receipt)


@pytest.mark.parametrize("name", ["result.json", "result.json.gz"])
def test_checkpoint_write_interruption_never_publishes_partial_content(tmp_path, monkeypatch, name):
    path = tmp_path / name
    original = inventory.tempfile.NamedTemporaryFile

    class InterruptedWrite:
        def __init__(self, **kwargs):
            self.handle = original(**kwargs)
            self.name = self.handle.name

        def __enter__(self):
            return self

        def __exit__(self, *args):
            self.handle.close()

        def write(self, data):
            self.handle.write(data[:len(data) // 2])
            self.handle.flush()
            raise KeyboardInterrupt()

    monkeypatch.setattr(inventory.tempfile, "NamedTemporaryFile", InterruptedWrite)
    with pytest.raises(KeyboardInterrupt):
        write_json(path, {"complete": True})
    assert not path.exists()
    assert not list(tmp_path.glob(".checkpoint-*"))
    monkeypatch.setattr(inventory.tempfile, "NamedTemporaryFile", original)
    write_json(path, {"complete": True})
    write_json(path, {"complete": True})
    with pytest.raises(ValueError, match="Refusing to replace"):
        write_json(path, {"complete": False})
    assert read_json(path) == {"complete": True}


def test_checkpoint_preserves_a_concurrent_writers_different_result(tmp_path, monkeypatch):
    path = tmp_path / "result.json"
    link = inventory.os.link

    def competing_writer(source, destination):
        Path(destination).write_bytes(b'{"winner":true}\n')
        link(source, destination)

    monkeypatch.setattr(inventory.os, "link", competing_writer)
    with pytest.raises(ValueError, match="Refusing to replace"):
        write_json(path, {"winner": False})
    assert read_json(path) == {"winner": True}


def test_retained_flanks_determine_both_views_including_inversions():
    ends = fusion_breakends(dict(chrD="chr2", posD="101", retainD="right",
                                chrA="chr7", posA="201", retainA="right"))
    assert ends == [dict(contig="chr2", position=100, retained_side="right"),
                    dict(contig="chr7", position=200, retained_side="right")]
    assert oriented_breakpoints(ends) == (dict(contig="chr2", position=100, strand="-"),
                                         dict(contig="chr7", position=200, strand="+"))
    assert oriented_breakpoints(ends, reverse=True) == (dict(contig="chr7", position=200, strand="-"),
                                                       dict(contig="chr2", position=100, strand="+"))
    assert geometry(ends[::-1]) == ends
    with pytest.raises(ValueError, match="Invalid"):
        geometry([dict(ends[0], retained_side=None), ends[1]])


def test_entire_shared_catalogue_retains_unresolved_targets_and_aliases():
    catalogue = osteosarc.load_sv_candidates()
    targets, groups, survey = nominations(catalogue, [], [])
    assert len(targets) == 637
    assert survey == []
    assert sum(t["geometry_id"] is None for t in targets.values()) == 120
    assert {name for group in groups.values() for name in group["nominations"]} == {
        name for name, target in targets.items() if target["geometry_id"] is not None}
    assert targets["shared:SV0001"]["original"]["original_calls"][0]["vcf"]["alt"].startswith("GTGTGCTGATATG[")
    # PARD3B's acceptor begins before the last retained base, not after it.
    pard = groups[targets["shared:SV0001"]["geometry_id"]]
    assert pard["breakends"][1] == dict(contig="chr9", position=22007647, retained_side="right")


def test_frozen_full_catalogue_and_source_denominator():
    directory = Path(__file__).parents[1] / "examples" / "sid_sv_audit" / "data"
    manifest = load_inventory(directory)
    assert len(manifest["nominations"]) == 2258
    assert len(manifest["fusion_survey"]) == 1271
    assert len(manifest["geometries"]) == 1493
    assert len(manifest["sources"]) == 913
    assert sum(s["selection"]["cohort"] == "tumor_candidate" for s in manifest["sources"].values()) == 77
    assert {n for g in manifest["geometries"].values() for n in g["nominations"]} == {
        n for n, t in manifest["nominations"].items() if t["geometry_id"]}
    sources = {n: s for n, s in manifest["sources"].items() if s["selection"]["cohort"] == "tumor_candidate"}
    ledger = coverage(manifest, sources, {}, {})
    assert ledger["expected_pairs"] == 173866
    assert ledger["counts"]["no_reconstruction_target"] == 120 * 77
    assert len(ledger["rows"]) == ledger["expected_pairs"]
    assert not ledger["all_pairs_accounted"]


def test_survey_calls_are_not_filtered_by_support_or_collapsed_into_alleles():
    row = dict(name="A::B", caller="arriba", sample="T0", chrD="chr2", posD="101", retainD="left",
               chrA="chr7", posA="201", retainA="right", insert="A")
    second = dict(row, caller="linx_sv", insert="G")
    summary = [dict(locusA="chr2:101", locusB="chr7:201", label="A::B", verdict="NONE")]
    targets, groups, _ = nominations(dict(targets={}), [row, second], summary)
    assert len(targets) == 2 and len(groups) == 1
    assert {t["original"]["insert"] for t in targets.values()} == {"A", "G"}
    with pytest.raises(ValueError, match="inventory disagree"):
        nominations(dict(targets={}), [row], [])


def test_source_scope_keeps_blood_separate_and_does_not_turn_a_path_into_metadata():
    row = dict(key="rna-seq/reprocessed/unknown/sample.bam", claims=[])
    selection = classify_source(row)
    assert selection["cohort"] == "tumor_candidate"
    assert selection["library_claims"] == selection["timepoint_claims"] == []
    assert selection["reason"] == "RNA_path_hint"
    assert classify_source(dict(key="rna-seq/tempus/name/WES/sample.bam", claims=[]))["cohort"] == "excluded"
    assert classify_source(dict(key="kamil/tumor/output/T2/outs/vdj_b/consensus.bam", claims=[
        dict(assay="scrna-seq", tissue="tumor", basis="published")]))["reason"] == "targeted_immune_repertoire_product"
    blood = dict(key="kamil/blood/output/Jan2025_GEX/outs/possorted_genome_bam.bam", claims=[
        dict(assay="scrna-seq", tissue="blood", basis="published")])
    assert classify_source(blood)["cohort"] == "blood_control"


def test_coverage_separates_missing_targets_pending_work_and_view_outcomes():
    manifest = dict(nominations={"a": dict(geometry_id="g"), "alias": dict(geometry_id="g"),
                                 "single": dict(geometry_id=None)}, geometries={"g": {}})
    sources = {"one": {}, "two": {}}
    headers = {"one": dict(status="ready"), "two": dict(status="no_listed_index")}
    outcomes = {("one", "g", "forward"): dict(status="no_candidate_paths")}
    result = coverage(manifest, sources, outcomes, headers)
    assert result["expected_pairs"] == 6
    assert not result["all_pairs_accounted"]
    assert result["counts"] == dict(pending_reconstruction=2, no_reconstruction_target=2, not_assessable=2)
    outcomes["one", "g", "reverse"] = dict(status="reconstruction_timeout")
    result = coverage(manifest, sources, outcomes, headers)
    assert result["all_pairs_accounted"]
    assert result["observed_geometry_views"] == 2  # Never count the alias again.
    assert result["counts"] == dict(accounted=2, no_reconstruction_target=2, not_assessable=2)
    rows = {(row["source_id"], row["nomination"]): row for row in result["rows"]}
    for name in ("a", "alias"):
        row = rows["one", name]
        assert row["geometry_id"] == "g"
        assert row["views"] == dict(forward="no_candidate_paths", reverse="reconstruction_timeout")
    for source in sources:
        assert rows[source, "single"] == dict(source_id=source, nomination="single", geometry_id=None,
                                               status="no_reconstruction_target", views={})
    outcomes["extraneous", "g", "forward"] = dict(status="no_candidate_paths")
    with pytest.raises(ValueError, match="outside"):
        coverage(manifest, sources, outcomes, headers)


def test_new_audit_reconstructs_original_pacbio_orf_without_qualities(tmp_path):
    """Independent pinned protein/count expectation, through the new adapter."""
    root = Path(__file__).parent / "data" / "fusions"
    with gzip.open(root / "corpus" / "TPST1--CRCP-T1.input.json.gz", "rt") as handle:
        original = json.load(handle)
    fusion = original["fusion"]
    ends = [dict(contig=fusion["donor"]["contig"], position=fusion["donor"]["position"],
                 retained_side="left" if fusion["donor"]["strand"] == "+" else "right"),
            dict(contig=fusion["acceptor"]["contig"], position=fusion["acceptor"]["position"],
                 retained_side="right" if fusion["acceptor"]["strand"] == "+" else "left")]
    group = dict(breakends=ends, nominations=["TPST1--CRCP"])
    reference = dict(models={r["transcript_id"]: r for r in original["references"]},
                     assignments={"test": dict(transcripts=[r["transcript_id"] for r in original["references"]])})
    source = dict(id="pacbio-fixture", url="pinned-original-PacBio-T1", claims=[])
    bam_path = tmp_path / "original.bam"
    sid_data.export("fusions/long-read/TPST1--CRCP.PacBio-T1.sam.gz", bam_path)
    with pysam.AlignmentFile(str(bam_path)) as bam:
        result = reconstruct_one(bam, "test", group, source, reference, "forward", dict(assemble=False))
    summary = summarize(result)
    candidate, = [c for c in summary["candidates"] if c["amino_acids"] == "MPSRRRGGSSLIPGRMPILRFSVTTRYFSY"]
    assert candidate["ends_with_stop_codon"]
    assert candidate["rna_support"]["fragments"] == 15
    assert candidate["rna_support"]["missing_quality_reads"] == 15
    assert not candidate["initiation_observed"] and not candidate["translation_observed"]
    # Regional copies of an identical ORF must not inflate event attribution.
    before = deepcopy(summary)
    duplicate = deepcopy(result["paths"][0])
    for junction in duplicate["junctions"]:
        junction["relation"] = "regional_novel_junction"
    result["paths"].append(duplicate)
    assert summarize(result)["candidates"] == before["candidates"]
    result["limitations"].append("input_acquisition_truncated")
    candidate, = [c for c in summarize(result)["candidates"]
                   if c["amino_acids"] == "MPSRRRGGSSLIPGRMPILRFSVTTRYFSY"]
    assert "reconstruction_limit:input_acquisition_truncated" in candidate["uncertainty_flags"]
    assert candidate["rna_support"]["fragments"] == 15


@pytest.fixture
def empty_audit(tmp_path, monkeypatch):
    """Real indexed BAM and pinned inputs for the offline acquisition/run/report path."""
    # Acquisition is mocked; host storage must not decide whether these tiny
    # offline fixtures reach the behavior under test. Guard tests override this.
    monkeypatch.setattr(shutil, "disk_usage", lambda path: SimpleNamespace(free=16 * 1024 ** 3))
    source = dict(id="source", key="test.bam", url="original.bam", claims=[], selection=dict(cohort="tumor_candidate"))
    group = dict(breakends=[dict(contig="chr1", position=100, retained_side="left"),
                           dict(contig="chr1", position=200, retained_side="right")], nominations=["target"])
    manifest = dict(nominations={"target": dict(geometry_id="g")}, geometries={"g": group},
                    sources={"source": source})
    write_json(tmp_path / "inventory.json.gz", manifest)
    write_json(tmp_path / "inventory-pin.json", dict(sha256=digest(tmp_path / "inventory.json.gz")))
    reference = dict(models={}, assignments={"g": dict(transcripts=[], excluded_transcripts=[])},
                     inventory_sha256=digest(tmp_path / "inventory.json.gz"))
    write_json(tmp_path / "references.json.gz", reference)
    write_json(tmp_path / "references-pin.json", dict(sha256=digest(tmp_path / "references.json.gz")))
    bam = tmp_path / "empty.bam"
    header = dict(HD=dict(SO="coordinate"), SQ=[dict(SN="chr1", LN=1000)])
    with pysam.AlignmentFile(str(bam), "wb", header=header):
        pass
    pysam.index(str(bam))
    write_json(tmp_path / "sources" / "source" / "header.json",
               dict(source_id="source", source_identity=identity(source), status="ready", header=header))
    batch = dict(id="batch", geometries=["g"], regions=[["chr1", 0, 300]], window=100)
    write_json(tmp_path / "batches.json", [batch])
    return source, batch, bam


@pytest.mark.parametrize("status,limits", [("bounded", []), ("truncated", ["max_partner_queries"]),
                                         ("incomplete", ["max_rounds"])])
def test_bounded_inputs_remain_explicit_through_offline_report(tmp_path, monkeypatch, empty_audit, status, limits):
    source, batch, bam = empty_audit
    monkeypatch.setattr(acquisition, "source_file", lambda source: source)
    monkeypatch.setattr(acquisition, "extract_reads", lambda *args, **kwargs: fake_subset(bam, dict(status=status, limits=limits)))
    result = acquisition.acquire_batch(tmp_path, source, batch, None, osteosarc.RecoveryPolicy())
    expected = "acquired" if status == "bounded" else status
    assert result["status"] == expected
    reconstruct.run_batch(tmp_path, "source", "batch", reconstruct.PARAMETERS, 30, "engine")
    for view in ("forward", "reverse"):
        result = read_json(reconstruct.result_path(tmp_path, "source", "g", view))
        assert result["status"] == "no_candidate_paths"
        assert result["acquisition_status"] == expected
        assert result["input_limitations"] == acquisition.input_limitations(dict(status=expected, receipt=dict(limits=limits)))
        assert set(result["input_limitations"]) <= set(result["limitations"])
    outcome = report.report(tmp_path, tmp_path / "report", require_complete=True)
    assert outcome["all_pairs_accounted"]
    ledger = read_json(tmp_path / "report" / "coverage.json.gz")
    assert {row["acquisition_status"] for row in ledger["outcomes"]} == {expected}
    # This confirms jobs ran, not that incomplete inputs establish biological absence.
    assert ledger["counts"] == {"accounted": 1}


def test_absent_contig_keeps_other_targets_and_cannot_become_a_negative(tmp_path, monkeypatch, empty_audit):
    source, batch, bam = empty_audit
    batch["regions"].append(["chrMissing", 0, 100])
    captured = []
    monkeypatch.setattr(acquisition, "source_file", lambda source: source)

    def extract(source, regions, **kwargs):
        captured.extend(regions)
        return fake_subset(bam, dict(status="bounded"))

    monkeypatch.setattr(acquisition, "extract_reads", extract)
    result = acquisition.acquire_batch(tmp_path, source, batch, None, osteosarc.RecoveryPolicy())
    assert result["status"] == "acquired"
    assert result["unavailable_contigs"] == ["chrMissing"]
    assert [r.contig for r in captured] == ["chr1"]
    reconstruct.run_batch(tmp_path, "source", "batch", reconstruct.PARAMETERS, 30, "engine")
    result = read_json(reconstruct.result_path(tmp_path, "source", "g", "forward"))
    assert result["status"] == "no_candidate_paths"  # The unaffected target was still queried.
    assert "input_acquisition_missing_contigs" in result["limitations"]
    # The same missing contig at the nominated event is explicitly unassessable.
    manifest = load_inventory(tmp_path)
    manifest["geometries"]["g"]["breakends"][0]["contig"] = "chrMissing"
    monkeypatch.setattr(reconstruct, "load_inventory", lambda directory: manifest)
    for view in ("forward", "reverse"):
        reconstruct.result_path(tmp_path, "source", "g", view).unlink()
    reconstruct.run_batch(tmp_path, "source", "batch", reconstruct.PARAMETERS, 30, "engine")
    result = read_json(reconstruct.result_path(tmp_path, "source", "g", "forward"))
    assert result["status"] == "not_assessable"
    assert result["reason"] == "missing_or_ambiguous_contig"


def test_report_rejects_mixed_engines_and_corrupted_details(tmp_path, monkeypatch, empty_audit):
    source, batch, bam = empty_audit
    monkeypatch.setattr(acquisition, "source_file", lambda source: source)
    monkeypatch.setattr(acquisition, "extract_reads", lambda *args, **kwargs: fake_subset(bam, dict(status="bounded")))
    acquisition.acquire_batch(tmp_path, source, batch, None, osteosarc.RecoveryPolicy())
    reconstruct.run_batch(tmp_path, "source", "batch", reconstruct.PARAMETERS, 30, "engine")
    path = reconstruct.result_path(tmp_path, "source", "g", "reverse")
    original = read_json(path)
    changed = deepcopy(original)
    changed["request"]["engine_id"] = "different-engine"
    path.unlink()
    write_json(path, changed)
    with pytest.raises(ValueError, match="mix engine"):
        report.report(tmp_path, tmp_path / "report")
    path.unlink()
    write_json(path, original)
    (tmp_path / original["reconstruction"]["path"]).write_bytes(b"corrupt")
    with pytest.raises(ValueError, match="checksum mismatch"):
        report.report(tmp_path, tmp_path / "report")


@pytest.mark.parametrize("timeout", [False, True])
def test_deadline_excludes_persistence_and_timeout_has_no_partial_candidates(
        tmp_path, monkeypatch, empty_audit, timeout):
    source, batch, bam = empty_audit
    monkeypatch.setattr(acquisition, "source_file", lambda source: source)
    monkeypatch.setattr(acquisition, "extract_reads", lambda *args, **kwargs: fake_subset(bam, dict(status="bounded")))
    acquisition.acquire_batch(tmp_path, source, batch, None, osteosarc.RecoveryPolicy())
    armed = []
    monkeypatch.setattr(reconstruct.signal, "alarm", lambda seconds: armed.append(seconds))
    persist = reconstruct.write_json

    def check_persistence(path, value):
        assert armed[-1] == 0
        persist(path, value)

    monkeypatch.setattr(reconstruct, "write_json", check_persistence)
    if timeout:
        def interrupted_summary(result):
            assert armed[-1] == 30
            raise TimeoutError("interrupted summary")
        monkeypatch.setattr(reconstruct, "summarize", interrupted_summary)
    reconstruct.run_batch(tmp_path, "source", "batch", reconstruct.PARAMETERS, 30, "engine")
    for orientation in ("forward", "reverse"):
        result = read_json(reconstruct.result_path(tmp_path, "source", "g", orientation))
        if timeout:
            assert result["status"] == "reconstruction_timeout"
            assert "candidates" not in result and "reconstruction" not in result
            assert not (tmp_path / "reconstructions").exists()
        else:
            assert result["status"] == "no_candidate_paths"
            assert "reconstruction" in result


def test_insufficient_cache_space_leaves_work_pending(tmp_path, monkeypatch, empty_audit):
    _, batch, _ = empty_audit
    monkeypatch.setattr(acquisition, "planned_batches", lambda *args: [batch])
    monkeypatch.setattr(acquisition.shutil, "disk_usage", lambda path: SimpleNamespace(free=0))
    with pytest.raises(OSError, match="Acquisition paused"):
        acquisition.acquire(tmp_path, tmp_path / "cache", workers=1)
    assert not (tmp_path / "sources" / "source" / "batch.json").exists()
    with pytest.raises(ValueError, match="Audit is incomplete"):
        report.report(tmp_path, tmp_path / "report", require_complete=True)
    ledger = read_json(tmp_path / "report" / "coverage.json.gz")
    assert ledger["counts"] == {"pending_reconstruction": 1}


def test_acquisition_pins_shared_provenance_and_rejects_modified_assets(tmp_path, monkeypatch, empty_audit):
    from osteosarc.read_receipts import write_read_receipt

    source, batch, bam = empty_audit
    workspace = tmp_path / "cache" / "osteosarc"
    derived = workspace / "derived" / "subset"
    derived.mkdir(parents=True)
    for suffix in ("", ".bai"):
        shutil.copyfile(str(bam) + suffix, str(derived / "reads.bam") + suffix)
    receipt = dict(status="bounded", records=0, limits=[], acquisition=[
        dict(request=dict(filters=dict(query_names=["a", "b"]))) for _ in range(5)])
    write_read_receipt(derived / "receipt.json", receipt, workspace)
    subset = osteosarc.ReadSubset(derived / "reads.bam", derived / "reads.bam.bai", receipt)
    monkeypatch.setattr(acquisition, "source_file", lambda source: source)
    monkeypatch.setattr(acquisition, "extract_reads", lambda *args, **kwargs: subset)
    saved = acquisition.acquire_batch(tmp_path, source, batch, None, osteosarc.RecoveryPolicy())
    assert saved["receipt"] == dict(status="bounded", records=0, limits=[])
    assert len(saved["upstream_receipt_files"]) == 2
    with pytest.raises(ValueError, match="request drift"):
        acquisition.acquire_batch(tmp_path, source, batch, None, osteosarc.RecoveryPolicy(), timeout=301)
    reconstruct.run_batch(tmp_path, "source", "batch", reconstruct.PARAMETERS, 30, "engine")
    asset, = (workspace / "query-names").glob("*.txt")
    asset.write_text("corrupt\n")
    with pytest.raises(ValueError, match="provenance checksum"):
        acquisition.acquire_batch(tmp_path, source, batch, None, osteosarc.RecoveryPolicy())
    with pytest.raises(ValueError, match="provenance checksum"):
        reconstruct.run_batch(tmp_path, "source", "batch", reconstruct.PARAMETERS, 30, "engine")
    with pytest.raises(ValueError, match="provenance checksum"):
        report.report(tmp_path, tmp_path / "report")


@pytest.mark.parametrize("failure", [
    acquisition.RecordLimitError("Acquisition exceeds record limit"),
    acquisition.subprocess.TimeoutExpired("samtools", 300, stderr=b"source stalled"),
    acquisition.subprocess.CalledProcessError(1, "samtools", stderr=b"source failed"),
])
def test_failed_batch_is_partitioned_without_losing_targets_or_context(tmp_path, monkeypatch, empty_audit, failure):
    source, _, bam = empty_audit
    manifest = load_inventory(tmp_path)
    manifest["geometries"]["other"] = deepcopy(manifest["geometries"]["g"])
    for end in manifest["geometries"]["other"]["breakends"]:
        end["position"] += 500
    manifest["nominations"]["other"] = dict(geometry_id="other")
    reference = read_json(tmp_path / "references.json.gz")
    reference["assignments"]["other"] = dict(transcripts=[], excluded_transcripts=[])
    for name in ("inventory.json.gz", "inventory-pin.json", "references.json.gz", "references-pin.json", "batches.json"):
        (tmp_path / name).unlink()
    write_json(tmp_path / "inventory.json.gz", manifest)
    write_json(tmp_path / "inventory-pin.json", dict(sha256=digest(tmp_path / "inventory.json.gz")))
    reference["inventory_sha256"] = digest(tmp_path / "inventory.json.gz")
    write_json(tmp_path / "references.json.gz", reference)
    write_json(tmp_path / "references-pin.json", dict(sha256=digest(tmp_path / "references.json.gz")))
    batch = acquisition.make_batch(manifest, reference, ["g", "other"], window=50)
    write_json(tmp_path / "batches.json", [batch])
    queried = []
    monkeypatch.setattr(acquisition, "source_file", lambda source: source)

    def extract(source, regions, **kwargs):
        queried.append(regions)
        if len(regions) > 1:
            raise failure
        return fake_subset(bam, dict(status="bounded"))

    monkeypatch.setattr(acquisition, "extract_reads", extract)
    result = acquisition.acquire_batch(tmp_path, source, batch, None, osteosarc.RecoveryPolicy(),
                                       manifest=manifest, reference=reference)
    assert result["status"] == "partitioned"
    assert result["error"]["type"] == type(failure).__name__
    if getattr(failure, "stderr", None):
        assert result["error"]["stderr"] == failure.stderr.decode()
    assert len(queried) == 3
    leaves, receipts = acquisition.acquisition_tree(tmp_path, "source", batch["id"])
    assert len(leaves) == 2 and len(receipts) == 3
    outcome = reconstruct.run_batch(tmp_path, "source", batch["id"], reconstruct.PARAMETERS, 30, "engine")
    assert outcome["outcomes"] == {"no_candidate_paths": 4}
    assert report.report(tmp_path, tmp_path / "report", require_complete=True)["expected_pairs"] == 2
    # A successful sibling does not excuse a missing child receipt.
    child_id = next(iter(leaves))
    (tmp_path / "sources" / "source" / (child_id + ".json")).unlink()
    with pytest.raises(FileNotFoundError):
        report.report(tmp_path, tmp_path / "missing-child")


def test_dense_acquisition_budgets_are_pinned(tmp_path, monkeypatch, empty_audit):
    _, batch, bam = empty_audit
    monkeypatch.setattr(acquisition, "planned_batches", lambda *args: [batch])
    monkeypatch.setattr(acquisition, "source_file", lambda source: source)
    def extract(source, regions, **kwargs):
        assert kwargs["recovery"].max_records == 6_500_000
        assert kwargs["timeout"] == 600
        return fake_subset(bam, dict(status="bounded"))
    monkeypatch.setattr(acquisition, "extract_reads", extract)
    acquisition.acquire(tmp_path, tmp_path / "cache", workers=1, min_free_gib=0,
                        max_acquisition_records=6_500_000, seed_timeout=600)
    receipt = read_json(tmp_path / "sources" / "source" / "batch.json")
    assert receipt["request"]["policy"]["max_records"] == 6_500_000
    assert receipt["request"]["timeout"] == 600


@pytest.mark.parametrize("status", ["bounded", "incomplete"])
def test_dense_support_survives_audit_adapter_checkpoints_and_report(
        tmp_path, monkeypatch, status):
    from dataclasses import asdict
    from tests.test_sv_rna import Scenario, aligned, record, write_bam

    scenario = Scenario()
    source = dict(id="source", url="original.bam", claims=[], selection=dict(cohort="tumor_candidate"))
    ends = [dict(contig="1", position=2500, retained_side="left"),
            dict(contig="2", position=5500, retained_side="right")]
    group = dict(breakends=ends, nominations=["target"])
    manifest = dict(nominations={"target": dict(geometry_id="g")}, geometries={"g": group},
                    sources={"source": source})
    write_json(tmp_path / "inventory.json.gz", manifest)
    write_json(tmp_path / "inventory-pin.json", dict(sha256=digest(tmp_path / "inventory.json.gz")))
    models = {r.transcript_id: dict(asdict(r), reference_name="GRCh38")
              for r in (scenario.donor_ref, scenario.acceptor_ref)}
    reference = dict(models=models, assignments={"g": dict(transcripts=sorted(models), excluded_transcripts=[])},
                     inventory_sha256=digest(tmp_path / "inventory.json.gz"))
    write_json(tmp_path / "references.json.gz", reference)
    write_json(tmp_path / "references-pin.json", dict(sha256=digest(tmp_path / "references.json.gz")))
    reads = [record("background-%d" % i, "1", 2000, "90M", scenario.donor_ref.sequence[100:190])
             for i in range(100)]
    for i in range(9):
        pieces = aligned("event-%d" % i, scenario.sequence, scenario.positions, qualities=False)
        for read in pieces:
            read.set_tag("CB", "cell-%d" % i)
            read.set_tag("UB", "umi-%d" % i)
        reads.extend(pieces)
    bam = write_bam(tmp_path / "original.bam", reads)
    with pysam.AlignmentFile(str(bam)) as alignment:
        header = alignment.header.to_dict()
    write_json(tmp_path / "sources" / "source" / "header.json",
               dict(source_id="source", source_identity=identity(source), status="ready", header=header))
    batch = acquisition.make_batch(manifest, reference, ["g"], 2000)
    write_json(tmp_path / "batches.json", [batch])
    monkeypatch.setattr(acquisition, "source_file", lambda source: source)
    monkeypatch.setattr(acquisition, "extract_reads", lambda *args, **kwargs: fake_subset(
        bam, dict(status=status, limits=["max_rounds"] if status == "incomplete" else [])))
    acquisition.acquire_batch(tmp_path, source, batch, None, osteosarc.RecoveryPolicy())
    assert reconstruct.PARAMETERS["dense_support"] is True
    parameters = dict(reconstruct.PARAMETERS, max_records=4, assemble=False)
    reconstruct.run_batch(tmp_path, "source", batch["id"], parameters, 30, "engine")
    result = read_json(reconstruct.result_path(tmp_path, "source", "g", "forward"))
    assert result["discovery"]["omitted_records"] > 100
    assert result["support_acquisition"]["records_scanned"] == len(reads)
    assert result["support_acquisition"]["complete"]
    candidate = max(result["candidates"], key=lambda c: c["rna_support"]["fragments"])
    assert candidate["rna_support"]["fragments"] == candidate["rna_support"]["cells"] == 9
    assert candidate["rna_support"]["missing_quality_reads"] == 9
    report.report(tmp_path, tmp_path / "report", require_complete=True)
    ledger = read_json(tmp_path / "report" / "coverage.json.gz")
    assert all(row["support_acquisition"]["records_scanned"] == len(reads) for row in ledger["outcomes"])
    exported = read_json(tmp_path / "report" / "candidate-orfs.json.gz")
    assert exported and all(c["discovery"]["omitted_records"] > 100 for c in exported)
    assert all(c["support_acquisition"]["complete"] for c in exported)
    if status == "incomplete":
        assert all("input_acquisition_incomplete" in c["input_limitations"] for c in exported)
    with pytest.raises(ValueError, match="request drift"):
        reconstruct.run_batch(tmp_path, "source", batch["id"], dict(parameters, dense_support=False), 30, "engine")


def test_priority_selection_unions_vaccine_claims_and_keeps_distinct_fusion_geometries():
    from osteosarc.models import Variant
    from examples.acquire_sid_priority_reads import select_targets

    def variant(name, **kwargs):
        return Variant(name, name, "GRCh38", (("chr1", 100, "A", "C"),), "ready", **kwargs)

    variants = [variant("index-only", vaccine_count=1), variant("overlap-only", vaccines=("mRNA",)),
                variant("source-only", on_site=False, annotations={"source_vaccines": ["JLF V2"]}),
                variant("unselected")]
    manifest = dict(nominations={
        "one": dict(geometry_id="g", original=dict(name="TPST1::CRCP")),
        "alias": dict(geometry_id="g", original=dict(name="TPST1::CRCP")),
        "alternative": dict(geometry_id="h", original=dict(name="TPST1::CRCP")),
        "background": dict(geometry_id="other", original=dict(name="FTH1::FTL"))})
    selected = select_targets(variants, manifest)
    assert set(selected["small_variants"]) == {"index-only", "overlap-only", "source-only"}
    assert selected["geometries"] == ["g", "h"]
    assert selected["small_variants"]["index-only"]["vaccine_claims"]["overlap"] == []


def test_expanded_priority_keeps_distinct_alleles_splice_sites_and_unresolved_nominations():
    from osteosarc.models import Variant
    from examples.acquire_sid_priority_reads import select_targets

    variants = [Variant("vaccine-fs", "A", "GRCh38", (("chr1", 100, "AG", "A"),), "ready", vaccine_count=1),
                Variant("different-fs", "A", "GRCh38", (("chr1", 101, "GA", "G"),), "ready"),
                Variant("inframe", "B", "GRCh38", (("chr1", 200, "ATGC", "A"),), "ready"),
                Variant("splice", "C", "GRCh38", (("chr1", 300, "A", "C"),), "ready",
                        annotations={"consequence": "splice_donor_variant&intron_variant"}),
                Variant("unresolved", "D", "GRCh38", (("chr1", 400, "A", "dup"),), "non_literal_allele"),
                Variant("missense", "E", "GRCh38", (("chr1", 500, "A", "C"),), "ready")]
    manifest = dict(nominations={
        "f": dict(geometry_id="foxo3", original=dict(name="FOXO3::STRADA;CCDC47")),
        "a": dict(geometry_id="atp5mg", original=dict(name="ATP5MG::KMT2A")),
        "other": dict(geometry_id="other", original=dict(name="FOXO3::LINC00222"))})
    previous = select_targets(variants, manifest)
    assert set(previous["small_variants"]) == {"vaccine-fs"} and previous["geometries"] == []
    expanded = select_targets(variants, manifest, include_neo_orfs=True)
    assert set(expanded["small_variants"]) == {"vaccine-fs", "different-fs", "inframe", "splice", "unresolved"}
    assert expanded["small_variants"]["vaccine-fs"]["reasons"] == ["vaccine_membership", "indel_nomination"]
    assert expanded["small_variants"]["unresolved"]["variant"]["status"] == "non_literal_allele"
    assert expanded["geometries"] == ["atp5mg", "foxo3"]


def test_supplemental_atp5mg_uses_original_fixture_without_changing_parent():
    from copy import deepcopy
    from examples.acquire_sid_neoorf_reads import FIXTURE, supplemental_inventory

    parent = dict(nominations={}, geometries={})
    before = deepcopy(parent)
    fixture = read_json(FIXTURE)
    derived = supplemental_inventory(parent, fixture, digest(FIXTURE), "parent-hash")
    assert parent == before
    gid = derived["nominations"]["fixture:ATP5MG--KMT2A"]["geometry_id"]
    assert oriented_breakpoints(derived["geometries"][gid]["breakends"]) == (
        fixture["fusion"]["donor"], fixture["fusion"]["acceptor"])
    assert derived["nominations"]["fixture:ATP5MG--KMT2A"]["original"]["fusion"] == fixture["fusion"]
    fixture["fusion"]["reference_name"] = "GRCh37"
    with pytest.raises(ValueError, match="assembly"):
        supplemental_inventory(parent, fixture, "other-hash", "parent-hash")


def test_original_bam_recount_preserves_regional_union_without_executable(tmp_path, monkeypatch):
    from examples.check_sid_sv_pilot import original_record_count

    path = tmp_path / "original.bam"
    sid_data.export("fusions/long-read/TPST1--CRCP.PacBio-T1.sam.gz", path)
    with pysam.AlignmentFile(path) as bam:
        records = list(bam)
    first = next(r for r in records if not r.is_unmapped)
    position = first.reference_start
    region = (first.reference_name, position, position + 1)
    overlapping = sum(r.reference_name == first.reference_name and not r.is_unmapped
                      and r.reference_start <= position < r.reference_end for r in records)
    assert 0 < overlapping < len(records)
    monkeypatch.setenv("PATH", str(tmp_path))
    assert original_record_count(path) == len(records)
    assert original_record_count(path, [region, region]) == overlapping


def test_priority_checker_retains_nonliteral_allele_as_unassessable(tmp_path, monkeypatch, empty_audit):
    from dataclasses import asdict
    from osteosarc.models import Variant
    from examples import acquire_sid_priority_reads as priority
    from examples.check_sid_priority_reads import verify

    source, _, bam = empty_audit
    selected = dict(scope="test", geometries=[], source_ids=["source"], variant_padding=150,
        small_variants={v.id: dict(variant=asdict(v)) for v in [
            Variant("literal", "A", "GRCh38", (("chr1", 100, "A", "C"),), "ready"),
            Variant("nonliteral", "B", "GRCh38", (("chr1", 200, "A", "dup"),), "non_literal_allele")]})
    write_json(tmp_path / "priority-selection.json", selected)
    monkeypatch.setattr(acquisition, "source_file", lambda s: s)
    monkeypatch.setattr(priority, "extract_reads", lambda *a, **kw: fake_subset(bam, dict(status="bounded", records=0)))
    priority.acquire_variant_batch(tmp_path, source, {"literal": selected["small_variants"]["literal"]},
                                   SimpleNamespace(root=tmp_path), osteosarc.RecoveryPolicy(), identity(selected))
    verify(tmp_path, tmp_path / "report")
    ledger = read_json(tmp_path / "report/priority-subsets.json.gz")
    assert ledger["selected_variant_product_pairs"] == 2
    assert ledger["ready_variant_product_pairs"] == 1
    unavailable, = [row for row in ledger["small_variant_inputs"] if row["acquisition_status"] == "not_assessable"]
    assert unavailable["targets"] == ["nonliteral"] and unavailable["reason"] == "non_literal_allele"
    assert "original_records" not in unavailable


def test_priority_acquisition_partitions_without_losing_vaccine_targets(tmp_path, monkeypatch, empty_audit):
    from dataclasses import asdict
    from osteosarc.models import Variant
    from examples import acquire_sid_priority_reads as priority

    source, _, bam = empty_audit
    targets = {name: dict(variant=asdict(Variant(name, name, "GRCh38", (("chr1", pos, "A", "C"),), "ready")))
               for name, pos in [("first", 100), ("second", 200)]}
    queries = []
    monkeypatch.setattr(acquisition, "source_file", lambda source: source)

    def extract(source, regions, **kwargs):
        queries.append(regions)
        if len(regions) > 1:
            raise acquisition.RecordLimitError("dense vaccine context")
        return fake_subset(bam, dict(status="bounded", records=0, limits=[]))

    monkeypatch.setattr(priority, "extract_reads", extract)
    result = priority.acquire_variant_batch(tmp_path, source, targets, SimpleNamespace(root=tmp_path),
                                           osteosarc.RecoveryPolicy(), "selection")
    assert result["status"] == "partitioned"
    assert [n for child in result["children"] for n in child["targets"]] == ["first", "second"]
    assert len(queries) == 3
    before = len(queries)
    assert priority.acquire_variant_batch(tmp_path, source, targets, SimpleNamespace(root=tmp_path),
                                          osteosarc.RecoveryPolicy(), "selection") == result
    assert len(queries) == before


@pytest.mark.parametrize("free", [0, 8 * 1024 ** 3 - 1, 8 * 1024 ** 3])
def test_priority_disk_guard_rejects_low_space_before_acquisition(tmp_path, monkeypatch, empty_audit, free):
    from dataclasses import asdict
    from osteosarc.models import Variant
    from examples import acquire_sid_priority_reads as priority

    source, _, bam = empty_audit
    targets = dict(target=dict(variant=asdict(Variant(
        "target", "gene", "GRCh38", (("chr1", 100, "A", "C"),), "ready"))))
    calls = []
    monkeypatch.setattr(shutil, "disk_usage", lambda path: SimpleNamespace(free=free))
    monkeypatch.setattr(acquisition, "source_file", lambda s: s)

    def extract(*args, **kwargs):
        calls.append(args)
        return fake_subset(bam, dict(status="bounded", records=0))

    monkeypatch.setattr(priority, "extract_reads", extract)
    if free < 8 * 1024 ** 3:
        with pytest.raises(OSError, match="less than 8 GiB"):
            priority.acquire_variant_batch(tmp_path, source, targets, SimpleNamespace(root=tmp_path),
                                           osteosarc.RecoveryPolicy(), "selection")
        assert not calls and not (tmp_path / "small-variants").exists()
    else:
        result = priority.acquire_variant_batch(tmp_path, source, targets, SimpleNamespace(root=tmp_path),
                                               osteosarc.RecoveryPolicy(), "selection")
        assert result["status"] == "bounded" and len(calls) == 1


@pytest.mark.parametrize("failure", [KeyboardInterrupt, RuntimeError])
def test_priority_failure_stops_workers_without_publishing_empty_results(tmp_path, monkeypatch, failure):
    from examples import acquire_sid_priority_reads as priority

    class InterruptedFuture:
        def result(self):
            raise failure()

    class Pool:
        def __init__(self, **kwargs):
            pass

        def __enter__(self):
            return self

        def __exit__(self, *args):
            pass

        def submit(self, *args):
            return InterruptedFuture()

    stopped, signals = [], []
    child = SimpleNamespace(pid=123, is_alive=lambda: True, join=lambda **kwargs: None,
                            terminate=lambda: stopped.append(123))
    monkeypatch.setattr(priority, "ProcessPoolExecutor", Pool)
    monkeypatch.setattr(priority, "as_completed", lambda futures: futures)
    monkeypatch.setattr(priority.multiprocessing, "active_children", lambda: [child])
    monkeypatch.setattr(priority.os, "kill", lambda pid, signum: signals.append((pid, signum)))
    with pytest.raises(failure):
        priority.run_selected_sources(tmp_path, tmp_path, ["source"], "selection", 30, 1)
    assert signals == [(123, priority.signal.SIGINT)]
    assert stopped == [123]
    assert not (tmp_path / "small-variants").exists()
