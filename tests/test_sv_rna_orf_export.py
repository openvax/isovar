"""Export fidelity and evidence denominators, including the COLO829 SV3 replay."""

import csv
import json
from copy import deepcopy

import pytest

from isovar import export_sv_rna_orfs, write_sv_rna_orfs
from isovar.cli.isovar_sv_rna import run as cli_run
from tests.test_sv_rna_orfs import inputs, insertion_inputs, run
from tests.testing_helpers import LINEAGE_SUMMARY, complete_umis


def reconstruction(args=None):
    seq, pos, reads, junction = args or inputs()
    orfs = run(seq, pos, reads, junction)
    path = dict(path_id="path1", sequence=seq, junctions=[junction], exploratory_orfs=orfs,
                frame_status="unresolved", unresolved_models=[], reconstruction_scopes=["seed_spanning"],
                end_reasons={"5prime": ["observations_end"], "3prime": ["observations_end"]})
    observations = {key: dict(identity=list(o.identity), reverse_complement=o.reverse_complement,
                             missing_qualities=o.missing_qualities) for key, o in reads.items()}
    return dict(schema="isovar.sv_rna_candidates.v5", event_id="D--A", reference_name="synthetic",
                sample_id="sample", source="source", event_provenance={}, donor={}, acceptor={},
                reference_models=[], parameters={}, limitations=[], paths=[path], observations=observations,
                cell_umi_evidence=dict(policy="isovar.cell_umi_labels.v1", reads=[]), read_lineage=dict(reads=[]))


def only(result):
    candidate, = export_sv_rna_orfs(result)["candidates"]
    return candidate


def test_export_unions_witnesses_across_paths_and_does_not_mutate_input():
    result = reconstruction()
    path = deepcopy(result["paths"][0])
    path["path_id"] = "path2"
    witnesses = path["exploratory_orfs"]["candidates"][0]["full_interval_support"]["witnesses"]
    witnesses *= 3
    result["paths"] += [path, deepcopy(path)]
    before = deepcopy(result)
    candidate = only(result)
    assert result == before
    assert len(candidate["occurrences"]) == 2
    assert all(len(o["witnesses"]) == 1 for o in candidate["occurrences"])
    support = candidate["rna_support"]
    assert support["fragments"] == support["reads"] == 1
    assert complete_umis(support) is None
    assert support["label_statuses"] == {"metadata_unavailable": 1}
    assert set(support["read_lineage"]) == LINEAGE_SUMMARY


def test_occurrences_keep_their_own_support_and_union_overlapping_mates():
    from isovar.rna_evidence import evidence_set, union_rna_support

    result = reconstruction()
    result["observations"]["full"]["identity"] = ["rg", "template", 64]
    add_witness(result, "mate", ["rg", "template", 128], reverse_complement=True)
    add_witness(result, "other", ["rg", "another", 0], missing=True)
    base = result["paths"][0]
    witnesses = {w["observation"]: w for w in
                 base["exploratory_orfs"]["candidates"][0]["full_interval_support"]["witnesses"]}
    selections = {"first": ["full", "mate", "full"], "second": ["mate", "other"], "empty": []}
    result["paths"] = []
    for name, keys in selections.items():
        path = deepcopy(base)
        path["path_id"] = name
        path["exploratory_orfs"]["candidates"][0]["full_interval_support"]["witnesses"] = [
            deepcopy(witnesses[key]) for key in keys]
        result["paths"].append(path)
    before = deepcopy(result)
    candidate = only(result)
    by_path = {o["path_id"]: o["rna_support"] for o in candidate["occurrences"]}
    assert result == before
    assert [(by_path[k]["reads"], by_path[k]["fragments"]) for k in selections] == [(2, 1), (2, 2), (0, 0)]
    for name, keys in selections.items():
        identities = [result["observations"][key]["identity"] for key in keys]
        expected = evidence_set(["sample", "source"], identities)
        assert all(by_path[name][key] == value for key, value in expected.items())
        assert by_path[name]["scope"] == "full_interval_junction_linked_witnesses_for_occurrence"
    assert by_path["first"]["missing_quality_reads"] == 0
    assert by_path["second"]["missing_quality_reads"] == 1
    assert by_path["first"]["fragment_query_orientations"]["mixed"] == 1
    assert by_path["empty"]["fragment_ids"] == []
    union = union_rna_support(by_path.values())
    assert union["reads"] == 3 and union["fragments"] == 2
    for key, value in union.items():
        actual = candidate["rna_support"][key]
        assert (set(actual) == set(value)) if key in ("read_ids", "fragment_ids") else actual == value
    assert candidate["rna_support"]["scope"] == "union_of_full_interval_junction_linked_witnesses_within_input"
    result["paths"].reverse()
    assert only(result) == candidate


def test_occurrence_support_preserves_library_and_source_identity():
    result = reconstruction()
    result["observations"]["full"]["identity"] = ["rg1", "same-name", 0]
    add_witness(result, "other_library", ["rg2", "same-name", 0])
    first = only(result)["occurrences"][0]["rna_support"]
    assert first["reads"] == first["fragments"] == 2
    result["event_id"] = "another-event"
    assert only(result)["occurrences"][0]["rna_support"] == first
    for field in ("sample_id", "source"):
        changed = deepcopy(result)
        changed[field] = "another"
        support = only(changed)["occurrences"][0]["rna_support"]
        assert set(support["read_ids"]).isdisjoint(first["read_ids"])
        assert set(support["fragment_ids"]).isdisjoint(first["fragment_ids"])


def test_sequence_ids_keep_synonymous_alternatives_and_scope_evidence_independently():
    result = reconstruction()
    first = only(result)
    alternative = deepcopy(result["paths"][0])
    alternative["path_id"] = "synonymous"
    alternative["sequence"] = alternative["sequence"].replace("AAA", "AAG")
    # This synthetic path has no full witnesses for its changed sequence.
    alternative["exploratory_orfs"]["candidates"][0]["full_interval_support"]["witnesses"] = []
    result["paths"].append(alternative)
    exported = export_sv_rna_orfs(result)
    assert len(exported["candidates"]) == 2
    assert len({c["protein_sequence_id"] for c in exported["candidates"]}) == 1
    assert len({c["nucleotide_sequence_id"] for c in exported["candidates"]}) == 2
    result["paths"].reverse()
    assert export_sv_rna_orfs(result) == exported
    result["paths"] = [result["paths"][1]]
    result["sample_id"] = "another_sample"
    changed = only(result)
    assert changed["candidate_id"] == first["candidate_id"]
    assert changed["rna_support"]["read_ids"] != first["rna_support"]["read_ids"]
    result["sample_id"] = "sample"
    result["event_id"] = "another_event"
    changed = only(result)
    assert changed["candidate_id"] != first["candidate_id"]
    assert changed["rna_support"]["read_ids"] == first["rna_support"]["read_ids"]
    result["source"] = "another_source"
    assert only(result)["rna_support"]["fragment_ids"] != first["rna_support"]["fragment_ids"]


def add_witness(result, key, identity, reverse_complement=False, missing=False):
    result["observations"][key] = dict(identity=identity, reverse_complement=reverse_complement, missing_qualities=missing)
    witnesses = result["paths"][0]["exploratory_orfs"]["candidates"][0]["full_interval_support"]["witnesses"]
    witness = deepcopy(witnesses[0])
    witness["observation"] = key
    witnesses.append(witness)


def test_mates_and_alternative_orientations_count_segments_and_fragments_separately():
    result = reconstruction()
    result["observations"]["full"]["identity"] = ["library", "read", 64]
    add_witness(result, "mate", ["library", "read", 128], reverse_complement=True, missing=True)
    add_witness(result, "placement", ["library", "read", 64])
    candidate = only(result)
    support = candidate["rna_support"]
    assert support["reads"] == 2 and support["fragments"] == 1
    assert support["fragment_query_orientations"] == dict(original_query=0, reverse_complement=0, mixed=1)
    assert support["missing_quality_reads"] == 1
    assert {"mixed_read_orientations", "missing_base_qualities"} <= set(candidate["uncertainty_flags"])


def test_known_shared_library_labels_and_signal_descendants_use_the_shared_ledgers():
    result = reconstruction()
    add_witness(result, "other", ["other_rg", "other_read", 0])
    identities = [o["identity"] for o in result["observations"].values()]
    scope = dict(source="source", sample_id="sample", library="shared_library")
    result["cell_umi_evidence"] = dict(reads=[dict(identity=i, library_scope_known=True, scope=scope, cell_barcode="cell",
        label=["sample", "source", "shared_library", "cell", "umi"], status="resolved_label") for i in identities])
    result["read_lineage"] = dict(reads=[dict(identity=i, signal_group=[i[0], "parent"], status="split_read")
                                        for i in identities])
    support = only(result)["rna_support"]
    assert complete_umis(support) == 1
    assert support["read_lineage"]["signal_groups"] == 2  # RG still partitions signal ancestry.
    occurrence_support = only(result)["occurrences"][0]["rna_support"]
    assert complete_umis(occurrence_support) == 1
    assert occurrence_support["read_lineage"]["signal_groups"] == 2
    result["read_lineage"]["reads"][1]["signal_group"] = ["library", "parent"]
    candidate = only(result)
    assert candidate["rna_support"]["fragments"] == 2
    assert candidate["rna_support"]["read_lineage"]["signal_groups"] == 1
    assert candidate["occurrences"][0]["rna_support"]["read_lineage"]["signal_groups"] == 1
    assert "shared_signal_ancestry" in candidate["uncertainty_flags"]
    del result["cell_umi_evidence"]["reads"][1]
    assert complete_umis(only(result)["rna_support"]) is None


def test_partial_unsupported_and_limited_hypotheses_are_exported_with_warnings():
    result = reconstruction(inputs("ATGAAAATGAAA"))
    result["paths"][0]["exploratory_orfs"]["candidates"][0]["full_interval_support"]["witnesses"] = []
    result["paths"][0]["exploratory_orfs"]["candidate_limit_reached"] = True
    result["limitations"] = ["max_paths", "repeated_genomic_position"]
    result["parameters"]["min_alternative_fragments"] = 1
    candidate = only(result)
    assert candidate["nucleotide_sequence"] == "ATGAAAATGAAA"
    assert candidate["amino_acids"] == "MKMK" and not candidate["ends_with_stop_codon"]
    assert {"partial_orf", "no_full_fragment_witness", "orf_candidate_limit_reached",
            "reconstruction_limit:max_paths", "reconstruction_limit:repeated_genomic_position",
            "nondefault_branch_thresholds"} <= set(candidate["uncertainty_flags"])
    # No witnesses: zero reads and UMIs, and neither count is marked exact.
    support = candidate["rna_support"]
    assert support["reads"] == support["umis"] == 0
    assert not support["umis_complete"] and not support["cells_complete"]
    assert not candidate["initiation_observed"] and not candidate["translation_observed"]


def test_stop_only_and_reverse_complement_only_flags_preserve_junction_provenance():
    result = reconstruction(insertion_inputs("ATG" + "GCC" * 14, "TGA" + "CCC" * 3, "CCC" * 8))
    result["paths"][0]["junctions"][0]["unplaced_bases"] = "TGA" + "CCC" * 3
    result["observations"]["full"]["reverse_complement"] = True
    candidate = only(result)
    assert {"termination_only_junction_crossing", "unplaced_junction_sequence",
            "reverse_complement_support_only"} <= set(candidate["uncertainty_flags"])
    junction, = candidate["occurrences"][0]["junctions"]
    assert junction["boundaries"] == ["donor_to_unplaced"]
    assert junction["query_interval"] == [45, 57]
    assert "direct_support" not in junction


def test_missing_or_disagreeing_start_annotations_do_not_choose_the_best_occurrence(tmp_path):
    from tests.test_orf_start import annotation, reference

    result = reconstruction()
    # Two paths with the same ORF can disagree about the transcript origin.
    # This test controls their annotation to exercise export's reconciliation.
    original_id = only(result)["candidate_id"]
    other = deepcopy(result["paths"][0])
    other["path_id"] = "other"
    other["exploratory_orfs"]["candidates"][0]["start_evidence"] = annotation(reference())
    result["paths"].append(other)
    candidate = only(result)
    assert candidate["candidate_id"] == original_id
    assert candidate["start_evidence_summary"] == dict(status="ambiguous", tier=None, priority=None)
    assert "start_tier_ambiguous" in candidate["uncertainty_flags"]
    paths = write_sv_rna_orfs(export_sv_rna_orfs(result), tmp_path / "ambiguous")
    with paths["tsv"].open() as handle:
        row, = csv.DictReader(handle, delimiter="\t")
    assert row["start_tier_status"] == "ambiguous" and row["start_priority"] == row["start_tier"] == ""


def test_rejects_wrong_schema_and_inconsistent_translation():
    result = reconstruction()
    result["paths"][0]["sequence"] = "A" * 15
    with pytest.raises(ValueError, match="disagree"):
        export_sv_rna_orfs(result)
    with pytest.raises(ValueError, match="requires"):
        export_sv_rna_orfs({})
    with pytest.raises(ValueError, match="requires"):
        export_sv_rna_orfs(dict(result, schema="isovar.sv_rna_candidates.v3"))
    with pytest.raises(ValueError, match="Expected"):
        write_sv_rna_orfs(dict(schema="isovar.sv_rna_orfs.v2"), "unused")


def test_writer_round_trip_and_empty_outputs(tmp_path):
    exported = export_sv_rna_orfs(reconstruction())
    paths = write_sv_rna_orfs(exported, tmp_path / "nested" / "sample.orfs")
    assert paths["json"].name == "sample.orfs.json"
    assert json.loads(paths["json"].read_text()) == exported
    with paths["tsv"].open() as handle:
        row, = csv.DictReader(handle, delimiter="\t")
    assert row["amino_acids"] == "MKMK" and row["nucleotide_sequence"] == "ATGAAAATGAAATAA"
    # The one witness has no label row, so it is unlabelled and the UMI count is not exact.
    assert (row["reads"], row["umis"], row["umis_complete"], row["unlabeled_reads"]) == ("1", "0", "False", "1")
    assert paths["protein"].read_text().splitlines()[1:] == ["MKMK"]
    assert paths["nucleotide"].read_text().splitlines()[1:] == ["ATGAAAATGAAATAA"]
    exported["candidates"] = []
    write_sv_rna_orfs(exported, tmp_path / "nested" / "sample.orfs")
    assert paths["protein"].read_text() == paths["nucleotide"].read_text() == ""
    assert len(paths["tsv"].read_text().splitlines()) == 1


@pytest.mark.parametrize("suffix", [".json", ".tsv", ".protein.fasta", ".nucleotide.fasta"])
def test_cli_rejects_output_collision_before_opening_inputs(tmp_path, capsys, suffix):
    prefix = tmp_path / "out"
    with pytest.raises(SystemExit):
        cli_run(["--input", "nonexistent", "--bam", "nonexistent", "--output", str(prefix) + suffix,
                 "--orf-output-prefix", str(prefix)])
    assert "Outputs must be distinct files" in capsys.readouterr().err


def test_path_end_reasons_are_exported_and_truncation_is_flagged():
    result = reconstruction()
    natural = only(result)
    assert natural["occurrences"][0]["end_reasons"] == result["paths"][0]["end_reasons"]
    assert "path_end_truncated" not in natural["uncertainty_flags"]
    result["paths"][0]["end_reasons"]["3prime"].append("path_limit")
    assert "path_end_truncated" in only(result)["uncertainty_flags"]


def test_factored_occurrence_order_matches_complete_canonical_json():
    from itertools import product

    from isovar.rna_evidence import canonical_json
    from isovar.sv_rna_orf_export import WitnessPool, _unique_occurrences

    pool = WitnessPool()
    values = [False, 0, 0.0, -0.0, "é", "\\\"", [], [1], {"z": 1, "a": 2}]
    witnesses = [dict(observation="read", value=value) for value in values]
    rows = []
    # Exercise empty arrays, proper array prefixes, optional metadata on either
    # side of witnesses, and canonical distinctions Python equality would lose.
    for before, after, count in product([{}, {"a": "x"}, {"a": "x", "b": (1, 2)}],
                                        [{}, {"z": "last"}], range(len(witnesses) + 1)):
        rows.append(dict(before, witnesses=pool.unique(witnesses[:count]), **after))
    rows += deepcopy(rows[:10])
    # Deep copies are input values to intern, not IDs in the export's pool.
    for row in rows:
        row["witnesses"] = pool.unique(row["witnesses"])
    expected = [json.loads(value) for value in sorted({canonical_json(row) for row in rows})]
    actual = _unique_occurrences(rows)
    assert canonical_json(actual) == canonical_json(expected)


def test_export_shares_equal_witness_values_without_aliasing_input():
    result = reconstruction()
    second = deepcopy(result["paths"][0])
    second["path_id"] = "path2"
    result["paths"].append(second)
    before = deepcopy(result)
    candidate = only(result)
    first, second = candidate["occurrences"]
    assert first["witnesses"][0] is not second["witnesses"][0]
    assert first["witnesses"][0]["observation_interval"] is second["witnesses"][0]["observation_interval"]
    first["witnesses"][0]["observation"] = "changed_export_only"
    assert result == before


def test_export_indexes_labels_and_lineage_once_and_looks_up_each_observation_once():
    class Rows(list):
        iterations = 0

        def __iter__(self):
            self.iterations += 1
            return super().__iter__()

    class Observations(dict):
        lookups = 0

        def __getitem__(self, key):
            self.lookups += 1
            return super().__getitem__(key)

    result = reconstruction()
    duplicate = deepcopy(result["paths"][0])
    duplicate["path_id"] = "duplicate"
    result["paths"].append(duplicate)
    alternative = deepcopy(result["paths"][0])
    alternative["path_id"] = "synonymous"
    alternative["sequence"] = alternative["sequence"].replace("AAA", "AAG")
    alternative["exploratory_orfs"]["candidates"][0]["full_interval_support"]["witnesses"] = []
    result["paths"].append(alternative)
    result["observations"] = Observations(result["observations"])
    result["cell_umi_evidence"]["reads"] = Rows()
    result["read_lineage"]["reads"] = Rows()
    candidates = export_sv_rna_orfs(result)["candidates"]
    assert sorted(candidate["rna_support"]["reads"] for candidate in candidates) == [0, 1]
    assert result["observations"].lookups == 1
    assert result["cell_umi_evidence"]["reads"].iterations == 1
    assert result["read_lineage"]["reads"].iterations == 1


@pytest.mark.parametrize("left,right", [("", ""), ("a", "ab"), ("ab", "a"),
                                        ('[{"a":1}]', '[{"a":1},{"a":2}]'),
                                        ('[]', '[{}]'), ('{"a":1}', '{"a":10}')])
def test_streamed_canonical_order_ignores_chunk_boundaries(left, right):
    from isovar.sv_rna_orf_export import _compare_parts
    for cut_a in range(len(left) + 1):
        for cut_b in range(len(right) + 1):
            assert _compare_parts([left[:cut_a], "", left[cut_a:]],
                                  [right[:cut_b], right[cut_b:]]) == ((left > right) - (left < right))


def test_occurrence_hash_collisions_still_compare_complete_values(monkeypatch):
    from isovar import sv_rna_orf_export as module

    class Collision:
        def update(self, chunk):
            pass

        def digest(self):
            return b"same"

    monkeypatch.setattr(module, "sha256", Collision)
    rows = [dict(path_id="same", witnesses=[dict(observation=key)]) for key in ("second", "first", "second")]
    assert module._unique_occurrences(rows) == [rows[1], rows[0]]


def test_sv3_rank_keeps_evidence_before_initiation_predictions(tmp_path):
    from isovar import candidates_from_result
    from tests.test_sv_rna import kinnex_sv3

    result = kinnex_sv3(tmp_path, False, "SMAFI23EHXSO.sv3.bam", 16749)
    for path in result["paths"]:
        short, long = path["exploratory_orfs"]["candidates"]
        assert short["start_evidence"]["initiation_efficiency"]["efficiency"] == 101
        assert long["start_evidence"]["initiation_efficiency"]["efficiency"] == 82
    export = export_sv_rna_orfs(result)
    short, long = export["candidates"]
    assert [(len(c["amino_acids"]), c["rna_support"]["fragments"])
            for c in (short, long)] == [(37, 4), (162, 3)]
    assert all(not c["initiation_observed"] and not c["translation_observed"] for c in (short, long))
    assert {c.origin["initiation_efficiency"]["efficiency"] for c in candidates_from_result(result)} == {101, 82}
    paths = write_sv_rna_orfs(export, tmp_path / "sv3")
    with paths["tsv"].open() as handle:
        first, second = csv.DictReader(handle, delimiter="\t")
    assert first["initiation_model"] == "noderer2014"
    assert first["initiation_context"] == "AACATCATGTG"
    assert (first["initiation_efficiency"], first["initiation_lower_bound"],
            first["initiation_upper_bound"]) == ("101", "93", "110")
    assert second["initiation_efficiency"] == "82"

    # Replaying old v5 results must yield the same score. With equal RNA
    # support and tiers, the first start wins even though its ID sorts last.
    assert short["candidate_id"] > long["candidate_id"]
    for path in result["paths"]:
        a, b = path["exploratory_orfs"]["candidates"]
        for c in (a, b):
            del c["start_evidence"]["initiation_efficiency"]
        retained = {w["observation"] for w in b["full_interval_support"]["witnesses"]}
        support = a["full_interval_support"]
        support["witnesses"] = [w for w in support["witnesses"] if w["observation"] in retained]
    tied = export_sv_rna_orfs(result)["candidates"]
    assert [(len(c["amino_acids"]), c["rna_support"]["fragments"]) for c in tied] == [(37, 3), (162, 3)]
    # The model must never overturn stronger fragment support.
    for path in result["paths"]:
        path["exploratory_orfs"]["candidates"][0]["full_interval_support"]["witnesses"] = []
    assert [len(c["amino_acids"]) for c in export_sv_rna_orfs(result)["candidates"]] == [162, 37]


def test_initiation_context_requires_agreement_across_occurrences(tmp_path):
    result = reconstruction(insertion_inputs("AACATCATGTGCC", "GCC", "GCCTAA"))
    assert only(result)["initiation_efficiency"]["efficiency"] == 101
    other = reconstruction(insertion_inputs("TGCCTCATGTGCC", "GCC", "GCCTAA"))["paths"][0]
    other["path_id"] = "alternative-flank"
    result["paths"].append(other)
    candidate = only(result)
    assert len(candidate["occurrences"]) == 2
    assert candidate["initiation_efficiency"] is None
    assert "initiation_context_unavailable_or_conflicting" in candidate["uncertainty_flags"]
    assert only(reconstruction())["initiation_efficiency"] is None
    paths = write_sv_rna_orfs(export_sv_rna_orfs(result), tmp_path / "mixed")
    with paths["tsv"].open() as handle:
        row, = csv.DictReader(handle, delimiter="\t")
    assert row["initiation_efficiency"] == ""
