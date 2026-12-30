"""A read's alternative placement is not an independent overlap witness."""

from dataclasses import replace

import pysam
import pytest

import isovar.rna_reconstruction as rna_reconstruction
from isovar.read_collector import ReadCollector
from isovar.rna_consensus import assemble_consensus_rna_paths
from isovar.rna_observation import RnaObservation
from isovar.rna_path_geometry import reverse_path
from isovar.rna_reconstruction import discover_rna_paths
from isovar.viral_sequences import _discover_viruses


def observations(independent=False, reverse=False):
    first = RnaObservation(
        "placement-a+", ("RG", "original", 0), ("sam-a",), "AAAA",
        tuple(("chr1", p, "+") for p in range(4)), (), False, (0, 4), False, False)
    second = replace(first, key="placement-b+", records=("sam-b",),
                     positions=tuple(("chr1", p, "+") for p in range(2, 6)), secondary=not independent,
                     identity=("RG", "independent" if independent else "original", 0))
    if reverse:
        first, second = [replace(observed, key=observed.key[:-1] + "-",
                                 sequence=reverse_path(observed.sequence, observed.positions)[0],
                                 positions=reverse_path(observed.sequence, observed.positions)[1],
                                 reverse_complement=True) for observed in (first, second)]
    return first, second


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("reverse_order", [False, True])
def test_alternative_placements_do_not_extend_their_own_seed(reverse, reverse_order):
    originals = observations(reverse=reverse)
    chosen = originals[::-1] if reverse_order else originals
    paths, notes = assemble_consensus_rna_paths(chosen, max_paths=10, min_overlap=2, max_error_rate=0.0)
    assert set(paths) == {o.comparison_key for o in originals}
    assert "incompatible_segment_placements_retained_as_alternatives" in notes


@pytest.mark.parametrize("reverse", [False, True])
def test_independent_original_read_still_extends(reverse):
    chosen = observations(independent=True, reverse=reverse)
    paths, notes = assemble_consensus_rna_paths(chosen, max_paths=10, min_overlap=2, max_error_rate=0.0)
    sequence, positions = paths[0]
    assert len(paths) == 1 and sequence == ("TTTTTT" if reverse else "AAAAAA")
    assert {position[1] for position in positions} == set(range(6))
    assert not notes


def test_shared_path_budget_retains_an_alternative_without_manufacturing_extension():
    chosen = observations()
    paths, notes = assemble_consensus_rna_paths(chosen, max_paths=1, min_overlap=2, max_error_rate=0.0)
    assert len(paths) == 1 and len(paths[0][0]) == 4
    assert "path_limit" in notes


@pytest.mark.parametrize("reverse_order", [False, True])
def test_independent_witness_of_identical_geometry_is_not_lost(reverse_order):
    first, second = observations()
    independent = replace(first, key="independent+", records=("sam-c",), identity=("RG", "independent", 0))
    chosen = [first, second, independent]
    if reverse_order:
        chosen.reverse()
    paths, _ = assemble_consensus_rna_paths(chosen, max_paths=10, min_overlap=2, max_error_rate=0.0)
    assert len(paths) == 1 and paths[0][0] == "AAAAAA"


@pytest.mark.parametrize('viral', [False, True])
def test_discovery_preserves_independent_originals_before_sharing_geometry(viral):
    header = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "chr1", "LN": 100}]})

    def read(name, start, secondary=False):
        record = pysam.AlignedSegment(header)
        record.query_name, record.query_sequence = name, "AAAA"
        record.query_qualities = [30] * 4
        record.reference_id, record.reference_start, record.cigarstring = 0, start, "4M"
        record.flag, record.mapping_quality = (256 if secondary else 0), 60
        return record

    class Originals:
        def templates(self, regions):
            yield [read("ambiguous", 0), read("ambiguous", 2, True)]
            yield [read("independent", 0)]

    discover = _discover_viruses if viral else discover_rna_paths
    paths, counts = discover(Originals(), {"chr1": [(0, 6, "+")]},
                             ReadCollector(use_secondary_alignments=True), 10, 10, 2)
    if viral:
        paths = [(row['sequence'], row['placements']) for row in paths]
        counts = counts['contigs'][0]
    assert len(paths) == 1 and paths[0][0] == "AAAAAA"
    assert counts["distinct_observations"] == counts["selected_segments"] == 2


@pytest.mark.parametrize('viral', [False, True])
def test_unassemblable_segment_does_not_spend_observation_budget(viral):
    from .test_sv_rna import record

    class Originals:
        def templates(self, regions):
            yield [record('ambiguous-bases', '1', 0, '4M', 'NNNN')]
            yield [record('observed-bases', '1', 0, '4M', 'ACGT')]

    discover = _discover_viruses if viral else discover_rna_paths
    paths, counts = discover(Originals(), {'1': [(0, 4, '+')]}, ReadCollector.for_rna_paths(), 1, 10, 2)
    if viral:
        paths = [(row['sequence'], row['placements']) for row in paths]
        counts = counts['contigs'][0]
    assert len(paths) == 1 and paths[0][0] == 'ACGT'
    assert counts['target_segments'] == 2
    assert counts['eligible_observed_segments'] == counts['selected_segments'] == 1
    assert not counts['truncated']


@pytest.mark.parametrize("notes, truncated", [
    ({"incompatible_segment_placements_retained_as_alternatives"}, False),
    ({"repeated_genomic_position"}, False),
    ({"path_limit"}, True)])
def test_only_a_reached_budget_truncates_discovery(monkeypatch, notes, truncated):
    # On Sid H1-2 an informational note marked discovery truncated, which
    # larger budgets could never clear, and blocked the dominant isoform.
    from .test_sv_rna import record

    class Originals:
        def templates(self, regions):
            yield [record('observed-bases', '1', 0, '4M', 'ACGT')]

    monkeypatch.setattr(rna_reconstruction, 'assemble_consensus_rna_paths', lambda *args, **kwargs: ([], set(notes)))
    _, counts = discover_rna_paths(Originals(), {'1': [(0, 4, '+')]}, ReadCollector.for_rna_paths(), 1, 10, 2)
    assert counts['truncated'] is truncated
    assert counts['limitations'] == sorted(notes)
