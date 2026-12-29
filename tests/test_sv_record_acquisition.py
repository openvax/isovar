"""Nominated breakpoint evidence takes precedence over background depth (#314)."""

from collections import Counter

import pysam
import pytest

from isovar.fusion import FusionBreakpoint
from isovar.sv_rna_collection import SVBudgetExceeded, SVSearchBudget, collect_sv_records

from .test_sv_rna import record, write_bam


def collect(path, breakpoints=(), regions=(), **kwargs):
    with pysam.AlignmentFile(str(path)) as bam:
        return collect_sv_records(bam, regions, [], breakpoints=breakpoints,
                                  breakpoint_window=10, **kwargs)


def test_breakpoints_precede_deep_background(tmp_path):
    priority = [record('%s%d' % (contig, i), contig, 10000, '10M', 'A' * 10)
                for contig in ('1', '2') for i in range(2)]
    background = [record('background%d' % i, '1', 1000, '10M', 'C' * 10) for i in range(20)]
    path = write_bam(tmp_path / 'deep.bam', background + priority)
    breakpoints = [FusionBreakpoint(c, 10000, '+') for c in ('1', '2')]
    reads, acquisition = collect(path, breakpoints, [('1', 1000, 1100)], max_records=6)
    assert {r.query_name for r in priority} <= {r.query_name for r in reads}
    assert len(reads) == 6 and acquisition['limitations'] == ['record_limit']
    # Neither records nor qualities/flags/tags are rewritten by prioritization.
    assert {r.to_string() for r in priority} <= {r.to_string() for r in reads}


@pytest.mark.parametrize('second_contig,second_position', [('2', 1000), ('1', 1010)])
def test_deep_breakpoint_windows_share_the_budget(tmp_path, second_contig, second_position):
    # In the same-contig case the windows overlap: merging them would starve
    # the second breakpoint behind the deep, coordinate-sorted first window.
    reads = [record('left%d' % i, '1', 991, '1M', 'A') for i in range(20)]
    reads += [record('right%d' % i, second_contig, second_position + 1, '1M', 'C') for i in range(20)]
    path = write_bam(tmp_path / 'balanced.bam', reads)
    breakpoints = [FusionBreakpoint('1', 1000, '+'), FusionBreakpoint(second_contig, second_position, '-')]
    selected, acquisition = collect(path, breakpoints, max_records=5)
    assert Counter(r.query_name.rstrip('0123456789') for r in selected) == dict(left=3, right=2)
    assert acquisition['queries'] == 2 and acquisition['limitations'] == ['record_limit']
    again, _ = collect(path, reversed(breakpoints), max_records=5)
    assert [r.to_string() for r in selected] == [r.to_string() for r in again]


@pytest.mark.parametrize('hint', ['SA', 'mate'])
def test_priority_links_inside_unvisited_background_are_recovered_first(tmp_path, hint):
    first = record('linked', '1', 1000, '10M', 'A' * 10, flag=65 if hint == 'mate' else 0)
    second = record('linked', '2', 8000, '10M', 'C' * 10, flag=129 if hint == 'mate' else 2048)
    third = record('linked', '1', 15000, '10M', 'G' * 10, flag=2177 if hint == 'mate' else 2048)
    if hint == 'SA':
        first.set_tag('SA', '2,8001,+,10M,60,0;')
    else:
        first.next_reference_id, first.next_reference_start = second.reference_id, second.reference_start
        for read in (second, third):
            read.next_reference_id, read.next_reference_start = first.reference_id, first.reference_start
    second.set_tag('SA', '1,15001,+,10M,60,0;')
    other_side = record('other-side', '2', 12000, '10M', 'T' * 10)
    background = [record('background%d' % i, '1', 5000, '10M', 'C' * 10) for i in range(20)]
    # A same-name record from another library must not enter via a link.
    collision = record('linked', '2', 8000, '10M', 'C' * 10, group='b')
    expected = [first, second, third, other_side]
    path = write_bam(tmp_path / 'links.bam', background + expected + [collision])
    breakpoints = [FusionBreakpoint('1', 1000, '+'), FusionBreakpoint('2', 12000, '+')]
    reads, acquisition = collect(path, breakpoints, [('1', 5000, 5100), ('2', 8000, 8100)], max_records=4)
    assert {r.to_string() for r in reads} == {r.to_string() for r in expected}
    assert [(h['contig'], h['start']) for h in acquisition['hop_queries'] if h['fetched']] == [
        ('2', 8000), ('1', 15000)]
    assert 'record_limit' in acquisition['limitations']


def test_overlapping_windows_deduplicate_without_losing_records(tmp_path):
    reads = [record('shared', '1', 1000, '20M', 'A' * 20),
             record('right', '1', 1015, '10M', 'C' * 10),
             record('background', '2', 5000, '10M', 'G' * 10)]
    path = write_bam(tmp_path / 'overlap.bam', reads + reads[:1])
    breakpoints = [FusionBreakpoint('1', 1000, '+'), FusionBreakpoint('1', 1010, '-')]
    selected, acquisition = collect(path, breakpoints, [('1', 990, 1030), ('2', 5000, 5100)], max_records=3)
    assert Counter(r.to_string() for r in selected) == Counter(r.to_string() for r in reads)
    assert acquisition['limitations'] == []  # Exactly full, with nothing omitted.


def test_query_limit_reports_unsearched_breakpoint(tmp_path):
    reads = [record(c, c, 1000, '10M', 'A' * 10) for c in ('1', '2')]
    path = write_bam(tmp_path / 'limited.bam', reads)
    selected, acquisition = collect(path, [FusionBreakpoint(c, 1000, '+') for c in ('1', '2')], max_queries=1)
    assert [r.query_name for r in selected] == ['1']
    assert acquisition['queries'] == 1 and acquisition['limitations'] == ['query_limit']
    assert acquisition['region_queries'] == [
        dict(contig='1', start=990, end=1010, priority=True, fetched=True, complete=True),
        dict(contig='2', start=990, end=1010, priority=True, fetched=False, complete=False)]


def test_exhausted_window_returns_its_remaining_budget_to_the_other(tmp_path):
    reads = [record('sparse', '1', 1000, '10M', 'A' * 10)]
    reads += [record('deep%d' % i, '2', 1000, '10M', 'C' * 10) for i in range(20)]
    path = write_bam(tmp_path / 'asymmetric.bam', reads)
    selected, acquisition = collect(path, [FusionBreakpoint(c, 1000, '+') for c in ('1', '2')], max_records=6)
    assert len(selected) == 6 and sum(r.reference_name == '2' for r in selected) == 5
    assert [q['complete'] for q in acquisition['region_queries']] == [True, False]
    assert acquisition['limitations'] == ['record_limit']


def test_query_cap_prevents_link_and_background_fetches(tmp_path):
    first = record('linked', '1', 1000, '10M', 'A' * 10)
    first.set_tag('SA', '2,8001,+,10M,60,0;')
    other_side = record('other', '2', 1000, '10M', 'C' * 10)
    linked = record('linked', '2', 8000, '10M', 'G' * 10, flag=2048)
    path = write_bam(tmp_path / 'query-cap.bam', [first, other_side, linked])
    selected, acquisition = collect(path, [FusionBreakpoint(c, 1000, '+') for c in ('1', '2')],
                                    [('2', 7900, 8100)], max_queries=2)
    assert {r.to_string() for r in selected} == {first.to_string(), other_side.to_string()}
    assert acquisition['queries'] == 2 and acquisition['limitations'] == ['query_limit']
    assert acquisition['hop_queries'] == [
        dict(contig='2', start=8000, end=8001, fragments=1, fetched=False, complete=False)]
    assert len(acquisition['region_queries']) == 2 and all(q['complete'] for q in acquisition['region_queries'])


def test_budget_clips_explicit_regions_reference_exons_and_link_queries(tmp_path):
    from isovar.fusion import FusionReference

    # Even two disjoint windows separated by less than the SA coalescing
    # distance must not be joined into a single interior fetch.
    linked = record("split", "1", 1000, "10M", "A" * 10)
    linked.set_tag("SA", "1,1021,+,10M,60,0;1,1201,+,10M,60,0;1,1481,+,10M,60,0;")
    middle = record("interior", "1", 1200, "10M", "G" * 10)
    path = write_bam(tmp_path / "bounds.bam", [linked, middle])
    ref = FusionReference("tx", "GRCh38", "annotation", "1", "+", ((1200, 1210),), "G" * 10)
    with pysam.AlignmentFile(str(path)) as bam:
        selected, audit = collect_sv_records(
            bam, [("1", 0, 20000)], [ref], breakpoint_window=10,
            breakpoints=[FusionBreakpoint("1", p, "+") for p in (1000, 1500)],
            budget=SVSearchBudget(flank=30))
    assert [r.query_name for r in selected] == ["split"]
    assert audit["searched_regions"] == [["1", 970, 1030], ["1", 1470, 1530]]
    assert "link_outside_breakpoint_windows" in audit["limitations"]
    assert [(h["start"], h["end"]) for h in audit["hop_queries"]] == [(1020, 1021), (1480, 1481)]


def test_multiply_placed_segment_parses_each_invalid_sa_once(monkeypatch):
    from isovar import rna_observation

    records = [record("multi", "1", 1000 + i, "200M", "A" * 200, flag=2048 if i else 0)
               for i in range(32)]
    for read in records:
        read.set_tag("SA", "1,5000,+,200M,60,0;")
    calls = Counter()
    parse = rna_observation.source_alignment_paths_from_pysam

    def counted(read, *args):
        calls[read.reference_start] += 1
        return parse(read, *args)

    monkeypatch.setattr(rna_observation, "source_alignment_paths_from_pysam", counted)
    assert rna_observation.segment_links(records) == set()
    assert calls == Counter(r.reference_start for r in records)


def test_segment_placement_budget_rejects_the_whole_group():
    budget = SVSearchBudget(flank=1000)
    records = [record("multi", "1", 1000 + i, "30M", "A" * 30) for i in range(65)]
    with pytest.raises(SVBudgetExceeded, match="segment_placement_limit"):
        budget.build_group(records)
    assert budget.read_groups == budget.query_bases == 0


@pytest.mark.parametrize("options", [
    {"max_scanned_records": False}, {"max_read_groups": -1}, {"max_query_bases": 0},
    {"timeout_seconds": float("nan")}, {"timeout_seconds": float("inf")},
])
def test_sv_budget_rejects_invalid_limits(options):
    with pytest.raises(ValueError):
        SVSearchBudget(flank=1000, **options)


def test_spliced_background_keeps_linked_and_unrelated_records_in_order(tmp_path):
    # The spliced alignment overlaps both exons by reference span alone.
    # The mate and SA queries must not hide other reads at those positions.
    spliced = record("spliced", "1", 1000, "10M800N10M", "A" * 20)
    split = record("split", "1", 1000, "10M", "T" * 10)
    split.set_tag("SA", "1,1201,+,10M,60,0;")
    supplementary = record("split", "1", 1200, "10M", "C" * 10, flag=2048)
    first = record("pair", "1", 1000, "10M", "A" * 10, flag=65)
    mate = record("pair", "1", 1500, "10M", "G" * 10, flag=129)
    first.next_reference_id, first.next_reference_start = 0, 1500
    mate.next_reference_id, mate.next_reference_start = 0, 1000
    left = record("left", "1", 1200, "10M", "A" * 10)
    right = record("right", "1", 1500, "10M", "T" * 10)
    gap = record("gap", "1", 1210, "290M", "C" * 290)
    bridge = record("bridge", "1", 1400, "5M100D5M", "C" * 10)
    expected = [spliced, first, mate, split, supplementary, left, bridge, right]
    path = write_bam(tmp_path / "links.bam", expected + [gap])
    bp = [FusionBreakpoint("1", 1000, "+")]
    regions = [("1", 1200, 1210), ("1", 1500, 1510)]
    budget = SVSearchBudget(flank=1000)
    with pysam.AlignmentFile(str(path)) as bam:
        def search(**limits):
            return collect_sv_records(bam, regions, [], breakpoints=bp, breakpoint_window=10,
                                      budget=budget, **limits)

        selected, audit = search()
        assert {r.to_string() for r in selected} == {r.to_string() for r in expected}
        assert audit["queries"] == 4 and audit["hop_queries"][0]["fragments"] == 2
        # Three primary, seven in the filtered hop, seven in one background
        # pass. Both gap-only records are charged even though never admitted.
        assert budget.scanned_records == 17
        audit["region_queries"].clear()
        again, repeated = search()
        assert len(repeated["region_queries"]) == 3
        assert [r.to_string() for r in again] == [r.to_string() for r in selected]
        assert budget.scanned_records == 17
        budget.deadline = 0
        with pytest.raises(SVBudgetExceeded, match="timeout"):
            search()


@pytest.mark.parametrize("limits, reason, scans", [
    ({"max_records": 2}, "record_limit", 3),
    ({"max_queries": 2}, "query_limit", 2),
])
def test_reciprocal_search_reuses_exact_capped_selection_only(tmp_path, limits, reason, scans):
    reads = [record(name, "1", pos, "10M", "C" * 10)
             for name, pos in (("primary", 1000), ("a", 1100), ("b", 1200))]
    path = write_bam(tmp_path / "limited.bam", reads)
    budget = SVSearchBudget(flank=500)
    with pysam.AlignmentFile(str(path)) as bam:
        def search(**caps):
            return collect_sv_records(
                bam, [("1", 1100, 1110), ("1", 1200, 1210)], [],
                breakpoints=[FusionBreakpoint("1", 1000, "+")], breakpoint_window=10,
                budget=budget, **caps)

        for _ in range(2):
            selected, audit = search(**limits)
            assert {r.query_name for r in selected} == {"primary", "a"}
            assert not audit["region_queries"][-1]["complete"]
            assert audit["limitations"] == [reason]
            assert budget.scanned_records == scans
            audit["limitations"].clear()
            audit["region_queries"][-1]["complete"] = True

        # Even the same intervals require a fresh search with different caps.
        selected, audit = search()
        assert {r.query_name for r in selected} == {"primary", "a", "b"}
        assert audit["limitations"] == []
        assert all(q["complete"] for q in audit["region_queries"])
        assert budget.scanned_records == scans + 3


def test_interrupted_scan_never_replays_partial_records(tmp_path):
    reads = [record(str(i), "1", 1000, "10M", "C" * 10) for i in range(3)]
    path = write_bam(tmp_path / "interrupted.bam", reads)
    budget = SVSearchBudget(flank=500, max_scanned_records=2)
    with pysam.AlignmentFile(str(path)) as bam:
        for _ in range(2):
            with pytest.raises(SVBudgetExceeded, match="scanned_record_limit"):
                collect_sv_records(bam, [], [], breakpoints=[FusionBreakpoint("1", 1000, "+")],
                                   breakpoint_window=10, budget=budget)


def test_reuse_requires_same_source_and_search_and_skips_dense_gap(tmp_path):
    reads = [record("start", "1", 1000, "10M", "T" * 10),
             record("end", "1", 1500, "10M", "G" * 10)]
    gap = [record(str(i), "1", 1300, "10M", "A" * 10) for i in range(1000)]
    path = write_bam(tmp_path / "dense.bam", reads + gap)
    other = write_bam(tmp_path / "other.bam", [reads[1]])
    budget = SVSearchBudget(flank=1000, max_scanned_records=100)
    regions = [("1", 1100, 1110), ("1", 1500, 1510)]
    bp = [FusionBreakpoint("1", 1000, "+")]
    with pysam.AlignmentFile(str(path)) as bam:
        for n in (1, 2):
            selected, _ = collect_sv_records(bam, regions[:n], [], breakpoints=bp,
                                             breakpoint_window=10, budget=budget)
            assert {r.query_name for r in selected} == {r.query_name for r in reads[:n]}
    selected, _ = collect(other, bp, regions, budget=budget)
    assert [r.query_name for r in selected] == ["end"]


def test_adaptive_exons_charge_each_long_alignment_once(tmp_path):
    from .test_pooled_deletions import RecordingBam

    reads = [record(str(i), "1", 100, "10M16000N10M", "A" * 20) for i in range(50)]
    reads += [record("del", "1", 500, "5M15600D5M", "G" * 10)]
    # Gap records are charged, but skipping back to the index after just 16
    # would be more costly than continuing through this sparse gap.
    noise = [record("noise%d" % i, "1", 5010, "10M", "T" * 10) for i in range(20)]
    path = write_bam(tmp_path / "exons.bam", reads + noise)
    regions = [("1", p, p+10) for p in [100, 5000, 11000, 16110]]
    budget = SVSearchBudget(flank=1000, max_scanned_records=len(reads) + len(noise))
    with pysam.AlignmentFile(path) as bam:
        recorded = RecordingBam(bam)
        selected, audit = collect_sv_records(recorded, regions, [], budget=budget)
    assert {r.to_string() for r in selected} == {r.to_string() for r in reads}
    assert audit["queries"] == 4 and not audit["limitations"]
    assert recorded.scanned == budget.scanned_records == len(reads) + len(noise)
    assert len(recorded.queries) == 1


def test_adaptive_hops_defer_only_later_fragment_matches_in_index_order(tmp_path):
    from .test_pooled_deletions import RecordingBam

    early = record("early", "1", 100, "10M", "A" * 10)
    late = record("late", "1", 100, "10M", "G" * 10, flag=65)
    early.set_tag("SA", "2,1001,+,10M,60,0;")
    late.next_reference_id, late.next_reference_start = 1, 5000
    first = record("early", "2", 1000, "10M", "C" * 10, flag=2048)
    spanning = [record("late", "2", 900, "10M4100N10M", "G" * 20, flag=f) for f in (385, 2177)]
    # Also recover the mate itself. An unrelated read group and a placement
    # ending exactly at the second target are not eligible for either hop.
    mate = record("late", "2", 5000, "10M", "G" * 10, flag=129)
    excluded = [record("late", "2", 901, "10M4100N10M", "G" * 20, group="b"),
                record("late", "2", 902, "10M4078N10M", "G" * 20)]
    path = write_bam(tmp_path / "hop.bam", [early, late, first, mate] + spanning + excluded)
    regions = [("1", 100, 110)]
    with pysam.AlignmentFile(path) as bam:
        for limits in ({}, dict(max_queries=2), dict(max_records=3), dict(max_records=4)):
            expected, original = collect_sv_records(bam, regions, [], **limits)
            traced = RecordingBam(bam)
            budget = SVSearchBudget(flank=1000)
            selected, audit = collect_sv_records(traced, regions, [], budget=budget, **limits)
            assert audit == original
            assert [r.to_string() for r in selected] == [r.to_string() for r in expected]
            if not limits:
                assert len(selected) == 6 and len(audit["hop_queries"]) == 2
                assert budget.scanned_records == traced.scanned == 8
                assert traced.queries == [("1", 100, 110), ("2", 1000, 5001)]


@pytest.mark.parametrize("count,gap", [(3, 1000), (80, 0)])
def test_dense_gaps_and_deferred_overflow_reseek_without_losing_placements(tmp_path, count, gap):
    from .test_pooled_deletions import RecordingBam

    # One short query, then two hop targets. Every long placement passes
    # through the first target but belongs exclusively to the second.
    seed = record("early", "1", 100, "10M", "A" * 10)
    seed.set_tag("SA", "2,1001,+,10M,60,0;")
    reads = [seed, record("early", "2", 1000, "10M", "C" * 10, flag=2048)]
    for i in range(count):
        name = "late%d" % i
        seed = record(name, "1", 100, "10M", "G" * 10)
        seed.set_tag("SA", "2,5001,+,10M,60,0;")
        reads.extend([seed, record(name, "2", 990, "10M4000N10M", "A" * 20, flag=2048)])
    noise = [record("other%d" % i, "2", 2000, "10M", "A" * 10) for i in range(gap)]
    path = write_bam(tmp_path / "dense-hop.bam", reads + noise)
    budget = SVSearchBudget(flank=1000, max_scanned_records=len(reads) + 2 * count)
    with pysam.AlignmentFile(path) as bam:
        traced = RecordingBam(bam)
        selected, audit = collect_sv_records(traced, [("1", 100, 110)], [], budget=budget)
    assert len(traced.queries) == 3 and traced.queries[-1] == ("2", 5000, 5001)
    assert traced.scanned == budget.scanned_records
    assert {r.to_string() for r in selected} == {r.to_string() for r in reads}
    assert all(q["complete"] for q in audit["hop_queries"])


def test_collect_sv_records_interleaves_breakpoints_without_multiple_iterators_reopen_1069(tmp_path):
    """Two-breakpoint interleaving must not reopen BAM handles via multiple_iterators=True (#1069)."""
    reads = [record(f"a{i}", "1", 1000 + i, "10M", "A" * 10) for i in range(12)]
    reads += [record(f"b{i}", "2", 2000 + i, "10M", "C" * 10) for i in range(12)]
    path = write_bam(tmp_path / "interleave.bam", reads)
    breakpoints = [FusionBreakpoint("1", 1005, "+"), FusionBreakpoint("2", 2005, "+")]

    class ReopenCountingBam:
        def __init__(self, inner):
            self._inner = inner
            self.reopen_calls = 0
            self.fetch_calls = 0

        def fetch(self, *args, **kwargs):
            self.fetch_calls += 1
            if kwargs.get("multiple_iterators"):
                self.reopen_calls += 1
            return self._inner.fetch(*args, **kwargs)

        def __getattr__(self, name):
            return getattr(self._inner, name)

    with pysam.AlignmentFile(str(path)) as raw_bam:
        # Uncapped: both windows complete on the single open handle with zero reopens.
        counted = ReopenCountingBam(raw_bam)
        budget = SVSearchBudget(flank=500, max_scanned_records=100)
        selected, audit = collect_sv_records(
            counted, [], [], breakpoints=breakpoints, breakpoint_window=50, budget=budget,
        )
        assert counted.reopen_calls == 0
        assert counted.fetch_calls == 2
        assert len(selected) == 24
        assert not audit["limitations"]

        # Capped by max_records: fair alternating admission still uses zero reopens.
        counted_cap = ReopenCountingBam(raw_bam)
        budget_cap = SVSearchBudget(flank=500, max_scanned_records=100)
        selected_cap, audit_cap = collect_sv_records(
            counted_cap, [], [], max_records=6,
            breakpoints=breakpoints, breakpoint_window=50, budget=budget_cap,
        )
        assert counted_cap.reopen_calls == 0
        names_cap = {r.query_name for r in selected_cap}
        assert len(names_cap) == 6
        assert len([n for n in names_cap if n.startswith("a")]) == 3
        assert len([n for n in names_cap if n.startswith("b")]) == 3
        assert audit_cap["limitations"] == ["record_limit"]

        # Overflow fallback when window 0 exceeds buf_cap (duplicate/unnamed records):
        # resumes seamlessly and recovers every valid read without data loss.
        dup_reads = [record("dup", "1", 1000, "10M", "A" * 10) for _ in range(10)]
        dup_reads += [record(f"a_late_{i}", "1", 1001 + i, "10M", "G" * 10) for i in range(4)]
        dup_reads += [record(f"b_win_{i}", "2", 2000 + i, "10M", "T" * 10) for i in range(6)]
    overflow_path = write_bam(tmp_path / "overflow.bam", dup_reads)
    with pysam.AlignmentFile(str(overflow_path)) as raw_bam:
        budget_ov = SVSearchBudget(flank=500, max_scanned_records=100)
        selected_ov, audit_ov = collect_sv_records(
            raw_bam, [], [], max_records=6,
            breakpoints=breakpoints, breakpoint_window=50, budget=budget_ov,
        )
        names_ov = {r.query_name for r in selected_ov}
        assert len(names_ov) == 6
        assert "dup" in names_ov
        assert any(n.startswith("a_late_") for n in names_ov)
        assert any(n.startswith("b_win_") for n in names_ov)
        assert audit_ov["limitations"] == ["record_limit"]
