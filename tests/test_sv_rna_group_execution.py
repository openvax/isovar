"""Grouped computation keeps original identity, ordering, and interval evidence."""

import random
from dataclasses import replace
from hashlib import sha256

import pysam
import pytest

from isovar.fusion import FusionBreakpoint
from isovar.read_collector import ReadCollector
from isovar.read_identity import segment_identity
from isovar.read_lineage import ReadLineage
from isovar.rna_library import original_library_context
from isovar.rna_observation import ObservationGeometryCache, _segment_path
from isovar.rna_path_geometry import overlap_offsets, position_runs
from isovar.sv_rna_collection import SVBudgetExceeded, SVSearchBudget
from isovar.sv_rna_event import OrientedAdjacency, SvObservationStore
from isovar.sv_rna_witnesses import junction_interval_witnesses
from tests.test_sv_rna import HEADER, record, write_bam
from tests.test_sv_rna_orfs import inputs


@pytest.mark.parametrize('input_format', ['bam', 'sam'])
def test_original_library_keeps_all_payloads_mates_and_name_spellings(tmp_path, input_format):
    reads = []
    for name in ('read1', 'read01', 'read001'):
        for flag in (65, 129, 2113, 321):
            read = record(name, '1', 100, '40M', 'A' * 40, flag=flag)
            read.set_tag('CB', name)
            reads.append(read)
    other_group = pysam.AlignedSegment.fromstring(reads[0].to_string(), HEADER)
    other_group.set_tag('RG', 'different-library')
    reads.append(other_group)
    excluded = record('excluded', '1', 100, '40M', 'A' * 40, flag=1024)
    reads += [excluded, reads[0], excluded]
    bam_path = write_bam(tmp_path / 'original.bam', reads)
    if input_format == 'sam':
        bam_path = tmp_path / 'original.sam'
        with pysam.AlignmentFile(bam_path, 'wh', header=HEADER) as output:
            for read in reads:
                output.write(read)
    original_digest = sha256(bam_path.read_bytes()).digest()
    with pysam.AlignmentFile(bam_path) as bam, original_library_context(
            bam, ReadCollector(), tmp_path, library_index=None, reference_name="test", read_filter_identity=None) as groups:
        counts = groups.statistics
        assert counts['records_scanned'] == len(reads)
        assert counts['excluded_records'] == {'duplicate': 2}
        assert counts['unique_records'] == len({r.to_string() for r in reads})
        assert groups.header.to_dict() == bam.header.to_dict()
        wanted = {r.to_string() for r in reads if not r.is_duplicate}
        assert {r.to_string() for group in groups.templates() for r in group} == wanted
        assert len(groups) == len({segment_identity(r) for r in reads if not r.is_duplicate})
        for identity in groups:
            assert identity in groups
            assert {r.to_string() for r in groups[identity]} == {
                r.to_string() for r in reads if segment_identity(r) == identity and not r.is_duplicate}
        if input_format == 'bam':
            assert groups.prepared.source == bam_path
        else:
            assert groups.prepared.source != bam_path
    assert sha256(bam_path.read_bytes()).digest() == original_digest


def test_grouped_geometry_keeps_the_original_overlap_cap_and_ties():
    reads = [record(name, '1', start, cigar, 'A' * length) for name, start, cigar, length in [
        ('a-short', 100, '10M', 10), ('z-long', 90, '40M', 40),
        ('b-long', 90, '40M', 40), ('a-long', 90, '40M', 40),
        ('partial', 105, '60M', 60), ('terminal-gap', 90, '40M20D', 40)]]
    store = SvObservationStore(reads, ReadCollector(), 3, HEADER.to_dict(), 'sample', 'source')
    window = tuple(('1', q, '+') for q in range(100, 110))
    found = store.overlapping(window, 0, len(window))
    # Equal full coverage, then furthest reference extent, then original ID.
    assert {store.observations[key].identity[1] for key, _ in found} == {
        'terminal-gap', 'a-long', 'b-long'}
    assert store.limited
    reverse = tuple(('1', q, '-') for q in range(109, 99, -1))
    found = store.overlapping(reverse, 0, len(reverse))
    assert {store.observations[key].identity[1] for key, _ in found} == {'a-long', 'b-long', 'terminal-gap'}


@pytest.mark.parametrize("strand", ["+", "-"])
def test_capped_extension_reconsiders_same_window_on_a_different_branch(strand):
    # The top-ranked segment agrees only on the second branch. Its competitor
    # would extend the first branch if filtering incorrectly freed a cap slot.
    competitor = "A" * 14 + "C" + "A" * 25 if strand == "+" else "A" * 25 + "G" + "A" * 14
    reads = [record("first", "1", 100, "40M", "A" * 40, flag=16),
             record("second", "1", 100, "40M", competitor)]
    budget = SVSearchBudget(flank=1000, max_query_bases=40)
    store = SvObservationStore(reads, ReadCollector(soft_clips="raw"), 1,
                               HEADER.to_dict(), "sample", "source", budget=budget)
    order = range(110, 130) if strand == "+" else range(129, 109, -1)
    positions = tuple(("1", q, strand) for q in order)
    bases = ("A" if strand == "+" else "T") * 20
    other = bases[:4] + "C" + bases[5:]
    assert not store.grouped_overlapping(positions, 10, 20, sequence=other)
    misplaced = (("1", 50, strand),) + positions[1:]
    assert not store.grouped_overlapping(misplaced, 10, 20, sequence=bases)
    assert store.limited and budget.query_bases == 0
    (observation, offset, _), = store.grouped_overlapping(positions, 10, 20, sequence=bases)
    assert observation.identity[1] == "first" and offset == -10
    assert budget.query_bases == 40


def test_deferred_noisy_read_still_witnesses_retained_join_under_budget():
    read = record("noisy", "1", 100, "10M30N10M", "C" + "A" * 19)
    event = OrientedAdjacency(FusionBreakpoint("2", 100, "+"), None, 5, set(), 0)
    positions = tuple(("1", q, "+") for q in [*range(100, 110), *range(140, 145)])
    for limit in (20, 19):
        budget = SVSearchBudget(flank=1000, max_query_bases=limit)
        store = SvObservationStore([read], ReadCollector(soft_clips="raw"), 1,
                                   HEADER.to_dict(), "sample", "source", budget=budget)
        store.classify(event, set(), lambda _: False)
        assert not store.grouped_overlapping(positions, 10, 15, sequence="A" * 15)
        assert budget.query_bases == 0
        if limit == 19:
            with pytest.raises(SVBudgetExceeded, match="query_base_limit"):
                store.join_support(positions[9], positions[10])
            continue
        for join in ((positions[9], positions[10]), (("1", 140, "-"), ("1", 109, "-"))):
            direct, segments = store.join_support(*join)
            assert segments == {segment_identity(read)}
            assert [(o.identity, kind) for o, _, _, kind in direct] == [(segment_identity(read), "N")]
            assert budget.query_bases == 20


def test_array_coverage_matches_original_segment_ranking_across_spliced_windows():
    rng = random.Random(714)
    for trial in range(20):
        reads = []
        for i in range(40):
            start, length, gap = rng.randrange(80, 125), rng.randrange(8, 30), rng.randrange(25, 50)
            name = 'read-%02d' % i
            reads.append(record(name, '1', start, '%dM%dN%dM' % (length, gap, length), 'A' * (2 * length)))
            if i % 5 == 0:
                reads.append(record(name, '1', start + 3, '50M', 'A' * 50, flag=256))
        store = SvObservationStore(reads, ReadCollector(), 7, HEADER.to_dict(), 'sample', 'source')
        bases = list(range(110, 121)) + list(range(160, 171))
        strand = '-' if trial % 2 else '+'
        window = tuple(('1', p, strand) for p in (reversed(bases) if strand == '-' else bases))
        runs = position_runs(window)
        scores = {}
        for identity, records in store.groups.items():
            blocks = {(r.reference_name, a, b) for r in records for a, b in r.get_blocks()}
            score = sum(max(0, min(b, high) - max(a, low))
                        for _, _, contig, low, high, _ in runs for c, a, b in blocks if c == contig)
            if score:
                low, high = store.extent[identity]['1']
                scores[identity] = (-score, -high if strand == '+' else low, identity)
        selected = sorted(scores, key=scores.__getitem__)[:7]
        expected = {pair for identity in selected for o in store.build(identity)
                    for pair in overlap_offsets(runs, 0, o.key, position_runs(o.positions))}
        assert store.overlapping(window, 0, len(window)) == expected
        assert store.limited == (len(scores) > 7)


def test_large_rank_tie_selects_original_ids_across_unequal_groups():
    reads = []
    for i in range(30):
        names = ['read-%02d' % (29 - i)] + ['z-extra-%02d-%d' % (i, j) for j in range(i % 4)]
        for name in names:
            reads.append(record(name, '1', 60 + i, '%dM' % (140 - i), 'A' * (140 - i)))
    store = SvObservationStore(reads, ReadCollector(), 5, HEADER.to_dict(), 'sample', 'source')
    window = tuple(('1', q, '+') for q in range(100, 110))
    found = store.overlapping(window, 0, len(window))
    assert {store.observations[key].identity[1] for key, _ in found} == {
        'read-%02d' % i for i in range(5)}
    assert store.limited


def test_shared_interval_comparison_keeps_each_original_orientation_and_query_offset():
    sequence, positions, observations, junction = inputs()
    original = observations.pop('full')
    for key, interval, reverse in [('first', (10, 25), False), ('second', (30, 45), False),
                                   ('reverse', (40, 55), True)]:
        observations[key] = replace(original, key=key, identity=('library', key, 0),
                                    query_interval=interval, reverse_complement=reverse)
    observations['elsewhere'] = replace(original, key='elsewhere',
                                        positions=tuple(('3', q, '+') for q in range(len(sequence))))
    junction['direct_observations'] = sorted(observations)
    cache = {}
    witnesses = junction_interval_witnesses(sequence, positions, 3, 9, [junction], observations, group_cache=cache)
    assert {w['observation']: w['original_query_interval'] for w in witnesses} == {
        'first': [13, 19], 'second': [33, 39], 'reverse': [46, 52]}
    assert all(w['observation_interval'] == [3, 9] for w in witnesses)
    assert len(next(iter(cache.values()))) == 2  # Same sequence at two distinct placements.
    assert witnesses == junction_interval_witnesses(sequence, positions, 3, 9, [junction], observations, group_cache=cache)


@pytest.mark.parametrize('reverse', [False, True])
@pytest.mark.parametrize('keep_clips', [False, True])
def test_run_geometry_preserves_hard_clips_insertions_gap_kinds_and_qualities(reverse, keep_clips):
    read = record('complex', '1', 100, '5H3S6M2I5M4D4M30N5M2S7H', 'A' * 27, flag=16 if reverse else 0)
    read.query_qualities = list(range(27))
    sequence, positions, breaks, interval, qualities = _segment_path(
        [read], ReadCollector(soft_clips="raw" if keep_clips else "none"), {}, ObservationGeometryCache())
    bases = list(range(100, 106)) + [None] * 2 + list(range(106, 111)) + list(range(115, 119)) + list(range(149, 154))
    if keep_clips:
        bases = [None] * 3 + bases + [None] * 2
    expected_qualities = list(range(27)) if keep_clips else list(range(3, 25))
    if reverse:
        bases.reverse()
        expected_qualities.reverse()
    assert positions == tuple(None if b is None else ('1', b, '-' if reverse else '+') for b in bases)
    assert sequence == ('T' if reverse else 'A') * len(bases)
    assert qualities == tuple(expected_qualities)
    expected_interval = ((7, 34) if reverse else (5, 32)) if keep_clips else (
        (9, 31) if reverse else (8, 30))
    assert interval == expected_interval
    if keep_clips:
        assert breaks == (((6, 7, 'N'), (10, 11, 'D')) if reverse else ((15, 16, 'D'), (19, 20, 'N')))
    else:
        assert breaks == (((4, 5, 'N'), (8, 9, 'D')) if reverse else ((12, 13, 'D'), (16, 17, 'N')))


def test_inapplicable_ancestry_does_not_fetch_original_records():
    class Unfetched(dict):
        def __getitem__(self, key):
            raise AssertionError('Illumina ancestry does not require a BAM seek')

    lineage = ReadLineage(Unfetched({('library', 'first', mate): None for mate in (64, 128)}),
                          {'RG': [{'ID': 'library', 'PL': 'ILLUMINA'}]})
    support = lineage.support([('library', 'first', 64), ('library', 'first', 128)])
    assert support['reads'] == support['unresolved_reads'] == 2
    assert support['statuses'] == {'unknown_producer': 2}
    assert support['signal_groups'] == 0


@pytest.mark.parametrize("change", ["tag", "qualities", "extra_placement", "collector"])
def test_sv_reuse_requires_complete_unchanged_group_and_policy(change):
    first = record("segment", "1", 100, "20M", "G" * 20)
    identity = segment_identity(first)
    policy = ReadCollector()
    budget = SVSearchBudget(flank=1000, max_query_bases=20)
    store = SvObservationStore([first], policy, 5, HEADER.to_dict(), "sample", "rna", budget=budget)
    store.build(identity)
    reads = [record("segment", "1", 100, "20M", "G" * 20)]
    if change == "tag":
        reads[0].set_tag("SA", "2,1501,+,20M,60,0;")
    elif change == "qualities":
        reads[0].query_qualities = [20] * 20
    elif change == "extra_placement":
        reads.append(record("segment", "2", 1500, "20M", "G" * 20, flag=2048))
    else:
        policy = ReadCollector(soft_clips="none")
    other = SvObservationStore(reads, policy, 5, HEADER.to_dict(), "sample", "rna", budget=budget)
    with pytest.raises(SVBudgetExceeded, match="query_base_limit"):
        other.build(identity)
    assert not other.built


def test_reused_build_keeps_view_local_joins_and_rejection_counts():
    reads = [record("segment", "1", 100, "10M30N10M", "G" * 20),
             record("segment", "2", 1500, "20M", "C" * 20, flag=2048)]
    reads[0].set_tag("SA", "2,2501,+,20M,60,0;")
    identity = segment_identity(reads[0])
    policy = ReadCollector()
    budget = SVSearchBudget(flank=1000, max_read_groups=1)
    stores = [SvObservationStore(reads, policy, 5, HEADER.to_dict(), "sample", "rna", budget=budget)
              for _ in range(3)]
    first, second, expired = stores
    for store in (first, second):
        store.build(identity)
        store.build(identity)
        assert store.reasons["SA_declared_piece_not_linked"] == 1
    assert first.joins and first.joins == second.joins
    assert first.joins is not second.joins
    assert budget.read_groups == 1 and budget.query_bases == 40
    budget.deadline = 0
    with pytest.raises(SVBudgetExceeded, match="timeout"):
        expired.build(identity)


def test_sv_reuse_separates_soft_clip_modes():
    read = record("clipped", "1", 100, "20M12S", "G" * 20 + "ACGTTGCATGCA")
    identity = segment_identity(read)
    budget = SVSearchBudget(flank=1000, max_read_groups=2, max_query_bases=100)
    none_store = SvObservationStore(
        [read], ReadCollector(soft_clips="none"), 5, HEADER.to_dict(), "sample", "rna", budget=budget,
    )
    auto_store = SvObservationStore(
        [read], ReadCollector(soft_clips="auto"), 5, HEADER.to_dict(), "sample", "rna", budget=budget,
    )
    assert {len(o.sequence) for o in none_store.build(identity)} == {20}
    assert {len(o.sequence) for o in auto_store.build(identity)} == {32}
    assert budget.read_groups == 2


def test_auto_mode_trims_short_terminal_overhangs_on_single_and_linked_segments():
    # Single record with 2-bp 5' cap and 1-bp 3' mismatch stub: trimmed under "auto", kept under "raw".
    stub_read = record("stub", "1", 100, "2S20M1S", "GG" + "ACGT" * 5 + "T")
    assert len(_segment_path([stub_read], ReadCollector(soft_clips="auto"), {})[0]) == 20
    assert len(_segment_path([stub_read], ReadCollector(soft_clips="raw"), {})[0]) == 23

    # Linked split read with internal 4-bp unplaced junction homology and a 1-bp terminal overhang:
    # "auto" preserves internal unplaced bases while trimming the 1-bp terminal stub.
    seq = "ACGT" * 5 + "TGCA" + "CGTA" * 5 + "G"
    primary = record("linked", "1", 100, "20M25S", seq)
    primary.set_tag("SA", "2,201,+,24H20M1H,60,0;")
    supp = record("linked", "2", 200, "24H20M1H", seq[24:44], flag=2048)
    supp.set_tag("SA", "1,101,+,20M25S,60,0;")
    auto_seq, auto_pos, _, _, _ = _segment_path([primary, supp], ReadCollector(soft_clips="auto"), {})
    assert auto_seq == seq[:-1]
    assert sum(p is None for p in auto_pos) == 4  # Internal junction bases kept; 1-bp tail trimmed.
    raw_seq, _, _, _, _ = _segment_path([primary, supp], ReadCollector(soft_clips="raw"), {})
    assert raw_seq == seq


def test_can_extend_alignment_screens_soft_clipped_reads_with_retained_introns_1068():
    """Soft-clipped incompatible reads must be deferred even when retained introns exist (#1068)."""
    # Default ReadCollector() has soft_clips="auto", trim_adapters=True, trim_poly_a=True.
    collector = ReadCollector()
    # Two-exon path (100..120, 200..220) vs incompatible soft-clipped read placing
    # exon 1 at 50..70 (splicing to 200..230) plus a compatible soft-clipped read
    # matching 100..120 -> 200..230.
    exon1 = "ACGTACGTACGTACGTACGT"
    exon2 = "TGCATGCATGCATGCATGCA"
    ext = "GCTAGCTAGC"
    clip = "ACGTTGCATGCA"
    incompat = record("incompat_clipped", "1", 50, "12S20M130N30M12S", clip + exon1 + exon2 + ext + clip)
    compat = record("compat_clipped", "1", 100, "12S20M80N30M12S", clip + exon1 + exon2 + ext + clip)
    # Retained-intron read populates store.retained_introns; must not disable pre-screening.
    ri_read = record("ri_read", "1", 100, "40M", exon1 + "CCCCCCCCCCCCCCCCCCCC")
    budget = SVSearchBudget(flank=1000, max_query_bases=5000)
    store = SvObservationStore(
        [incompat, compat, ri_read], collector, 10, HEADER.to_dict(), "sample", "source", budget=budget,
    )
    donor_key = (("1", 119, "+"), ("1", 120, "+"))
    event = OrientedAdjacency(FusionBreakpoint("2", 500, "+"), None, 5, set(), 0)
    store.classify(event, set(), lambda _: True, splice_donors=frozenset({donor_key}))
    assert donor_key in store.retained_introns

    path_seq = exon1 + exon2
    path_pos = tuple(("1", p, "+") for p in [*range(100, 120), *range(200, 220)])
    # Window sits on exon2 (200..220); incompat_clipped overlaps exon2 and extends to 230
    # but disagrees on exon1 (50..70 vs 100..120), so can_extend_alignment defers it.
    groups = store.grouped_overlapping(path_pos, 20, 40, sequence=path_seq)
    built_names = {identity[1] for identity in store.built}
    assert "compat_clipped" in built_names
    assert "incompat_clipped" not in built_names
    assert segment_identity(incompat) in store.deferred
    assert any(obs.identity[1] == "compat_clipped" for obs, _, _ in groups)


@pytest.mark.parametrize("strand", ["+", "-"])
def test_exact_anchor_runs_and_collinear_assessment_match_on_both_strands(strand):
    """Run-accelerated exact_anchor_runs and collinear reading dedup match across strands (#1068)."""
    from isovar.fusion import FusionReference
    from isovar.transcript_path_frames import TranscriptPathModel, assess_transcript_path, exact_anchor_runs

    # 3 coding exons (30 bp each = 90 bp): ATG + 28 sense codons + TAA
    cdna = "ATG" + "GCT" * 9 + "GAC" * 10 + "TTC" * 9 + "TAA"
    exons = ((100, 130), (200, 230), (300, 330))
    ref = FusionReference(
        transcript_id="ENST_STRAND",
        reference_name="GRCh38",
        annotation="test",
        contig="chr1",
        strand=strand,
        exons=exons,
        sequence=cdna,
        cds_start=0,
        cds_end=90,
    )
    model = TranscriptPathModel(ref)
    # Introduce two substitutions inside exon 1 and exon 2 so exact_anchor_runs splits
    # into 3 collinear anchors, then depart into an intergenic tail at offset 75.
    mut_cdna = list(cdna[:75])
    mut_cdna[15] = "A" if mut_cdna[15] != "A" else "C"
    mut_cdna[45] = "A" if mut_cdna[45] != "A" else "C"
    tail = "GGGGGGGGGGGGGGGTAA"
    seq = "".join(mut_cdna) + tail
    positions = model.positions[:75] + tuple(("chr2", 500 + i, "+") for i in range(len(tail)))

    anchors = exact_anchor_runs(seq, positions, model)
    assert [(a.query_start, a.query_end, a.transcript_start) for a in anchors] == [
        (0, 15, 0),
        (16, 45, 16),
        (46, 75, 46),
    ]
    assessment = assess_transcript_path(
        seq, positions, model, min_anchor_bases=12, permitted_departures={75: "breakpoint_junction"},
    )
    assert len(assessment.readings) == 1
    reading = assessment.readings[0]
    assert reading.translation_start == 0
    assert reading.departure == 75
    assert reading.substitutions == (15, 45)
    assert len(reading.anchors) == 3
    assert reading.ends_with_stop_codon is True
