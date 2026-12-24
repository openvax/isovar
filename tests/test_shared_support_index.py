"""Differential tests against an independent exhaustive support oracle (#938)."""

from contextlib import ExitStack, contextmanager
from itertools import product
import random
from unittest.mock import patch

import numpy as np
import pytest

from isovar import protein_sequence_creator, shared_read_support
from isovar import variant_sequence_creator, variant_sequence_helpers as helpers
from isovar.allele_read import AlleleRead
from isovar.allele_read_helpers import group_unique_sequences
from isovar.assembly import merge_identical_sequences
from isovar.protein_sequence_creator import ProteinSequenceCreator
from isovar.read_identity import read_sort_key
from isovar.shared_read_support import SharedReadSupportIndex
from isovar.variant_sequence import VariantSequence


def _support_with_live_index(sequences, read_groups, *, preserve_candidate_transcript_ids=False):
    sequences = list(sequences)
    if not sequences:
        return []
    max_prefix = max(len(s.prefix) for s in sequences)
    max_suffix = max(len(s.suffix) for s in sequences)
    extra_reads = [read for seq in sequences for read in seq.reads]
    index = SharedReadSupportIndex(
        read_groups, max_prefix=max_prefix, max_suffix=max_suffix, extra_reads=extra_reads
    )
    return index.support_sequences(
        sequences,
        preserve_candidate_transcript_ids=preserve_candidate_transcript_ids,
    )


def exhaustive_support(sequences, read_groups, *, preserve_candidate_transcript_ids=False, calls=None):
    """Independent O(|candidates| * |reads|) oracle without flank indexing or bitmasks."""
    if calls is not None:
        calls[0] += 1
    all_reads = sorted(
        {read for group in read_groups.values() for read in group},
        key=read_sort_key,
    )
    return _exhaustive_support_from_reads(
        sequences,
        all_reads,
        preserve_candidate_transcript_ids=preserve_candidate_transcript_ids,
    )


def _exhaustive_support_from_reads(sequences, ordered_reads, *, preserve_candidate_transcript_ids=False):
    result = []
    for sequence in sequences:
        reads = set()
        conflict_constraints = dict(sequence._source_alignments)
        for read in ordered_reads:
            overlap = (
                min(len(read.prefix), len(sequence.prefix))
                + len(read.allele)
                + min(len(read.suffix), len(sequence.suffix))
            )
            if not (
                read.allele == sequence.alt
                and overlap > 0
                and (read.prefix.endswith(sequence.prefix) or sequence.prefix.endswith(read.prefix))
                and (read.suffix.startswith(sequence.suffix) or sequence.suffix.startswith(read.suffix))
            ):
                continue
            transcript_ids = read.compatible_transcript_ids
            if not (
                (sequence.compatible_transcript_ids is None and transcript_ids is None)
                or (
                    sequence.compatible_transcript_ids is not None
                    and (
                        transcript_ids is None
                        or sequence.compatible_transcript_ids.issubset(transcript_ids)
                    )
                )
            ):
                continue
            placements = getattr(read, "source_alignments", ())
            if not all(
                key not in conflict_constraints or conflict_constraints[key] == value
                for key, value in placements
            ):
                continue
            for key, value in placements:
                conflict_constraints[key] = value
            reads.add(read)
        if preserve_candidate_transcript_ids:
            result.append(
                VariantSequence._from_validated(
                    prefix=sequence.prefix,
                    alt=sequence.alt,
                    suffix=sequence.suffix,
                    reads=frozenset(reads),
                    compatible_transcript_ids=sequence.compatible_transcript_ids,
                    source_alignments=None,
                )
            )
        else:
            result.append(VariantSequence(sequence.prefix, sequence.alt, sequence.suffix, reads))
    return result


def exhaustive_trim_variant_sequences(
    variant_sequences,
    min_variant_sequence_coverage,
    *,
    support_index=None,
    preserve_candidate_transcript_ids=False,
    calls=None,
):
    """Independent exhaustive trimming oracle matching the two-pass biological contract."""
    if calls is not None:
        calls[0] += 1
    variant_sequences = [sequence for sequence in variant_sequences if len(sequence) > 0]
    if not variant_sequences:
        return []
    if support_index is not None:
        pool_reads = {
            read
            for groups in support_index.by_allele.values()
            for group in groups
            for read in group[2]
        }
    else:
        pool_reads = {read for sequence in variant_sequences for read in sequence.reads}
    ordered_reads = sorted(pool_reads, key=read_sort_key)

    merged = merge_identical_sequences(variant_sequences)
    supported = _exhaustive_support_from_reads(
        merged,
        ordered_reads,
        preserve_candidate_transcript_ids=preserve_candidate_transcript_ids,
    )
    trimmed = [
        candidate
        for sequence in supported
        if len(candidate := sequence.trim_by_coverage(min_variant_sequence_coverage)) > 0
    ]
    trimmed = merge_identical_sequences(trimmed)
    return _exhaustive_support_from_reads(
        trimmed,
        ordered_reads,
        preserve_candidate_transcript_ids=preserve_candidate_transcript_ids,
    )


@contextmanager
def patch_exhaustive_trim():
    """Patch every production caller of trim_variant_sequences with the independent oracle.

    Yields a one-element list ``calls`` incremented on every invocation so tests
    prove the independent oracle actually executed.
    """
    calls = [0]

    def _oracle(
        variant_sequences,
        min_variant_sequence_coverage,
        *,
        support_index=None,
        preserve_candidate_transcript_ids=False,
    ):
        return exhaustive_trim_variant_sequences(
            variant_sequences,
            min_variant_sequence_coverage,
            support_index=support_index,
            preserve_candidate_transcript_ids=preserve_candidate_transcript_ids,
            calls=calls,
        )

    with ExitStack() as stack:
        stack.enter_context(patch.object(helpers, "trim_variant_sequences", _oracle))
        stack.enter_context(patch.object(variant_sequence_creator, "trim_variant_sequences", _oracle))
        stack.enter_context(patch.object(protein_sequence_creator, "trim_variant_sequences", _oracle))
        yield calls


def signature(sequences):
    return [(s.prefix, s.alt, s.suffix, s.reads, s.coverage().tolist()) for s in sequences]


def random_case(seed):
    rng = random.Random(seed)
    reads = []
    for i in range(60):
        # Repeated names are NOT interchangeable with distinct allele objects.
        read = AlleleRead(
            "".join(rng.choices("AACCGT", k=rng.randrange(18))),
            rng.choice(["", "A", "TGC"]),
            "".join(rng.choices("AACCGT", k=rng.randrange(18))),
            name=str(i % 17), source_read_count=rng.choice([1, 2, 3]))
        reads.append(read)
        reads.append(AlleleRead(read.prefix, read.allele, read.suffix, read.name + "_copy"))
    sequences = [VariantSequence(r.prefix, r.allele, r.suffix, [r]) for r in reads]
    for read in reads[::3]:
        prefix = read.prefix[rng.randrange(len(read.prefix) + 1):]
        suffix = read.suffix[:rng.randrange(len(read.suffix) + 1)]
        sequences.append(VariantSequence(prefix, read.allele, suffix, [read]))
    rng.shuffle(sequences)
    return reads, sequences


def conflicting_segment_case(seed):
    """Build reads with genuine conflicting segment placements to exercise the conflict path."""
    rng = random.Random(seed)
    reads = []
    for i in range(12):
        seg_key = ("read_seg", i % 4)
        for placement in range(2):
            prefix = "".join(rng.choices("ACG", k=rng.randrange(2, 8)))
            suffix = "".join(rng.choices("TGC", k=rng.randrange(2, 8)))
            reads.append(
                AlleleRead(
                    prefix,
                    "C",
                    suffix,
                    name=f"seg_{i % 4}",
                    source_alignments=((seg_key, f"place_{placement}"),),
                )
            )
    sequences = [VariantSequence(r.prefix, r.allele, r.suffix, [r]) for r in reads]
    return reads, sequences


@pytest.mark.parametrize("seed", range(60))
def test_shared_support_exactly_matches_exhaustive(seed):
    reads, sequences = random_case(seed)
    groups = group_unique_sequences(reads)
    calls = [0]
    expected = exhaustive_support(sequences, groups, calls=calls)
    assert calls[0] == 1
    assert signature(_support_with_live_index(sequences, groups)) == signature(expected)


@pytest.mark.parametrize("seed", range(30))
@pytest.mark.parametrize("minimum", [0, 1, 2, 4])
def test_both_trimming_passes_match_exhaustive(seed, minimum):
    _, sequences = random_case(seed)
    # Verify the conflict-free fast path actually executes on these inputs.
    read_groups = group_unique_sequences({r for s in sequences for r in s.reads})
    index = SharedReadSupportIndex(
        read_groups,
        max_prefix=max(len(s.prefix) for s in sequences),
        max_suffix=max(len(s.suffix) for s in sequences),
    )
    assert not index.conflicting_segments
    observed = helpers.trim_variant_sequences(sequences, minimum, support_index=index)
    calls = [0]
    expected = exhaustive_trim_variant_sequences(
        sequences, minimum, support_index=index, calls=calls
    )
    assert calls[0] == 1
    assert signature(observed) == signature(expected)


@pytest.mark.parametrize("seed", range(15))
@pytest.mark.parametrize("minimum", [0, 1, 2])
def test_conflicting_segments_trimming_matches_exhaustive(seed, minimum):
    """Explicitly exercise the conflicting_segments branch in SharedReadSupportIndex."""
    reads, sequences = conflicting_segment_case(seed)
    read_groups = group_unique_sequences(reads)
    index = SharedReadSupportIndex(
        read_groups,
        max_prefix=max(len(s.prefix) for s in sequences),
        max_suffix=max(len(s.suffix) for s in sequences),
    )
    assert index.conflicting_segments
    observed = helpers.trim_variant_sequences(sequences, minimum, support_index=index)
    calls = [0]
    expected = exhaustive_trim_variant_sequences(
        sequences, minimum, support_index=index, calls=calls
    )
    assert calls[0] == 1
    assert signature(observed) == signature(expected)


def test_differential_comparison_detects_deliberate_support_discrepancy():
    """Self-test: a deliberate support drop MUST fail the differential signature check."""
    _, sequences = random_case(0)
    observed = helpers.trim_variant_sequences(sequences, 2)
    expected = exhaustive_trim_variant_sequences(sequences, 2)
    assert observed and signature(observed) == signature(expected)
    corrupted = list(expected)
    victim = corrupted[0]
    fewer_reads = list(victim.reads)[:-1]
    corrupted[0] = VariantSequence(victim.prefix, victim.alt, victim.suffix, fewer_reads)
    assert signature(observed) != signature(corrupted)


@pytest.mark.parametrize("alt", ["", "C", "AACGT"])
def test_extreme_flanks_overlap_bounds_and_duplicate_names(alt):
    flanks = ["", "A", "AA", "AAA", "CAA", "N", "\x00", "\U0010ffff", "\U0010ffffA", "AC" * 3000]
    reads = [AlleleRead(left, alt, right, "same", source_read_count=n % 3 + 1)
             for n, (left, right) in enumerate((left, right) for left in flanks for right in flanks)]
    sequences = [VariantSequence(left, alt, right, []) for left in flanks[:9] for right in flanks[:9]]
    groups = group_unique_sequences(reads)
    assert signature(_support_with_live_index(sequences, groups)) == signature(
        exhaustive_support(sequences, groups))


def test_empty_inputs_and_candidates_without_support():
    sequence = VariantSequence("A", "", "T", [])
    assert _support_with_live_index([], {}) == []
    observed, = _support_with_live_index([sequence], {})
    assert observed is sequence


@pytest.mark.parametrize("seed", range(30))
def test_interval_coverage_matches_original_slice_updates(seed):
    reads, sequences = random_case(seed)
    sequences += [VariantSequence("A" * left, alt, "T" * right, reads)
                  for left, right in [(0, 0), (0, 25), (25, 0), (3, 7), (30, 30)]
                  for alt in ("", "C", "TGC")]
    for sequence in sequences:
        expected = np.zeros(len(sequence), dtype="int32")
        start, end = sequence.variant_indices()
        for read in sequence.reads:
            expected[max(0, start - len(read.prefix)):min(len(sequence), end + len(read.suffix))] += 1
        assert sequence.coverage().dtype == expected.dtype
        np.testing.assert_array_equal(sequence.coverage(), expected)
        assert sequence.coverage() is sequence.coverage()


def test_disabled_coverage_logging_does_not_format_arrays():
    class UnformattableCoverage(np.ndarray):
        def __str__(self):
            raise AssertionError("eager formatting")

    sequence = VariantSequence("AA", "C", "GG", [AlleleRead("AA", "C", "GG", "x")])
    sequence._coverage_cache = sequence.coverage().view(UnformattableCoverage)
    with patch("isovar.variant_sequence.logger.isEnabledFor", return_value=False):
        assert sequence.trim_by_coverage(1).reads == sequence.reads


@pytest.mark.parametrize("minimum", [0, 1, 2])
def test_trimmed_coverage_cache_is_exact_and_does_not_alias_parent(minimum):
    reads = [AlleleRead("AAAA", "C", "GGGG", "long"), AlleleRead("AA", "C", "GG", "short")]
    sequence = VariantSequence("AAAA", "C", "GGGG", reads)
    trimmed = sequence.trim_by_coverage(minimum)
    recalculated = VariantSequence(trimmed.prefix, trimmed.alt, trimmed.suffix, trimmed.reads)
    np.testing.assert_array_equal(trimmed.coverage(), recalculated.coverage())
    before = sequence.coverage().copy()
    trimmed.coverage()[:] = -100
    np.testing.assert_array_equal(sequence.coverage(), before)


def test_group_coverage_uses_original_object_counts_not_names_or_multiplicity():
    reads = [AlleleRead("X" * i + "AA", "C", "GG" + "Y" * i, "same", source_read_count=i + 1)
             for i in range(1, 100)]
    sequence = VariantSequence("AA", "C", "GG", [])
    result, = _support_with_live_index([sequence], group_unique_sequences(reads))
    assert result.reads == frozenset(reads)
    assert result.coverage().tolist() == [99] * 5


@pytest.mark.parametrize("upstream", [False, True])
def test_index_avoids_cartesian_scan_for_distinct_branches(upstream, monkeypatch):
    """An operation-count regression, independent of CPU/CI timing noise."""
    reads = [AlleleRead("".join(bases) if upstream else "A", "C",
                        "A" if upstream else "".join(bases), str(i))
             for i, bases in enumerate(product("ACGT", repeat=5))]
    sequences = [VariantSequence(r.prefix, r.allele, r.suffix, [r]) for r in reads]
    visited = []

    class CountingEntries(list):
        def __getitem__(self, index):
            visited.append(index)
            return super().__getitem__(index)

    original = shared_read_support._FlankIndex.__init__

    def instrument(self, *args, **kwargs):
        original(self, *args, **kwargs)
        self.entries = CountingEntries(self.entries)

    monkeypatch.setattr(shared_read_support._FlankIndex, "__init__", instrument)
    assert _support_with_live_index(sequences, group_unique_sequences(reads)) == sequences
    assert len(visited) == len(reads)  # 1,024 comparisons, not 1,048,576.


@pytest.mark.parametrize("preference", ["support", "balanced", "context"])
@pytest.mark.parametrize("assembly", [False, True])
@pytest.mark.parametrize("alt", ["", "C", "GATTACA"])
@pytest.mark.parametrize("minimum", [0, 2])
def test_adaptive_contexts_preserve_all_candidates_and_support(preference, assembly, alt, minimum):
    rng = random.Random(227)
    reads = []
    for i in range(45):
        left, right = "ACGT" * 25, "TGCA" * 25
        if i % 3:
            offset = rng.randrange(100)
            left = left[:offset] + "G" + left[offset + 1:]
        if i % 5:
            offset = rng.randrange(100)
            right = right[:offset] + "C" + right[offset + 1:]
        reads.append(AlleleRead(left[rng.randrange(80):], alt, right[:rng.randrange(1, 101)],
                                str(i % 31), source_read_count=1 + i % 2))
    creator = ProteinSequenceCreator(protein_sequence_preference=preference, variant_sequence_assembly=assembly,
                                     min_variant_sequence_coverage=minimum)
    observed = creator.variant_sequences_from_reads(None, reads)
    with patch_exhaustive_trim() as calls:
        expected = creator.variant_sequences_from_reads(None, reads)
    assert calls[0] > 0
    assert signature(observed) == signature(expected)


def test_repeated_transcript_assignments_preserve_exact_support_intersection():
    reads = [AlleleRead("AG", "C", "TT", str(i), compatible_transcript_ids=ids)
             for i, ids in enumerate([{"a", "b"}, {"b", "c"}, None] * 100)]
    candidate = VariantSequence("AG", "C", "TT", reads[:2])
    index = SharedReadSupportIndex(group_unique_sequences(reads), max_prefix=2, max_suffix=2)
    supported, = index.trim_and_support_no_conflicts([candidate], 1)
    assert supported.compatible_transcript_ids == frozenset({"b"})
    assert supported.reads == frozenset(reads)


@pytest.mark.parametrize("alt", ["", "C"])
def test_dense_masks_retain_exact_support_and_share_pool_across_candidates(alt):
    import pickle

    reads = [AlleleRead("T", alt, "G", name=str(i)) for i in range(600)]
    reads.extend(AlleleRead(p, alt, "G", name=p) for p in ("AT", "CT"))
    candidates = [VariantSequence(r.prefix, alt, r.suffix, [r]) for r in reads[-2:]]
    groups = group_unique_sequences(reads)
    result = _support_with_live_index(candidates, groups)
    expected = exhaustive_support(candidates, groups)
    assert signature(result) == signature(expected)
    assert result[0].read_support.pool is result[1].read_support.pool
    assert isinstance(result[0].reads, frozenset)
    assert result[0].reads - result[1].reads == {reads[-2]}
    assert {id(r) for r in result[0].reads} == {id(r) for r in expected[0].reads}
    restored = pickle.loads(pickle.dumps(result))
    assert signature(restored) == signature(expected)
    assert hash(restored[0]) == hash(expected[0])
