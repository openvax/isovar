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

"""Equivalence and regression tests for Magnetar Wave 3 performance fixes (#1103-#1105)."""

from difflib import SequenceMatcher
import random

import edlib
import pysam
import pytest
from varcode import ContigResolver
from varcode.mutant_transcript import TranscriptEdit

from isovar.allele_read import AlleleRead
from isovar.fusion import FusionReference
from isovar.read_collector import (
    _scan_cigar_for_locus,
    _slice_reference_blocks,
    _truncate_reference_blocks_keep_coords,
)
from isovar.read_merging import (
    CompactLocusRead,
    base_tokens_from_locus_read,
    merge_locus_read_pair,
)
from isovar.rna_observation import (
    ObservationIndex,
    RnaObservation,
    can_extend_alignment,
    prepare_alignment_screen_info,
)
from isovar.rna_path_assembly import extend_path_both_directions
from isovar.rna_path_geometry import PathPositions, next_position, position_runs
from isovar.soft_clip_screening import (
    MIN_ADAPTER_EXACT_EDGE,
    MIN_ADAPTER_FUZZY_OVERLAP,
    _builtin_adapter_sequences,
    _trim_adapter_from_clip_right,
)
from isovar.sv_integration import adapt_prepared_references
from isovar.sv_rna_collection import RecordDeduplicator
from isovar.sv_rna_event import coding_splice_donors
from isovar.sv_rna_witnesses import _best_extensions
from isovar.transcript_edit_helpers import transcript_edits_from_sequence_diff
from isovar.transcript_path_frames import TranscriptPathModel
from isovar.variant_sequence import VariantSequence


def _reference_trim_adapter_right_unprefiltered(
    clip: str, adapters: tuple[str, ...], max_error_rate: float
) -> tuple[int, int]:
    """Unprefiltered brute-force edlib reference implementation for exact equivalence testing."""
    n = len(clip)
    if n < MIN_ADAPTER_EXACT_EDGE:
        return 0, n
    valid_adapters = tuple(a for a in adapters if len(a) >= MIN_ADAPTER_EXACT_EDGE)
    if not valid_adapters:
        return 0, n
    cut = n
    for _ in range(4):
        if cut < MIN_ADAPTER_EXACT_EDGE:
            break
        start_cut = cut
        sub = clip[:cut]
        for adapter in valid_adapters:
            seed = adapter[:MIN_ADAPTER_EXACT_EDGE]
            pos = sub.find(seed)
            while pos != -1 and pos < cut:
                rem = len(sub) - pos
                cmp_len = min(rem, len(adapter))
                mismatches = sum(
                    1 for a, b in zip(sub[pos : pos + cmp_len], adapter[:cmp_len]) if a != b
                )
                max_err = (
                    0 if cmp_len < MIN_ADAPTER_FUZZY_OVERLAP else int(cmp_len * max_error_rate)
                )
                if mismatches <= max_err:
                    cut = pos
                    sub = clip[:cut]
                    break
                pos = sub.find(seed, pos + 1)
            if cut < MIN_ADAPTER_EXACT_EDGE:
                return 0, cut

        if cut >= MIN_ADAPTER_FUZZY_OVERLAP:
            sub_rev = sub[::-1]
            for adapter in valid_adapters:
                if len(sub) >= len(adapter):
                    budget = int(len(adapter) * max_error_rate)
                    res = edlib.align(adapter, sub, mode="HW", task="locations", k=budget)
                    dist = res["editDistance"]
                    if dist >= 0 and res["locations"]:
                        min_end = min(loc[1] for loc in res["locations"])
                        if dist > 0:
                            first = max(0, min_end + 1 - len(adapter) - dist)
                            anchored = edlib.align(
                                adapter[::-1],
                                sub[first : min_end + 1][::-1],
                                mode="SHW",
                                task="locations",
                                k=dist,
                            )
                            starts = [min_end - rev_end for _, rev_end in anchored["locations"]]
                            start_pos = (
                                max(starts) if starts else min(loc[0] for loc in res["locations"])
                            )
                        else:
                            start_pos = min(
                                loc[0] for loc in res["locations"] if loc[1] == min_end
                            )
                        if start_pos < cut:
                            cut = start_pos
                            sub = clip[:cut]
                            sub_rev = sub[::-1]
                            if cut < MIN_ADAPTER_FUZZY_OVERLAP:
                                break
                max_ov = min(len(sub), len(adapter))
                best_score = None
                best_consumed = 0
                for ov in range(MIN_ADAPTER_FUZZY_OVERLAP, max_ov + 1):
                    budget = int(ov * max_error_rate)
                    res = edlib.align(
                        adapter[:ov][::-1],
                        sub_rev[: ov + budget],
                        mode="SHW",
                        task="locations",
                        k=budget,
                    )
                    dist = res["editDistance"]
                    if 0 <= dist <= budget and res["locations"]:
                        consumed = min(
                            loc[1] for loc in res["locations"] if loc[1] is not None
                        ) + 1
                        if consumed <= len(sub):
                            score = (ov - 3 * dist, -dist, ov)
                            if best_score is None or score > best_score:
                                best_score = score
                                best_consumed = consumed
                if best_consumed:
                    cut = len(sub) - best_consumed
                    sub = clip[:cut]
                    sub_rev = sub[::-1]
                    if cut < MIN_ADAPTER_FUZZY_OVERLAP:
                        break
        if cut >= start_cut:
            break
    return 0, cut


def _mutate_sequence(seq: str, rng: random.Random, num_edits: int) -> str:
    chars = list(seq)
    for _ in range(num_edits):
        if not chars:
            break
        kind = rng.choice(("sub", "ins", "del"))
        pos = rng.randrange(len(chars))
        if kind == "sub":
            chars[pos] = rng.choice([b for b in "ACGT" if b != chars[pos]])
        elif kind == "ins":
            chars.insert(pos, rng.choice("ACGT"))
        elif len(chars) > 1:
            chars.pop(pos)
    return "".join(chars)


def test_band_bounded_adapter_trimming_matches_unprefiltered_edlib():
    """Band-bounded pigeonhole prefilter is 100% lossless vs brute-force edlib (#1103)."""
    adapters = _builtin_adapter_sequences()
    rng = random.Random(20261230)
    _trim_adapter_from_clip_right.cache_clear()

    test_clips: list[str] = []
    # Random biological clips (no intentional adapters)
    for length in (7, 8, 10, 14, 25, 45, 90):
        for _ in range(8):
            test_clips.append("".join(rng.choice("ACGT") for _ in range(length)))
    # Mutated partial right-edge overlaps across all budget bands (ov=9..len(adapter))
    for _ in range(80):
        adapter = rng.choice(adapters)
        ov = rng.randint(9, len(adapter))
        prefix = adapter[:ov]
        flank = "".join(rng.choice("ACGT") for _ in range(rng.randint(0, 35)))
        edits = rng.randint(0, max(1, int(ov * 0.20)))
        test_clips.append(flank + _mutate_sequence(prefix, rng, edits))
    # Mutated full internal adapters + trailing junk + stacked dual adapters
    for _ in range(40):
        a1 = rng.choice(adapters)
        a2 = rng.choice(adapters)
        flank = "".join(rng.choice("ACGT") for _ in range(rng.randint(4, 25)))
        tail = "".join(rng.choice("ACGT") for _ in range(rng.randint(0, 20)))
        m1 = _mutate_sequence(a1, rng, rng.randint(0, 3))
        m2 = _mutate_sequence(a2[: rng.randint(10, len(a2))], rng, rng.randint(0, 2))
        test_clips.append(flank + m1 + tail)
        test_clips.append(flank + m1 + m2)

    for rate in (0.0, 0.15, 0.20, 0.25):
        for clip in test_clips:
            got = _trim_adapter_from_clip_right(clip, adapters, rate)
            expected = _reference_trim_adapter_right_unprefiltered(clip, adapters, rate)
            assert got == expected, f"Mismatch at rate={rate} clip={clip!r}: got={got}, expected={expected}"


def test_scan_cigar_coalesces_eqx_ops_and_block_slicing_matches_naive():
    """--eqx (=/X) CIGAR scanning and binary-searched block slicing match naive logic (#1103)."""
    # minimap2 --eqx CIGAR with multiple = (7) and X (8) ops separated by I (1), D (2), N (3).
    eqx_cigar = [
        (4, 15),
        (7, 40), (8, 1), (7, 30), (8, 1), (7, 28),  # 100 bp contiguous block [15, 115) -> [1000, 1100)
        (1, 3),                                      # 3 bp insertion at r=1100
        (7, 50), (8, 1), (7, 49),                    # 100 bp contiguous block [118, 218) -> [1100, 1200)
        (3, 500),                                    # intron skip [1200, 1700)
        (7, 60), (2, 2), (7, 40),                    # 2 bp deletion inside exon 2
        (4, 10),
    ]
    m_cigar = [
        (4, 15),
        (0, 100),
        (1, 3),
        (0, 100),
        (3, 500),
        (0, 60), (2, 2), (0, 40),
        (4, 10),
    ]
    assert _scan_cigar_for_locus(eqx_cigar, 1000, 1050, 1051) == _scan_cigar_for_locus(
        m_cigar, 1000, 1050, 1051
    )
    # Insertion locus at r=1100
    assert _scan_cigar_for_locus(eqx_cigar, 1000, 1100, 1100) == _scan_cigar_for_locus(
        m_cigar, 1000, 1100, 1100
    )
    # Intron skip returns None
    assert _scan_cigar_for_locus(eqx_cigar, 1000, 1400, 1401) is None

    # 20-block read exercises binary search (>8 blocks) + identity fast path + empty edges.
    blocks = tuple((i * 100, i * 100 + 80, 10000 + i * 500, 10080 + i * 500) for i in range(20))

    def naive_slice(blks, lo, hi):
        out = []
        for qs, qe, rs, re in blks:
            os_ = max(qs, lo)
            oe = min(qe, hi)
            if os_ < oe:
                d = os_ - qs
                out.append((os_ - lo, oe - lo, rs + d, rs + d + (oe - os_)))
        return tuple(out)

    def naive_trunc(blks, lo, hi):
        out = []
        for qs, qe, rs, re in blks:
            os_ = max(qs, lo)
            oe = min(qe, hi)
            if os_ < oe:
                d = os_ - qs
                out.append((os_, oe, rs + d, rs + d + (oe - os_)))
        return tuple(out)

    # Identity fast path returns the exact same tuple object without reallocation.
    assert _slice_reference_blocks(blocks, 0, 2000) is blocks
    assert _truncate_reference_blocks_keep_coords(blocks, 0, 2000) is blocks

    for lo, hi in [(0, 0), (0, 50), (75, 105), (450, 1320), (1950, 2050), (2500, 3000), (100, 90)]:
        assert _slice_reference_blocks(blocks, lo, hi) == naive_slice(blocks, lo, hi)
        assert _truncate_reference_blocks_keep_coords(blocks, lo, hi) == naive_trunc(blocks, lo, hi)


def test_sorted_two_pointer_merge_locus_read_pair_matches_general_path():
    """O(N+M) sorted two-pointer mate merge matches the unsorted fallback on all edge cases (#1103)."""
    def make_mate(mate_bits, seq, blocks, quals, var_q_start, var_q_end, junctions=()):
        return CompactLocusRead(
            name="frag1",
            sequence=seq,
            reference_blocks=blocks,
            quality_scores=quals,
            reference_base0_start_inclusive=105,
            reference_base0_end_exclusive=106,
            read_base0_start_inclusive=var_q_start,
            read_base0_end_exclusive=var_q_end,
            splice_junctions=junctions,
            source_alignments=((("", "frag1", mate_bits), (0, blocks[0][2], f"{len(seq)}M", False)),),
            is_primary=True,
            is_secondary=False,
        )

    def shuffled_tokenize(read):
        tokens, idx_map = base_tokens_from_locus_read(read)
        if tokens is None:
            return None, None
        return list(reversed(tokens)), idx_map

    # 1. Disjoint compact mates rejected early without tokenization
    r1_disj = make_mate(64, "ACGTACGT", ((0, 8, 100, 108),), [30] * 8, 5, 6)
    r2_disj = make_mate(128, "TGCATGCA", ((0, 8, 120, 128),), [30] * 8, 0, 1)
    assert merge_locus_read_pair(r1_disj, r2_disj) is None

    # 2. Overlapping mates with soft clips, shared bases (max qual), and higher-qual mismatch resolution
    # r1 aligned [100..108)="ACGTACGT" (pos 103='T', Q=10); r2 aligned [102..110)="GCACGTTT" (pos 103='C', Q=35)
    r1 = make_mate(64, "GGACGTACGT", ((2, 10, 100, 108),), [25, 25, 30, 30, 30, 10, 35, 30, 30, 30], 7, 8)
    r2 = make_mate(128, "GCACGTTTAA", ((0, 8, 102, 110),), [30, 35, 20, 30, 30, 30, 30, 30, 20, 20], 3, 4)
    fast_merged = merge_locus_read_pair(r1, r2)
    ref_merged = merge_locus_read_pair(r1, r2, tokenize=shuffled_tokenize)
    assert fast_merged is not None and ref_merged is not None
    assert fast_merged.sequence == ref_merged.sequence
    assert fast_merged.sequence[5] == "C"  # higher-qual mismatch resolved to 'C'
    assert fast_merged.quality_scores == ref_merged.quality_scores
    assert fast_merged.reference_blocks == ref_merged.reference_blocks
    assert fast_merged.read_base0_start_inclusive == ref_merged.read_base0_start_inclusive
    assert fast_merged.read_base0_end_exclusive == ref_merged.read_base0_end_exclusive

    # 3. Equal-quality mismatch in overlap is rejected identically (pos 103: 'T' Q=10 vs 'C' Q=10)
    r2_tie = make_mate(128, "GCACGTTTAA", ((0, 8, 102, 110),), [30, 10, 20, 30, 30, 30, 30, 30, 20, 20], 3, 4)
    assert merge_locus_read_pair(r1, r2_tie) is None
    assert merge_locus_read_pair(r1, r2_tie, tokenize=shuffled_tokenize) is None

    # 4. Discordant indel inside overlap rejected identically
    r1_del = make_mate(64, "ACGTACGT", ((0, 4, 100, 104), (4, 8, 105, 109)), [30] * 8, 5, 6)
    r2_nodel = make_mate(128, "ACGTGACGT", ((0, 9, 100, 109),), [30] * 9, 5, 6)
    assert merge_locus_read_pair(r1_del, r2_nodel) is None
    assert merge_locus_read_pair(r1_del, r2_nodel, tokenize=shuffled_tokenize) is None

    # 5. Discordant splice junction vs deletion rejected identically
    r1_j = make_mate(64, "ACGTACGT", ((0, 4, 100, 104), (4, 8, 150, 154)), [30] * 8, 5, 6, junctions=((104, 150),))
    r2_noj = make_mate(128, "ACGTACGT", ((0, 4, 100, 104), (4, 8, 150, 154)), [30] * 8, 5, 6, junctions=())
    assert merge_locus_read_pair(r1_j, r2_noj) is None
    assert merge_locus_read_pair(r1_j, r2_noj, tokenize=shuffled_tokenize) is None


def test_coding_splice_donors_matches_per_base_scan_without_materializing_positions():
    """O(#exons) coding_splice_donors matches per-base positions scan on + and - strands (#1104)."""
    # Build + strand (4 exons, 5' UTR in exon 0, CDS spans exons 1..2, 3' UTR in exon 3,
    # plus two adjacent exons with zero intron gap) and - strand (3 exons).
    seq_plus = "AAAA" + "ATG" + "GCT" * 5 + "TAA" + "CCCC"  # 4 + 3 + 15 + 3 + 4 = 29 bp
    exons_plus = ((100, 106), (200, 208), (208, 215), (400, 408))  # lengths: 6, 8, 7, 8 = 29
    ref_plus = FusionReference(
        "T_PLUS", "GRCh38", "test", "chr1", "+", exons_plus, seq_plus, cds_start=4, cds_end=25
    )

    seq_minus = "TT" + "ATG" + "CCA" * 4 + "TGA" + "GGGG"  # 2 + 3 + 12 + 3 + 4 = 24 bp
    exons_minus = ((1000, 1008), (1500, 1508), (2000, 2008))  # 8 + 8 + 8 = 24
    ref_minus = FusionReference(
        "T_MINUS", "GRCh38", "test", "chr1", "-", exons_minus, seq_minus, cds_start=2, cds_end=20
    )

    # Mark one intron entry as exonic in an alternative isoform to verify exonic() filtering.
    alt_exonic = {("chr1", 106, "+")}
    models = [TranscriptPathModel(ref_plus), TranscriptPathModel(ref_minus)]
    got = coding_splice_donors(models, lambda pos: pos in alt_exonic)

    # Confirm fast path never materialized model.positions!
    assert "positions" not in models[0].__dict__
    assert "positions" not in models[1].__dict__

    # Compare against original per-base positions reference algorithm
    expected = set()
    for model in models:
        ref = model.reference
        limit = min(ref.cds_end, len(model.positions)) - 1
        for offset in range(max(0, ref.cds_start), max(0, limit)):
            left = model.positions[offset]
            nxt = model.positions[offset + 1]
            intron_entry = next_position(left)
            if nxt != intron_entry and intron_entry not in alt_exonic:
                expected.add((left, intron_entry))
    assert got == frozenset(expected)
    assert (("chr1", 105, "+"), ("chr1", 106, "+")) not in got  # filtered by alt_exonic
    assert (("chr1", 214, "+"), ("chr1", 215, "+")) in got
    assert (("chr1", 1500, "-"), ("chr1", 1499, "-")) in got


def test_adapt_prepared_references_reuses_and_fusion_reference_stop_codon_check():
    """adapt_prepared_references avoids redundant FusionReference copies; internal stops fail (#1104)."""
    # Include an out-of-frame TAA spanning codon boundary: ATG GGT AAC TAA -> 'TAA' at index 5 (5 % 3 == 2)
    out_of_frame_seq = "ATGGGTAACTAA"
    ref = FusionReference(
        "T1", "GRCh38", "test", "1", "+", ((100, 112),), out_of_frame_seq, cds_start=0, cds_end=12
    )
    # Same contig name -> exact object identity reused without re-instantiation
    same_resolver = ContigResolver(("1", "2"), reference_name="GRCh38")
    reused = adapt_prepared_references((ref,), same_resolver)
    assert len(reused) == 1 and reused[0] is ref

    # Different contig alias ("1" -> "chr1") -> adapted via FusionReference.with_contig
    # without copying immutable exon/sequence data or holding a global side-table cache.
    chr_resolver = ContigResolver(("chr1", "chr2"), reference_name="GRCh38")
    first_adapted = adapt_prepared_references((ref,), chr_resolver)
    second_adapted = adapt_prepared_references((ref,), chr_resolver)
    assert first_adapted[0].contig == "chr1"
    assert second_adapted[0] == first_adapted[0]
    assert first_adapted[0].exons is ref.exons
    assert first_adapted[0].sequence is ref.sequence

    # In-frame internal stop codons (TAA/TAG/TGA at % 3 == 0) are still rejected
    for stop in ("TAA", "TAG", "TGA"):
        with pytest.raises(ValueError, match="Reference CDS"):
            FusionReference(
                "TBAD", "GRCh38", "test", "1", "+", ((100, 112),),
                "ATG" + stop + "GCTTAA", cds_start=0, cds_end=12,
            )


def test_sv_path_extension_geom_id_and_can_extend_and_dedup_and_best_extensions():
    """Verify geom_id C-keys, single-run can_extend_alignment, RecordDeduplicator, and _best_extensions (#1104)."""
    # 1. Two distinct PathPositions objects with identical placements merge via obs_group_keys
    pos_a = PathPositions([("chr1", 100 + i, "+") for i in range(25)])
    pos_b = PathPositions([("chr1", 100 + i, "+") for i in range(25)])
    assert pos_a is not pos_b
    seq = "ACGTACGTACGTACGTACGTACGTA"
    obs_a = RnaObservation("r1+", ("", "r1", 0), ("d1",), seq, pos_a, (), False, (0, 25), False, False)
    obs_b = RnaObservation("r2+", ("", "r2", 0), ("d2",), seq, pos_b, (), False, (0, 25), False, False)
    index = ObservationIndex([obs_a, obs_b])
    assert index.obs_group_keys["r1+"] == index.obs_group_keys["r2+"]

    pruned, notes = [], set()
    seed_pos = PathPositions([("chr1", 100 + i, "+") for i in range(15)])
    paths = list(extend_path_both_directions(
        seq[:15], seed_pos, index, min_overlap=10, thresholds=(1, 0.2, 0.2),
        budget=8, pruned=pruned, notes=notes,
    ))
    assert any(p[0] == seq for p in paths)

    # 2. can_extend_alignment fast single-run path matches expected True/False on + and - strands
    a = pysam.AlignedSegment()
    a.query_name = "read1"
    a.reference_id = 0
    a.reference_start = 100
    a.flag = 0
    a.mapping_quality = 60
    a.cigartuples = [(0, 25)]
    a.query_sequence = seq
    a.query_qualities = pysam.qualitystring_to_array("I" * 25)
    # Give reference_name via header
    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 10000}]})
    a = pysam.AlignedSegment(header)
    a.query_name = "read1"
    a.reference_id = 0
    a.reference_start = 100
    a.flag = 0
    a.mapping_quality = 60
    a.cigartuples = [(0, 25)]
    a.query_sequence = seq
    a.query_qualities = pysam.qualitystring_to_array("I" * 25)
    info = prepare_alignment_screen_info(a)
    window_runs = position_runs(seed_pos[5:15])
    assert can_extend_alignment(a, seq[:15], seed_pos, window_runs, 5, read_screen_info=info) is True
    bad_seq = "T" * 15
    assert can_extend_alignment(a, bad_seq, seed_pos, window_runs, 5, read_screen_info=info) is False

    # 3. RecordDeduplicator deduplicates exact copies and preserves tag-distinct collisions
    dedup = RecordDeduplicator()
    b_copy = pysam.AlignedSegment.fromstring(a.to_string(), header)
    b_diff_tag = pysam.AlignedSegment.fromstring(a.to_string(), header)
    b_diff_tag.set_tag("NH", 2)
    assert dedup.add(a) is True
    assert dedup.add(b_copy) is False
    assert dedup.contains(b_copy) is True
    assert dedup.add(b_diff_tag) is True
    assert len(dedup) == 2

    # 4. _best_extensions bulk-slice fast path matches exact mismatch & non-ACGT boundaries in both directions
    long_seq = "ACGT" * 80 + "N" + "ACGT" * 80  # 641 bp with N at index 320
    long_pos = PathPositions([("chr1", 1000 + i, "+") for i in range(len(long_seq))])
    # Observation with a mismatch at index 250 (before N at 320) and exact match before 250
    obs_seq = long_seq[:250] + "T" + long_seq[251:]
    obs = RnaObservation(
        "long+", ("", "frag_long", 0), ("d",), obs_seq, long_pos, ((19, 20, "N"),), False,
        (0, len(obs_seq)), False, False,
    )
    joins = {(long_pos[19], long_pos[20]): [(obs, 19, 20, "N")]}
    ext_fwd = _best_extensions(long_seq, long_pos, joins, (20, 20), (10, 30), 400, 1, splice=True)
    assert ext_fwd == [(("", "frag_long"), 250, "long+")]
    # Exact match up to N at index 320 stops at 320
    obs_exact = RnaObservation(
        "exact+", ("", "frag_exact", 0), ("d2",), long_seq, long_pos, ((19, 20, "N"),), False,
        (0, len(long_seq)), False, False,
    )
    joins_exact = {(long_pos[19], long_pos[20]): [(obs_exact, 19, 20, "N")]}
    assert _best_extensions(long_seq, long_pos, joins_exact, (20, 20), (10, 30), 400, 1, splice=True) == [
        (("", "frag_exact"), 320, "exact+")
    ]
    # Reverse direction stops right after N at index 321
    joins_rev = {(long_pos[599], long_pos[600]): [(obs_exact, 599, 600, "N")]}
    assert _best_extensions(long_seq, long_pos, joins_rev, (600, 600), (590, 610), 100, -1, splice=True) == [
        (("", "frag_exact"), 321, "exact+")
    ]


def test_aligned_positions_c_zip_and_sequence_diff_prefix_fast_paths():
    """Verify aligned_positions C-speed tuple build and exact-prefix sequence diff (#1105)."""
    r1 = AlleleRead(
        prefix="ACGTAC",
        allele="T",
        suffix="GGCCAA",
        name="r1",
        reference_blocks=((2, 11, 1000, 1009),),  # 2bp left clip, 9bp aligned, 2bp right clip
    )
    vs_single = VariantSequence(prefix="ACGTAC", alt="T", suffix="GGCCAA", reads=[r1])
    ap = vs_single.aligned_positions()
    assert ap == ((), (), (1000,), (1001,), (1002,), (1003,), (1004,), (1005,), (1006,), (1007,), (1008,), (), ())

    # Multi-block with insertion (None) and full coverage (no empty offsets -> tuple(zip(first)))
    r2 = AlleleRead(
        prefix="ACGT",
        allele="T",
        suffix="GGCC",
        name="r2",
        reference_blocks=((0, 4, 2000, 2004), (5, 9, 2004, 2008)),
    )
    vs_ins = VariantSequence(prefix="ACGT", alt="T", suffix="GGCC", reads=[r2])
    assert vs_ins.aligned_positions() == (
        (2000,), (2001,), (2002,), (2003,), (None,), (2004,), (2005,), (2006,), (2007,)
    )

    # transcript_edits_from_sequence_diff exact equality + truncated/extended prefix fast paths
    def ref_diff(ref_seq, obs_seq, start_offset, ignore_del=False, ignore_ins=False):
        matcher = SequenceMatcher(a=ref_seq, b=obs_seq, autojunk=False)
        out = []
        for tag, i1, i2, j1, j2 in matcher.get_opcodes():
            if tag == "equal":
                continue
            if tag == "delete" and ignore_del and i2 == len(ref_seq) and j2 == len(obs_seq):
                continue
            if tag == "insert" and ignore_ins and i2 == len(ref_seq) and j2 == len(obs_seq):
                continue
            out.append(TranscriptEdit(start_offset + i1, start_offset + i2, obs_seq[j1:j2], None))
        return tuple(out)

    cases = [
        ("ACGTACGTACGT", "ACGTACGTACGT", False, False),
        ("ACGTACGTACGT", "ACGTAC", True, False),
        ("ACGTACGTACGT", "ACGTAC", False, False),
        ("ACGTAC", "ACGTACGTACGT", False, True),
        ("ACGTAC", "ACGTACGTACGT", False, False),
        ("ACGTACGTACGT", "ACGTTC", True, True),
        ("ACGTACGT", "ACGTTCGT", True, True),
    ]
    for ref_seq, obs_seq, ig_del, ig_ins in cases:
        got = transcript_edits_from_sequence_diff(
            ref_seq, obs_seq, 50,
            ignore_terminal_deletions=ig_del,
            ignore_terminal_insertions=ig_ins,
        )
        assert got == ref_diff(ref_seq, obs_seq, 50, ig_del, ig_ins)
