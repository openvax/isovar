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

"""Regression tests for fragment-level phasing and unlinked-allele integrity (#1121, #1122, #1123, #1129)."""

from __future__ import annotations

import pytest

from isovar import assemble_consensus_rna_paths, is_calibrated_rare_allele
from tests.test_antigen_isoforms import reconstruct, target_models
from tests.test_sv_rna import aligned
from tests.test_unified_rna_tiling import _obs


def _set_bases(seq: str, edits: dict[int, str]) -> str:
    chars = list(seq)
    for idx, base in edits.items():
        chars[idx] = base
    return "".join(chars)


# ---------------------------------------------------------------------------
# #1121: Retain per-fragment resolved calls (bases & insertions) through phasing & polishing
# ---------------------------------------------------------------------------


def test_discordant_equal_quality_mates_do_not_emit_unsupported_haplotypes_1121():
    """Equal-Q discordant pairs abstain at both sites and never emit phantom AC/CA paths."""
    pos = [("1", i, "+") for i in range(100, 200)]

    def _read(name: str, bases: str, mate: int = 0):
        return _obs(name, bases + "A" * 98, pos, mate=mate, qualities=[35] * 100)

    reads = [_read(str(i), s) for i, s in enumerate(["AA", "AA", "CC", "CC"])]
    for i in range(2):
        reads += [_read(f"pair{i}", "AC", 64), _read(f"pair{i}", "CA", 128)]
    paths, _ = assemble_consensus_rna_paths(reads, max_error_rate=0.05)
    assert sorted(seq[:2] for seq, _ in paths) == ["AA", "CC"]


def test_discordant_mates_bam_level_no_zero_support_recombinant_isoforms_1121(tmp_path):
    """BAM reproduction on 450-bp T1 at offsets 60 and 110 emits only AA and CC haplotypes."""
    targets, paths = target_models("+")
    s, p = targets[0].reference.sequence, paths[0]
    aa = _set_bases(s, {60: "A", 110: "A"})
    cc = _set_bases(s, {60: "C", 110: "C"})
    ac = _set_bases(s, {60: "A", 110: "C"})
    ca = _set_bases(s, {60: "C", 110: "A"})

    reads = []
    for i in range(2):
        reads += aligned(f"aa{i}", aa, p)
        reads += aligned(f"cc{i}", cc, p)
        reads += aligned(f"pair{i}", ac, p, flag=65)
        reads += aligned(f"pair{i}", ca, p, flag=129)
    for r in reads:
        r.query_qualities = [35] * len(r.query_sequence)

    res = reconstruct(tmp_path, reads, targets[:1], max_error_rate=0.05)
    novel = [x for x in res["isoforms"] if x["origin"] == "observed_assembly"]
    summary = sorted(
        (
            x["sequence"][60] + x["sequence"][110],
            x["unique_fragments"],
            x["exact_compatible_fragments"],
            x["compatible_fragments"],
        )
        for x in novel
    )
    # Only AA and CC are emitted (zero phantom AC/CA isoforms); discordant pairs tie equally
    # between AA and CC (1 edit each) while each true haplotype retains 2 exact unique fragments.
    assert summary == [("AA", 2, 2, 4), ("CC", 2, 2, 4)]


def test_unequal_quality_mates_and_tied_alt_placements_resolve_per_fragment_1121():
    """Higher-Q mate wins per site across R1/R2; equal-Q tied alt placements abstain."""
    pos = [("1", i, "+") for i in range(100, 200)]

    # Unequal-Q mates: R1 has A(Q35)C(Q8), R2 has C(Q8)A(Q35) -> fragment resolves cleanly to AA.
    reads = [
        _obs("cc0", "CC" + "A" * 98, pos, qualities=[35] * 100),
        _obs("cc1", "CC" + "A" * 98, pos, qualities=[35] * 100),
        _obs("aa0", "AA" + "A" * 98, pos, qualities=[35] * 100),
        _obs("pair0", "AC" + "A" * 98, pos, mate=64, qualities=[35, 8] + [35] * 98),
        _obs("pair0", "CA" + "A" * 98, pos, mate=128, qualities=[8, 35] + [35] * 98),
    ]
    paths, _ = assemble_consensus_rna_paths(reads, max_error_rate=0.05)
    assert sorted(seq[:2] for seq, _ in paths) == ["AA", "CC"]

    # Tied alternative placements sharing the same fragment identity abstain rather than emitting AC/CA.
    reads_alt = [
        _obs("aa0", "AA" + "A" * 98, pos, qualities=[35] * 100),
        _obs("aa1", "AA" + "A" * 98, pos, qualities=[35] * 100),
        _obs("cc0", "CC" + "A" * 98, pos, qualities=[35] * 100),
        _obs("cc1", "CC" + "A" * 98, pos, qualities=[35] * 100),
    ]
    for i in range(2):
        p1 = _obs(f"alt{i}", "AC" + "A" * 98, pos, qualities=[35] * 100)
        p2 = _obs(f"alt{i}", "CA" + "A" * 98, pos, qualities=[35] * 100)
        # Distinct keys sharing the exact same fragment identity simulate tied placements.
        p1 = p1.__class__(**{**p1.__dict__, "key": f"a:alt{i}:p1+"})
        p2 = p2.__class__(**{**p2.__dict__, "key": f"a:alt{i}:p2+"})
        reads_alt.extend([p1, p2])
    paths_alt, _ = assemble_consensus_rna_paths(reads_alt, max_error_rate=0.05)
    assert sorted(seq[:2] for seq, _ in paths_alt) == ["AA", "CC"]


def test_discordant_mate_insertions_resolve_per_fragment_1121():
    """Equal-Q discordant insertions (C vs G, or C vs no-ins) abstain; higher-Q insertion wins."""
    base_pos = [("1", i, "+") for i in range(100, 160)]
    ins_pos = base_pos[:30] + [None] + base_pos[30:]
    wt_seq = "A" * 60
    ins_c = "A" * 30 + "C" + "A" * 30
    ins_g = "A" * 30 + "G" + "A" * 30

    # 1. Two pairs each disagreeing C vs G at equal Q35 + 2 WT -> ONLY WT emitted.
    obs_tie = [
        _obs("wt0", wt_seq, base_pos, qualities=[35] * 60),
        _obs("wt1", wt_seq, base_pos, qualities=[35] * 60),
    ]
    for i in range(2):
        obs_tie.append(_obs(f"p{i}", ins_c, ins_pos, mate=64, qualities=[35] * 61))
        obs_tie.append(_obs(f"p{i}", ins_g, ins_pos, mate=128, qualities=[35] * 61))
    paths_tie, _ = assemble_consensus_rna_paths(obs_tie, max_error_rate=0.05)
    assert [s for s, _ in paths_tie] == [wt_seq]

    # 2. Two pairs each disagreeing C (Q35) vs no-ins (Q35) + 2 WT -> ONLY WT emitted.
    obs_ins_vs_wt = [
        _obs("wt0", wt_seq, base_pos, qualities=[35] * 60),
        _obs("wt1", wt_seq, base_pos, qualities=[35] * 60),
    ]
    for i in range(2):
        obs_ins_vs_wt.append(_obs(f"p{i}", ins_c, ins_pos, mate=64, qualities=[35] * 61))
        obs_ins_vs_wt.append(_obs(f"p{i}", wt_seq, base_pos, mate=128, qualities=[35] * 60))
    paths_ins_vs_wt, _ = assemble_consensus_rna_paths(obs_ins_vs_wt, max_error_rate=0.05)
    assert [s for s, _ in paths_ins_vs_wt] == [wt_seq]

    # 3. Unequal-Q mate insertions: C (Q35) beats G (Q8) -> emits WT and ins_c (never ins_g).
    obs_uneq = [
        _obs("wt0", wt_seq, base_pos, qualities=[35] * 60),
        _obs("wt1", wt_seq, base_pos, qualities=[35] * 60),
    ]
    for i in range(2):
        obs_uneq.append(_obs(f"p{i}", ins_c, ins_pos, mate=64, qualities=[35] * 61))
        obs_uneq.append(
            _obs(f"p{i}", ins_g, ins_pos, mate=128, qualities=[35] * 30 + [8] + [35] * 30)
        )
    paths_uneq, _ = assemble_consensus_rna_paths(obs_uneq, max_error_rate=0.05)
    assert sorted(s for s, _ in paths_uneq) == sorted([wt_seq, ins_c])


# ---------------------------------------------------------------------------
# #1122: Second segregating site must not erase a rescued 2/20 Q35 rare allele
# ---------------------------------------------------------------------------


def test_rescued_rare_allele_split_across_second_site_is_preserved_as_unphased_1122():
    """2/20 Q35 allele split across a second site is retained unphased with explicit limitation."""
    pos = [("1", i, "+") for i in range(100, 200)]
    assert is_calibrated_rare_allele(2, 20, 2 * 3.30103)

    # Control: single segregating site -> AA and GA full-length, no unresolved_haplotype_phase.
    ctrl_obs = [
        _obs(str(i), b + "A" * 98, pos, qualities=[35] * 100)
        for i, b in enumerate(["AA"] * 18 + ["GA"] * 2)
    ]
    ctrl_paths, ctrl_notes = assemble_consensus_rna_paths(ctrl_obs, max_error_rate=0.05)
    assert sorted(s[:2] for s, _ in ctrl_paths) == ["AA", "GA"]
    assert "unresolved_haplotype_phase" not in ctrl_notes

    # Variable site 2 splits the 2 G reads into GA and GC -> AA and AC stay full-length,
    # G is retained unphased (never erased, and neither singleton full haplotype GA/GC fabricated).
    split_obs = [
        _obs(str(i), b + "A" * 98, pos, qualities=[35] * 100)
        for i, b in enumerate(["AA"] * 9 + ["AC"] * 9 + ["GA", "GC"])
    ]
    split_paths, split_notes = assemble_consensus_rna_paths(split_obs, max_error_rate=0.05)
    assert "unresolved_haplotype_phase" in split_notes
    full_seqs = sorted(s[:2] for s, p in split_paths if len(s) == 100)
    assert full_seqs == ["AA", "AC"]
    g_partials = [
        (s, p) for s, p in split_paths if ("1", 100, "+") in p and s[p.index(("1", 100, "+"))] == "G"
    ]
    assert len(g_partials) == 1
    assert ("1", 101, "+") not in g_partials[0][1]


def test_rescued_rare_allele_split_across_second_site_bam_level_1122(tmp_path):
    """BAM-level 450-bp T1 check at offsets 60 & 110 preserves G unphased and records exact support."""
    targets, paths = target_models("+")
    s, p = targets[0].reference.sequence, paths[0]
    aa = _set_bases(s, {60: "A", 110: "A"})
    ac = _set_bases(s, {60: "A", 110: "C"})
    ga = _set_bases(s, {60: "G", 110: "A"})
    gc = _set_bases(s, {60: "G", 110: "C"})

    # Use a reference matching AA so AA is the annotated background.
    ref_aa = targets[0].reference.__class__(
        "T1", "test", "test:1", "1", "+", targets[0].reference.exons, aa, 30, len(aa) - 30
    )
    target_aa = [targets[0].__class__("G", "CTA", ref_aa)]

    def _make_reads(seq_list):
        out = []
        for idx, seq in enumerate(seq_list):
            for r in aligned(f"r{idx}", seq, p):
                r.query_qualities = [35] * len(r.query_sequence)
                out.append(r)
        return out

    # Control: 18 AA + 2 GA -> both full-length with 18 and 2 exact fragments.
    ctrl = reconstruct(
        tmp_path / "ctrl", _make_reads([aa] * 18 + [ga] * 2), target_aa, max_error_rate=0.05
    )
    ctrl_by_b = {r["sequence"][60] + r["sequence"][110]: r for r in ctrl["isoforms"]}
    assert set(ctrl_by_b) == {"AA", "GA"}
    assert ctrl_by_b["AA"]["exact_compatible_fragments"] == 18
    assert ctrl_by_b["GA"]["exact_compatible_fragments"] == 2
    assert "unresolved_haplotype_phase" not in ctrl["discovery"]["limitations"]

    # Split: 9 AA + 9 AC + 1 GA + 1 GC -> AA & AC full-length (neither GA nor GC full-length),
    # G retained as an unphased 110-bp partial supported exactly by BOTH GA and GC reads!
    split = reconstruct(
        tmp_path / "split",
        _make_reads([aa] * 9 + [ac] * 9 + [ga, gc]),
        target_aa,
        max_error_rate=0.05,
    )
    assert "unresolved_haplotype_phase" in split["discovery"]["limitations"]
    full_by_b = {r["sequence"][60] + r["sequence"][110]: r for r in split["isoforms"]}
    assert set(full_by_b) == {"AA", "AC"}
    assert full_by_b["AA"]["exact_compatible_fragments"] == 9
    assert full_by_b["AC"]["exact_compatible_fragments"] == 9
    assert full_by_b["AA"]["error_tolerant_compatible_fragments"] == 1
    assert full_by_b["AC"]["error_tolerant_compatible_fragments"] == 1

    g_partials = [
        row
        for row in split["partial_sequences"]
        if len(row["sequence"]) == 110 and row["sequence"][60] == "G"
    ]
    assert len(g_partials) == 1
    gp = g_partials[0]
    assert gp["compatible_models"] == []
    assert gp["supporting_fragments"] == 2
    assert gp["coverage"] == [2] * 110
    assert gp["sequence_status"] == "whole_path_observed"
    assert len(gp["whole_path_segments"]) == 2


# ---------------------------------------------------------------------------
# #1123: Shared 5' stem must not clone an unlinked SNP onto both splice branches
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("strand", ["+", "-"])
def test_shared_extending_stem_snp_does_not_clone_onto_both_splice_branches_1123(tmp_path, strand):
    """Extending 5' shared stem carrying an unlinked SNP stays partial; neither branch clones it."""
    targets, pos = target_models(strand)
    s = targets[0].reference.sequence
    orig_base = s[60]
    alt_base = "A" if orig_base != "A" else "C"
    alt_stem = s[:60] + alt_base + s[61:150]

    reads = []
    for i in range(3):
        reads += aligned(f"alt{i}", alt_stem, pos[0][:150])
        reads += aligned(f"ref{i}", s[:150], pos[0][:150])
        for j in (0, 1):
            reads += aligned(f"arm{j}_{i}", targets[j].reference.sequence[100:], pos[j][100:])

    res = reconstruct(tmp_path / f"extend_{strand}", reads, targets, max_error_rate=0.05)
    # Zero novel full-length A-bearing isoforms cloned onto T1 or T2!
    novel_full = [x for x in res["isoforms"] if x["origin"] == "observed_assembly"]
    assert novel_full == []
    assert "unresolved_haplotype_phase" in res["discovery"]["limitations"]

    # Shared ref stem remains available for full coverage of both reference isoforms.
    by_tx = {r["annotated_transcript_ids"][0]: r for r in res["isoforms"]}
    for tx in ("T1", "T2"):
        assert by_tx[tx]["sequence_status"] == "fully_covered_hypothesis"
        assert all(c >= 3 for c in by_tx[tx]["coverage"])
        assert by_tx[tx]["compatible_fragments"] == 6

    # Unlinked variant stem is preserved honestly as an unphased partial sequence.
    alt_partials = [p for p in res["partial_sequences"] if p["sequence"] == alt_stem]
    assert len(alt_partials) == 1
    assert alt_partials[0]["compatible_models"] == []
    assert alt_partials[0]["unique_fragments"] == 3
    assert alt_partials[0]["compatible_fragments"] == 3


@pytest.mark.parametrize("strand", ["+", "-"])
def test_shared_contained_stem_and_linked_positive_controls_1123(tmp_path, strand):
    """Contained stem stays partial; reads linking SNP to T1 assemble ONLY T1+SNP (never T2+SNP)."""
    targets, pos = target_models(strand)
    s0 = targets[0].reference.sequence
    s1 = targets[1].reference.sequence
    orig_base = s0[60]
    alt_base = "A" if orig_base != "A" else "C"
    alt_stem = s0[:60] + alt_base + s0[61:150]
    t1_alt_full = s0[:60] + alt_base + s0[61:]

    # 1. Contained stem control (full-length WT T1/T2 reads + short SNP stem): no full-length novel isoform.
    contained_reads = []
    for i in range(3):
        contained_reads += aligned(f"t1_{i}", s0, pos[0])
        contained_reads += aligned(f"t2_{i}", s1, pos[1])
        contained_reads += aligned(f"alt{i}", alt_stem, pos[0][:150])
        contained_reads += aligned(f"ref{i}", s0[:150], pos[0][:150])
    res_contained = reconstruct(
        tmp_path / f"contained_{strand}", contained_reads, targets, max_error_rate=0.05
    )
    assert [x for x in res_contained["isoforms"] if x["origin"] == "observed_assembly"] == []
    assert any(p["sequence"] == alt_stem for p in res_contained["partial_sequences"])

    # 2. Positive control (single-read linkage): 2 reads span pos 60 (alt) + T1's exon-1/exon-2 junction.
    linked_reads = []
    for i in range(3):
        linked_reads += aligned(f"alt{i}", alt_stem, pos[0][:150])
        linked_reads += aligned(f"ref{i}", s0[:150], pos[0][:150])
        for j in (0, 1):
            linked_reads += aligned(f"arm{j}_{i}", targets[j].reference.sequence[100:], pos[j][100:])
    for i in range(2):
        linked_reads += aligned(f"link_t1_{i}", t1_alt_full[:260], pos[0][:260])

    res_linked = reconstruct(
        tmp_path / f"linked_{strand}", linked_reads, targets, max_error_rate=0.05
    )
    novel_linked = [x for x in res_linked["isoforms"] if x["origin"] == "observed_assembly"]
    assert len(novel_linked) == 1
    assert novel_linked[0]["sequence"] == t1_alt_full
    # 2 linking reads + 3 alt stem reads are unique to T1+SNP (since T2+SNP is never fabricated).
    assert novel_linked[0]["unique_fragments"] == 5
    assert novel_linked[0]["compatible_fragments"] == 8  # 2 link + 3 alt stem + 3 arm0
    # T2+SNP (length 360) must NEVER be fabricated.
    assert not any(len(x["sequence"]) == len(s1) and x["origin"] == "observed_assembly" for x in res_linked["isoforms"])

    # 3. Positive control (paired-end mate linkage): R1 carries SNP in stem, R2 spans T1 junction.
    mate_reads = []
    for i in range(3):
        mate_reads += aligned(f"alt{i}", alt_stem, pos[0][:150])
        mate_reads += aligned(f"ref{i}", s0[:150], pos[0][:150])
        for j in (0, 1):
            mate_reads += aligned(f"arm{j}_{i}", targets[j].reference.sequence[100:], pos[j][100:])
    for i in range(2):
        mate_reads += aligned(f"mate_link_{i}", alt_stem, pos[0][:150], flag=65)
        mate_reads += aligned(f"mate_link_{i}", s0[100:], pos[0][100:], flag=129)

    res_mate = reconstruct(
        tmp_path / f"mate_linked_{strand}", mate_reads, targets, max_error_rate=0.05
    )
    novel_mate = [x for x in res_mate["isoforms"] if x["origin"] == "observed_assembly"]
    assert len(novel_mate) == 1
    assert novel_mate[0]["sequence"] == t1_alt_full
    assert not any(len(x["sequence"]) == len(s1) and x["origin"] == "observed_assembly" for x in res_mate["isoforms"])


# ---------------------------------------------------------------------------
# #1129: Singleton full signatures must not collapse mutually exclusive pairs into AA/CC
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("asymmetric_qual", [False, True])
def test_singleton_full_signatures_preserve_supported_pairs_and_never_fabricate_contradicted_pair_1129(
    asymmetric_qual,
):
    """['ACA', 'ACC', 'CAA', 'CAC'] preserves AC and CA pairs and never emits AA or CC at sites 0..1."""
    pos = [("1", i, "+") for i in range(100, 200)]
    calls = ["ACA", "ACC", "CAA", "CAC"]
    obs = []
    for i, b in enumerate(calls):
        seq = b + "A" * 97
        if asymmetric_qual:
            quals = [35 if ch == "A" else 8 for ch in b] + [35] * 97
        else:
            quals = [35] * 100
        obs.append(_obs(str(i), seq, pos, qualities=quals))

    paths, notes = assemble_consensus_rna_paths(obs, max_error_rate=0.05)
    assert "unresolved_haplotype_phase" in notes

    # Collect all emitted base pairs spanning genomic positions 100 and 101.
    pairs_01 = set()
    for seq, p in paths:
        pos_map = {coord: seq[idx] for idx, coord in enumerate(p) if coord is not None}
        if ("1", 100, "+") in pos_map and ("1", 101, "+") in pos_map:
            pairs_01.add(pos_map[("1", 100, "+")] + pos_map[("1", 101, "+")])
    assert pairs_01 == {"AC", "CA"}

    # Site 2 supported alleles A and C (at genomic position 102) are also preserved cleanly.
    alleles_2 = set()
    for seq, p in paths:
        pos_map = {coord: seq[idx] for idx, coord in enumerate(p) if coord is not None}
        if ("1", 102, "+") in pos_map:
            alleles_2.add(pos_map[("1", 102, "+")])
    assert alleles_2 == {"A", "C"}

    # Exact mode (max_error_rate=0.0) still preserves all four input sequences verbatim.
    exact_paths, exact_notes = assemble_consensus_rna_paths(obs, max_error_rate=0.0)
    assert sorted(s[:3] for s, _ in exact_paths) == sorted(calls)
    assert "unresolved_haplotype_phase" not in exact_notes
