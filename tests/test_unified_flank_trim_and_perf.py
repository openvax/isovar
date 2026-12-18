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

"""Regression tests for unified Mott/column flank trimming, deep-locus speedups, and varcode 14.9 SV integration."""

from collections import defaultdict
from pathlib import Path
import pickle
import pytest
from varcode import Variant
from varcode.structural_variant import StructuralVariant

from isovar import run_isovar
from isovar.allele_read import AlleleRead
from isovar.allele_read_helpers import (
    _mott_covers_variant,
    _mott_usable_interval,
    trim_low_quality_flanks,
)
from isovar.assembly import _precompute_observation_group_masks, greedy_merge_helper
from isovar.protein_sequence import ProteinSequence
from isovar.read_identity import observation_groups
from isovar.variant_sequence import VariantSequence

from .genomes_for_testing import grch38
from .test_protein_sequences import _reads, _translation_with_reads


# ---------------------------------------------------------------------------
# 1. Real-data COLO829 EPHB4 p.P346L (LLESGGREDLTY) Q=2 B-tail recovery
# ---------------------------------------------------------------------------


def test_colo829_ephb4_illumina_recovers_full_49aa_biognosys_ms_peptide():
    """Real COLO829 SRR8615617 EPHB4 p.P346L recovers full 49-aa protein containing LLESGGREDLTY.

    Previously 22/77 alt reads carrying Illumina HiSeq 3'-end Q=2 B-tails across
    the variant base bypassed trim_low_quality_flanks() untrimmed, inflating
    6-aa stub support and dragging the 49-aa consensus below the 0.85 balanced
    budget (truncating 3 aa short of LLESGGREDLTY).
    """
    bam_path = Path(__file__).parent / "data" / "colo829_whole_run" / "SRR8615617.all_sites.grch38.bam"
    variant = Variant("7", 100819817, "G", "A", grch38)

    results = run_isovar([variant], str(bam_path), nc_orf_catalog=None)
    assert len(results) == 1
    res = results[0]
    # Raw ReadEvidence alt counts are never altered by flank trimming.
    assert res.num_alt_reads >= 77
    assert res.top_protein_sequence is not None
    protein = res.top_protein_sequence
    assert protein.amino_acids == "TPPSAPRSVVSRLNGSSLHLEWSALLESGGREDLTYALRCRECRPGGSC"
    assert "LLESGGREDLTY" in protein.amino_acids
    assert len(protein.amino_acids) == 49
    assert protein.num_supporting_fragments >= 55


# ---------------------------------------------------------------------------
# 2. Unified Mott inward B-tail trim & Dorado RNA004 systematic low-Q columns
# ---------------------------------------------------------------------------


def test_mott_inward_trim_and_variant_coverage_semantics():
    """Mott inward trimming strips terminal Q=2 B-tails while sparing interior dips."""
    # Classic Illumina 3' Q=2 B-tail covering the variant at offset 10
    btail_quals = (35,) * 6 + (2,) * 15
    ml, mr = _mott_usable_interval(btail_quals, 10)
    assert (ml, mr) == (0, 6)
    assert not _mott_covers_variant(ml, mr, plen=10, alen=1)

    # Isolated interior Q=6 dip recovers immediately -> untouched by Mott inward trim
    dip_quals = (30,) * 10 + (6,) + (30,) * 10
    ml_dip, mr_dip = _mott_usable_interval(dip_quals, 10)
    assert (ml_dip, mr_dip) == (0, 21)
    assert _mott_covers_variant(ml_dip, mr_dip, plen=10, alen=1)

    # Deletion junction (alen == 0): covered if at least one adjacent base survives
    del_quals_clean_left = (30,) * 10 + (2,) * 10
    ml_d, mr_d = _mott_usable_interval(del_quals_clean_left, 10)
    assert (ml_d, mr_d) == (0, 10)
    assert _mott_covers_variant(ml_d, mr_d, plen=10, alen=0)

    del_quals_eaten = (30,) * 5 + (2,) * 15
    ml_e, mr_e = _mott_usable_interval(del_quals_eaten, 10)
    assert (ml_e, mr_e) == (0, 5)
    assert not _mott_covers_variant(ml_e, mr_e, plen=10, alen=0)


def test_btail_exclusion_and_isolated_low_q_allele_flank_trimming():
    """Dead Q=2 B-tail reads are excluded when clean reads exist, while isolated low-Q alleles trim flanks normally."""
    prefix = "ACGTACGTAC"  # 10 bp, genomic [100, 110)
    allele = "A"           # 1 bp, genomic [110, 111)
    suffix = "TTGGCCAATTGGCCAA"  # 16 bp, genomic [111, 127)
    blocks = ((0, 27, 100, 127),)

    clean = [
        AlleleRead(
            prefix=prefix,
            allele=allele,
            suffix=suffix,
            name=f"clean_{i}",
            reference_blocks=blocks,
            quality_scores=(35,) * 27,
        )
        for i in range(4)
    ]
    # Read whose variant allele itself sits inside a 3' Illumina Q=2 B-tail -> excluded from assembly
    bad_suffix = suffix[:6] + "T" + suffix[7:]
    btail_err = AlleleRead(
        prefix=prefix,
        allele=allele,
        suffix=bad_suffix,
        name="btail_err",
        reference_blocks=blocks,
        quality_scores=(35,) * 6 + (2,) * 21,
    )
    # Read with isolated Q=7 allele surrounded by Q=35 flanks + a trailing Q=2 tail -> keeps clean flanks!
    iso_quals = (35,) * 10 + (7,) + (35,) * 6 + (2,) * 10
    iso_read = AlleleRead(
        prefix=prefix,
        allele=allele,
        suffix=bad_suffix,
        name="iso_low_allele",
        reference_blocks=blocks,
        quality_scores=iso_quals,
    )

    out = trim_low_quality_flanks(clean + [btail_err, iso_read], min_flank_base_quality=10)
    assert len(out) == 5
    assert [r.name for r in out] == ["clean_0", "clean_1", "clean_2", "clean_3", "iso_low_allele"]
    assert out[-1].prefix == prefix
    assert out[-1].suffix == suffix[:6]
    assert out[-1].reference_blocks == ((0, 17, 100, 117),)

    # When EVERY read at a locus sits inside a low-Q B-tail, never empty the locus.
    only_btail = trim_low_quality_flanks([btail_err], min_flank_base_quality=10)
    assert len(only_btail) == 1 and only_btail[0] is btail_err


def test_systematic_site_specific_low_q_column_protects_modified_base_dips():
    """Dorado RNA004-style isolated m6A/pseudouridine Q5-Q9 column is stepped over when >=3 fragments agree."""
    prefix = "ACGTACGTACGT"  # 12 bp, [100, 112)
    allele = "G"             # 1 bp, [112, 113)
    suffix = "TTGGCCAATTGG"  # 12 bp, [113, 125)
    blocks = ((0, 25, 100, 125),)

    # 4 independent fragments all dip to Q=6 at exact genomic coordinate 117 (suffix[4] == 'C')
    mod_quals = [28] * 25
    mod_quals[12 + 1 + 4] = 6  # isolated single dip (far below 7-dip oscillation threshold!)
    rna004_reads = [
        AlleleRead(
            prefix=prefix,
            allele=allele,
            suffix=suffix,
            name=f"rna004_{i}",
            reference_blocks=blocks,
            quality_scores=tuple(mod_quals),
        )
        for i in range(4)
    ]
    out = trim_low_quality_flanks(rna004_reads, min_flank_base_quality=10)
    assert all(r is orig for r, orig in zip(out, rna004_reads))

    # Contrast: stochastic single-read Q=6 mismatch at coordinate 117 is STILL trimmed!
    stochastic_reads = [
        AlleleRead(
            prefix=prefix,
            allele=allele,
            suffix=suffix,
            name=f"hq_{i}",
            reference_blocks=blocks,
            quality_scores=(35,) * 25,
        )
        for i in range(3)
    ]
    bad_suffix = suffix[:4] + "A" + suffix[5:]
    err_quals = [35] * 25
    err_quals[12 + 1 + 4] = 6
    stochastic_reads.append(
        AlleleRead(
            prefix=prefix,
            allele=allele,
            suffix=bad_suffix,
            name="err_1",
            reference_blocks=blocks,
            quality_scores=tuple(err_quals),
        )
    )
    out_stoch = trim_low_quality_flanks(stochastic_reads, min_flank_base_quality=10)
    assert out_stoch[-1].suffix == suffix[:4]


# ---------------------------------------------------------------------------
# 3. Deep-locus optimization correctness & invariance tests
# ---------------------------------------------------------------------------


def _naive_aligned_positions(vs: VariantSequence):
    """Independent reference oracle for VariantSequence.aligned_positions()."""
    placements = defaultdict(set)
    seq_len = len(vs)
    prefix_len = len(vs.prefix)
    for read in vs.reads:
        shift = prefix_len - len(read.prefix)
        previous_end = None
        for q0, q1, g0, _ in read.reference_blocks:
            start = q0 if previous_end is None else previous_end
            lo = max(start, -shift)
            hi = min(q1, seq_len - shift)
            for query in range(lo, hi):
                placements[shift + query].add(g0 + query - q0 if query >= q0 else None)
            previous_end = q1
    return tuple(
        tuple(sorted(placements[o], key=lambda g: (g is None, g))) if o in placements else ()
        for o in range(seq_len)
    )


def test_aligned_positions_fast_delta_merge_matches_naive_oracle():
    """Fast delta-span aligned_positions matches naive per-base oracle across spliced, inserted, and conflicting blocks."""
    # Case A: many overlapping reads sharing exon deltas + spliced intron
    r1 = AlleleRead("ACGTAC", "G", "TTGGCCAA", name="r1", reference_blocks=((0, 7, 100, 107), (7, 15, 500, 508)))
    r2 = AlleleRead("GTAC", "G", "TTGGCC", name="r2", reference_blocks=((0, 5, 102, 107), (5, 11, 500, 506)))
    r3 = AlleleRead("AC", "G", "TTGGCCAA", name="r3", reference_blocks=((0, 3, 104, 107), (3, 11, 500, 508)))
    vs_spliced = VariantSequence("ACGTAC", "G", "TTGGCCAA", reads={r1, r2, r3})
    assert vs_spliced.aligned_positions() == _naive_aligned_positions(vs_spliced)

    # Case B: insertion gap (None placement) + conflicting second read placement at same offsets
    r_ins = AlleleRead("ACGT", "GTT", "AACC", name="ri", reference_blocks=((0, 5, 200, 205), (7, 11, 205, 209)))
    r_conflict = AlleleRead("ACGT", "GTT", "AACC", name="rc", reference_blocks=((0, 11, 200, 211),))
    vs_conflict = VariantSequence("ACGT", "GTT", "AACC", reads={r_ins, r_conflict})
    assert vs_conflict.aligned_positions() == _naive_aligned_positions(vs_conflict)
    assert vs_conflict.aligned_positions()[5] == (205, None)

    # Case C: unaligned reads (empty reference_blocks)
    r_unaligned = AlleleRead("ACGT", "G", "TTAA", name="ru")
    vs_unaligned = VariantSequence("ACGT", "G", "TTAA", reads={r_unaligned})
    assert vs_unaligned.aligned_positions() == _naive_aligned_positions(vs_unaligned)


def test_protein_sequence_cache_isolation_value_identity_and_pickle():
    """ProteinSequence support caching preserves value identity, pickle round-trip, and set isolation."""
    # Cloned reads with distinct object identity but identical SAM segment/fragment identity
    r_a = AlleleRead(
        "ACGT", "A", "TTGG", name="frag1",
        source_alignments=((("rg1", "frag1", 0x40), ("1", 100, "9M")),),
        compatible_transcript_ids=frozenset({"T1"}),
    )
    r_b = r_a.with_compatible_transcript_ids(frozenset({"T2"}))
    r_r2 = AlleleRead(
        "ACGT", "A", "TTGG", name="frag1",
        source_alignments=((("rg1", "frag1", 0x80), ("1", 100, "9M")),),
        compatible_transcript_ids=frozenset({"T2"}),
    )
    t1 = _translation_with_reads("MAAA", [r_a], "ATGAAAGCC")
    t2 = _translation_with_reads("MAAA", [r_b, r_r2], "ATGAAAGCC")
    p1 = ProteinSequence.from_translations([t1, t2])
    p2 = ProteinSequence.from_translations([t1, t2])

    # Private cache slots must not leak into _fields or alter equality/repr
    assert not any(f.startswith("_") for f in ProteinSequence._fields)
    assert p1.num_supporting_fragments == 1
    assert p1.num_supporting_reads == 2
    assert p1 == p2

    # Mutating returned supporting_reads set must never corrupt internal cache
    returned = p1.supporting_reads
    returned.clear()
    assert len(p1.supporting_reads) == 2
    assert p1.num_supporting_fragments == 1
    assert p1.num_supporting_reads == 2

    # Legacy reads without source_alignments work identically
    legacy_t = _translation_with_reads("MAAA", _reads("L", 4, source_read_count=2), "ATGAAAGCC")
    p_legacy = ProteinSequence.from_translations([legacy_t])
    assert p_legacy.num_supporting_fragments == 4
    assert p_legacy.num_supporting_reads == 8

    # Pickle round-trip works cleanly
    unpickled = pickle.loads(pickle.dumps(p_legacy))
    assert unpickled.num_supporting_fragments == 4
    assert unpickled.num_supporting_reads == 8


def test_greedy_merge_bitmask_scoring_matches_exact_observation_groups():
    """Precomputed bitmask scoring in greedy_merge_helper matches observation_groups with and without merged mates."""
    # Merged pair + retained single-mate view sharing segment key ("rg", "f1", 0x40)
    sa_r1 = (("rg", "f1", 0x40), ("1", 100, "10M"))
    sa_r2 = (("rg", "f1", 0x80), ("1", 100, "10M"))
    r_merged = AlleleRead("ACGTAC", "G", "TTGG", name="f1", source_alignments=(sa_r1, sa_r2))
    r_single = AlleleRead("ACGT", "G", "TTGGCC", name="f1", source_alignments=(sa_r1,))
    r_other = AlleleRead("ACGTAC", "G", "TTGGCC", name="f2", source_alignments=((("rg", "f2", 0x40), ("1", 100, "12M")),))

    vs1 = VariantSequence("ACGTAC", "G", "TTGG", reads={r_merged})
    vs2 = VariantSequence("ACGT", "G", "TTGGCC", reads={r_single})
    vs3 = VariantSequence("ACGTAC", "G", "TTGGCC", reads={r_other})

    masks, needs_exact = _precompute_observation_group_masks([vs1, vs2, vs3])
    assert needs_exact == [True, True, False]
    assert (masks[0] | masks[2]).bit_count() == len(observation_groups(vs1.reads | vs3.reads))
    merged, did_merge = greedy_merge_helper([vs1, vs2, vs3], min_overlap_size=5)
    assert did_merge is True
    assert any(s.sequence == "ACGTACGTTGGCC" for s in merged)


# ---------------------------------------------------------------------------
# 4. varcode>=14.9.0 native INFO/CT, INFO/STRANDS, and sequence-resolved <INS>
# ---------------------------------------------------------------------------


def test_varcode_14_9_native_ct_strands_and_ins_integration(tmp_path, monkeypatch):
    """varcode>=14.9.0 populates oriented Breakend.keeps from CT/STRANDS and coding effects on <INS>."""
    import varcode
    from packaging.version import Version
    from tests.test_sv_integration import (
        EXPECTED_CHIMERIC_AA,
        _make_fake_genome,
        _write_chimeric_bam,
    )
    from isovar.sv_rna_reconciliation import hypotheses_from_varcode
    from isovar.sv_source_preparation import resolve_sv_adjacencies

    if Version(varcode.__version__) < Version("14.9.0"):
        pytest.skip("Requires varcode>=14.9.0")

    genome = _make_fake_genome()
    # Delly CT=3to5 and Sniffles STRANDS=+- natively populate Breakend.keeps in varcode 14.9+
    sv_ct = StructuralVariant(
        "1", 1030, "BND", end=1030, mate_contig="2", mate_start=2001,
        ref="T", alt="<TRA>", info={"connection_type": "3to5"}, genome=genome,
    )
    sv_strands = StructuralVariant(
        "1", 1030, "BND", end=1030, mate_contig="2", mate_start=2001,
        ref="T", alt="<TRA>", info={"strands": "+-"}, genome=genome,
    )
    for sv in (sv_ct, sv_strands):
        assert sv.junctions
        assert all(
            (first.keeps, second.keeps) == ("left", "right")
            for first, second in sv.junctions
        )
        geom = resolve_sv_adjacencies(sv)
        assert geom.is_actionable
        assert "unoriented_breakend_all_orientations_evaluated" not in geom.limitations

    # End-to-end reconstruction through run_isovar() recovers the exact chimeric protein cleanly
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [])
    bam = _write_chimeric_bam(tmp_path)
    results = run_isovar(variants=[sv_ct, sv_strands], alignment_file=str(bam), nc_orf_catalog=None)
    assert len(results) == 2
    for res in results:
        assert res.top_protein_sequence is not None
        assert res.top_protein_sequence.amino_acids == EXPECTED_CHIMERIC_AA
        assert "unoriented_breakend_all_orientations_evaluated" not in res.sv_rna_result["limitations"]

    # Real GRCh38 check: varcode 14.9+ sequence-resolved <INS> yields coding effect via effects()
    monkeypatch.undo()
    real_ins = StructuralVariant(
        "13", 110634738, "INS", end=110634738, ref="C", alt="<INS>",
        alt_assembly="GCT", genome=grch38,
    )
    ins_effects = real_ins.effects()
    assert any(getattr(e, "mutant_protein_sequence", None) is not None for e in ins_effects)
    # Real GRCh38 check: Delly CT=3to5 translocation produces hypotheses without crashing
    real_tra = StructuralVariant(
        "13", 110634738, "BND", end=110634738, mate_contig="7", mate_start=100819817,
        ref="C", alt="<TRA>", info={"connection_type": "3to5"}, genome=grch38,
    )
    assert real_tra.junctions[0][0].keeps == "left"
    assert real_tra.junctions[0][1].keeps == "right"
    tra_hyps = hypotheses_from_varcode(real_tra.effects())
    assert isinstance(tra_hyps, list)


def test_systematic_columns_count_each_fragment_once_per_base_and_position():
    from isovar.allele_read_helpers import _systematic_low_quality_columns

    def observation(name, base="G", quality=5):
        return AlleleRead("A", base, "C", name, reference_blocks=((0, 3, 12, 15),),
                          quality_scores=(30, quality, 30))

    first = observation("first")
    second = observation("second")
    third = observation("third", quality=30)
    fourth = observation("fourth", quality=30)
    reads = [first, second, first, third, fourth]
    assert _systematic_low_quality_columns(reads, 10) == {13: "G"}
    # A second placement of the first fragment can cast a distinct base
    # vote but cannot add another fragment to the denominator.
    assert _systematic_low_quality_columns(reads + [observation("first", "A")], 10) == {13: "G"}
    assert _systematic_low_quality_columns(reads + [observation("fifth", quality=30)], 10) == {}
    assert _systematic_low_quality_columns([first, first, second], 10) == {}
