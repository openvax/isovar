"""Shared initiation model on independent, observed RNA paths (#907)."""

import csv
from dataclasses import replace
from io import StringIO
from pathlib import Path

import pysam
import pytest
try:
    from orfdata.translation_initiation import (
        SiteScore,
        StartEvidence,
        TranscriptInput,
        predict_start_sites,
    )
except ImportError:
    from orfdata.models import (
        SiteScore,
        StartEvidence,
        TranscriptInput,
        assess_initiation as predict_start_sites,
    )
from pyensembl import cached_release
from varcode import Variant, transcript_product

from isovar import (
    ReadCollector, assess_rna_initiation, assess_sv_rna_paths, reconstruct_variant_rna_paths,
    variant_rna_path_input_from_dict, write_rna_initiation_tsv,
)
from isovar.rna_path_geometry import position_runs
from isovar.sv_rna_reconciliation import product_positions
from tests.test_sv_rna import kinnex_sv3
from tests.test_variant_rna_paths import bam_file, inputs


def test_kinnex_splice_path_keeps_global_leader_separate_from_sv3_products(tmp_path):
    name = "SMAFI23EHXSO.sv3-splice.bam"
    result = kinnex_sv3(tmp_path, False, name, 19034)
    subset = Path(__file__).parent / "data" / "colo829_whole_run" / name
    with pysam.AlignmentFile(str(subset), index_filename=str(tmp_path / "subset.bai")) as bam:
        assessment = assess_sv_rna_paths(result, bam, [], read_collector=ReadCollector(soft_clips="raw"))

    window = "TTTGCCCTGTTGTCAGGCCTATAGTAGAACTTCTTTTGGAGTTGCTTCTTATGGA"
    for path in assessment["paths"]:
        r = assess_rna_initiation(path)
        start = path["sequence"].index(window)
        interval = start, start + len(window)
        ranked = list(r.ranked_candidates(interval))
        assert len(ranked) == 10
        assert [(s.codon, s.aa_length) for s in ranked[:2]] == [("ATG", 37), ("ATG", 162)]
        lead = r.selection.leading_initiation
        assert lead.uncertain_access and r.assessment.candidate_at(lead.primary_offset).stop_offset < start
        assert r.selection.frame_preserving.best_offset is None
        rows = [row for row in r.evidence(interval) if row["candidate"].is_aug]
        assert rows[0]["codon_fragments"] == rows[1]["codon_fragments"]
        assert [len(row["through_stop_fragments"]) for row in rows] == [4, 3]
        for row in rows:
            assert not row["translation_observed"] and not row["initiation_observed"]
            assert row["junctions"][-1]["with_start"] == row["codon_fragments"]
            assert all(not j["with_start"] and not j["crosses"] for j in row["junctions"][:-1])

    stream = StringIO()
    write_rna_initiation_tsv([dict(event_id=result["event_id"], source_id=result["source"], view_id="splice",
                                   status=result["status"], reconstruction=result, assessment=assessment)],
                             stream, ranked=True)
    table = list(csv.DictReader(StringIO(stream.getvalue()), delimiter="\t"))
    assert len(table) == sum(len(assess_rna_initiation(p).assessment.candidates) for p in assessment["paths"])
    assert len({row["path_id"] for row in table}) == 2
    leads = [row for row in table if row["start"] == row["leading_start"]]
    assert len(leads) == 2 and all(not row["coding_window_indices"] for row in leads)
    assert all(row["access_uncertain"] == "True" for row in table)


def test_supported_leaders_change_the_competition_but_shared_reads_do_not():
    common = "GCCACCATGAAATAA"
    leaders = ["GCCACCATGGGCTAA", "GCCACCCCGGGCTAA"]
    results = []
    for i, leader in enumerate(leaders):
        seq = leader + common
        boundary = len(leader)
        matches = [dict(fragment_id=["rg", str(i)], mate=1, path_interval=[0, len(seq)]),
                   dict(fragment_id=["rg", "common"], mate=1, path_interval=[boundary, len(seq)])]
        join = dict(junction_index=0, relation="first_exon", query_interval=(boundary, boundary),
                    exact_sequence_support=dict(interval=(boundary - 2, boundary + 2),
                                                complete_fragments=[["rg", str(i)]]))
        path = dict(sequence=seq, path_id=str(i), exact_matches=matches, junctions=[join])
        tx = TranscriptInput(seq, cds_start=boundary + 6, cds_end=len(seq), five_prime_complete=True,
                             three_prime_complete=True)
        r = assess_rna_initiation(path, transcript=tx)
        assert r.assessment == predict_start_sites(replace(tx, junction_offsets=(boundary,)))
        coding = next(s for s in r.evidence() if s["start"] == boundary + 6)
        assert len(coding["codon_fragments"]) == 2
        assert coding["junctions"][0]["with_start"] == [("rg", str(i))]
        assert not coding["junctions"][0]["crosses"]
        assert not list(r.ranked_candidates((boundary, boundary)))
        results.append(r)
    assert results[0].assessment.candidate_at(6).orf_class == "upstream"
    assert results[1].assessment.candidate_at(6) is None


def test_clipped_path_with_start_specific_assay_and_incomplete_stop():
    seq = "GCCACCACGTCCATGAAAAT"
    site = StartEvidence(6, "initiation_footprint", codon="ACG", assay="QTI-seq", source="tumor")
    tx = TranscriptInput(seq, five_prime_complete=False, three_prime_complete=False, evidence=(site,))
    path = dict(path_id="clipped", sequence=seq, exact_matches=[])
    r = assess_rna_initiation(path, transcript=tx)
    assert r.selection.leading_initiation.primary_offset == 6
    assert r.assessment.candidate_at(6).support == (site,)
    assert next(r.evidence())["through_stop_fragments"] is None
    assert not list(r.ranked_candidates((18, 20)))
    assert not list(r.ranked_candidates((18, 18)))
    with pytest.raises(ValueError, match="entire observed"):
        assess_rna_initiation(path, transcript=TranscriptInput("CCC" + seq))
    with pytest.raises(ValueError, match="outside"):
        list(r.ranked_candidates((-1, 7)))
    with pytest.raises(ValueError, match="reference competitor"):
        assess_rna_initiation(dict(path, origin="reference_model"))


def test_path_budget_and_genetic_code_are_explicit():
    path = dict(path_id="mt", sequence="ATGTGATAA", exact_matches=[])
    tx = TranscriptInput(path["sequence"], translation_table=2)
    r = assess_rna_initiation(path, transcript=tx, max_bases=9)
    assert r.assessment == predict_start_sites(tx)
    assert next(r.evidence())["stop"] == 6
    limited = assess_rna_initiation(path, max_bases=8)
    assert limited.selection is None and limited.status == "path_base_limit"
    assert list(limited.evidence()) == []
    with pytest.raises(ValueError, match="genetic codes"):
        assess_rna_initiation(dict(path, coding=[{"translation_table": 1}]), transcript=tx)


def test_exact_match_retention_is_bounded_for_literal_paths(tmp_path):
    data, sequence = inputs()
    original = bam_file(tmp_path / "input.bam", sequence)
    def paths(limit):
        with pysam.AlignmentFile(original) as bam:
            return reconstruct_variant_rna_paths(
                bam, **variant_rna_path_input_from_dict(data), source="original", min_overlap=12,
                min_anchor_bases=12, flank=100, max_path_matches=limit)["paths"]

    original_paths = paths(0)
    retained = paths(100)
    limited = paths(1)
    for before, after, overflow in zip(original_paths, retained, limited, strict=True):
        assert "exact_matches" not in before
        assert before["coverage"] == after["coverage"] == overflow["coverage"]
        assert overflow["path_match_limit_reached"] and "exact_matches" not in overflow
        with pytest.raises(ValueError, match="max_path_matches"):
            list(assess_rna_initiation(overflow).evidence())
    alt = next(p for p in retained if p["sequence"].startswith("ATG") and p["focal_alleles"][0]["state"] == "ALT")
    r = assess_rna_initiation(alt)
    assert r.assessment.transcript.junction_offsets == (24,)
    row = next(r.evidence())
    assert row["codon_fragments"] == row["junctions"][0]["with_start"] == [("rg", "alt")]
    assert row["through_stop_fragments"] is None


@pytest.mark.parametrize("gene,tid", [("MLH1", "ENST00000231790"), ("BRCA2", "ENST00000380152")])
def test_modeled_start_loss_retains_both_products_and_never_calls_loss_from_clipping(gene, tid):
    # Parsons et al. GFP comparisons, https://pmc.ncbi.nlm.nih.gov/articles/PMC4041856/
    genome = cached_release(87)
    tx = genome.transcript_by_id(tid)
    ref = transcript_product(tx)
    start = min(tx.start_codon_spliced_offsets)
    if gene == "MLH1":
        alt = transcript_product(tx, variants=[Variant("3", 36993548, "A", "G", genome=genome)])
        first, second = start + 88, start + 102
        lead, lengths = second, [5, 722]
    else:
        alt = transcript_product(tx, skip_exons=[2])
        removed = len(ref.cdna_sequence) - len(alt.cdna_sequence)
        first, second = start + 322 - removed, start + 369 - removed
        lead, lengths = first, [12, 3295]
    for clip in (0, first - 10):
        seq = alt.cdna_sequence[clip:]
        path = dict(path_id=gene, sequence=seq, blocks=position_runs(product_positions(alt)[clip:]), exact_matches=[])
        model = TranscriptInput(seq, five_prime_complete=not clip, three_prime_complete=True)
        r = assess_rna_initiation(path, transcript=model, reference=ref)
        starts = [first - clip, second - clip]
        assert [r.assessment.candidate_at(i).aa_length for i in starts] == lengths
        assert [r.assessment.translate(i) for i in starts] == [alt.translate_from(i + clip).protein_sequence for i in starts]
        panel = r.compare_products(starts, predictions=[alt.translate_from(second)])
        assert len(panel.paths) == 3
        assert ((1, 2) in panel.groups("protein")) == (clip == 0)
        assert panel.paths[0].product.evidence["partial"] == bool(clip)
        if clip:
            assert r.comparison is None and r.status == "unverified_path_ends"
            assert r.selection.canonical_output.direction == "not_applicable"
        else:
            assert r.comparison.lost_annotated_start.ref_offset == start
            assert r.selection.leading_initiation.primary_offset == lead
            assert r.selection.frame_preserving.best_offset == second
            assert r.selection.canonical_output.direction in ("decreased", "likely_abolished_or_severely_reduced")
            if gene == "BRCA2":
                # Reporter-context predictions from openvax/orfdata#257.
                # The retained c.323 window is identical after exon skipping.
                # Simulate batch roundoff on the reference score (#916).
                retained = first + removed
                assert ref.cdna_sequence[retained-100:retained+103] == seq[first-100:first+103]

                def make_titer(*, affects_selection):
                    def titer(sequence, offset, codon, table):
                        if sequence == ref.cdna_sequence and offset == retained:
                            return SiteScore("titer", 0.223 - 2.7e-9, "titer_context_score",
                                             provenance="simulated float32 roundoff",
                                             affects_selection=affects_selection)
                        if sequence == seq and offset in (first, second):
                            return SiteScore("titer", 0.223 if offset == first else 0.325,
                                             "titer_context_score", provenance="orfdata#257",
                                             affects_selection=affects_selection)
                        return None

                    return titer

                # Reporting-only experimental mode (ORFdata 0.81+ default for TITER):
                # preserves the baseline provisional lead while surfacing the conflict.
                reported = assess_rna_initiation(
                    path, transcript=model, reference=ref,
                    extra_scorers=(make_titer(affects_selection=False),),
                )
                rep_pair = reported.comparison.pair_for_alt(first)
                assert rep_pair.ref_offset == retained and rep_pair.route_changed
                rep_delta, = [d for d in rep_pair.score_deltas if d.model == "titer"]
                assert rep_delta.direction == "unchanged" and rep_delta.delta == 0
                rep_choice = reported.selection.leading_initiation
                assert rep_choice.status == "provisional_sequence_lead"
                assert rep_choice.primary_offset == lead
                assert any(c.startswith("experimental_model_conflict:") for c in rep_choice.model_conflicts)
                assert "experimental_model_disagreement_recorded" in rep_choice.reasons
                assert reported.selection.frame_preserving.best_offset == second

                # Opt-in selection mode (affects_selection=True): leaves leading TIS unresolved.
                conflict = assess_rna_initiation(
                    path, transcript=model, reference=ref,
                    extra_scorers=(make_titer(affects_selection=True),),
                )
                pair = conflict.comparison.pair_for_alt(first)
                assert pair.ref_offset == retained and pair.route_changed
                delta, = [d for d in pair.score_deltas if d.model == "titer"]
                assert delta.direction == "unchanged" and delta.delta == 0
                choice = conflict.selection.leading_initiation
                assert choice.status == "unresolved_alternatives"
                assert choice.primary_offset is None and choice.model_conflicts
                assert any(c.startswith("model_conflict:") for c in choice.model_conflicts)
                assert {first, second} <= set(choice.alternative_offsets)
                assert conflict.selection.frame_preserving.best_offset == second
            unmapped = assess_rna_initiation(dict(path, blocks=[]), transcript=model, reference=ref)
            assert unmapped.comparison is None and unmapped.status == "unresolved_origins"


def test_upstream_start_gain_and_changed_stop_keep_unchanged_p16_protein():
    # CDKN2A c.-34G>T, https://pubmed.ncbi.nlm.nih.gov/9916806/
    tx = cached_release(87).transcript_by_id("ENST00000304494")
    ref = transcript_product(tx)
    m = min(tx.start_codon_spliced_offsets)
    seq = ref.cdna_sequence
    gain = seq[:m - 34] + "T" + seq[m - 33:]
    assert seq[m - 35:m - 32] == "AGG" and gain[m - 35:m - 32] == "ATG"
    blocks = position_runs(product_positions(ref))
    path = dict(path_id="p16", sequence=gain, blocks=blocks, exact_matches=[])
    r = assess_rna_initiation(path, reference=ref, transcript=TranscriptInput(
        gain, five_prime_complete=True, three_prime_complete=True))
    uorf = r.comparison.pair_for_alt(m - 35)
    assert uorf.start_gained and uorf.alt_candidate.orf_class == "upstream_overlapping"
    assert r.selection.canonical_output.direction == "decreased"
    canonical, = r.compare_products([m]).paths
    assert canonical.product.protein_sequence == ref.protein_sequence
    assert not canonical.novel_residues and not canonical.peptides

    # A synthetic stop in the gained uORF removes the overlap.
    short = gain[:m - 26] + "TAA" + gain[m - 23:]
    baseline = replace(ref, cdna_sequence=gain)
    shortened = assess_rna_initiation(dict(path, sequence=short), reference=baseline, transcript=TranscriptInput(
        short, five_prime_complete=True, three_prime_complete=True))
    retained = shortened.comparison.pair_for_ref(m - 35)
    assert retained.stop_changed and retained.alt_candidate.orf_class == "upstream"
    assert shortened.selection.canonical_output.direction == "increased"


def test_kozak_change_and_frameshift_retain_distinct_mechanisms():
    genome = cached_release(87)
    for tid, offset, old, new in [("ENST00000590230", -3, "A", "T"), ("ENST00000357654", 67, "AG", "")]:
        tx = genome.transcript_by_id(tid)
        ref = transcript_product(tx)
        m = min(tx.start_codon_spliced_offsets)
        pos = m + offset
        assert ref.cdna_sequence[pos:pos + len(old)] == old
        seq = ref.cdna_sequence[:pos] + new + ref.cdna_sequence[pos + len(old):]
        placed = product_positions(ref)
        blocks = position_runs(placed[:pos + len(new)] + placed[pos + len(old):])
        path = dict(path_id=tid, sequence=seq, blocks=blocks, exact_matches=[])
        r = assess_rna_initiation(path, reference=ref, transcript=TranscriptInput(
            seq, five_prime_complete=True, three_prime_complete=True))
        if new:
            assert r.comparison.pair_for_ref(m).kozak_changed
            assert r.comparison.pair_for_ref(m).noderer_delta.delta < 0
        else:
            # BRCA1 c.68_69delAG, https://www.jci.org/articles/view/87033
            assert r.assessment.candidate_at(m).aa_length == 38
            for met in (128, 297):
                start = m + (met - 1) * 3 - 2
                assert r.comparison.pair_for_alt(start).preserves_reference_frame
                assert r.assessment.translate(start) == ref.protein_sequence[met - 1:]


def test_compare_with_repeated_origin_is_unassessed_and_never_picks_a_copy():
    tx = cached_release(87).transcript_by_id("ENST00000304494")
    ref = transcript_product(tx)
    origins = ref.base_origins
    repeated = replace(ref, evidence=dict(ref.evidence, base_origins=origins[:1] + origins[:-1]))
    path = dict(path_id="ambiguous", sequence=ref.cdna_sequence, blocks=position_runs(product_positions(ref)))
    r = assess_rna_initiation(path, transcript=TranscriptInput(
        ref.cdna_sequence, five_prime_complete=True, three_prime_complete=True), reference=repeated)
    assert r.comparison is None and r.status == "unresolved_origins"
    assert r.assessment.candidates


def test_partial_cds_supplies_only_phase_and_destroyed_anchors_do_not_become_starts():
    seq = "GCCACCAAACTCATGAAATAG"
    path = dict(path_id="clipped", sequence=seq, exact_matches=[],
                proteins=[dict(candidate=dict(translation_start=3, complete_5prime=False))])
    result = assess_rna_initiation(path)
    assert result.assessment.transcript.cds_start is None
    assert result.assessment.candidate_at(12).frame_relative_to_anchor == 0
    anchor = assess_rna_initiation(path, transcript=TranscriptInput(seq, cds_start=6))
    assert anchor.assessment.candidate_at(6).codon == "AAA"
    assert 6 not in [s.start_offset for s in anchor.ranked_candidates()]
    assert 6 not in [s["start"] for s in anchor.evidence()]


def test_adaptive_path_preserves_two_local_witnesses_without_inventing_a_full_read(tmp_path):
    from tests.test_cpx_rna import A, B, INTERNAL, call, record, write_bam
    from isovar import reconstruct_cpx_rna

    reads = [record("left", "1", 122, "18M160N30M", A + INTERNAL),
             record("right", "1", 300, "30M170N18M", INTERNAL + B)]
    bam_path = write_bam(tmp_path / "overlap.bam", reads)
    with pysam.AlignmentFile(bam_path) as bam:
        original = reconstruct_cpx_rna(bam, call())
        retained = reconstruct_cpx_rna(bam, call(), max_path_matches=10)
        limited = reconstruct_cpx_rna(bam, call(), max_path_matches=1)
    assert original["budget"]["scanned_records"] == retained["budget"]["scanned_records"]
    assert "exact_matches" not in original["paths"][0]
    path, = retained["paths"]
    assert path["sequence"] == A + INTERNAL + B and path["spanning_fragments"] == 0
    result = assess_rna_initiation(path)
    assert result.assessment.transcript.junction_offsets == (18, 48)
    first = next(result.evidence())
    left, right = first["junctions"]
    assert first["start"] == 0
    assert [f[1] for f in left["with_start"]] == ["left"]
    assert [f[1] for f in right["fragments"]] == ["right"]
    assert right["with_start"] == []
    assert limited["paths"][0]["path_match_limit_reached"]
    assert "exact_matches" not in limited["paths"][0]
