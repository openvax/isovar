"""Observed viral coding predictions use ORFdata and preserve sample evidence."""

import gzip
from hashlib import md5, sha256
import json
from pathlib import Path

import pysam
import pytest
from orfdata import ReferenceContext, TranscriptORF
from orfdata.rna import SourceRNA
from orfdata.viral import viral_orfs

from isovar import write_viral_proteins
from isovar.cli.commands import run
from isovar.dna import reverse_complement_dna
from isovar.viral_coding import viral_coding_predictions
from tests.test_viral_sequences import read, reconstruct


@pytest.fixture
def hpv_inputs(tmp_path):
    text = gzip.decompress((Path(__file__).parent / "data/viral/hpv16-GDC.fa.gz").read_bytes()).decode()
    dna = "".join(text.splitlines()[1:])
    assert len(dna) == 7906 and md5(dna.encode()).hexdigest() == "f2463721818c29998ef5ab917e6df74a"
    sequences = {"HPV16": dna, "host": "ACGT" * 250}
    fasta = tmp_path / "reference.fa"
    fasta.write_text("".join(">%s\n%s\n" % row for row in sequences.items()))
    header = pysam.AlignmentHeader.from_dict(dict(
        SQ=[dict(SN=name, LN=len(seq), M5=md5(seq.encode()).hexdigest()) for name, seq in sequences.items()],
        RG=[dict(ID="a", SM="sample")]))
    return sequences, fasta, header


def e7_prediction(row):
    return next(c for c in row["coding"] if any(r["protein_id"] == "NP_041326.1" for r in c["reference_orfs"]))


def test_complete_sample_e7_variant_uses_observed_rna_and_original_support(tmp_path, hpv_inputs):
    dna, _, _ = hpv_inputs
    observed = dna["HPV16"][538:882]
    assert observed[645 - 539] == "A"
    observed = observed[:645 - 539] + "C" + observed[645 - 539 + 1:]
    result = reconstruct(tmp_path, hpv_inputs,
                         [read(hpv_inputs, "observed-E7", "HPV16", 538, sequence=observed, length=344)],
                         contigs=["HPV16"])
    row, = result["sequences"]
    coding = e7_prediction(row)
    assert row["sequence"] == observed and row["rna_strand"] == "unknown"
    assert (coding["query_start"], coding["query_end"]) == (23, 320)
    assert coding["status"] == "complete_CDS"
    assert len(coding["amino_acids"]) == 98 and coding["amino_acids"][27] == "F"
    source, = coding["reference_orfs"]
    assert source["reference_amino_acids"][27] == "L"
    assert source["protein_matches_reference"] is False
    assert source["coding_path"] == "compatible_at_observed_positions"
    assert source["start_status"] == "observed_source_start" and source["stop_status"] == "source_stop"
    assert coding["all_bases_observed"] and len(coding["whole_cds_segments"]) == 1
    assert row["compatible_fragments"] == result["support"]["target_fragments"] == 1
    assert result["coding_reference"]["provider"] == "orfdata"
    coverage = result["coding_reference"]["contigs"][0]
    assert coverage["coding_models"] == 9
    assert coverage["reference"]["id"] == "GRCh38.d1.vd1:HPV16"
    assert coverage["reference"]["virus"]["type"] == "HPV16"
    assert coverage["reference"]["host_taxon_ids"] == [9606]
    assert "dna" not in coverage["reference"] and "orfs" not in coverage["reference"]
    json.dumps(result["coding_reference"])
    output = tmp_path / "proteins.fa"
    write_viral_proteins(result, output)
    with pysam.FastxFile(str(output)) as records:
        assert any(r.sequence == coding["amino_acids"] and "status=complete_CDS" in r.comment for r in records)


def test_partial_coding_path_keeps_missing_start_and_stop(tmp_path, hpv_inputs):
    result = reconstruct(tmp_path, hpv_inputs, [read(hpv_inputs, "partial", "HPV16", 582, length=60)],
                         contigs=["HPV16"])
    coding = e7_prediction(result["sequences"][0])
    assert coding["status"] == "partial_CDS"
    assert not coding["complete_start"] and not coding["observed_stop"]
    assert coding["amino_acids"].startswith("L")  # ordinary Leu, not an invented initiating Met
    assert len(coding["amino_acids"]) == 20
    assert coding["whole_cds_segments"] == []


@pytest.mark.parametrize("protein_id,blocks,length", [
    ("YP_009268707.1", ((83, 226), (409, 417)), 50),
    ("YP_009268708.1", ((865, 880), (3358, 3620)), 92),
])
def test_source_joined_products_preserve_phase_and_separate_other_coding_paths(
        tmp_path, hpv_inputs, protein_id, blocks, length):
    dna = hpv_inputs[0]["HPV16"]
    observed = "".join(dna[a - 1:b] for a, b in blocks)
    first, second = blocks
    cigar = "%dM%dN%dM" % (first[1] - first[0] + 1, second[0] - first[1] - 1,
                            second[1] - second[0] + 1)
    result = reconstruct(tmp_path, hpv_inputs,
                         [read(hpv_inputs, "joined", "HPV16", first[0] - 1,
                               sequence=observed, cigar=cigar)], contigs=["HPV16"])
    predictions = [c for c in result["sequences"][0]["coding"]
                   if any(r["protein_id"] == protein_id for r in c["reference_orfs"])]
    coding, = predictions
    reference = next(r for r in coding["reference_orfs"] if r["protein_id"] == protein_id)
    assert len(coding["amino_acids"]) == length
    assert coding["status"] == "complete_CDS" and reference["protein_matches_reference"] is True
    assert reference["coding_path"] == "compatible_at_observed_positions"
    assert any(r["coding_path"] == "altered" for r in coding["reference_orfs"])


def test_reverse_oriented_path_translates_without_changing_rna_coordinates(hpv_inputs):
    dna = hpv_inputs[0]["HPV16"]
    observed = dna[538:882]
    positions = [("HPV16", p, "-") for p in reversed(range(538, 882))]
    rows = viral_coding_predictions("reverse", reverse_complement_dna(observed), positions,
                                    viral_orfs(dna, contig="HPV16"))
    coding = e7_prediction(dict(coding=rows))
    assert coding["orientation"] == "-" and coding["status"] == "complete_CDS"
    assert (coding["query_start"], coding["query_end"]) == (24, 321)
    assert coding["reference_orfs"][0]["protein_matches_reference"] is True


def synthetic_model():
    coding = "ATGAAACCCGGGTTTTAA"
    context = ReferenceContext(999999, "synthetic_fixture", "fixture", "fixture", "1",
                               sequence_sha256=sha256(coding.encode()).hexdigest())
    rna = SourceRNA("fixture-CDS", coding, context, "synthetic coding fixture",
                    contig="fixture", strand="+", exons=((1, 18),))
    return TranscriptORF.at(rna, 0, orf_id="fixture-protein", source=rna.source)


def test_observed_insertion_changes_translation_and_never_fills_the_stop():
    model = synthetic_model()
    sequence = model.coding_sequence[:6] + "A" + model.coding_sequence[6:]
    positions = [("fixture", p, "+") for p in range(6)] + [None] + [
        ("fixture", p, "+") for p in range(6, 18)]
    coding, = viral_coding_predictions("inserted", sequence, positions, [model])
    assert coding["amino_acids"] != model.protein_sequence
    # ORFdata >=0.39 retains an observed incomplete terminal codon; older
    # supported releases stop at the last complete codon. Neither may add
    # reference bases or turn this partial observation into an observed stop.
    assert coding["coding_sequence"] == sequence[coding["query_start"]:coding["query_end"]]
    assert coding["coding_sequence"].startswith(sequence[:18])
    assert 18 <= coding["query_end"] <= len(sequence)
    assert not coding["observed_stop"] and coding["status"] == "partial_CDS"
    assert coding["reference_orfs"][0]["coding_path"] == "altered"


def test_lost_source_start_is_not_promoted_to_an_initiation_claim():
    model = synthetic_model()
    sequence = "GTC" + model.coding_sequence[3:]
    positions = [("fixture", p, "+") for p in range(len(sequence))]
    coding, = viral_coding_predictions("lost-start", sequence, positions, [model])
    assert not coding["complete_start"] and coding["amino_acids"].startswith("V")
    assert coding["reference_orfs"][0]["start_status"] == "source_start_altered"


def test_observed_early_stop_is_distinct_from_source_termination():
    model = synthetic_model()
    sequence = model.coding_sequence[:6] + "TAA" + model.coding_sequence[9:]
    coding, = viral_coding_predictions("early-stop", sequence,
        [("fixture", p, "+") for p in range(len(sequence))], [model])
    assert coding["amino_acids"] == "MK" and coding["observed_stop"]
    assert coding["reference_orfs"][0]["stop_status"] == "alternative_stop"
    assert coding["reference_orfs"][0]["protein_matches_reference"] is False


def test_same_name_unqualified_reference_retains_rna_with_explicit_coding_gap(tmp_path, hpv_inputs):
    dna, fasta, _ = hpv_inputs
    changed = "A" if dna["HPV16"][0] != "A" else "C"
    dna["HPV16"] = changed + dna["HPV16"][1:]
    fasta.write_text("".join(">%s\n%s\n" % row for row in dna.items()))
    header = pysam.AlignmentHeader.from_dict(dict(
        SQ=[dict(SN=name, LN=len(seq), M5=md5(seq.encode()).hexdigest()) for name, seq in dna.items()],
        RG=[dict(ID="a", SM="sample")]))
    inputs = dna, fasta, header
    result = reconstruct(tmp_path, inputs, [read(inputs, "still-RNA", "HPV16", 582, length=60)],
                         contigs=["HPV16"])
    assert result["sequences"] and not result["sequences"][0]["coding"]
    assert result["sequences"][0]["coding_status"] == "unavailable_reference"
    assert result["coding_reference"]["contigs"][0]["reason"] == "no_sequence_qualified_ORFdata_reference"


def test_command_exports_predicted_proteins_without_a_gtf(tmp_path, hpv_inputs):
    reconstruct(tmp_path, hpv_inputs, [read(hpv_inputs, "E7", "HPV16", 538, length=344)], contigs=["HPV16"])
    output = tmp_path / "out"
    run(["viral-rna", "--bam", str(tmp_path / "rna.bam"), "--genome-fasta", str(hpv_inputs[1]),
         "--sample-id", "sample", "--contig", "HPV16", "--alignment-reference", "custom",
         "--reference-cache", str(tmp_path / "cache"), "--output-dir", str(output)])
    result = json.loads((output / "viral.json").read_text())
    assert e7_prediction(result["sequences"][0])["status"] == "complete_CDS"
    proteins_text = (output / "proteins.fa").read_text()
    assert "status=complete_CDS" in proteins_text
    assert "length=98" in proteins_text and "supporting_fragments=1" in proteins_text
    assert (output / "sequences.fa").is_file()


def test_write_viral_proteins_skips_tiny_fragments_by_default(tmp_path):
    model = synthetic_model()
    sequence = model.coding_sequence[:6] + "TAA" + model.coding_sequence[9:]
    coding_rows = viral_coding_predictions(
        "early-stop", sequence, [("fixture", p, "+") for p in range(len(sequence))], [model]
    )
    assert coding_rows[0]["amino_acids"] == "MK"
    result = dict(sequences=[dict(id="seq1", supporting_fragments=3, coding=coding_rows)])
    default_out = tmp_path / "default.fa"
    write_viral_proteins(result, default_out)
    assert default_out.read_text() == ""
    all_out = tmp_path / "all.fa"
    write_viral_proteins(result, all_out, min_amino_acids=1)
    text = all_out.read_text()
    assert "MK\n" in text and "length=2" in text and "supporting_fragments=3" in text


def test_viral_cli_warns_on_sample_mismatch_and_gdc_hint(tmp_path, hpv_inputs, caplog):
    reconstruct(tmp_path, hpv_inputs, [read(hpv_inputs, "E7", "HPV16", 538, length=344)], contigs=["HPV16"])
    output = tmp_path / "out-warn"
    with caplog.at_level("WARNING", logger="isovar"):
        run(["viral-rna", "--bam", str(tmp_path / "rna.bam"), "--genome-fasta", str(hpv_inputs[1]),
             "--sample-id", "wrong-sample", "--contig", "HPV16", "--alignment-reference", "custom",
             "--reference-cache", str(tmp_path / "cache"), "--output-dir", str(output)])
    assert any("differs from BAM @RG SM" in record.getMessage() for record in caplog.records)

    with pytest.raises(ValueError, match="--alignment-reference custom"):
        reconstruct(tmp_path, hpv_inputs, [], reference_profile="GRCh38.d1.vd1", contigs=None)


@pytest.mark.parametrize("stop_codon", ["TAA", "TAG", "TGA"])
def test_viral_coding_skips_zero_length_protein_when_first_codon_is_stop(stop_codon):
    """#993: First aligned viral codon being a stop codon emits no empty amino_acids record."""
    from isovar import candidates_from_result

    model = synthetic_model()
    sequence = stop_codon + model.coding_sequence[3:]
    positions = [("fixture", p, "+") for p in range(len(sequence))]
    coding_rows = viral_coding_predictions("codon0-stop", sequence, positions, [model])
    assert coding_rows == []

    viral_result = {
        "schema": "isovar.viral_sequences.v1",
        "sample_id": "S1",
        "source": "rna.bam",
        "reference": {"assembly": "custom"},
        "support": {"target_fragments": 2},
        "sequences": [
            {
                "id": "codon0-stop",
                "sequence": sequence,
                "viral_contigs": ["fixture"],
                "coding": coding_rows,
                "coding_status": "no_coding_prediction",
                "sequence_status": "observed",
                "rna_support": {"reads": 4, "fragments": 2},
            }
        ],
    }
    candidate_set = candidates_from_result(viral_result)
    assert len(candidate_set) == 0
    assert len(candidate_set.unresolved) == 1
    assert candidate_set.unresolved[0]["sequence_id"] == "codon0-stop"


def test_viral_programmed_frameshifts_minus1_plus1_and_disrupted_slippage():
    """#1050: -1/+1 programmed frameshifts translate cleanly before/after shift and fail closed if disrupted."""
    from isovar import candidates_from_result, from_rna_result

    # -1 frameshift at coding_offset=9: ATG AAA CCC (MKP) + re-read C -> CAG GTT TAA (QV*)
    seq_m1 = "ATGAAACCCAGGTTTAA"
    ctx_m1 = ReferenceContext(999999, "synthetic_retrovirus", "fixture", "fixture", "1",
                              sequence_sha256=sha256(seq_m1.encode()).hexdigest())
    rna_m1 = SourceRNA("gag-pol-rna", seq_m1, ctx_m1, "retrovirus fixture",
                       contig="v1", strand="+", exons=((1, len(seq_m1)),))
    model_m1 = TranscriptORF.at(rna_m1, 0, orf_id="gag-pol", source=rna_m1.source, frameshifts=[(9, -1)])
    assert model_m1.protein_sequence == "MKPQV"

    pos_m1 = [("v1", p, "+") for p in range(len(seq_m1))]
    row_m1, = viral_coding_predictions("fs-m1", seq_m1, pos_m1, [model_m1])
    assert row_m1["amino_acids"] == "MKPQV"
    assert row_m1["status"] == "complete_CDS"
    assert row_m1["applied_frameshifts"] == [[9, -1]]
    assert row_m1["coding_sequence"] == "ATGAAACCCCAGGTTTAA"
    assert row_m1["reference_orfs"][0]["protein_matches_reference"] is True
    assert any(
        e["kind"] == "programmed_frameshift" and e["status"] == "applied" and e["shift"] == -1
        for e in row_m1["coding_exceptions"]
    )

    # Round-trip through RNACandidateSet and ORFdata Proteome validates frameshifted coding_sequence
    viral_payload = {
        "schema": "isovar.viral_sequences.v1",
        "sample_id": "S1",
        "source": "rna.bam",
        "reference": {"assembly": "GRCh38"},
        "support": {"target_fragments": 3},
        "sequences": [
            {
                "id": "fs-m1",
                "sequence": seq_m1,
                "viral_contigs": ["v1"],
                "coding": [row_m1],
                "coding_status": "annotated",
                "sequence_status": "observed",
                "rna_support": {"reads": 3, "fragments": 3},
            }
        ],
    }
    cset = candidates_from_result(viral_payload)
    assert len(cset) == 1
    assert cset[0].amino_acids == "MKPQV"
    assert cset[0].origin["applied_frameshifts"] == [[9, -1]]
    host_ref = ReferenceContext(9606, "human", "GRCh38", "Ensembl", "110")
    proteome = from_rna_result(viral_payload, reference=host_ref)
    assert any(p.sequence == "MKPQV" for p in proteome.proteins)

    # Partial RNA starting AFTER the -1 frameshift anchors directly in the post-shift reading frame!
    post_seq = seq_m1[8:]  # CAGGTTTAA -> Q V *
    post_pos = pos_m1[8:]
    row_post, = viral_coding_predictions("fs-m1-post", post_seq, post_pos, [model_m1])
    assert row_post["amino_acids"] == "QV"
    assert row_post["status"] == "partial_CDS"
    assert row_post["observed_stop"] is True
    assert row_post["applied_frameshifts"] == []
    assert any(e["status"] == "upstream_of_observed_anchor" for e in row_post["coding_exceptions"])

    # Upstream in-frame 3-bp insertion preserves the slippage site at observed coding offset 12
    ins3_seq = seq_m1[:3] + "GGG" + seq_m1[3:]
    ins3_pos = pos_m1[:3] + [None, None, None] + pos_m1[3:]
    row_ins3, = viral_coding_predictions("fs-m1-ins3", ins3_seq, ins3_pos, [model_m1])
    assert row_ins3["amino_acids"] == "MGKPQV"
    assert row_ins3["applied_frameshifts"] == [[12, -1]]

    # Upstream out-of-frame 1-bp insertion breaks slippage frame -> never fabricates a shift
    ins1_seq = seq_m1[:3] + "G" + seq_m1[3:]
    ins1_pos = pos_m1[:3] + [None] + pos_m1[3:]
    row_ins1, = viral_coding_predictions("fs-m1-ins1", ins1_seq, ins1_pos, [model_m1])
    assert row_ins1["applied_frameshifts"] == []
    assert any(e["status"] == "altered_at_slippage_site" for e in row_ins1["coding_exceptions"])

    # +1 frameshift at coding_offset=9 (skips base 9 'T'): ATG AAA CCC [T] GGT TAA -> MKPG*
    seq_p1 = "ATGAAACCCTGGTTAA"
    ctx_p1 = ReferenceContext(999999, "synthetic_plus1", "fixture", "fixture", "1",
                              sequence_sha256=sha256(seq_p1.encode()).hexdigest())
    rna_p1 = SourceRNA("plus1-rna", seq_p1, ctx_p1, "plus1 fixture",
                       contig="v2", strand="+", exons=((1, len(seq_p1)),))
    model_p1 = TranscriptORF.at(rna_p1, 0, orf_id="orf-p1", source=rna_p1.source, frameshifts=[(9, 1)])
    pos_p1 = [("v2", p, "+") for p in range(len(seq_p1))]
    row_p1, = viral_coding_predictions("fs-p1", seq_p1, pos_p1, [model_p1])
    assert row_p1["amino_acids"] == "MKPG"
    assert row_p1["applied_frameshifts"] == [[9, 1]]
    assert row_p1["reference_orfs"][0]["protein_matches_reference"] is True


def test_viral_readthrough_non_atg_start_polyprotein_and_unmodeled_exception(tmp_path):
    """#1050: stop readthrough, non-ATG start, mature polyprotein products, and unmodeled RecodingEvents."""
    from orfdata.rna import ProteinProduct, RecodingEvent
    from isovar import candidates_from_result

    # Non-ATG start (GTG -> M), internal readthrough stop at codon 2 (TGA -> Q), 2 mature peptides,
    # plus an explicit ribosome_skipping RecodingEvent (unmodeled in translation -> explicitly flagged).
    seq = "GTGAAATGACCCGGGTTTTAA"  # GTG(M) AAA(K) TGA(Q) CCC(P) GGG(G) TTT(F) TAA(*)
    ctx = ReferenceContext(999999, "synthetic_poly", "fixture", "fixture", "1",
                           sequence_sha256=sha256(seq.encode()).hexdigest())
    rna = SourceRNA("poly-rna", seq, ctx, "polyprotein fixture",
                    contig="vp", strand="+", exons=((1, len(seq)),))
    p1 = ProteinProduct("mat_core", "core", "mature_peptide", 0, 3, "fixture")
    p2 = ProteinProduct("mat_env", "env", "mature_peptide", 3, 6, "fixture")
    skip_event = RecodingEvent("ribosome_skipping", 9, 0, source="fixture", cis_element="2A")
    model = TranscriptORF.at(
        rna, 0, orf_id="polyprotein", source=rna.source,
        start_codon="GTG", recoded={2: "Q"}, products=(p1, p2), recoding_events=(skip_event,),
    )
    assert model.protein_sequence == "MKQPGF"
    pos = [("vp", p, "+") for p in range(len(seq))]

    row, = viral_coding_predictions("poly-full", seq, pos, [model])
    assert row["amino_acids"] == "MKQPGF"
    assert row["status"] == "complete_CDS"
    assert row["start_codon"] == "GTG"
    assert row["applied_recoded"] == {"2": "Q"}
    assert row["reference_orfs"][0]["protein_matches_reference"] is True
    assert any(e["kind"] == "decoded_stop_codon" and e["status"] == "applied" for e in row["coding_exceptions"])
    assert any(e["kind"] == "ribosome_skipping" and e["status"] == "unmodeled_exception" for e in row["coding_exceptions"])
    by_prod = {p["product_id"]: p for p in row["mature_products"]}
    assert by_prod["mat_core"]["amino_acids"] == "MKQ" and by_prod["mat_core"]["status"] == "complete_product"
    assert by_prod["mat_env"]["amino_acids"] == "PGF" and by_prod["mat_env"]["matches_reference"] is True

    # Validated cleanly by RNACandidateSet
    cset = candidates_from_result({
        "schema": "isovar.viral_sequences.v1",
        "sample_id": "S1",
        "source": "rna.bam",
        "reference": {"assembly": "GRCh38"},
        "support": {"target_fragments": 2},
        "sequences": [{
            "id": "poly-full",
            "sequence": seq,
            "viral_contigs": ["vp"],
            "coding": [row],
            "coding_status": "annotated",
            "sequence_status": "observed",
            "rna_support": {"reads": 2, "fragments": 2},
        }],
    })
    assert cset[0].amino_acids == "MKQPGF"
    assert len(cset[0].origin["mature_products"]) == 2

    # write_viral_proteins optionally exports mature cleavage products
    fasta_out = tmp_path / "poly_mature.fa"
    write_viral_proteins(
        dict(sequences=[dict(id="poly-full", supporting_fragments=2, coding=[row])]),
        fasta_out,
        min_amino_acids=3,
        include_mature_products=True,
    )
    fasta_text = fasta_out.read_text()
    assert ":mat_core" in fasta_text and ":mat_env" in fasta_text

    # Sample missense in mat_env (TTT -> TAT, F -> Y) + sense mutation at readthrough stop (TGA -> TGG, W)
    mut_seq = "GTGAAATGGCCTGGG" + "TAT" + "TAA"
    row_mut, = viral_coding_predictions("poly-mut", mut_seq, pos, [model])
    assert row_mut["amino_acids"] == "MKWPGY"
    assert row_mut["applied_recoded"] == {}
    assert any(e["status"] == "sense_codon_in_observed_rna" for e in row_mut["coding_exceptions"])
    mut_env = next(p for p in row_mut["mature_products"] if p["product_id"] == "mat_env")
    assert mut_env["amino_acids"] == "PGY" and mut_env["matches_reference"] is False

    # Premature stop inside mat_env marks it truncated_by_early_stop
    early_seq = "GTGAAATGACCC" + "TAA" + "TTTTAA"
    row_early, = viral_coding_predictions("poly-early", early_seq, pos, [model])
    early_env = next(p for p in row_early["mature_products"] if p["product_id"] == "mat_env")
    assert early_env["amino_acids"] == "P" and early_env["status"] == "truncated_by_early_stop"


def test_viral_overlapping_cds_polycistronic_and_real_hdv_editing(hpv_inputs):
    """#1050: overlapping frames, polycistronic transcripts (HPV16 E6+E7), and real ORFdata HDV S/L-HDAg."""
    # 1. Overlapping out-of-frame CDSs on one viral transcript
    # Frame 0: ATG AAA CCC GGG TAA (MKPG*, 0..15)
    # Frame +1: start at offset 4: ATG -> let's build explicit overlapping ORFs:
    # Pos 0..20: ATG ACC ATG GGA TCC TGA A...
    # Frame 0 (0..18): ATG ACC ATG GGA TCC TGA -> M T M G S *
    # Frame +1 (7..19): TGG GAT CCT GAA -> let's start Frame +1 at pos 4: CCA TGG GAT CCT GAT TAA (not ATG)
    # Use pos 0..21: ATG ACA TGG GAT CCT GTA TAA ->
    #   Frame 0 (0..21): ATG(0) ACA(3) TGG(6) GAT(9) CCT(12) GTA(15) TAA(18) -> MTWDPV*
    #   Frame +1 (5..20): ATG(5) GGA(8) TCC(11) TGT(14) ATA(17) -> wait need stop at 20:
    #   Pos 0..23: ATG ACA TGG GAT CCT GTA TAA A ->
    #   Frame +1 (5..23): ATG(5) GGA(8) TCC(11) TGT(14) ATA(17) TAA -> pos 20..23='TAA' -> len 23!
    #   Let's check: seq = "ATGACATGGGATCCTGTATAA" (len 21) -> 5..8='ATG', 8..11='GGA', 11..14='TCC', 14..17='TGT', 17..20='ATA' -> add 'ATAA' ->
    seq_ov = "ATGACATGGGATCCTGTATAATAA"
    # Frame 0 (0..21): ATG ACA TGG GAT CCT GTA TAA -> MTWDPV*
    # Frame +1 (5..23): ATG GGA TCC TGT ATA ATA -> wait 17..20='ATA', 20..23='ATA', let's make 17..20='TAA' ->
    # pos 15..18='GTA', 18..21='TAA' -> 17='A', 18='T', 19='A', 20='A' -> 17..20='ATA'. Change pos 17 to 'T': pos 15..18='GTT'(V), 18..21='TAA'(*):
    # Frame +1 at 17..20 is 'TTA'(L), 20..23='TAA'(*):
    seq_ov = "ATGACATGGGATCCTGTTTAATAA"
    # Check:
    # Frame 0: 0..3=ATG(M), 3..6=ACA(T), 6..9=TGG(W), 9..12=GAT(D), 12..15=CCT(P), 15..18=GTT(V), 18..21=TAA(*) -> MTWDPV
    # Frame +1: 5..8=ATG(M), 8..11=GGA(G), 11..14=TCC(S), 14..17=TGT(C), 17..20=TTA(L), 20..23=ATA? Wait: 17='T',18='T',19='A',20='A',21='T',22='A',23='A' -> 17..20='TTA'(L), 20..23='ATA'! Make 20..23='TAA': pos 20='T',21='A',22='A' -> 18..21='TAA' means pos 20='A'!
    # Easy: put Frame 0 stop at 18..21='TAG' (pos 20='G'), wait still pos 20='G'. Put Frame 0 stop at 18..21='TGA' (pos 20='A'), then 20..23='ATA'? No, 19..22='GAA', 20..23='AAT'. Just extend Frame +1 one more codon past Frame 0 stop:
    seq_ov = "ATGACATGGGATCCTGTTTGATAA"
    # Frame 0: 0..3=ATG, 3..6=ACA, 6..9=TGG, 9..12=GAT, 12..15=CCT, 15..18=GTT, 18..21=TGA(*) -> MTWDPV (0..21)
    # Frame +1: 5..8=ATG, 8..11=GGA, 11..14=TCC, 14..17=TGT, 17..20=TTG(L), 20..23=ATA -> add 'TAA' after 23 ->
    seq_ov = "ATGACATGGGATCCTGTTTGATATAA"
    # Frame +1: 20..23=ATA(I), 23..26=TAA(*) -> MGSCLI (5..26)
    ctx_ov = ReferenceContext(999999, "synthetic_ov", "fixture", "fixture", "1",
                              sequence_sha256=sha256(seq_ov.encode()).hexdigest())
    rna_ov1 = SourceRNA("ov1", seq_ov[:21], ctx_ov, "ov fixture", contig="vov", strand="+", exons=((1, 21),))
    rna_ov2 = SourceRNA("ov2", seq_ov[5:], ctx_ov, "ov fixture", contig="vov", strand="+", exons=((6, 26),))
    m_ov1 = TranscriptORF.at(rna_ov1, 0, orf_id="orfA", source="ov fixture")
    m_ov2 = TranscriptORF.at(rna_ov2, 0, orf_id="orfB", source="ov fixture")
    pos_ov = [("vov", p, "+") for p in range(len(seq_ov))]
    ov_rows = viral_coding_predictions("overlapping", seq_ov, pos_ov, [m_ov1, m_ov2])
    assert {r["amino_acids"] for r in ov_rows} == {"MTWDPV", "MGSCLI"}
    assert ov_rows[0]["overlapping_coding_ids"] == [ov_rows[1]["id"]]
    assert ov_rows[1]["overlapping_coding_ids"] == [ov_rows[0]["id"]]
    assert ov_rows[0]["polycistronic_coding_ids"] == []

    # 2. Polycistronic transcript: real HPV16 bicistronic E6 + E7 mRNA region
    dna_hpv = hpv_inputs[0]["HPV16"]
    hpv_models = viral_orfs(dna_hpv, contig="HPV16")
    # GDC HPV16 E6 + E7 span bases 80..900 (0-based)
    bicistronic = dna_hpv[75:900]
    bicistronic_pos = [("HPV16", p, "+") for p in range(75, 900)]
    hpv_rows = viral_coding_predictions("hpv-e6-e7", bicistronic, bicistronic_pos, hpv_models)
    e6_row = next(r for r in hpv_rows if any(o["protein_id"] == "NP_041325.1" for o in r["reference_orfs"]))
    e7_row = next(r for r in hpv_rows if any(o["protein_id"] == "NP_041326.1" for o in r["reference_orfs"]))
    assert e6_row["status"] == "complete_CDS" and e7_row["status"] == "complete_CDS"
    assert e7_row["id"] in e6_row["polycistronic_coding_ids"]
    assert e6_row["id"] in e7_row["polycistronic_coding_ids"]

    # 3. Real bundled ORFdata HDV (NC_001653.2): overlapping S-HDAg (195 aa) & ADAR1-edited L-HDAg (214 aa)
    hdv_models = viral_orfs(reference_id="NC_001653.2", contig="HDV")
    l_hdag_model = next(m for m in hdv_models if m.gene_name == "L-HDAg")
    s_hdag_model = next(m for m in hdv_models if m.gene_name == "S-HDAg")
    hdv_pos = [("HDV", p - 1, "-") for p in l_hdag_model.genomic_positions]
    # Edited RNA (TGG at codon 195 -> translates full 214-aa L-HDAg)
    hdv_edited_rows = viral_coding_predictions("hdv-edited", l_hdag_model.coding_sequence, hdv_pos, hdv_models)
    assert any(r["amino_acids"] == l_hdag_model.protein_sequence and r["status"] == "complete_CDS" for r in hdv_edited_rows)
    # Unedited RNA (TAG at codon 195 -> terminates at 195-aa S-HDAg)
    unedited_seq = s_hdag_model.coding_sequence + l_hdag_model.coding_sequence[len(s_hdag_model.coding_sequence):]
    hdv_unedited_rows = viral_coding_predictions("hdv-unedited", unedited_seq, hdv_pos, hdv_models)
    assert any(r["amino_acids"] == s_hdag_model.protein_sequence and r["status"] == "complete_CDS" for r in hdv_unedited_rows)


def test_viral_coding_frameshift_partial_status_and_mature_product_frameshift_tail_1062():
    """#1062: Partial reads over -1 frameshift stay compatible; frameshift neoantigen tails inside mature products are preserved."""
    from orfdata.rna import ProteinProduct

    # 1. -1 programmed ribosomal frameshift at coding offset 9 (re-reads genomic base 8).
    # Pre-shift: ATG(0..3) AAA(3..6) CCC(6..9) -> genomic 0..8
    # -1 shift re-reads genomic base 8 ('C'), then 9..17: CGG(8..11) TTT(11..14) TAA(14..17)
    fs_dna = "ATGAAACCCGGTTTTAA"
    ctx_fs = ReferenceContext(999998, "synthetic_fs", "fixture", "fixture", "1",
                              sequence_sha256=sha256(fs_dna.encode()).hexdigest())
    rna_fs = SourceRNA("fs1", fs_dna, ctx_fs, "fs fixture", contig="vfs", strand="+", exons=((1, len(fs_dna)),))
    model_fs = TranscriptORF.at(rna_fs, 0, orf_id="orf_fs", source="fs fixture", frameshifts=[(9, -1)])
    # Partial read ending right at the pre-shift boundary (covers base 8 once, before shift).
    partial_seq = fs_dna[:9]
    partial_pos = [("vfs", i, "+") for i in range(9)]
    partial_rows = viral_coding_predictions("fs-partial", partial_seq, partial_pos, [model_fs])
    assert len(partial_rows) == 1
    assert partial_rows[0]["reference_orfs"][0]["coding_path"] == "compatible_at_observed_positions"

    # 2. Frameshift inside mature polyprotein product preserves the mutant tail up to premature stop.
    # Reference polyprotein: ATG(M) AAA(K) CCC(P) GGG(G) TTT(F) CCC(P) TAA(*)
    # Product spans codons 1..5 (KPGF).
    poly_ref = "ATGAAACCCGGGTTTCCCTAA"
    ctx_p = ReferenceContext(999997, "synthetic_poly", "fixture", "fixture", "1",
                             sequence_sha256=sha256(poly_ref.encode()).hexdigest())
    rna_p = SourceRNA("poly_ref", poly_ref, ctx_p, "poly fixture", contig="vpoly", strand="+", exons=((1, len(poly_ref)),))
    prod = ProteinProduct(product_id="mat1", name="mat1", kind="mature_peptide", start=1, end=5, source="poly fixture")
    model_p = TranscriptORF.at(rna_p, 0, orf_id="orf_poly", source="poly fixture", products=(prod,))
    # Delete 1 base at index 9 ('G') -> ATG AAA CCC GGT TTC CCT AA -> M K P G F P (wait: pick sequence that creates novel AAs + stop!)
    # Insert 1 'A' after index 9 (between CCC and GGG): ATG AAA CCC AGG GTT TCC CTA A -> M K P R V S L -> add stop TAA:
    # Let's make obs delete base 9 ('G') from ATG AAA CCC GGT AAT ...:
    # Better: use poly_ref = "ATGAAACCCGGAGGGTCTTAATAA" -> wait stop at 18:
    # Codons: 0:ATG(M) 1:AAA(K) 2:CCC(P) 3:GGT(G) 4:TAG? no -> 3:GGA(G) 4:GAT(D) 5:TTC(F) 6:TAA(*)
    poly_ref = "ATGAAACCCGGAGATTTCTAA"
    ctx_p = ReferenceContext(999997, "synthetic_poly", "fixture", "fixture", "1",
                             sequence_sha256=sha256(poly_ref.encode()).hexdigest())
    rna_p = SourceRNA("poly_ref", poly_ref, ctx_p, "poly fixture", contig="vpoly", strand="+", exons=((1, len(poly_ref)),))
    prod = ProteinProduct(product_id="mat1", name="mat1", kind="mature_peptide", start=1, end=5, source="poly fixture")
    model_p = TranscriptORF.at(rna_p, 0, orf_id="orf_poly", source="poly fixture", products=(prod,))
    # Insert 'T' after codon 2 (index 9): ATG(M) AAA(K) CCC(P) TGG(W) AGA(R) TTT(F) CTA... -> instead insert 'C' + stop 'TAA':
    # Delete base 9 ('G') from poly_ref -> ATG AAA CCC GAG ATT TCT AA -> M K P E I S (all shifted, ends without stop)
    # Better: delete base 9 ('G') from "ATGAAACCCGGATAAGTTTAA" ->
    # Ref: 0:ATG(M) 1:AAA(K) 2:CCC(P) 3:GGA(G) 4:TAA? no, ref must not stop early!
    # Ref: 0:ATG(M) 1:AAA(K) 2:CCC(P) 3:GTA(V) 4:ACT(T) 5:TAA(*) -> delete base 9 ('G'):
    # Obs: ATG AAA CCC TAA CTT AA -> immediate stop; instead ref:
    # 0:ATG(M) 1:AAA(K) 2:CCC(P) 3:GGT(G) 4:ATT(I) 5:AAC(N) 6:TAA(*) -> delete base 9 ('G'):
    # Obs: 0:ATG(M) 1:AAA(K) 2:CCC(P) 3:GTA(V) 4:TTA(L) 5:ACT(T) -> wait where's stop?
    # Ref: 0:ATG(M) 1:AAA(K) 2:CCC(P) 3:GGT(G) 4:AGT(S) 5:AAC(N) 6:TAA(*) ->
    # Delete base 9 ('G') -> ATG(0..3) AAA(3..6) CCC(6..9) GTA(9..12=V) GTA(12..15=V) ACT(15..18=T)...
    # Put 'ATAA' in frame +1: ref codons 4='ATA'(I), 5='AAA'(K), 6='TAA'(*) -> shifted frame reads 'TAA' at 13..16!
    poly_ref = "ATGAAACCCGGTATAAAATAA"  # M K P G I K * (codons 0..6); prod 1..6 = KPGIK
    ctx_p = ReferenceContext(999997, "synthetic_poly", "fixture", "fixture", "1",
                             sequence_sha256=sha256(poly_ref.encode()).hexdigest())
    rna_p = SourceRNA("poly_ref", poly_ref, ctx_p, "poly fixture", contig="vpoly", strand="+", exons=((1, len(poly_ref)),))
    prod = ProteinProduct(product_id="mat1", name="mat1", kind="mature_peptide", start=1, end=6, source="poly fixture")
    model_p = TranscriptORF.at(rna_p, 0, orf_id="orf_poly", source="poly fixture", products=(prod,))
    # Delete base 9 ('G'): ATG(M) AAA(K) CCC(P) GTA(V) TAA(*) ... -> frameshift mutant residue 'V' then early stop!
    obs_fs_seq = poly_ref[:9] + poly_ref[10:]
    obs_fs_pos = [("vpoly", i, "+") for i in range(9)] + [("vpoly", i, "+") for i in range(10, len(poly_ref))]
    fs_rows = viral_coding_predictions("poly-fs", obs_fs_seq, obs_fs_pos, [model_p])
    assert len(fs_rows) == 1
    assert fs_rows[0]["amino_acids"] == "MKPV"
    mat_row = fs_rows[0]["mature_products"][0]
    assert mat_row["status"] == "truncated_by_early_stop"
    assert mat_row["matches_reference"] is False
    assert mat_row["amino_acids"] == "KPV"  # preserves frameshift mutant residue 'V'!
