from varcode import Variant


from isovar.reference_sequence_key import ReferenceSequenceKey

from .genomes_for_testing import grch38, grcm38


def test_sequence_key_for_variant_on_transcript_substitution():
    # rs769125639 is a simple T>A substitution in the 6th nucleotide of
    # BRCA2-001's 5' UTR
    brca2_variant_rs769125639 = Variant("13", 32315479, "T", "A", grch38)
    brca2_001 = grch38.transcripts_by_name("BRCA2-001")[0]
    # first 50 characters of BRCA2-001:
    #  "GGGCTTGTGGCGCGAGCTTCTGAAACTAGGCGGCAGAGGCGGAGCCGCTG"
    brca2_ref_seq = brca2_001.sequence[:50]
    assert brca2_ref_seq == "GGGCTTGTGGCGCGAGCTTCTGAAACTAGGCGGCAGAGGCGGAGCCGCTG"
    print(brca2_ref_seq)
    # get the 5 nucleotides before the variant and 10 nucleotides after
    sequence_key = ReferenceSequenceKey.from_variant_and_transcript(
        variant=brca2_variant_rs769125639,
        transcript=brca2_001,
        context_size=10)
    expected_sequence_key = ReferenceSequenceKey(
        strand="+",
        sequence_before_variant_locus=brca2_ref_seq[:5],
        sequence_at_variant_locus="T",
        sequence_after_variant_locus=brca2_ref_seq[6:16])
    assert sequence_key == expected_sequence_key


def test_sequence_key_for_variant_on_transcript_deletion():
    # Delete the 6th nucleotide of BRCA2-001's 5' UTR
    brca2_variant_deletion = Variant("13", 32315479, "T", "", grch38)
    brca2_001 = grch38.transcripts_by_name("BRCA2-001")[0]
    # first 50 characters of BRCA2-001:
    #  "GGGCTTGTGGCGCGAGCTTCTGAAACTAGGCGGCAGAGGCGGAGCCGCTG"
    brca2_ref_seq = brca2_001.sequence[:50]
    assert brca2_ref_seq == "GGGCTTGTGGCGCGAGCTTCTGAAACTAGGCGGCAGAGGCGGAGCCGCTG"
    print(brca2_ref_seq)
    # get the 5 nucleotides before the variant and 10 nucleotides after
    sequence_key = ReferenceSequenceKey.from_variant_and_transcript(
        variant=brca2_variant_deletion,
        transcript=brca2_001,
        context_size=10)
    expected_sequence_key = ReferenceSequenceKey(
        strand="+",
        sequence_before_variant_locus=brca2_ref_seq[:5],
        sequence_at_variant_locus="T",
        sequence_after_variant_locus=brca2_ref_seq[6:16])
    assert sequence_key == expected_sequence_key


def test_sequence_key_for_variant_on_transcript_insertion():
    # Insert 'CCC' after the 6th nucleotide of BRCA2-001's 5' UTR
    brca2_variant_insertion = Variant(
        "13", 32315479, "T", "TCCC", grch38)
    brca2_001 = grch38.transcripts_by_name("BRCA2-001")[0]
    # first 50 characters of BRCA2-001:
    #  "GGGCTTGTGGCGCGAGCTTCTGAAACTAGGCGGCAGAGGCGGAGCCGCTG"
    brca2_ref_seq = brca2_001.sequence[:50]
    assert brca2_ref_seq == "GGGCTTGTGGCGCGAGCTTCTGAAACTAGGCGGCAGAGGCGGAGCCGCTG"
    print(brca2_ref_seq)
    # get the 5 nucleotides before the variant and 10 nucleotides after
    sequence_key = ReferenceSequenceKey.from_variant_and_transcript(
        variant=brca2_variant_insertion,
        transcript=brca2_001,
        context_size=10)

    # expecting nothing at the variant locus since we're inserting between
    # two reference nucleotides
    expected_sequence_key = ReferenceSequenceKey(
        strand="+",
        sequence_before_variant_locus=brca2_ref_seq[:6],
        sequence_at_variant_locus="",
        sequence_after_variant_locus=brca2_ref_seq[6:16])
    assert sequence_key == expected_sequence_key


def test_sequence_key_for_variant_on_transcript_substitution_reverse_strand():
    # Replace start codon of TP53-001 with 'CCC', however since this is on
    # reverse strand the variant becomes "CAT">"GGG"
    tp53_substitution = Variant("17", 7676592, "CAT", "GGG", grch38)
    tp53_001 = grch38.transcripts_by_name("TP53-001")[0]
    # Sequence of TP53 around start codon with 10 context nucleotides:
    # In [51]: t.sequence[190-10:190+13]
    # Out[51]: 'GGTCACTGCC_ATG_GAGGAGCCGC'
    assert tp53_001.sequence[190 - 10:190 + 13] == "GGTCACTGCCATGGAGGAGCCGC"

    # get the 5 nucleotides before the variant and 10 nucleotides after
    sequence_key = ReferenceSequenceKey.from_variant_and_transcript(
        variant=tp53_substitution,
        transcript=tp53_001,
        context_size=10)

    expected_sequence_key = ReferenceSequenceKey(
        strand="-",
        sequence_before_variant_locus="GGTCACTGCC",
        sequence_at_variant_locus="ATG",
        sequence_after_variant_locus="GAGGAGCCGC")
    assert sequence_key == expected_sequence_key


def test_sequence_key_for_variant_on_transcript_deletion_reverse_strand():
    # delete start codon of TP53-001, which in reverse complement means
    # deleting the sequence "CAT"
    tp53_deletion = Variant("17", 7676592, "CAT", "", grch38)
    tp53_001 = grch38.transcripts_by_name("TP53-001")[0]
    # Sequence of TP53 around start codon with 10 context nucleotides:
    # In [51]: t.sequence[190-10:190+13]
    # Out[51]: 'GGTCACTGCC_ATG_GAGGAGCCGC'
    assert tp53_001.sequence[190 - 10:190 + 13] == "GGTCACTGCCATGGAGGAGCCGC"

    # get the 5 nucleotides before the variant and 10 nucleotides after
    sequence_key = ReferenceSequenceKey.from_variant_and_transcript(
        variant=tp53_deletion,
        transcript=tp53_001,
        context_size=10)

    expected_sequence_key = ReferenceSequenceKey(
        strand="-",
        sequence_before_variant_locus="GGTCACTGCC",
        sequence_at_variant_locus="ATG",
        sequence_after_variant_locus="GAGGAGCCGC")
    assert sequence_key == expected_sequence_key


def test_sequence_key_for_variant_on_transcript_insertion_reverse_strand():
    # insert 'CCC' after start codon of TP53-001, which on the reverse
    # complement means inserting "GGG" between "CTC_CAT"
    tp53_insertion = Variant("17", 7676589, "CTC", "CTCGGG", grch38)
    tp53_001 = grch38.transcripts_by_name("TP53-001")[0]
    # Sequence of TP53 around start codon with 10 context nucleotides:
    # In [51]: t.sequence[190-10:190+13]
    # Out[51]: 'GGTCACTGCC_ATG_GAGGAGCCGC'
    assert tp53_001.sequence[190 - 10:190 + 13] == "GGTCACTGCCATGGAGGAGCCGC"

    # The above gives us the cDNA sequence from the transcript, whereas the
    # reverse complement genomic sequence is:
    #    GCGGCTCCTC_CAT_GGCAGTGACC

    # get the 5 nucleotides before the variant and 10 nucleotides after
    sequence_key = ReferenceSequenceKey.from_variant_and_transcript(
        variant=tp53_insertion,
        transcript=tp53_001,
        context_size=10)

    expected_sequence_key = ReferenceSequenceKey(
        strand="-",
        sequence_before_variant_locus="CACTGCCATG",
        sequence_at_variant_locus="",
        sequence_after_variant_locus="GAGGAGCCGC")
    assert sequence_key == expected_sequence_key


def test_reference_sequence_key_hash_and_equality_same_objects():
    rsk1 = ReferenceSequenceKey(
        strand="+",
        sequence_before_variant_locus="AAA",
        sequence_at_variant_locus="T",
        sequence_after_variant_locus="GGG")
    rsk2 = ReferenceSequenceKey(
        strand="+",
        sequence_before_variant_locus="AAA",
        sequence_at_variant_locus="T",
        sequence_after_variant_locus="GGG")
    assert rsk1 == rsk2
    assert hash(rsk1) == hash(rsk2)
    assert str(rsk1) == str(rsk2)
    assert repr(rsk1) == repr(rsk2)


def test_reference_sequence_key_hash_and_equality_different_objects():
    rsk1 = ReferenceSequenceKey(
        strand="+",
        sequence_before_variant_locus="AAA",
        sequence_at_variant_locus="T",
        sequence_after_variant_locus="GGG")
    rsk_different_strand = ReferenceSequenceKey(
        strand="-",
        sequence_before_variant_locus="AAA",
        sequence_at_variant_locus="T",
        sequence_after_variant_locus="GGG")
    assert rsk1 != rsk_different_strand
    assert hash(rsk1) != hash(rsk_different_strand)
    assert str(rsk1) != str(rsk_different_strand)
    assert repr(rsk1) != repr(rsk_different_strand)


def test_reference_sequence_key_from_weird_deletion():
    # variant reads into the intron; want to make sure isovar skips over such cases

    variant = Variant("11", 106262686, "GTGAAGG", "", grcm38)
    transcript = grcm38.transcript_by_id("ENSMUST00000021049")
    sequence_key, exclusion = ReferenceSequenceKey.from_variant_and_transcript_with_reason(
        variant=variant,
        transcript=transcript,
        context_size=10)
    assert sequence_key is None, '%s\n%s' % (sequence_key, transcript)
    assert exclusion is not None
    assert exclusion.reason == "spans_splice_junction"
    assert exclusion.transcript_id == "ENSMUST00000021049"
    assert exclusion.strand == "+"
    assert exclusion.reference_name == "GRCm38"
    assert exclusion.variant_contig == "11"
    assert exclusion.variant_start == 106262686
    assert exclusion.variant_ref == "GTGAAGG"
    assert exclusion.variant_ref_length == 7
    assert 0 < exclusion.exonic_overlap_bases < 7
    assert ReferenceSequenceKey.from_variant_and_transcript(
        variant=variant, transcript=transcript, context_size=10) is None


def test_excluded_reference_context_distinguishes_splice_junction_mismatch_and_intronic():
    from isovar import reference_contexts_and_exclusions_for_variant
    from isovar.dna import reverse_complement_dna

    # 1. Minus-strand exon/intron boundary deletion on TP53-001 (GRCh38).
    tp53 = grch38.transcripts_by_name("TP53-001")[0]
    assert tp53.strand == "-"
    # Find an exon boundary (start of an exon where start-1 is intronic).
    exon = tp53.exons[1]
    exonic_part_cdna = tp53.sequence[tp53.spliced_offset(exon.start + 2):tp53.spliced_offset(exon.start) + 1]
    exonic_part_dna = reverse_complement_dna(exonic_part_cdna)
    # Deletion starting 2 bp into the intron and crossing 3 bp into the exon.
    minus_junction_del = Variant("17", exon.start - 2, "AA" + exonic_part_dna, "", grch38)
    key, excl = ReferenceSequenceKey.from_variant_and_transcript_with_reason(
        minus_junction_del, tp53, context_size=10)
    assert key is None and excl is not None
    assert excl.reason == "spans_splice_junction"
    assert excl.strand == "-"
    assert excl.exonic_overlap_bases == 3 and excl.variant_ref_length == 5
    assert excl.reference_name == "GRCh38"
    assert excl.to_dict()["reason"] == "spans_splice_junction"

    # 2. Junction-spanning deletion whose exonic bases ALSO disagree with transcript -> true mismatch.
    wrong_base = "C" if exonic_part_dna[0] != "C" else "T"
    bad_junction_del = Variant("17", exon.start - 2, "AA" + wrong_base + exonic_part_dna[1:], "", grch38)
    key_bad, excl_bad = ReferenceSequenceKey.from_variant_and_transcript_with_reason(
        bad_junction_del, tp53, context_size=10)
    assert key_bad is None and excl_bad is not None
    assert excl_bad.reason == "reference_sequence_mismatch"

    # 3. True exonic reference allele mismatch on + strand (BRCA2-001 5' UTR pos 32315479 is 'T').
    brca2 = grch38.transcripts_by_name("BRCA2-001")[0]
    wrong_ref_snv = Variant("13", 32315479, "G", "A", grch38)
    key_mm, excl_mm = ReferenceSequenceKey.from_variant_and_transcript_with_reason(
        wrong_ref_snv, brca2, context_size=10)
    assert key_mm is None and excl_mm is not None
    assert excl_mm.reason == "reference_sequence_mismatch"
    assert excl_mm.observed_transcript_ref == "T"
    assert excl_mm.expected_ref_on_transcript == "G"

    # 4. Intronic variant with zero exonic reference bases -> no_exonic_reference_bases.
    intronic_pos = exon.start - 10
    intronic_var = Variant("17", intronic_pos, "A", "G", grch38)
    key_in, excl_in = ReferenceSequenceKey.from_variant_and_transcript_with_reason(
        intronic_var, tp53, context_size=10)
    assert key_in is None and excl_in is not None
    assert excl_in.reason == "no_exonic_reference_bases"
    assert excl_in.exonic_overlap_bases == 0

    # 5. End-to-end helper exposes coding exclusions (start-codon & splice-junction) without losing variant.
    from isovar.reference_coding_sequence_key import ReferenceCodingSequenceKey

    utr_var = Variant("13", 32315479, "T", "A", grch38)
    ckey, cexcl = ReferenceCodingSequenceKey.from_variant_and_transcript_with_reason(
        utr_var, brca2, context_size=10)
    assert ckey is None and cexcl is not None
    assert cexcl.reason == "variant_before_or_in_start_codon"
    assert cexcl.transcript_id == brca2.id

    start_loss_var = Variant("17", 7676592, "CAT", "GGG", grch38)
    contexts, exclusions = reference_contexts_and_exclusions_for_variant(
        start_loss_var, context_size=10, transcript_id_whitelist={tp53.id})
    assert contexts == []
    assert len(exclusions) == 1
    assert exclusions[0].reason == "variant_before_or_in_start_codon"
    assert exclusions[0].transcript_id == tp53.id

    splice_del = Variant("11", 106262686, "GTGAAGG", "", grcm38)
    sp_contexts, sp_exclusions = reference_contexts_and_exclusions_for_variant(
        splice_del, context_size=10, transcript_id_whitelist={"ENSMUST00000021049"})
    assert sp_contexts == []
    assert len(sp_exclusions) == 1
    assert sp_exclusions[0].reason == "spans_splice_junction"
    assert sp_exclusions[0].reference_name == "GRCm38"
