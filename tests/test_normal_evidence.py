"""Reference confidence is explicit; neither missing calls nor caller copies provide it."""

import pysam
import pytest
from varcode import Variant

from isovar.normal_evidence import (
    NormalEvidencePolicy, assess_normal_record, literal_allele_key, normal_source_state, reconcile_normal_states,
)


def record(*, genotype=(0, 0), alleles=("A", "<NON_REF>"), start=99, stop=110,
           quality=40, depth=12, minimum_depth=10, passed=True):
    header = pysam.VariantHeader()
    header.contigs.add("chr1", length=1000)
    header.add_sample("normal.COLUMN")
    for name, number, kind in (("GT", 1, "String"), ("GQ", 1, "Integer"),
                               ("DP", 1, "Integer"), ("MIN_DP", 1, "Integer")):
        header.formats.add(name, number, kind, name)
    header.info.add("END", 1, "Integer", "End of reference block")
    row = header.new_record(contig="chr1", start=start, stop=stop, alleles=alleles)
    row.samples["normal.COLUMN"]["GT"] = genotype
    if quality is not None:
        row.samples["normal.COLUMN"]["GQ"] = quality
    if depth is not None:
        row.samples["normal.COLUMN"]["DP"] = depth
    if minimum_depth is not None:
        row.samples["normal.COLUMN"]["MIN_DP"] = minimum_depth
    if passed:
        row.filter.add("PASS")
    return row


TARGET = Variant("1", 105, "A", "G")
POLICY = NormalEvidencePolicy()


@pytest.mark.parametrize("assembly", ["GRCh37", "hg19", "b37", "NCBI37"])
def test_normal_allele_keys_keep_grch37_mitochondrial_references_distinct(assembly):
    # Trim a shared VCF anchor without moving either sequence's coordinates.
    keys = {name: literal_allele_key(name, 12994, "AT", "AC", reference_name=assembly)
            for name in ("M", "chrM", "CHRM", "MT", "chrMT", "mt")}
    assert keys["M"] == keys["chrM"] == keys["CHRM"] == ("chrM", 12995, "T", "C")
    assert keys["MT"] == keys["chrMT"] == keys["mt"] == ("MT", 12995, "T", "C")


@pytest.mark.parametrize("assembly", [None, "GRCh38", "hg38", "GRCm39"])
def test_other_build_normal_allele_keys_keep_mitochondrial_aliases(assembly):
    assert literal_allele_key("chrM", 100, "A", "G", reference_name=assembly) == (
        literal_allele_key("MT", 100, "A", "G", reference_name=assembly))


def assess(row, target=TARGET):
    return assess_normal_record(row, "normal.COLUMN", target, POLICY)


def state(rows, *, confidence=True):
    return normal_source_state([assess(row) for row in rows], (104, 105), reference_confidence=confidence)


def test_reference_block_spans_internal_locus():
    assert state([record()]) == "confidently_reference"


@pytest.mark.parametrize("kwargs", [dict(genotype=(None, None)), dict(genotype=(0, None)),
    dict(quality=None), dict(quality=19), dict(minimum_depth=None), dict(minimum_depth=0), dict(passed=False)])
def test_no_call_or_missing_confidence_never_becomes_reference(kwargs):
    evidence = assess(record(**kwargs))
    assert evidence["reference_interval"] is None and evidence["rejection_reasons"]
    assert state([record(**kwargs)]) == "uncalled"


def test_absence_states_remain_distinct():
    assert state([], confidence=True) == "uncalled"
    assert state([], confidence=False) == "variant_only_absence"
    assert reconcile_normal_states([]) == "unavailable"


def test_multiallelic_genotype_does_not_call_every_alt():
    row = record(genotype=(0, 2), alleles=("A", "G", "T"), start=104, stop=105)
    evidence = assess(row)
    assert evidence["called_alternate_indexes"] == [2]
    assert not evidence["target_allele_called"]
    assert state([row]) == "other_allele_observed"
    assert assess(row, Variant("1", 105, "A", "T"))["target_allele_called"]


def test_reference_alt_conflicts_are_preserved():
    alt = record(genotype=(0, 1), alleles=("A", "G"), start=104, stop=105)
    assert state([alt]) == "alternate_observed"
    assert state([record(), alt]) == "conflicting_calls"
    assert reconcile_normal_states(["confidently_reference", "alternate_observed"]) == "conflicting_calls"
    assert reconcile_normal_states(["confidently_reference", "other_allele_observed"]) == "conflicting_calls"


def test_duplicate_processing_products_do_not_outvote_conflicting_evidence():
    assert reconcile_normal_states(["confidently_reference"] * 9 + ["alternate_observed"]) == "conflicting_calls"


def test_structural_variant_reference_genotype_does_not_call_every_base_reference():
    assert assess(record(alleles=("A", "<DEL>")))["reference_interval"] is None


def test_whole_query_interval_requires_contiguous_reference_blocks():
    rows = [assess(record(start=99, stop=104)), assess(record(start=105, stop=110))]
    assert normal_source_state(rows, (103, 107), reference_confidence=True) == "uncalled"
    rows.append(assess(record(start=104, stop=105)))
    assert normal_source_state(rows, (103, 107), reference_confidence=True) == "confidently_reference"


def test_incompatible_explicit_reference_bases_do_not_establish_confidence():
    evidence = assess(record(start=104, stop=105, alleles=("C", "<NON_REF>")))
    assert evidence["rejection_reasons"] == ["reference_allele_mismatch"]
    assert evidence["reference_interval"] is None


@pytest.mark.parametrize("sample_filter,accepted", [("PASS", True), (("PASS",), True),
                                                  (("LowGQX", "HighDP"), False)])
def test_sample_filters_support_vcf_scalar_and_vector_fields(sample_filter, accepted):
    row = record()
    row.header.formats.add("FT", 1 if isinstance(sample_filter, str) else ".", "String", "Genotype filter")
    row.samples["normal.COLUMN"]["FT"] = sample_filter
    assert assess(row)["accepted"] is accepted


def test_strelka_indel_depth_is_declared_and_does_not_replace_block_minimum():
    row = record(genotype=(0, 1), start=104, stop=106, alleles=("AG", "A"), depth=None)
    row.header.formats.add("DPI", 1, "Integer", "Depth at the position preceding the indel")
    row.samples["normal.COLUMN"]["DPI"] = 12
    target = Variant("1", 105, "AG", "A")
    assert not assess_normal_record(row, "normal.COLUMN", target, POLICY)["accepted"]
    policy = NormalEvidencePolicy(indel_depth_field="DPI")
    result = assess_normal_record(row, "normal.COLUMN", target, policy)
    assert result["accepted"] and result["target_allele_called"]
    assert (result["depth_field"], result["depth"]) == ("DPI", 12)
    block = record(minimum_depth=None)
    block.header.formats.add("DPI", 1, "Integer", "Indel depth")
    block.samples["normal.COLUMN"]["DPI"] = 100
    assert not assess_normal_record(block, "normal.COLUMN", TARGET, policy)["accepted"]


@pytest.mark.parametrize("value", [-1, True, 1.5, float("nan"), "20"])
def test_thresholds_require_nonnegative_integers(value):
    with pytest.raises(ValueError, match="nonnegative integers"):
        NormalEvidencePolicy(minimum_depth=value)


def test_one_base_and_multi_base_gvcf_blocks_enforce_min_dp_distinct_from_per_site_calls(tmp_path):
    """#1005: Single- and multi-base gVCF blocks gate on MIN_DP; per-site calls gate on DP."""
    vcf_path = tmp_path / "gvcf_blocks.vcf"
    vcf_path.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "##contig=<ID=1,length=200>",
                '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
                '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
                '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum depth">',
                '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tN",
                # 1-base block with END=POS and low MIN_DP=1 despite DP=20
                "1\t10\t.\tA\t<NON_REF>\t.\tPASS\tEND=10\tGT:DP:MIN_DP:GQ\t0/0:20:1:60",
                # Multi-base block with low MIN_DP=1 despite DP=20
                "1\t20\t.\tA\t<NON_REF>\t.\tPASS\tEND=25\tGT:DP:MIN_DP:GQ\t0/0:20:1:60",
                # 1-base block with END=POS and missing MIN_DP
                "1\t30\t.\tA\t<NON_REF>\t.\tPASS\tEND=30\tGT:DP:GQ\t0/0:20:60",
                # 1-base block with END=POS and sufficient MIN_DP=15
                "1\t40\t.\tA\t<NON_REF>\t.\tPASS\tEND=40\tGT:DP:MIN_DP:GQ\t0/0:20:15:60",
                # 1-base block with impossible MIN_DP > DP
                "1\t50\t.\tA\t<NON_REF>\t.\tPASS\tEND=50\tGT:DP:MIN_DP:GQ\t0/0:10:20:60",
                # Per-site reference call (no END, no MIN_DP) uses DP
                "1\t60\t.\tA\t<NON_REF>\t.\tPASS\t.\tGT:DP:GQ\t0/0:20:60",
                # Ordinary literal site uses DP
                "1\t70\t.\tA\tC\t.\tPASS\t.\tGT:DP:GQ\t0/0:20:60",
                # Symbolic SV uses DP and never establishes reference_interval
                "1\t80\t.\tA\t<DEL>\t.\tPASS\tEND=95\tGT:DP:GQ\t0/0:20:60",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    by_pos = {}
    with pysam.VariantFile(vcf_path) as reader:
        for rec in reader:
            by_pos[rec.pos] = assess_normal_record(
                rec, "N", Variant("1", rec.pos, "A", "C"), POLICY
            )

    # 1-base and multi-base low MIN_DP blocks both fail on MIN_DP.
    for pos in (10, 20):
        ev = by_pos[pos]
        assert ev["record_kind"] == "reference_block"
        assert ev["depth_field"] == "MIN_DP"
        assert ev["depth"] == 1
        assert not ev["accepted"]
        assert "minimum_depth_unavailable_or_low" in ev["rejection_reasons"]
        assert ev["reference_interval"] is None

    # 1-base block with missing MIN_DP fails on MIN_DP.
    assert by_pos[30]["record_kind"] == "reference_block"
    assert by_pos[30]["depth_field"] == "MIN_DP"
    assert by_pos[30]["depth"] is None
    assert not by_pos[30]["accepted"]
    assert "minimum_depth_unavailable_or_low" in by_pos[30]["rejection_reasons"]

    # 1-base block with sufficient MIN_DP succeeds as a reference block.
    assert by_pos[40]["record_kind"] == "reference_block"
    assert by_pos[40]["depth_field"] == "MIN_DP"
    assert by_pos[40]["depth"] == 15
    assert by_pos[40]["accepted"]
    assert by_pos[40]["reference_interval"] == [39, 40]

    # Impossible MIN_DP > DP reports diagnostic rejection.
    assert not by_pos[50]["accepted"]
    assert "inconsistent_block_depth" in by_pos[50]["rejection_reasons"]

    # Per-site reference call (no END, no MIN_DP) uses DP.
    assert by_pos[60]["record_kind"] == "per_site_reference"
    assert by_pos[60]["depth_field"] == "DP"
    assert by_pos[60]["accepted"]
    assert by_pos[60]["reference_interval"] == [59, 60]

    # Ordinary literal site uses DP.
    assert by_pos[70]["record_kind"] == "literal_site"
    assert by_pos[70]["depth_field"] == "DP"
    assert by_pos[70]["accepted"]
    assert by_pos[70]["reference_interval"] == [69, 70]

    # Symbolic SV uses DP and never claims base-level reference confidence.
    assert by_pos[80]["record_kind"] == "symbolic_variant"
    assert by_pos[80]["depth_field"] == "DP"
    assert by_pos[80]["accepted"]
    assert by_pos[80]["reference_interval"] is None


def test_called_gvcf_placeholder_is_rejected_and_distinct_from_identified_alt():
    """#1006: Called <NON_REF>/<*> is rejected rather than reported as other_allele_observed."""
    target = Variant("1", 10, "A", "C")
    header = pysam.VariantHeader()
    header.contigs.add("1", length=200)
    header.add_sample("N")
    for name, kind in (("GT", "String"), ("DP", "Integer"), ("MIN_DP", "Integer"), ("GQ", "Integer")):
        header.formats.add(name, 1, kind, name)

    def make_ev(alleles, gt):
        rec = header.new_record(contig="1", start=9, stop=10, alleles=alleles, filter="PASS")
        rec.samples["N"].update({"GT": gt, "DP": 20, "MIN_DP": 20, "GQ": 60})
        return assess_normal_record(rec, "N", target, POLICY)

    # Called placeholder (<NON_REF> or <*>) is rejected with reason and retains genotype/symbols.
    for symbol in ("<NON_REF>", "<*>"):
        ev = make_ev(("A", symbol), (0, 1))
        assert not ev["accepted"]
        assert ev["rejection_reasons"] == ["called_non_ref_placeholder_allele"]
        assert ev["genotype"] == [0, 1]
        assert ev["alternates"] == [symbol]
        assert ev["called_placeholder_indexes"] == [1]
        st = normal_source_state([ev], (9, 10), reference_confidence=True)
        assert st == "uncalled"
        # Reconciliation preserves distinction and avoids fabricating a conflict with reference.
        assert reconcile_normal_states(["confidently_reference", st]) == "confidently_reference"
        assert reconcile_normal_states([st]) == "uncalled"

    # Homozygous reference with uncalled placeholder still establishes reference confidence.
    hom_ref = make_ev(("A", "<NON_REF>"), (0, 0))
    assert hom_ref["accepted"] and hom_ref["called_placeholder_indexes"] == []
    assert normal_source_state([hom_ref], (9, 10), reference_confidence=True) == "confidently_reference"

    # Literal target alongside uncalled placeholder -> alternate_observed.
    lit_target = make_ev(("A", "C", "<NON_REF>"), (0, 1))
    assert lit_target["accepted"] and lit_target["target_allele_called"]
    assert normal_source_state([lit_target], (9, 10), reference_confidence=True) == "alternate_observed"

    # Distinct literal alternate alongside uncalled placeholder -> other_allele_observed.
    lit_other = make_ev(("A", "G", "<NON_REF>"), (0, 1))
    assert lit_other["accepted"] and not lit_other["target_allele_called"]
    assert normal_source_state([lit_other], (9, 10), reference_confidence=True) == "other_allele_observed"
    assert reconcile_normal_states(["confidently_reference", "other_allele_observed"]) == "conflicting_calls"


def test_assess_normal_record_normalizes_lowercase_soft_masked_alleles():
    """#988: Soft-masked lowercase REF/ALT bases in VCF/gVCF match uppercase target variants."""
    target = Variant("1", 105, "A", "G")
    lower_alt = record(genotype=(0, 1), alleles=("a", "g"), start=104, stop=105, minimum_depth=None)
    ev = assess(lower_alt, target=target)
    assert ev["accepted"]
    assert ev["rejection_reasons"] == []
    assert ev["target_allele_called"] is True
    assert normal_source_state([ev], (104, 105), reference_confidence=True) == "alternate_observed"

    lower_ref_block = record(genotype=(0, 0), alleles=("a", "<NON_REF>"), start=104, stop=105)
    ev_ref = assess(lower_ref_block, target=target)
    assert ev_ref["accepted"]
    assert ev_ref["reference_interval"] == [104, 105]

    lower_indel = record(genotype=(0, 1), alleles=("ag", "a"), start=104, stop=106, minimum_depth=None)
    ev_indel = assess(lower_indel, target=Variant("1", 105, "AG", "A"))
    assert ev_indel["accepted"]
    assert ev_indel["target_allele_called"] is True


def test_dot_alt_gvcf_reference_blocks_require_min_dp_and_skip_eager_info_end_format(tmp_path, monkeypatch):
    """#1019 & #1029: ALT=. gVCF reference blocks gate on MIN_DP; literal/multi-bp/MIN_DP records avoid str(record)."""
    import isovar.normal_evidence as normal_evidence

    vcf_path = tmp_path / "dot_alt.g.vcf"
    vcf_path.write_text(
        "\n".join([
            "##fileformat=VCFv4.2",
            "##contig=<ID=1,length=200>",
            '##INFO=<ID=END,Number=1,Type=Integer,Description="Stop position of the interval">',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
            '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum depth in block">',
            '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tN",
            # Multi-base ALT=. block (Strelka2/DRAGEN/bcftools): DP=20, MIN_DP=1 -> rejected!
            "1\t10\t.\tA\t.\t.\tPASS\tEND=25\tGT:DP:MIN_DP:GQ\t0/0:20:1:60",
            # Multi-base ALT=. block with sufficient MIN_DP=12 -> accepted reference_block.
            "1\t30\t.\tA\t.\t.\tPASS\tEND=35\tGT:DP:MIN_DP:GQ\t0/0:20:12:60",
            # 1-base ALT=. block with END=40 and missing MIN_DP -> rejected reference_block.
            "1\t40\t.\tA\t.\t.\tPASS\tEND=40\tGT:DP:GQ\t0/0:20:60",
            # 1-base ALT=. block with MIN_DP=25 > DP=20 -> inconsistent_block_depth.
            "1\t50\t.\tA\t.\t.\tPASS\tEND=50\tGT:DP:MIN_DP:GQ\t0/0:20:25:60",
            # Per-site ALT=. without END or MIN_DP -> per_site_reference using DP.
            "1\t60\t.\tA\t.\t.\tPASS\t.\tGT:DP:GQ\t0/0:20:60",
            # Ordinary literal SNV -> literal_site using DP.
            "1\t70\t.\tA\tG\t.\tPASS\t.\tGT:DP:GQ\t0/1:20:60",
        ])
        + "\n",
        encoding="utf-8",
    )

    info_end_calls = []
    real_declares = normal_evidence.record_declares_info_end

    def spy_declares(rec):
        info_end_calls.append(rec.pos)
        return real_declares(rec)

    monkeypatch.setattr(normal_evidence, "record_declares_info_end", spy_declares)

    by_pos = {}
    with pysam.VariantFile(vcf_path) as reader:
        for rec in reader:
            by_pos[rec.pos] = assess_normal_record(
                rec, "N", Variant("1", rec.pos, "A", "C"), POLICY
            )

    # Multi-base ALT=. low MIN_DP block fails MIN_DP gating.
    assert by_pos[10]["record_kind"] == "reference_block"
    assert by_pos[10]["depth_field"] == "MIN_DP"
    assert by_pos[10]["depth"] == 1
    assert not by_pos[10]["accepted"]
    assert "minimum_depth_unavailable_or_low" in by_pos[10]["rejection_reasons"]
    assert by_pos[10]["reference_interval"] is None

    # Multi-base ALT=. sufficient MIN_DP block succeeds.
    assert by_pos[30]["record_kind"] == "reference_block"
    assert by_pos[30]["depth_field"] == "MIN_DP"
    assert by_pos[30]["accepted"]
    assert by_pos[30]["reference_interval"] == [29, 35]

    # 1-bp ALT=. END=40 without MIN_DP is rejected on MIN_DP.
    assert by_pos[40]["record_kind"] == "reference_block"
    assert by_pos[40]["depth_field"] == "MIN_DP"
    assert not by_pos[40]["accepted"]
    assert "minimum_depth_unavailable_or_low" in by_pos[40]["rejection_reasons"]

    # MIN_DP > DP triggers inconsistent_block_depth on ALT=. block.
    assert by_pos[50]["record_kind"] == "reference_block"
    assert not by_pos[50]["accepted"]
    assert "inconsistent_block_depth" in by_pos[50]["rejection_reasons"]

    # Per-site ALT=. without END or MIN_DP uses DP.
    assert by_pos[60]["record_kind"] == "per_site_reference"
    assert by_pos[60]["depth_field"] == "DP"
    assert by_pos[60]["accepted"]
    assert by_pos[60]["reference_interval"] == [59, 60]

    # #1029: record_declares_info_end only runs for 1-bp ref-only records lacking MIN_DP (pos 40 & 60),
    # never for multi-base blocks (10, 30), MIN_DP blocks (50), or literal SNVs (70).
    assert info_end_calls == [40, 60]
