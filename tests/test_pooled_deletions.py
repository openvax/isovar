"""Deletion evidence in technical libraries and an independent normal (#900)."""

import pysam
import pytest
from varcode import StructuralVariant, Variant
from varcode.sv_allele_parser import parse_symbolic_alt

from isovar import ReadCollector, run_isovar
from isovar.normal_rna import NormalRNAEvidence
from isovar.read_identity import source_library_ids
from isovar.sample_manifest import PooledAlignmentFiles
from tests.test_sv_integration import _make_single_contig_multi_exon_genome


def deletion_pair(span):
    genome, first, middle, last = _make_single_contig_multi_exon_genome()
    tx = genome.transcript_by_id("ENST_MULTI1")
    end = 1024 + span
    tx.exons[-1].start = end - 5
    tx.exons[-1].end = tx.end = end + 21
    tx.exon_intervals = [(e.start, e.end) for e in tx.exons]
    ref = first[24:] + "C" * 170 + middle + "C" * (span - 212) + last[:6]
    anchor = first[23]
    literal = Variant("1", 1024, anchor + ref, anchor, genome)
    symbolic = parse_symbolic_alt("1", 1024, anchor, "<DEL>", {"END": end}, genome=genome)
    return literal, symbolic, first[:24] + last[6:]


def write_library(path, span, seq, *, contig="1", n=3, gap="D", interior=0):
    header = dict(SQ=[dict(SN=contig, LN=span + 30000)], RG=[dict(ID="rg")])
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        def emit(name, pos, cigar, bases):
            read = pysam.AlignedSegment(out.header)
            read.query_name = name
            read.reference_id = 0
            read.reference_start = pos
            read.cigarstring = cigar
            read.query_sequence = bases
            read.query_qualities = pysam.qualitystring_to_array("I" * len(bases))
            read.mapping_quality = 60
            read.set_tag("RG", "rg")
            out.write(read)

        for i in range(n):
            emit(f"frag{i}", 1000, f"24M{span}{gap}21M", seq)
        for i in range(interior):
            emit(f"noise{i}", 1024 + span // 2, "30M", "C" * 30)
    pysam.index(str(path))
    return path


class RecordingBam:
    def __init__(self, bam):
        self.bam = bam
        self.queries = []
        self.scanned = 0

    def __getattr__(self, name):
        return getattr(self.bam, name)

    def fetch(self, contig, start, end, **kwargs):
        self.queries.append((contig, start, end))
        for read in self.bam.fetch(contig, start, end, **kwargs):
            self.scanned += 1
            yield read


@pytest.mark.parametrize("span", [1000, 1001, 50_000, 2_630_382])
def test_pooled_deletions_and_normal_across_local_limit(tmp_path, monkeypatch, span):
    monkeypatch.setattr(StructuralVariant, "effects", lambda *a, **kw: [])
    literal, symbolic, seq = deletion_pair(span)
    noise = 200 if span >= 50_000 else 0
    a = write_library(tmp_path / "a.bam", span, seq, interior=noise)
    b = write_library(tmp_path / "b.bam", span, seq, interior=noise)
    normal = write_library(tmp_path / "normal.bam", span, seq, n=2, interior=noise)
    with pysam.AlignmentFile(a) as fa, pysam.AlignmentFile(b) as fb, pysam.AlignmentFile(normal) as fn:
        left, right = RecordingBam(fa), RecordingBam(fb)
        pool = PooledAlignmentFiles("tumor", [("a", left), ("b", right)])
        r_lit, = run_isovar([literal], pool, normal_bam=normal, nc_orf_catalog=None)
        r_sym, = run_isovar([symbolic], pool, normal_bam=normal, nc_orf_catalog=None)
        assert r_lit.variant == literal and r_sym.variant == symbolic
        for r in (r_lit, r_sym):
            assert r.num_alt_fragments == r.num_alt_reads == 6
            assert source_library_ids(r.read_evidence.alt_reads) == ("a", "b")
            assert r.top_protein_sequence.amino_acids == "MAEGSKVLDYINQK"
            assert r.top_protein_sequence.num_supporting_fragments == 6
            assert r.normal_rna.status == "alt_observed"
            assert r.normal_rna.alt == 2
            if span > 1000:
                control = RecordingBam(fn)
                assert NormalRNAEvidence.collect(r, control, ReadCollector()) == r.normal_rna
                assert control.queries == [("1", 1023, 1025)]
                assert control.scanned == 2
                assert r.sv_rna_result["budget"]["read_groups"] == 6
        if noise:
            for bam in (left, right):
                assert all(end <= 11_025 or start >= 1024 + span - 10_000 for _, start, end in bam.queries)
                assert bam.scanned <= 24  # two inputs, two breakpoints, discovery + OEA
        # Combined literal + symbolic representation deduplicates to a single result.
        deduped = run_isovar([literal, symbolic], pool, normal_bam=normal, nc_orf_catalog=None)
        assert [r.variant for r in deduped] == [literal]


def test_independent_normal_filters_aliases_and_limits(tmp_path, monkeypatch):
    monkeypatch.setattr(StructuralVariant, "effects", lambda *a, **kw: [])
    literal, symbolic, seq = deletion_pair(50000)
    a = write_library(tmp_path / "a.bam", 50000, seq)
    b = write_library(tmp_path / "b.bam", 50000, seq, contig="chr1")
    normal = write_library(tmp_path / "normal.bam", 50000, seq, gap="N")
    empty = write_library(tmp_path / "empty.bam", 50000, seq, n=0)
    with pysam.AlignmentFile(a) as fa, pysam.AlignmentFile(b) as fb:
        pool = PooledAlignmentFiles("tumor", [("a", fa), ("b", fb)])
        r, = run_isovar([symbolic], pool, normal_bam=normal, nc_orf_catalog=None)
        assert r.num_alt_fragments == 6
        assert r.normal_rna.status == "no_coverage"
        assert r.normal_rna.alt == 0
        with pysam.AlignmentFile(normal) as spliced:
            # These records cost scans but require no query sequence.
            def status(**limits):
                return NormalRNAEvidence.collect(r, spliced, ReadCollector(), sv_options=limits).status
            assert status(max_query_bases=1) == "no_coverage"
            assert status(max_scanned_records=1) == "unassessed"
        r, = run_isovar([literal], pool, normal_bam=empty, nc_orf_catalog=None)
        assert r.normal_rna.status == "no_coverage" and r.num_alt_fragments == 6
        r, = run_isovar([literal], pool, normal_bam=normal, nc_orf_catalog=None,
                         sv_options={"max_scanned_records": 1})
        assert r.sv_rna_result["status"] == "unassessed"
        assert r.num_alt_fragments == 0 and r.top_protein_sequence is None
        assert r.normal_rna.status == "unassessed"
        assert r.normal_rna.alt is r.normal_rna.ref is r.normal_rna.other is None


def test_mixed_pool_preserves_normal_and_candidate_scopes(tmp_path, monkeypatch):
    from isovar.rna_candidates import candidates_from_result

    monkeypatch.setattr(StructuralVariant, "effects", lambda *a, **kw: [])
    literal, _, seq = deletion_pair(50000)
    a = write_library(tmp_path / "a.bam", 50000, seq)
    b = write_library(tmp_path / "b.bam", 50000, seq)
    normal = write_library(tmp_path / "control.bam", 50000, seq, n=1)
    snv = Variant("1", 1010, seq[9], "C" if seq[9] != "C" else "A", literal.genome)
    with pysam.AlignmentFile(a) as fa, pysam.AlignmentFile(b) as fb:
        pool = PooledAlignmentFiles("tumor", [("a", fa), ("b", fb)])
        small, deletion = run_isovar([snv, literal], pool, normal_bam=normal, nc_orf_catalog=None)
        assert small.variant == snv and small.num_ref_reads == 6
        assert small.normal_rna.ref == 1
        assert deletion.num_alt_reads == 6 and deletion.normal_rna.alt == 1
        candidates = candidates_from_result(deletion, sample_id="tumor", source="pooled:tumor[a,b]")
        assert candidates.candidates
        assert all(c.origin["normal_rna"]["num_normal_alt_reads"] == 1 for c in candidates)
        assert deletion.to_record()["num_normal_alt_reads"] == 1
        # The same names in the two source files retain their original SAM tags.
        assert next(fa.fetch("1", 1000, 1001)).get_tag("RG") == "rg"


@pytest.mark.parametrize("span", [1000, 1001])
def test_normal_deletion_distinguishes_ref_unknown_filter_and_budget(tmp_path, monkeypatch, span):
    from types import SimpleNamespace

    def unavailable(*args):
        assert span <= 1000
        raise KeyError("unavailable reference")

    monkeypatch.setattr("isovar.variant_helpers.reference_range", unavailable)
    literal, symbolic, seq = deletion_pair(span)
    path = tmp_path / "control.bam"
    with pysam.AlignmentFile(path, "wb", header=dict(SQ=[dict(SN="1", LN=10000)])) as out:
        read = pysam.AlignedSegment(out.header)
        read.query_name = "reference"
        read.reference_id = 0
        read.reference_start = 1000
        read.query_sequence = seq[:24] + literal.ref + seq[24:]
        read.cigarstring = f"{len(read.query_sequence)}M"
        read.query_qualities = pysam.qualitystring_to_array("I" * len(read.query_sequence))
        read.mapping_quality = 60
        out.write(read)
    pysam.index(str(path))

    with pysam.AlignmentFile(path) as f:
        def normal(variant, collector=None, vcf_info=None, **limits):
            return NormalRNAEvidence.collect(SimpleNamespace(variant=variant), f, collector or ReadCollector(),
                                             sv_options=limits, vcf_info=vcf_info)
        assert normal(literal).ref == 1
        assert normal(symbolic).status == "unresolved_reference"
        assert normal(symbolic).ref is None
        assert normal(literal, ReadCollector(read_filter=lambda read: False)).status == "no_coverage"
        assert normal(symbolic, max_query_bases=100).status == "unassessed"
        assert normal(symbolic, vcf_info={"INSSEQ": "GC"}).status == "unsupported_variant"
        uncertain = StructuralVariant("1", 1024, "DEL", end=2025, ci_start=(-2, 3), genome=literal.genome)
        assert normal(uncertain).status == "unsupported_variant"


def test_normal_rna_collect_batch_windows_small_variants_and_matches_collect(tmp_path):
    """#1027: NormalRNAEvidence.collect_batch shares windowed BAM fetches and matches collect() exactly."""
    from types import SimpleNamespace

    literal, _symbolic, seq = deletion_pair(120)
    v_alt = Variant("1", 1010, seq[9], "G" if seq[9] != "G" else "A", genome=literal.genome)
    v_ref = Variant("1", 1015, seq[14], "C" if seq[14] != "C" else "T", genome=literal.genome)
    v_miss = Variant("missing_chr", 1010, "A", "G", genome=literal.genome)

    read_seq = list(seq[:24] + literal.ref + seq[24:])
    read_seq[9] = v_alt.alt
    read_str = "".join(read_seq)

    path = tmp_path / "normal_batch.bam"
    with pysam.AlignmentFile(path, "wb", header=dict(SQ=[dict(SN="1", LN=10000)])) as out:
        seg = pysam.AlignedSegment(out.header)
        seg.query_name = "norm1"
        seg.reference_id = 0
        seg.reference_start = 1000
        seg.query_sequence = read_str
        seg.cigarstring = f"{len(read_str)}M"
        seg.query_qualities = pysam.qualitystring_to_array("I" * len(read_str))
        seg.mapping_quality = 60
        out.write(seg)
    pysam.index(str(path))

    rc = ReadCollector()
    stubs = [SimpleNamespace(variant=v) for v in (v_alt, v_ref, v_miss)]
    fetches = []

    class _CountingBam:
        def __init__(self, inner):
            self._inner = inner

        def fetch(self, contig, start=None, end=None, *args, **kwargs):
            fetches.append((contig, start, end))
            return self._inner.fetch(contig, start, end, *args, **kwargs)

        def __getattr__(self, name):
            return getattr(self._inner, name)

    with pysam.AlignmentFile(path) as raw:
        expected = [NormalRNAEvidence.collect(s, raw, rc) for s in stubs]
        batched = NormalRNAEvidence.collect_batch(stubs, _CountingBam(raw), rc)

    assert batched == expected
    assert [b.status for b in batched] == ["alt_observed", "ref_observed", "unresolved_contig"]
    # Both nearby SNVs on contig 1 were fetched in one shared BAM window instead of two.
    assert len(fetches) == 1


def test_normal_rna_insertion_representational_equivalence(tmp_path):
    """#1092: NormalRNAEvidence treats literal and sequence-resolved SV insertions identically."""
    from types import SimpleNamespace

    literal_del, _symbolic_del, seq = deletion_pair(120)
    ins_seq = "ACGTGCATGC" * 130  # 1300 bp insertion
    v_lit = Variant("1", 1024, "", ins_seq, genome=literal_del.genome)
    v_sv_asm = StructuralVariant(
        "1", 1024, "INS", alt_assembly=ins_seq, genome=literal_del.genome, normalize_contig_names=False
    )
    v_sv_info = StructuralVariant(
        "1", 1024, "INS", genome=literal_del.genome, normalize_contig_names=False
    )
    v_sv_imprecise = StructuralVariant(
        "1", 1024, "INS", alt_assembly=ins_seq, info={"IMPRECISE": True},
        genome=literal_del.genome, normalize_contig_names=False,
    )

    right_flank = seq[24:]
    path = tmp_path / "normal_ins.bam"
    with pysam.AlignmentFile(path, "wb", header=dict(SQ=[dict(SN="1", LN=10000)])) as out:
        r_alt = pysam.AlignedSegment(out.header)
        r_alt.query_name = "long_ins_alt"
        r_alt.reference_id = 0
        r_alt.reference_start = 1000
        r_alt.query_sequence = seq[:24] + ins_seq + right_flank
        r_alt.cigarstring = f"24M{len(ins_seq)}I{len(right_flank)}M"
        r_alt.query_qualities = pysam.qualitystring_to_array("I" * len(r_alt.query_sequence))
        r_alt.mapping_quality = 60
        out.write(r_alt)

        r_ref = pysam.AlignedSegment(out.header)
        r_ref.query_name = "long_ins_ref"
        r_ref.reference_id = 0
        r_ref.reference_start = 1000
        r_ref.query_sequence = seq[:24] + right_flank
        r_ref.cigarstring = f"{24 + len(right_flank)}M"
        r_ref.query_qualities = pysam.qualitystring_to_array("I" * len(r_ref.query_sequence))
        r_ref.mapping_quality = 60
        out.write(r_ref)
    pysam.index(str(path))

    rc = ReadCollector()
    with pysam.AlignmentFile(path) as bam:
        ev_lit = NormalRNAEvidence.collect(SimpleNamespace(variant=v_lit), bam, rc)
        ev_asm = NormalRNAEvidence.collect(SimpleNamespace(variant=v_sv_asm), bam, rc)
        ev_info = NormalRNAEvidence.collect(
            SimpleNamespace(variant=v_sv_info), bam, rc, vcf_info={"SVINSSEQ": ins_seq}
        )
        ev_imp = NormalRNAEvidence.collect(SimpleNamespace(variant=v_sv_imprecise), bam, rc)
        batched = NormalRNAEvidence.collect_batch(
            [
                SimpleNamespace(variant=v_lit),
                SimpleNamespace(variant=v_sv_asm),
                SimpleNamespace(variant=v_sv_info),
                SimpleNamespace(variant=v_sv_imprecise),
            ],
            bam,
            rc,
            vcf_info_by_variant={v_sv_info: {"SVINSSEQ": ins_seq}},
        )

    assert ev_lit.status == "alt_observed"
    assert ev_lit.alt == 1 and ev_lit.ref == 1 and ev_lit.other == 0
    assert ev_asm == ev_lit
    assert ev_info == ev_lit
    assert ev_imp.status == "unsupported_variant"
    assert batched == [ev_lit, ev_asm, ev_info, ev_imp]
