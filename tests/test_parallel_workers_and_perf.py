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

"""Tests for high-depth optimizations, cross-process pickling, and bounded worker parallelism (#89)."""

import pickle
from pathlib import Path

import pandas as pd
import pysam
import pytest
from pyensembl import ensembl_grch37
from varcode import Variant

from isovar import (
    AlleleRead,
    LibraryInput,
    ReadCollector,
    SampleGroup,
    VariantSequence,
    run_isovar,
)
from isovar.cli import isovar_main


def _exon_window(tx_id: str):
    tx = ensembl_grch37.transcript_by_id(tx_id)
    cds_coords = list(tx.start_codon_positions) + list(tx.stop_codon_positions)
    exon = [
        e for e in tx.exons
        if e.end - e.start >= 120
        and e.start >= min(cds_coords)
        and e.end <= max(cds_coords)
    ][0]
    offset = 0
    exon_tx_seq = None
    for ex in tx.exons:
        ex_len = ex.end - ex.start + 1
        if ex.id == exon.id:
            exon_tx_seq = tx.sequence[offset : offset + ex_len]
            break
        offset += ex_len
    assert exon_tx_seq is not None
    comp = str.maketrans("ACGT", "TGCA")
    genomic_seq = exon_tx_seq.translate(comp)[::-1] if tx.strand == "-" else exon_tx_seq
    return tx, exon, genomic_seq


def _write_indexed_bam(path: Path, header: dict, specs: list[dict]) -> Path:
    unsorted = path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for spec in specs:
            seg = pysam.AlignedSegment(out.header)
            seg.query_name = spec["qname"]
            seg.query_sequence = spec["seq"]
            seg.flag = spec.get("flag", 0)
            seg.reference_id = spec.get("reference_id", 0)
            seg.reference_start = spec["start"]
            seg.mapping_quality = spec.get("mapq", 60)
            seg.cigartuples = spec.get("cigartuples", [(0, len(spec["seq"]))])
            seg.query_qualities = pysam.qualitystring_to_array("I" * len(spec["seq"]))
            out.write(seg)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    unsorted.unlink()
    return path


def test_allele_read_and_variant_sequence_reset_hash_cache_on_unpickle():
    """#89: Pickling must never carry process-local PYTHONHASHSEED hashes across processes."""
    r = AlleleRead(
        prefix="AAA",
        allele="G",
        suffix="CCC",
        name="r1",
        source_alignments=((("RG1", "r1", 0), (0, 10, "7M", False)),),
    )
    _ = hash(r)
    assert r._hash_cache is not None
    # Simulate a hash computed under a different process PYTHONHASHSEED.
    r._hash_cache = 123456789
    restored_r = pickle.loads(pickle.dumps(r))
    assert restored_r._hash_cache is None
    assert hash(restored_r) != 123456789
    assert restored_r in {
        AlleleRead(
            prefix="AAA",
            allele="G",
            suffix="CCC",
            name="r1",
            source_alignments=((("RG1", "r1", 0), (0, 10, "7M", False)),),
        )
    }

    vs = VariantSequence(prefix="AAA", alt="G", suffix="CCC", reads={restored_r})
    _ = hash(vs)
    vs._hash_cache = 987654321
    restored_vs = pickle.loads(pickle.dumps(vs))
    assert restored_vs._hash_cache is None
    assert hash(restored_vs) == hash(vs) or restored_vs == vs


def test_windowed_predecoded_collection_matches_single_variant_collection(tmp_path):
    """#89: Hoisted per-read CIGAR/sequence decoding matches per-variant collection bit-for-bit."""
    tx, exon, gseq = _exon_window("ENST00000269305")
    alt_map = {"A": "G", "G": "A", "C": "T", "T": "C"}

    # Mix SNVs, an insertion, and a deletion inside one windowed exon.
    v_snv1 = Variant(tx.contig, exon.start + 15, gseq[15], alt_map[gseq[15]], ensembl_grch37)
    v_del = Variant(tx.contig, exon.start + 30, gseq[30:33], "", ensembl_grch37)
    v_ins = Variant(tx.contig, exon.start + 45, "", "AC", ensembl_grch37)
    v_snv2 = Variant(tx.contig, exon.start + 60, gseq[60], alt_map[gseq[60]], ensembl_grch37)
    variants = [v_snv1, v_del, v_ins, v_snv2]

    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": str(tx.contig), "LN": 81195210}],
    }
    start0 = exon.start - 1

    snv_both = list(gseq)
    snv_both[15] = v_snv1.alt
    snv_both[60] = v_snv2.alt
    del_seq = gseq[:30] + gseq[33:]
    ins_seq = gseq[:46] + "AC" + gseq[46:]
    # Intron skip spanning v_del (30..33)
    skip_seq = gseq[:20] + gseq[40:]

    bam = _write_indexed_bam(
        tmp_path / "mixed.bam",
        header,
        [
            {"qname": "ref1", "seq": gseq, "start": start0},
            {"qname": "snv1", "seq": "".join(snv_both), "start": start0},
            {
                "qname": "del1",
                "seq": del_seq,
                "start": start0,
                "cigartuples": [(0, 30), (2, 3), (0, len(gseq) - 33)],
            },
            {
                "qname": "ins1",
                "seq": ins_seq,
                "start": start0,
                "cigartuples": [(0, 46), (1, 2), (0, len(gseq) - 46)],
            },
            {
                "qname": "skip1",
                "seq": skip_seq,
                "start": start0,
                "cigartuples": [(0, 20), (3, 20), (0, len(gseq) - 40)],
            },
        ],
    )
    rc = ReadCollector()
    with pysam.AlignmentFile(str(bam)) as handle:
        windowed = list(rc.read_evidence_generator(variants, handle))
        single = [(v, rc.read_evidence_for_variant(v, handle)) for v in variants]
    assert windowed == single


def test_num_workers_equivalence_input_order_phasing_and_germline(tmp_path):
    """#89: num_workers=1, 2, 4 produce exact equivalent results, input order, and phasing."""
    alt_map = {"A": "G", "G": "A", "C": "T", "T": "C"}
    tx1, ex1, gs1 = _exon_window("ENST00000269305")  # chr 17 TP53
    tx2, ex2, gs2 = _exon_window("ENST00000288602")  # chr 7 BRAF

    # Interleave variants across two chromosomes to test exact input-order restoration.
    v17_a = Variant(tx1.contig, ex1.start + 15, gs1[15], alt_map[gs1[15]], ensembl_grch37)
    v7_a = Variant(tx2.contig, ex2.start + 15, gs2[15], alt_map[gs2[15]], ensembl_grch37)
    v17_b = Variant(tx1.contig, ex1.start + 30, gs1[30], alt_map[gs1[30]], ensembl_grch37)
    v7_b = Variant(tx2.contig, ex2.start + 30, gs2[30], alt_map[gs2[30]], ensembl_grch37)
    v17_germ = Variant(tx1.contig, ex1.start + 45, gs1[45], alt_map[gs1[45]], ensembl_grch37)
    variants = [v17_a, v7_a, v17_b, v7_b]

    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [
            {"SN": str(tx1.contig), "LN": 81195210},
            {"SN": str(tx2.contig), "LN": 159138663},
        ],
    }

    s17_cis = list(gs1)
    s17_cis[15] = v17_a.alt
    s17_cis[30] = v17_b.alt
    s17_cis[45] = v17_germ.alt
    s7_cis = list(gs2)
    s7_cis[15] = v7_a.alt
    s7_cis[30] = v7_b.alt

    specs = []
    for i in range(6):
        specs.append({"qname": f"c17_{i}", "seq": "".join(s17_cis), "start": ex1.start - 1, "reference_id": 0})
        specs.append({"qname": f"c7_{i}", "seq": "".join(s7_cis), "start": ex2.start - 1, "reference_id": 1})

    bam = _write_indexed_bam(tmp_path / "multi_chr.bam", header, specs)

    res1 = run_isovar(
        variants,
        str(bam),
        germline_variants=[v17_germ],
        nc_orf_catalog=False,
        min_shared_fragments_for_phasing=2,
        num_workers=1,
    )
    res2 = run_isovar(
        variants,
        str(bam),
        germline_variants=[v17_germ],
        nc_orf_catalog=False,
        min_shared_fragments_for_phasing=2,
        num_workers=2,
    )
    res4 = run_isovar(
        variants,
        str(bam),
        germline_variants=[v17_germ],
        nc_orf_catalog=False,
        min_shared_fragments_for_phasing=2,
        num_workers=4,
    )

    assert [r.variant for r in res1] == variants
    assert res1 == res2 == res4
    # Cross-variant phasing and germline phasing are preserved across worker boundaries.
    assert v17_b in res2[0].phased_variants_in_supporting_reads
    assert v7_b in res2[1].phased_variants_in_supporting_reads
    assert v17_germ in res2[0].germline_read_evidence

    # Pooled SampleGroup also produces exact equivalence with num_workers=2.
    bam2 = _write_indexed_bam(
        tmp_path / "multi_chr_lib2.bam",
        header,
        [{"qname": "c17_0", "seq": "".join(s17_cis), "start": ex1.start - 1, "reference_id": 0}],
    )
    group = SampleGroup(
        sample_id="S1",
        libraries=(
            LibraryInput("S1", "lib1", path=bam),
            LibraryInput("S1", "lib2", path=bam2),
        ),
    )
    p1 = run_isovar(variants, group, nc_orf_catalog=False, num_workers=1)
    p2 = run_isovar(variants, group, nc_orf_catalog=False, num_workers=2)
    assert p1 == p2
    assert p2[0].num_alt_reads == 7  # 6 from lib1 + 1 from lib2 (no QNAME collision!)

    # Unpicklable read_filter gracefully falls back to num_workers=1 instead of crashing.
    rc_lambda = ReadCollector(read_filter=lambda _seg: True)
    res_fallback = run_isovar(
        variants,
        str(bam),
        read_collector=rc_lambda,
        nc_orf_catalog=False,
        num_workers=2,
    )
    assert [r.to_record() for r in res_fallback] == [
        r.to_record() for r in run_isovar(variants, str(bam), nc_orf_catalog=False, num_workers=1)
    ]

    # Validation guardrails
    for bad in (0, -1, True, 1.5):
        with pytest.raises(ValueError, match="num_workers"):
            run_isovar(variants, str(bam), nc_orf_catalog=False, num_workers=bad)

    # CLI --num-workers end-to-end check
    vcf = tmp_path / "vars.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        + "".join(
            f"{v.contig}\t{v.start}\t.\t{v.ref}\t{v.alt}\t.\tPASS\t.\n"
            for v in variants
        ),
        encoding="utf-8",
    )
    out1 = tmp_path / "out1.csv"
    out2 = tmp_path / "out2.csv"
    isovar_main.run(["--vcf", str(vcf), "--genome", "GRCh37", "--bam", str(bam), "--output", str(out1)])
    isovar_main.run([
        "--vcf", str(vcf), "--genome", "GRCh37", "--bam", str(bam),
        "--num-workers", "2", "--output", str(out2),
    ])
    pd.testing.assert_frame_equal(pd.read_csv(out1), pd.read_csv(out2))


def test_worker_budget_uses_available_memory_and_nested_cgroup_limits(tmp_path):
    from isovar.main import linux_worker_budget

    proc, group = tmp_path / "proc", tmp_path / "cgroup"
    (proc / "self").mkdir(parents=True)
    (group / "job" / "task").mkdir(parents=True)
    gib = 1024 ** 3

    def budget(n=32):
        return linux_worker_budget(n, proc=proc, cgroup=group)

    assert budget() == 32
    (proc / "meminfo").write_text(f"MemAvailable: {33 * gib // 1024} kB\n")
    assert budget() == 8
    (proc / "self/cgroup").write_text("0::/job/task\n")
    (group / "memory.max").write_text("max\n")
    (group / "job/memory.max").write_text(str(10 * gib))
    (group / "job/task/memory.max").write_text(str(12 * gib))
    assert budget() == 2
    assert budget(1) == 1
    (group / "job/memory.stat").write_text(f"anon {2 * gib}\nfile {gib}\n")
    assert budget() == 1
    (proc / "self/cgroup").write_text("0::/\n")
    (group / "memory.max").write_text(str(10 * gib))
    assert budget() == 2
    (group / "memory.max").write_text(str(6 * gib))
    assert budget() == 1


def test_default_screened_policy_enables_inpool_and_windowed_germline_collection(tmp_path, monkeypatch):
    """#1025: Default soft_clip_policy='screened' uses windowed QNAME-filtered and in-pool germline paths."""
    from isovar import germline_evidence as ge_mod
    from isovar import main as main_mod

    alt_map = {"A": "G", "G": "A", "C": "T", "T": "C"}
    tx1, ex1, gs1 = _exon_window("ENST00000269305")  # chr 17 TP53
    tx2, ex2, gs2 = _exon_window("ENST00000288602")  # chr 7 BRAF

    v17 = Variant(tx1.contig, ex1.start + 15, gs1[15], alt_map[gs1[15]], ensembl_grch37)
    v7 = Variant(tx2.contig, ex2.start + 15, gs2[15], alt_map[gs2[15]], ensembl_grch37)
    v17_germ = Variant(tx1.contig, ex1.start + 45, gs1[45], alt_map[gs1[45]], ensembl_grch37)

    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [
            {"SN": str(tx1.contig), "LN": 81195210},
            {"SN": str(tx2.contig), "LN": 159138663},
        ],
    }
    s17 = list(gs1)
    s17[15] = v17.alt
    s17[45] = v17_germ.alt
    s7 = list(gs2)
    s7[15] = v7.alt

    specs = []
    for i in range(4):
        specs.append({"qname": f"cis17_{i}", "seq": "".join(s17), "start": ex1.start - 1, "reference_id": 0})
        specs.append({"qname": f"cis7_{i}", "seq": "".join(s7), "start": ex2.start - 1, "reference_id": 1})
    # Unrelated reads at the germline locus that do not cover the somatic site should be skipped by QNAME filter.
    for i in range(4):
        specs.append({"qname": f"unrel_{i}", "seq": gs1[35:], "start": ex1.start - 1 + 35, "reference_id": 0})

    bam = _write_indexed_bam(tmp_path / "screened_germ.bam", header, specs)
    rc = ReadCollector()
    assert rc.soft_clip_policy == "screened"

    # 1. Serial germline_read_evidence uses windowed read_evidence_generator with include_consensus_clips=False.
    gen_calls = []
    orig_gen = ReadCollector.read_evidence_generator

    def spy_gen(self, variants, alignment_file, **kwargs):
        gen_calls.append(dict(kwargs))
        return orig_gen(self, variants, alignment_file, **kwargs)

    monkeypatch.setattr(ReadCollector, "read_evidence_generator", spy_gen)
    res1 = run_isovar(
        [v17, v7],
        str(bam),
        read_collector=rc,
        germline_variants=[v17_germ],
        nc_orf_catalog=False,
        num_workers=1,
    )
    assert any(
        call.get("include_consensus_clips") is False and call.get("allowed_query_names_by_variant")
        for call in gen_calls
    )
    assert v17_germ in res1[0].germline_read_evidence
    assert res1[0].germline_read_evidence[v17_germ].alt_read_names == {f"cis17_{i}" for i in range(4)}

    # 2. num_workers=2 uses the in-pool parallel germline path (discover_covered_germline_variants) under screened.
    monkeypatch.setattr(ReadCollector, "read_evidence_generator", orig_gen)
    monkeypatch.setattr(main_mod, "linux_worker_budget", lambda n: n)
    discover_calls = []
    orig_discover = main_mod.discover_covered_germline_variants

    def spy_discover(*args, **kwargs):
        discover_calls.append(True)
        return orig_discover(*args, **kwargs)

    monkeypatch.setattr(main_mod, "discover_covered_germline_variants", spy_discover)
    res2 = run_isovar(
        [v17, v7],
        str(bam),
        read_collector=rc,
        germline_variants=[v17_germ],
        nc_orf_catalog=False,
        num_workers=2,
    )
    assert len(discover_calls) == 1
    assert res1 == res2

    # 3. _mate_reference_blocks skips contigs without germline variants and batches nearby un-MC'd mates.
    unsorted = tmp_path / "mates.unsorted.bam"
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for i in range(3):
            r1 = pysam.AlignedSegment(out.header)
            r1.query_name = f"pair_{i}"
            r1.flag = 0x41
            r1.reference_id = 0
            r1.reference_start = ex1.start - 1
            r1.mapping_quality = 60
            r1.cigartuples = [(0, 25)]
            r1.query_sequence = "".join(s17[:25])
            r1.query_qualities = pysam.qualitystring_to_array("I" * 25)
            r1.next_reference_id = 0
            r1.next_reference_start = ex1.start - 1 + 40 + i * 20
            out.write(r1)

            r2 = pysam.AlignedSegment(out.header)
            r2.query_name = f"pair_{i}"
            r2.flag = 0x81
            r2.reference_id = 0
            r2.reference_start = ex1.start - 1 + 40 + i * 20
            r2.mapping_quality = 60
            r2.cigartuples = [(0, 25)]
            r2.query_sequence = "".join(s17[40 : 65])
            r2.query_qualities = pysam.qualitystring_to_array("I" * 25)
            r2.next_reference_id = 0
            r2.next_reference_start = ex1.start - 1
            out.write(r2)
    mate_bam = tmp_path / "mates.bam"
    pysam.sort("-o", str(mate_bam), str(unsorted))
    pysam.index(str(mate_bam))
    unsorted.unlink()

    fetch_windows = []

    class _CountingBam:
        def __init__(self, inner):
            self._inner = inner

        def fetch(self, contig, start, end, *args, **kwargs):
            fetch_windows.append((contig, start, end))
            return self._inner.fetch(contig, start, end, *args, **kwargs)

        def __getattr__(self, name):
            return getattr(self._inner, name)

    with pysam.AlignmentFile(str(mate_bam)) as raw_bam:
        ev = rc.read_evidence_for_variant(v17, raw_bam)
        res_stub = type("Stub", (), {"variant": v17, "read_evidence": ev})()
        wrapped = _CountingBam(raw_bam)
        # Contig absent from by_reference -> only the single somatic locus fetch, 0 mate fetches.
        assert list(ge_mod._mate_reference_blocks(res_stub, wrapped, by_reference={str(tx2.contig): []})) == []
        assert len(fetch_windows) == 1
        # All 3 nearby un-MC'd mates on contig 0 share ONE batched mate fetch window (1 somatic + 1 mate = 2).
        fetch_windows.clear()
        blocks = list(ge_mod._mate_reference_blocks(res_stub, wrapped, by_reference={str(tx1.contig): []}))
        assert len(blocks) == 3
        assert len(fetch_windows) == 2
