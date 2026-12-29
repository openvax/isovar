"""Replay independent primer, adapter, and internal-linker boundaries on small, pinned public prefixes."""

import csv
import hashlib
import sys
import tempfile
import zlib
from collections import Counter
from itertools import islice
from pathlib import Path

import datacache
import pysam

from isovar import Adapter, ReadCollector, ReadEndProfile
from isovar.adapter_profile_inference import (
    BUILTIN_ADAPTER_CATALOGUE,
    SampledRead,
    infer_adapter_profiles_from_reads,
)
from isovar.dna import reverse_complement_dna
from isovar.read_end_inference import infer_read_ends

PACBIO = "https://downloads.pacbcloud.com/public/dataset/Kinnex-full-length-RNA/"
ENA = "https://ftp.sra.ebi.ac.uk/vol1/fastq/"
ONT = "https://ont-open-data.s3.amazonaws.com/UHRR_HG002_2026.06/analysis/"
PREFIX = 4 * 1024 * 1024
FILES = {
    "truseq_r1": (
        ENA + "SRR290/014/SRR29091014/SRR29091014_1.fastq.gz",
        "55157361239a8365ea8abd9f7038f8db2126bae7524d681c8c0367e43f8a6074",
    ),
    "truseq_r2": (
        ENA + "SRR290/014/SRR29091014/SRR29091014_2.fastq.gz",
        "0a0d942c30933cbd87c2d74679fb2226d7e724409b255e1cf40028fa0e252b21",
    ),
    "nextera_r1": (
        ENA + "SRR302/054/SRR30246354/SRR30246354_1.fastq.gz",
        "9603c8b189a1e06f751d4bbc425e392ae282020ece7ddd325fa9bceda4d90a3f",
    ),
    "nextera_r2": (
        ENA + "SRR302/054/SRR30246354/SRR30246354_2.fastq.gz",
        "b955cb246f9a503d0cc707a997881b20dd2f2bd481ece26958ead48cd28753c5",
    ),
    "kapa_r1": (
        ENA + "SRR403/051/SRR40335151/SRR40335151_1.fastq.gz",
        "40886c41efb4573e2324f7c65e2eecc47553b01169796ffb2598113629a4f80a",
    ),
    "kapa_r2": (
        ENA + "SRR403/051/SRR40335151/SRR40335151_2.fastq.gz",
        "3a9598464ea1b2cfebcb38d899aee03c2a2a415b3f652b3b50cc0c44f970f505",
    ),
    "segmented": (
        PACBIO + "DATA-Revio-UHRR/1-Sreads/segmented-1.bam",
        "88338542b2e0a7a437f1cfb66f453954ab2577bac1193a2ba210c49dc4078b5a",
    ),
    "flnc": (
        PACBIO + "DATA-Revio-UHRR/2-FLNC/flnc-1.bam",
        "396af1d09bd34f4986eca94fbbc82fa74d395481303b2a30f234541c40669d71",
    ),
    "primers": (
        PACBIO + "REF-primers/IsoSeq_v2_primers_12.fasta",
        "af554b24b45b7cc4184888b3acb7148befa446f746a3f9cc4a9930b94c8e16b4",
    ),
    "kinnex_v2_hifi": (
        PACBIO + "DATA-Kinnex_v2-RevioSPRQNx-UHRR_SIRV_8fold/data/hifi_reads/m84036_260711_083147_s3.hifi_reads.bam",
        "cf161496136819bec3f77eefd778698bf3d9a252c4a7878de4384d12a6e3cc4b",
    ),
    "kinnex_v2_flnc": (
        PACBIO + "DATA-Kinnex_v2-RevioSPRQNx-UHRR_SIRV_8fold/data/flnc_bams/m84036_260711_083147_s3.bcM0002--bcM0002.IsoSeqX_bc04_5p--IsoSeqX_3p.flnc.bam",
        "c3a4e75de521ba439805eee973c63b39c307b3ebd7f99149875f34097064f64c",
    ),
    "mas8_primers": (
        PACBIO + "REF-MAS_adapters/MAS-Seq_Adapter_v3/mas8_primers.fasta",
        "cef01668969f5f923b8846a38614c794be39e328f37a56a126d71a96f8e304fd",
    ),
    "ont_pcb114_aligned": (
        ONT + "cDNA/HAC/HG002/PCB114_24/HG002_PCB114_24_PolyA_1/samples/barcode01/alignment/reads.bam",
        "62805a58b9ab9a29902bca2a7b2b97892b07122be8231c7b914bcea74c332323",
    ),
    "ont_rna004_aligned": (
        ONT + "dRNA/HAC/HG002/RNA004/HG002_RNA004_PolyA_1/samples/HG002_RNA004_PolyA_1/alignment/reads.bam",
        "2757b99c7c3e6a24a7ef1b1427028941f91c42d2a39e638246a3702ac7c356d6",
    ),
}
FULL_FILES = {"primers", "mas8_primers"}


def data(label):
    url, digest = FILES[label]
    headers = {} if label in FULL_FILES else {"Range": f"bytes=0-{PREFIX - 1}"}
    payload = datacache.fetch_bytes(url, headers=headers, max_bytes=PREFIX, timeout=90)
    if hashlib.sha256(payload).hexdigest() != digest:
        raise ValueError(f"Unexpected bytes for {url}")
    return payload


def fastq(label):
    lines = zlib.decompressobj(31).decompress(data(label)).decode().split("\n")
    for i in range(0, len(lines) - 4, 4):
        if not lines[i].startswith("@") or not lines[i + 2].startswith("+") or len(lines[i + 1]) != len(lines[i + 3]):
            raise ValueError("Invalid FASTQ record")
        yield lines[i].split()[0], lines[i + 1]


def insert_length(x, y):
    """Require a unique exact mate overlap of at least 50 bases without consulting adapter motifs."""
    size = len(x)
    if size != len(y):
        raise ValueError("Expected equal read lengths")
    second = reverse_complement_dna(y)
    hits = [n for n in range(50, 2 * size - 49)
            if x[max(0, n - size):n] == second[max(0, size - n):2 * size - n]]
    if len(hits) == 1 and set(x[max(0, hits[0] - size):hits[0]]) == set("ACGT"):
        return hits[0]
    return None


def paired_illumina(r1_label, r2_label, explicit_profile):
    """Evaluate paired Illumina read-through under both explicit and auto-inferred profiles."""
    pairs = list(zip(fastq(r1_label), fastq(r2_label)))
    sampled = []
    for (first, x), (second, y) in pairs[:400]:
        if first != second:
            raise ValueError("FASTQ names differ")
        sampled.append(SampledRead(qname=first, sequence=x, mate=1, is_mapped=False, locus_key=f"unmapped:{x[:20]}"))
        sampled.append(SampledRead(qname=second, sequence=y, mate=2, is_mapped=False, locus_key=f"unmapped:{y[:20]}"))
    auto_profile = infer_adapter_profiles_from_reads(sampled).read_end_profile

    rows = []
    for mode, profile in (("explicit", explicit_profile), ("auto", auto_profile)):
        scores = [Counter() for _ in range(4)]
        for (first, x), (second, y) in pairs:
            if first != second:
                raise ValueError("FASTQ names differ")
            n = insert_length(x, y)
            if n is None or len(x) - 12 < n <= len(x):
                continue
            for counts, (mate, seq, other) in zip(
                scores, ((1, x, None), (2, y, None), (1, x, y), (2, y, x)), strict=True
            ):
                view = infer_read_ends(seq, profile=profile, mate=mate, trim_adapters=True, mate_sequence=other)
                if n > len(seq):
                    counts["negative"] += 1
                    counts["negative_cut"] += view.end < len(seq)
                else:
                    counts["positive"] += 1
                    counts["detected"] += view.end < len(seq)
                    counts["boundary"] += view.end == n
                    counts["overtrimmed"] += view.end < n
        for orientation, counts in zip(("R1", "R2", "R1+mate", "R2+mate"), scores, strict=True):
            rows.append((mode, orientation, counts))
    return rows


def segments(label, count):
    """Use only the specified complete records from the checksum-pinned prefix."""
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "reads.bam"
        path.write_bytes(data(label))
        with pysam.AlignmentFile(path, check_sq=False, ignore_truncation=True) as bam:
            records = {(r.query_name.split("/")[0], r.get_tag("zm"), r.get_tag("di")): r.query_sequence
                       for r in islice(bam, count)}
    if len(records) != count:
        raise ValueError("Incomplete prefix or duplicate movie, well and segment")
    return records


def bam_prefix_records(label):
    """Read all complete BAM records from a checksum-pinned Range prefix."""
    records = []
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "reads.bam"
        path.write_bytes(data(label))
        bam = pysam.AlignmentFile(path, check_sq=False, ignore_truncation=True)
        try:
            for record in bam:
                records.append(record)
        except OSError:
            pass
        finally:
            try:
                bam.close()
            except OSError:
                pass
    return records


def kinnex_terminal():
    lines = data("primers").decode().splitlines()
    adapters = tuple(Adapter(name[1:], seq if name.endswith("_5p") else reverse_complement_dna(seq),
                             end="left" if name.endswith("_5p") else "right", role="primer")
                     for name, seq in zip(lines[::2], lines[1::2], strict=True))
    profile = ReadEndProfile("Kinnex Iso-Seq v2", adapters=adapters, both_orientations=True)
    raw, final = segments("segmented", 3214), segments("flnc", 3160)
    scores = [Counter(), Counter()]
    for key in sorted(raw.keys() & final.keys()):
        seq, insert = raw[key], final[key]
        reverse = reverse_complement_dna(insert)
        if seq.count(insert) + seq.count(reverse) != 1:
            raise ValueError("Nonunique retained sequence")
        forward = insert in seq
        a = seq.index(insert if forward else reverse)
        b = a + len(insert)
        if a == 0 or b == len(seq):
            raise ValueError("Expected both terminal regions to be removed")
        view = infer_read_ends(seq, profile=profile, trim_adapters=True)
        counts = scores[0 if forward else 1]
        counts["positive"] += 1
        counts["detected"] += view.start > 0 and view.end < len(seq)
        counts["boundary"] += view.start == a if forward else view.end == b
        counts["overtrimmed"] += view.start > a or view.end < b
        counts["negative"] += 1
        counts["negative_cut"] += infer_read_ends(insert, profile=profile, trim_adapters=True).sequence != insert
    return [("explicit", "forward", scores[0]), ("explicit", "reverse", scores[1])]


def kinnex_v2_internal():
    """Measure real MAS-8 internal-linker barrier sensitivity and FLNC specificity."""
    lines = data("mas8_primers").decode().splitlines()
    mas8 = [(lines[i][1:], lines[i + 1]) for i in range(0, len(lines), 2)]
    adapters = tuple(
        Adapter(
            name=name,
            sequence=seq,
            role="linker",
            placement="internal" if name not in {"A", "Q"} else "terminal",
            end="left" if name == "A" else "right",
            max_error_rate=0.10,
        )
        for name, seq in mas8
    )
    profile = ReadEndProfile("Kinnex-v2-MAS8", adapters=adapters, both_orientations=True)
    hifi_by_zmw = {r.get_tag("zm"): r.query_sequence for r in bam_prefix_records("kinnex_v2_hifi") if r.has_tag("zm") and r.query_sequence}
    flnc_by_zmw: dict[int, list[str]] = {}
    for r in bam_prefix_records("kinnex_v2_flnc"):
        if r.has_tag("zm") and r.query_sequence:
            flnc_by_zmw.setdefault(r.get_tag("zm"), []).append(r.query_sequence)
    counts = Counter()
    for zmw in sorted(hifi_by_zmw.keys() & flnc_by_zmw.keys()):
        hseq = hifi_by_zmw[zmw]
        view = infer_read_ends(hseq, profile=profile, trim_adapters=True)
        placed = []
        for fseq in flnc_by_zmw[zmw]:
            pos = hseq.find(fseq)
            if pos < 0:
                pos = hseq.find(reverse_complement_dna(fseq))
            if pos >= 0:
                placed.append((pos, pos + len(fseq), fseq))
        placed.sort()
        for (_a1, b1, _), (a2, _b2, _) in zip(placed, placed[1:]):
            if a2 <= b1:
                continue
            counts["positive"] += 1
            in_gap = any(iv[0] >= b1 and iv[1] <= a2 for iv in view.barrier_intervals)
            counts["detected"] += int(in_gap)
            counts["boundary"] += int(in_gap)
            if not in_gap and any(iv[0] < a2 and iv[1] > b1 for iv in view.barrier_intervals):
                counts["overtrimmed"] += 1
        for pos, pend, fseq in placed:
            counts["negative"] += 1
            if not any(lo <= pos and pend <= hi for lo, hi in view.usable_intervals):
                counts["overtrimmed"] += 1
            if infer_read_ends(fseq, profile=profile, trim_adapters=True).barrier_intervals:
                counts["negative_cut"] += 1
    return [("explicit", "internal_joins", counts)]


def ont_aligned_prefix(label, explicit_profile):
    """Evaluate terminal clip detection and aligned-base preservation on ONT Kit14 / RNA004 prefixes."""
    records = [r for r in bam_prefix_records(label) if not r.is_unmapped and r.query_sequence]
    by_locus: dict[str, list[pysam.AlignedSegment]] = {}
    for r in records:
        lk = f"{r.reference_name}:{r.reference_start // 500}"
        if len(by_locus.get(lk, ())) < 20:
            by_locus.setdefault(lk, []).append(r)
    chosen = [r for group in by_locus.values() for r in group][:400]
    sampled = []
    for r in chosen:
        seq = r.query_sequence
        lclip = r.cigartuples[0][1] if r.cigartuples and r.cigartuples[0][0] == 4 else 0
        rclip = r.cigartuples[-1][1] if r.cigartuples and r.cigartuples[-1][0] == 4 else 0
        if r.is_reverse:
            seq = reverse_complement_dna(seq)
            lclip, rclip = rclip, lclip
        sampled.append(
            SampledRead(
                qname=r.query_name,
                sequence=seq,
                read_group=r.get_tag("RG") if r.has_tag("RG") else "",
                mate=0,
                left_soft_clip=lclip,
                right_soft_clip=rclip,
                is_mapped=True,
                locus_key=f"{r.reference_name}:{r.reference_start // 500}",
                has_qualities=r.query_qualities is not None,
            )
        )
    auto_profile = infer_adapter_profiles_from_reads(sampled).read_end_profile

    rows = []
    for mode, profile in (("explicit", explicit_profile), ("auto", auto_profile)):
        collector = ReadCollector(read_end_profile=profile, trim_adapters=True, trim_poly_a=True)
        counts = Counter()
        for r in records:
            qlen = len(r.query_sequence)
            a_start, a_end = r.query_alignment_start, r.query_alignment_end
            has_clip = a_start >= 12 or (qlen - a_end) >= 12
            view = collector.read_sequence_view(r)
            trimmed = view.start > 0 or view.end < qlen
            aligned_ok = view.contains_usable_interval(a_start, a_end)
            if has_clip:
                counts["positive"] += 1
                counts["detected"] += int(trimmed)
                counts["boundary"] += int(trimmed and aligned_ok)
                counts["overtrimmed"] += int(not aligned_ok)
            else:
                counts["negative"] += 1
                counts["negative_cut"] += int(trimmed or not aligned_ok)
        rows.append((mode, "aligned_clips", counts))
    return rows


if __name__ == "__main__":
    truseq_profile = ReadEndProfile(
        "TruSeq",
        adapters=tuple(a for a in BUILTIN_ADAPTER_CATALOGUE if a.name.startswith("illumina_truseq_r")),
    )
    nextera_profile = ReadEndProfile(
        "Nextera-XT",
        adapters=tuple(a for a in BUILTIN_ADAPTER_CATALOGUE if a.name == "illumina_nextera_3p"),
    )
    kapa_profile = ReadEndProfile(
        "KAPA-HyperPrep",
        adapters=tuple(a for a in BUILTIN_ADAPTER_CATALOGUE if a.name.startswith("illumina_truseq_r")),
    )
    ont_cdna_profile = ReadEndProfile(
        "ONT-Kit14-cDNA",
        adapters=(
            Adapter("ont_cdna_ssp_5p", "TTTCTGTTGGTGCTGATATTGCT", end="left", min_overlap=10, max_error_rate=0.20, role="primer"),
            Adapter("ont_cdna_vnp_3p", reverse_complement_dna("ACTTGCCTGTCGCTCTATCTTC"), end="right", min_overlap=10, max_error_rate=0.20, role="primer"),
        ),
        both_orientations=True,
    )
    ont_rna004_profile = ReadEndProfile("ONT-RNA004", adapters=())

    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    fields = ["positive", "detected", "boundary", "overtrimmed", "negative", "negative_cut"]
    writer.writerow(["library", "kit", "mode", "orientation", *fields])
    suites = [
        ("SRR29091014", "Illumina-TruSeq", lambda: paired_illumina("truseq_r1", "truseq_r2", truseq_profile)),
        ("SRR30246354", "Illumina-Nextera-XT", lambda: paired_illumina("nextera_r1", "nextera_r2", nextera_profile)),
        ("SRR40335151", "Illumina-KAPA-HyperPrep", lambda: paired_illumina("kapa_r1", "kapa_r2", kapa_profile)),
        ("Revio-UHRR", "PacBio-Kinnex-v1-terminal", kinnex_terminal),
        ("RevioSPRQNx-UHRR-8fold", "PacBio-Kinnex-v2-MAS8-internal", kinnex_v2_internal),
        ("HG002-PCB114-24", "ONT-SQK-PCB114-24", lambda: ont_aligned_prefix("ont_pcb114_aligned", ont_cdna_profile)),
        ("HG002-RNA004", "ONT-SQK-RNA004", lambda: ont_aligned_prefix("ont_rna004_aligned", ont_rna004_profile)),
    ]
    for library, kit, measure in suites:
        for mode, orientation, row in measure():
            writer.writerow([library, kit, mode, orientation, *(row[k] for k in fields)])
