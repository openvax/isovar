"""Replay independent primer and insert boundaries on small, pinned public prefixes."""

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

from isovar import Adapter, ReadEndProfile
from isovar.adapter_profile_inference import BUILTIN_ADAPTER_CATALOGUE
from isovar.dna import reverse_complement_dna
from isovar.read_end_inference import infer_read_ends

PACBIO = "https://downloads.pacbcloud.com/public/dataset/Kinnex-full-length-RNA/"
ENA = "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR290/014/SRR29091014/"
PREFIX = 4 * 1024 * 1024
FILES = {
    "R1": (ENA + "SRR29091014_1.fastq.gz", "55157361239a8365ea8abd9f7038f8db2126bae7524d681c8c0367e43f8a6074"),
    "R2": (ENA + "SRR29091014_2.fastq.gz", "0a0d942c30933cbd87c2d74679fb2226d7e724409b255e1cf40028fa0e252b21"),
    "segmented": (PACBIO + "DATA-Revio-UHRR/1-Sreads/segmented-1.bam",
                  "88338542b2e0a7a437f1cfb66f453954ab2577bac1193a2ba210c49dc4078b5a"),
    "flnc": (PACBIO + "DATA-Revio-UHRR/2-FLNC/flnc-1.bam",
             "396af1d09bd34f4986eca94fbbc82fa74d395481303b2a30f234541c40669d71"),
    "primers": (PACBIO + "REF-primers/IsoSeq_v2_primers_12.fasta",
                "af554b24b45b7cc4184888b3acb7148befa446f746a3f9cc4a9930b94c8e16b4"),
}


def data(label):
    url, digest = FILES[label]
    headers = {} if label == "primers" else {"Range": f"bytes=0-{PREFIX - 1}"}
    payload = datacache.fetch_bytes(url, headers=headers, max_bytes=PREFIX, timeout=90)
    if hashlib.sha256(payload).hexdigest() != digest:
        raise ValueError(f"Unexpected bytes for {url}")
    return payload


def fastq(label):
    lines = zlib.decompressobj(31).decompress(data(label)).decode().split("\n")
    for i in range(0, len(lines) - 4, 4):
        if not lines[i].startswith("@") or not lines[i+2].startswith("+") or len(lines[i+1]) != len(lines[i+3]):
            raise ValueError("Invalid FASTQ record")
        yield lines[i].split()[0], lines[i+1]


def insert_length(x, y):
    """Require a unique exact mate overlap of at least 50 bases without consulting adapter motifs."""
    size = len(x)
    if size != len(y):
        raise ValueError("Expected equal read lengths")
    second = reverse_complement_dna(y)
    hits = [n for n in range(50, 2*size - 49)
            if x[max(0, n-size):n] == second[max(0, size-n):2*size-n]]
    if len(hits) == 1 and set(x[max(0, hits[0]-size):hits[0]]) == set("ACGT"):
        return hits[0]
    return None


def truseq():
    adapters = tuple(a for a in BUILTIN_ADAPTER_CATALOGUE if a.name.startswith("illumina_truseq_r"))
    profile = ReadEndProfile("TruSeq", adapters=adapters)
    scores = [Counter() for _ in range(4)]
    for (first, x), (second, y) in zip(fastq("R1"), fastq("R2")):
        if first != second:
            raise ValueError("FASTQ names differ")
        n = insert_length(x, y)
        if n is None or len(x) - 12 < n <= len(x):
            continue
        for counts, (mate, seq, other) in zip(scores, ((1, x, None), (2, y, None), (1, x, y), (2, y, x)), strict=True):
            view = infer_read_ends(seq, profile=profile, mate=mate, trim_adapters=True,
                                   mate_sequence=other)
            if n > len(seq):
                counts["negative"] += 1
                counts["negative_cut"] += view.end < len(seq)
            else:
                counts["positive"] += 1
                counts["detected"] += view.end < len(seq)
                counts["boundary"] += view.end == n
                counts["overtrimmed"] += view.end < n
    return scores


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


def kinnex():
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
    return scores


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    fields = ["positive", "detected", "boundary", "overtrimmed", "negative", "negative_cut"]
    writer.writerow(["library", "orientation", *fields])
    for library, labels, measure in [("SRR29091014", ("R1", "R2", "R1+mate", "R2+mate"), truseq),
                                     ("Revio-UHRR", ("forward", "reverse"), kinnex)]:
        for orientation, row in zip(labels, measure(), strict=True):
            writer.writerow([library, orientation, *(row[k] for k in fields)])
