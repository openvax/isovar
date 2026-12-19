"""Replay the public COLO829 SV3 example at one discovery budget per process."""

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import resource
import sys
import tempfile
from threading import Event, Thread
import time

import pysam

from isovar import reconstruct_sv_rna
from isovar.fusion import FusionBreakpoint, FusionReference
from isovar.read_collector import ReadCollector


def measure(bam, max_records, max_groups):
    """Return reconstruction and peak resource measurements for the fixed region."""
    models = Path(__file__).resolve().parents[1] / "tests/data/colo829_whole_run/ensembl87_cnih3_models.json.gz"
    with gzip.open(models) as stream:
        references = [FusionReference(**model) for model in json.load(stream)["models"]]
    with tempfile.TemporaryDirectory() as scratch, pysam.AlignmentFile(bam) as alignments:
        done = Event()
        peak = 0

        def sample_scratch():
            nonlocal peak
            while not done.wait(0.5):
                try:
                    size = sum(p.stat().st_size for p in Path(scratch).rglob("*") if p.is_file())
                except FileNotFoundError:
                    continue
                peak = max(peak, size)

        monitor = Thread(target=sample_scratch)
        monitor.start()
        start = time.monotonic()
        try:
            result = reconstruct_sv_rna(
                alignments, event_id="COLO829_SOMATIC_SV3_DEL", reference_name="GRCh38",
                donor=FusionBreakpoint("chr1", 224595102, "+"),
                acceptor=FusionBreakpoint("chr1", 224598323, "+"),
                regions=[("chr1", 221000000, 228000000)], references=references,
                sample_id="COLO829", source="SRR8615617",
                event_provenance={"vcf": "colo829-sv-grch38.vcf"},
                read_collector=ReadCollector(use_soft_clipped_bases=True),
                dense_support=True, max_records=max_records, max_evidence_groups=max_groups,
                scratch_dir=scratch)
        finally:
            done.set()
            monitor.join()
        seconds = time.monotonic() - start
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return result, round(seconds, 2), round(rss / (2**20 if sys.platform == "darwin" else 1024), 1), round(peak / 2**20, 1)


def summarize(result):
    """Hash candidate sequences and complete-input witness sets without writing read IDs."""
    paths = result["paths"]
    sequences = sorted(p["sequence"] for p in paths)
    full = [p["full_interval_support"] for p in paths]
    witnesses = sorted((p["path_id"], sorted(w["observation"] for w in support["witnesses"]))
                       for p, support in zip(paths, full, strict=True))
    acquisition = result["support_acquisition"]
    discovery = result["discovery"]
    return {
        **{field: discovery[field] for field in (
            "eligible_regional_groups", "selected_groups", "omitted_groups",
            "eligible_regional_records", "selected_records", "omitted_records")},
        "support_records": acquisition["records_scanned"],
        "support_complete": acquisition["complete"],
        "paths": len(paths),
        "full_paths_with_witnesses": sum(bool(s["witnesses"]) for s in full),
        "max_full_fragments": max((s["fragments"] for s in full), default=0),
        "sequence_sha256": hashlib.sha256(json.dumps(sequences).encode()).hexdigest(),
        "witness_sha256": hashlib.sha256(json.dumps(witnesses).encode()).hexdigest(),
        "limitations": ",".join(sorted(result["limitations"])),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bam")
    parser.add_argument("--records", type=int, required=True)
    parser.add_argument("--groups", type=int)
    args = parser.parse_args()
    result, seconds, rss, scratch = measure(args.bam, args.records, args.groups)
    row = dict(records=args.records, groups=args.groups, seconds=seconds,
               rss_mib=rss, scratch_mib=scratch, **summarize(result))
    writer = csv.DictWriter(sys.stdout, fieldnames=list(row), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerow(row)
