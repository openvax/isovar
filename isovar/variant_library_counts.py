"""Whole-library denominators for the ordinary single-source variant export."""

import json
import sqlite3
from contextlib import closing
from dataclasses import dataclass
from os import fsdecode

from .read_collector import ReadCollector
from .read_identity import segment_identity


@dataclass(frozen=True)
class VariantLibraryCounts:
    """Distinct eligible segments and templates from one declared whole library."""

    sample_id: str
    source: str
    read_groups_json: str
    count_policy_json: str
    reads: int
    fragments: int

    @classmethod
    def from_alignment(cls, alignment_file, read_collector, sample_id):
        """Count eligible segments and templates across all indexed references.

        The caller declares that this file represents the complete library for
        this sample. A disk-backed template table keeps memory use bounded.
        """
        if not isinstance(sample_id, str) or not sample_id.strip():
            raise ValueError("A nonempty sample ID is required for library CPM")
        groups = alignment_file.header.to_dict().get("RG", [])
        samples = {group["SM"] for group in groups if group.get("SM")}
        if samples - {sample_id}:
            raise ValueError("Library CPM sample %r disagrees with BAM/CRAM @RG SM values %s"
                             % (sample_id, sorted(samples)))
        policy = read_collector.collection_parameters()
        if (policy["custom_read_filter"] or
                type(read_collector).alignment_filter_reason is not ReadCollector.alignment_filter_reason):
            raise ValueError("Library CPM requires a reproducible built-in alignment eligibility policy")
        policy.update(include_supplementary_alignments=True, exclude_unmapped=True,
                      exclude_qc_fail=True, min_base_quality=None)
        with closing(sqlite3.connect("")) as db:
            db.execute("CREATE TABLE templates (rg TEXT, name TEXT, segments INTEGER, "
                       "PRIMARY KEY (rg, name)) WITHOUT ROWID")
            records = (segment_identity(read) for read in alignment_file.fetch()
                       if read_collector.alignment_filter_reason(read) is None)
            # The two SAM mate bits give four possible segment identities per template.
            db.executemany(
                "INSERT INTO templates VALUES (?, ?, ?) ON CONFLICT (rg, name) DO UPDATE "
                "SET segments = segments | excluded.segments",
                ((rg, name, 1 << (bits >> 6)) for rg, name, bits in records))
            reads = fragments = 0
            for mask, count in db.execute("SELECT segments, count(*) FROM templates GROUP BY segments"):
                reads += mask.bit_count() * count
                fragments += count
        return cls(sample_id, fsdecode(alignment_file.filename), json.dumps(groups, sort_keys=True),
                   json.dumps(policy, sort_keys=True), reads, fragments)

    def add_to_dataframe(self, frame):
        """Append denominators, provenance and unit-matched per-million values."""
        frame = frame.assign(library_sample_id=self.sample_id, library_source=self.source,
                             library_read_groups=self.read_groups_json,
                             library_count_policy=self.count_policy_json)
        for unit, total in (("reads", self.reads), ("fragments", self.fragments)):
            frame["library_" + unit] = total
            for allele in ("total", "ref", "alt", "other"):
                column = f"num_{allele}_{unit}"
                frame[f"{allele}_{unit}_per_million"] = (
                    frame[column] * (1e6 / total) if total else float("nan"))
        return frame
