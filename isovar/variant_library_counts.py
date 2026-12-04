"""Whole-library denominators for the ordinary single-source variant export."""

from contextlib import ExitStack
from dataclasses import dataclass
import json
from os import fsdecode
from pathlib import Path
import struct
from tempfile import TemporaryDirectory

from .read_collector import ReadCollector
from .read_identity import segment_identity

DEFAULT_IN_MEMORY_TEMPLATE_LIMIT = 500_000
_PARTITION_COUNT = 64
_RECORD_HEADER = struct.Struct("<IIB")


def _validate_sample_id(sample_id) -> str:
    if not isinstance(sample_id, str) or not sample_id or sample_id != sample_id.strip():
        raise ValueError(
            "A nonempty sample ID without leading or trailing whitespace is required for library CPM"
        )
    return sample_id


def _validate_read_groups(groups, sample_id: str) -> list[dict]:
    groups = list(groups) if groups else []
    samples = {group["SM"] for group in groups if group.get("SM")}
    if samples:
        if samples - {sample_id}:
            raise ValueError(
                "Library CPM sample %r disagrees with BAM/CRAM @RG SM values %s"
                % (sample_id, sorted(samples))
            )
        missing_sm = [group.get("ID", "<unnamed>") for group in groups if not group.get("SM")]
        if missing_sm:
            raise ValueError(
                "Library CPM requires every @RG header to declare SM when any @RG declares SM; "
                "missing SM on read groups %s" % sorted(missing_sm)
            )
    libraries = {group["LB"] for group in groups if group.get("LB")}
    if len(libraries) > 1:
        raise ValueError(
            "Library CPM requires a single library per BAM/CRAM, but @RG declares multiple LB values %s"
            % sorted(libraries)
        )
    return groups


def _uses_custom_eligibility(read_collector) -> bool:
    return (
        read_collector.read_filter is not None
        or getattr(read_collector.alignment_filter_reason, "__func__", None)
        is not ReadCollector.alignment_filter_reason
    )


def _count_policy(read_collector) -> dict:
    policy = read_collector.collection_parameters()
    if policy["custom_read_filter"] or _uses_custom_eligibility(read_collector):
        raise ValueError("Library CPM requires a reproducible built-in alignment eligibility policy")
    policy.update(
        include_supplementary_alignments=True,
        exclude_unmapped=True,
        exclude_qc_fail=True,
        min_base_quality=None,
    )
    return policy


def _count_eligible_templates(
    records,
    *,
    scratch_dir: str | Path | None = None,
    in_memory_limit: int = DEFAULT_IN_MEMORY_TEMPLATE_LIMIT,
    partition_count: int = _PARTITION_COUNT,
) -> tuple[int, int]:
    """Count distinct eligible segments and templates with bounded memory.

    Accumulates in memory up to ``in_memory_limit`` distinct templates. Larger
    libraries spill to ``partition_count`` hash-partitioned files under
    ``scratch_dir`` so disk I/O stays sequential and peak memory stays bounded.
    """
    if in_memory_limit < 1:
        raise ValueError("in_memory_limit must be positive")
    if partition_count < 1:
        raise ValueError("partition_count must be positive")
    if scratch_dir is not None and not Path(scratch_dir).is_dir():
        raise ValueError("scratch_dir must be an existing directory: %s" % (scratch_dir,))

    templates: dict[tuple[int, bytes], int] = {}
    rg_ids: dict[str, int] = {}

    def rg_id_for(rg: str) -> int:
        if not isinstance(rg, str):
            raise ValueError("SAM RG tags must be strings")
        rid = rg_ids.get(rg)
        if rid is None:
            rid = len(rg_ids)
            rg_ids[rg] = rid
        return rid

    record_iter = iter(records)
    first_overflow = None
    for rg, name, bits in record_iter:
        key = (rg_id_for(rg), name.encode("utf-8"))
        # The two SAM mate bits give four possible segment identities per template.
        mask = 1 << (bits >> 6)
        prev = templates.get(key)
        if prev is not None:
            templates[key] = prev | mask
        elif len(templates) < in_memory_limit:
            templates[key] = mask
        else:
            first_overflow = (key, mask)
            break

    if first_overflow is None:
        reads = sum(mask.bit_count() for mask in templates.values())
        return reads, len(templates)

    pack = _RECORD_HEADER.pack
    with TemporaryDirectory(prefix="isovar-library-cpm-", dir=scratch_dir) as tmpdir:
        paths = [Path(tmpdir) / f"part-{i:03d}.bin" for i in range(partition_count)]
        with ExitStack() as stack:
            writers = [stack.enter_context(open(path, "wb", buffering=65536)) for path in paths]

            def write_entry(rid: int, name_bytes: bytes, mask: int) -> None:
                bucket = hash((rid, name_bytes)) % partition_count
                writers[bucket].write(pack(rid, len(name_bytes), mask))
                writers[bucket].write(name_bytes)

            for (rid, name_bytes), mask in templates.items():
                write_entry(rid, name_bytes, mask)
            templates.clear()

            (overflow_rid, overflow_name), overflow_mask = first_overflow
            write_entry(overflow_rid, overflow_name, overflow_mask)

            for rg, name, bits in record_iter:
                write_entry(rg_id_for(rg), name.encode("utf-8"), 1 << (bits >> 6))

        reads = 0
        fragments = 0
        header_size = _RECORD_HEADER.size
        unpack = _RECORD_HEADER.unpack
        for path in paths:
            if path.stat().st_size == 0:
                continue
            bucket_templates: dict[tuple[int, bytes], int] = {}
            with open(path, "rb", buffering=65536) as reader:
                while True:
                    header = reader.read(header_size)
                    if not header:
                        break
                    rid, name_len, mask = unpack(header)
                    name_bytes = reader.read(name_len)
                    key = (rid, name_bytes)
                    prev = bucket_templates.get(key)
                    bucket_templates[key] = mask if prev is None else (prev | mask)
            reads += sum(mask.bit_count() for mask in bucket_templates.values())
            fragments += len(bucket_templates)
            path.unlink()
        return reads, fragments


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
    def from_alignment(
        cls,
        alignment_file,
        read_collector,
        sample_id,
        *,
        scratch_dir: str | Path | None = None,
        in_memory_limit: int = DEFAULT_IN_MEMORY_TEMPLATE_LIMIT,
    ):
        """Count eligible segments and templates across one declared library.

        Parameters
        ----------
        alignment_file : pysam.AlignmentFile
            Single-sample, single-library BAM/CRAM. Uses indexed reference
            iteration when an index is present and falls back to sequential
            ``until_eof=True`` scanning otherwise.
        read_collector : ReadCollector
            Built-in alignment eligibility policy matching the locus numerators.
        sample_id : str
            Nonempty biological sample identifier matching ``@RG SM`` if set.
        scratch_dir : str or pathlib.Path, optional
            Existing directory for temporary hash-partitioned spill files when
            the library exceeds ``in_memory_limit`` templates.
        in_memory_limit : int, optional
            Maximum distinct templates kept in memory before spilling to
            sequential hash-partitioned files.
        """
        sample_id = _validate_sample_id(sample_id)
        groups = _validate_read_groups(alignment_file.header.to_dict().get("RG", []), sample_id)
        policy = _count_policy(read_collector)
        iterator = (
            alignment_file.fetch()
            if alignment_file.has_index()
            else alignment_file.fetch(until_eof=True)
        )
        records = (
            segment_identity(read)
            for read in iterator
            if read_collector.alignment_filter_reason(read) is None
        )
        reads, fragments = _count_eligible_templates(
            records, scratch_dir=scratch_dir, in_memory_limit=in_memory_limit
        )
        source = fsdecode(alignment_file.filename) if alignment_file.filename is not None else ""
        return cls(
            sample_id,
            source,
            json.dumps(groups, sort_keys=True),
            json.dumps(policy, sort_keys=True),
            reads,
            fragments,
        )

    @classmethod
    def from_rna_library(cls, library, read_collector, sample_id):
        """Count eligible segments and templates from a reusable RNA library index.

        Parameters
        ----------
        library : PreparedRnaLibrary or RnaLibraryIndex
            Content-addressed original-RNA index prepared for the same BAM and
            eligibility policy.
        read_collector : ReadCollector
            Built-in alignment eligibility policy to verify against the index.
        sample_id : str
            Nonempty biological sample identifier matching ``@RG SM`` if set.
        """
        from .rna_library import PreparedRnaLibrary, RnaLibraryIndex

        sample_id = _validate_sample_id(sample_id)
        policy = _count_policy(read_collector)
        if isinstance(library, PreparedRnaLibrary):
            with library.open(
                mitochondrion_by_length=read_collector.match_mitochondrion_by_length
            ) as index:
                return cls.from_rna_library(index, read_collector, sample_id)
        if not isinstance(library, RnaLibraryIndex):
            raise TypeError("library must be a PreparedRnaLibrary or RnaLibraryIndex")

        library.validate_eligibility(read_collector)
        stats = library.statistics
        groups = _validate_read_groups(stats["header"].get("RG", []), sample_id)
        reads = 0
        fragments = 0
        for mask, count in library.connection.execute(
            "SELECT eligible_segments, count(*) FROM templates "
            "WHERE eligible_segments > 0 GROUP BY eligible_segments"
        ):
            reads += mask.bit_count() * count
            fragments += count
        return cls(
            sample_id,
            fsdecode(library.prepared.source),
            json.dumps(groups, sort_keys=True),
            json.dumps(policy, sort_keys=True),
            reads,
            fragments,
        )

    def add_to_dataframe(self, frame):
        """Append denominators, provenance and unit-matched per-million values."""
        frame = frame.assign(
            library_sample_id=self.sample_id,
            library_source=self.source,
            library_read_groups=self.read_groups_json,
            library_count_policy=self.count_policy_json,
        )
        for unit, total in (("reads", self.reads), ("fragments", self.fragments)):
            frame["library_" + unit] = total
            for allele in ("total", "ref", "alt", "other"):
                column = f"num_{allele}_{unit}"
                frame[f"{allele}_{unit}_per_million"] = (
                    frame[column] * (1e6 / total) if total else float("nan")
                )
        return frame
