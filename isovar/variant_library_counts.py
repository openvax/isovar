"""Whole-library denominators and RPM/FPM normalization across Isovar targets."""

from __future__ import annotations

from collections import Counter
from collections.abc import Mapping
from contextlib import ExitStack
from dataclasses import dataclass
import json
import math
from numbers import Integral, Real
import os
from os import fsdecode
from pathlib import Path
import struct
from tempfile import TemporaryDirectory
from typing import Any

import pysam

from .alignment_open import open_alignment_file
from .default_parameters import MIN_READ_MAPPING_QUALITY, NUM_RNA_DECOMPRESSION_THREADS
from .logging import get_logger
from .read_collector import ReadCollector
from .read_identity import segment_identity

logger = get_logger(__name__)

DEFAULT_IN_MEMORY_TEMPLATE_LIMIT = 500_000
_PARTITION_COUNT = 64
_RECORD_HEADER = struct.Struct("<IIB")
_VALID_DENOMINATOR_BASES = frozenset(("total", "aligned"))
_VALID_COUNT_METHODS = frozenset(("auto", "flagstat", "exact"))


def _validate_sample_id(sample_id) -> str:
    if not isinstance(sample_id, str) or not sample_id or sample_id != sample_id.strip():
        raise ValueError(
            "A nonempty sample ID without leading or trailing whitespace is required for library CPM"
        )
    return sample_id


def _validate_nonnegative_int(value: Any, field_name: str, *, allow_none: bool = False) -> int | None:
    if value is None:
        if allow_none:
            return None
        raise ValueError(f"{field_name} must be a nonnegative integer, got None")
    if isinstance(value, bool) or not isinstance(value, Integral):
        raise ValueError(f"{field_name} must be a nonnegative integer, got {value!r}")
    count = int(value)
    if count < 0:
        raise ValueError(f"{field_name} must be a nonnegative integer, got {value!r}")
    return count


def _validate_mapping_rate(value: Any) -> float | None:
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(f"mapping_rate must be a finite number in [0, 1], got {value!r}")
    rate = float(value)
    if not math.isfinite(rate) or rate < 0.0 or rate > 1.0:
        raise ValueError(f"mapping_rate must be a finite number in [0, 1], got {value!r}")
    return rate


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


def _alignment_file_path(alignment_file) -> str | None:
    if isinstance(alignment_file, (str, os.PathLike)):
        path = os.fspath(alignment_file)
        return path if path and os.path.isfile(path) else None
    raw = getattr(alignment_file, "filename", None)
    if raw is None:
        return None
    decoded = fsdecode(raw)
    return decoded if decoded and os.path.isfile(decoded) else None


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


def _run_flagstat(path: str, *, threads: int) -> dict[str, Any]:
    raw = pysam.flagstat("-@", str(threads), "-O", "json", path)
    if isinstance(raw, list):
        raw = "".join(raw)
    elif isinstance(raw, bytes):
        raw = raw.decode("utf-8")
    parsed = json.loads(raw)
    qc = parsed.get("QC-passed reads")
    if not isinstance(qc, Mapping):
        raise ValueError("Unexpected pysam.flagstat JSON output: missing 'QC-passed reads'")
    return dict(qc)


def _flagstat_counts_from_qc(
    qc: Mapping[str, Any],
    *,
    allow_incomplete_pairs: bool,
) -> dict[str, Any]:
    primary = int(qc["primary"])
    primary_mapped = int(qc["primary mapped"])
    primary_duplicates = int(qc["primary duplicates"])
    secondary = int(qc["secondary"])
    supplementary = int(qc["supplementary"])
    paired = int(qc["paired in sequencing"])
    read1 = int(qc["read1"])
    read2 = int(qc["read2"])
    both_mapped = int(qc["with itself and mate mapped"])
    singletons = int(qc["singletons"])

    if primary == 0:
        library_layout = "empty"
        total_reads = 0
        total_fragments = 0
        aligned_reads = 0
        aligned_fragments = 0
        unmapped_reads = 0
        mapping_rate = None
        unmapped_records_unavailable = True
    elif paired == 0:
        library_layout = "single"
        total_reads = primary
        total_fragments = primary
        aligned_reads = primary_mapped
        aligned_fragments = primary_mapped
        unmapped_reads = primary - primary_mapped
        mapping_rate = aligned_reads / total_reads
        unmapped_records_unavailable = unmapped_reads == 0
    elif paired == primary:
        if read1 + read2 != primary:
            raise ValueError(
                "Paired-end BAM/CRAM has paired primary reads without READ1/READ2 flags "
                "(read1=%d, read2=%d, primary=%d); use VariantLibraryCounts.from_alignment() "
                "for exact template deduplication" % (read1, read2, primary)
            )
        incomplete = (read1 != read2) or (both_mapped % 2 != 0)
        if incomplete:
            if not allow_incomplete_pairs:
                raise ValueError(
                    "Incomplete or regional paired-end BAM/CRAM detected by flagstat "
                    "(read1=%d, read2=%d, both_mapped=%d); whole-library RPM/FPM requires a "
                    "complete library (pass allow_incomplete_pairs=True or use "
                    "VariantLibraryCounts.from_alignment() for exact template deduplication)"
                    % (read1, read2, both_mapped)
                )
            library_layout = "incomplete_paired"
            total_reads = primary
            total_fragments = max(read1, read2)
            aligned_reads = primary_mapped
            aligned_fragments = (both_mapped + 1) // 2 + singletons
        else:
            library_layout = "paired"
            total_reads = primary
            total_fragments = read1
            aligned_reads = primary_mapped
            aligned_fragments = (both_mapped // 2) + singletons
        unmapped_reads = primary - primary_mapped
        mapping_rate = aligned_reads / total_reads
        unmapped_records_unavailable = unmapped_reads == 0
    else:
        raise ValueError(
            "Mixed paired-end and single-end BAM/CRAM detected by flagstat "
            "(paired=%d, primary=%d); use VariantLibraryCounts.from_alignment() "
            "for exact template deduplication" % (paired, primary)
        )

    return {
        "library_layout": library_layout,
        "total_reads": total_reads,
        "total_fragments": total_fragments,
        "aligned_reads": aligned_reads,
        "aligned_fragments": aligned_fragments,
        "unmapped_reads": unmapped_reads,
        "primary_duplicates": primary_duplicates,
        "mapping_rate": mapping_rate,
        "unmapped_records_unavailable": unmapped_records_unavailable,
        "flagstat": {
            "primary": primary,
            "primary_mapped": primary_mapped,
            "primary_duplicates": primary_duplicates,
            "secondary": secondary,
            "supplementary": supplementary,
            "paired": paired,
            "read1": read1,
            "read2": read2,
            "both_mapped": both_mapped,
            "singletons": singletons,
        },
    }


def _rate_per_million(numerator: int | None, denominator: int | None) -> float | None:
    if numerator is None or denominator is None or denominator <= 0:
        return None
    return float(numerator) * (1e6 / denominator)


@dataclass(frozen=True)
class VariantLibraryCounts:
    """Whole-library read/fragment denominators and provenance for one declared library.

    Supports both fast compiled-htslib ``flagstat`` whole-library counting
    (``from_flagstat``, providing universal ``N_total`` = mapped + unmapped
    QC-pass denominators alongside ``N_aligned`` and ``mapping_rate`` in O(1)
    RAM) and policy-exact template deduplication (``from_alignment`` /
    ``from_rna_library``).
    """

    sample_id: str
    source: str
    read_groups_json: str
    count_policy_json: str
    reads: int
    fragments: int
    total_reads: int | None = None
    total_fragments: int | None = None
    aligned_reads: int | None = None
    aligned_fragments: int | None = None
    unmapped_reads: int | None = None
    primary_duplicates: int | None = None
    mapping_rate: float | None = None
    unmapped_records_unavailable: bool | None = None
    library_layout: str | None = None
    count_method: str = "exact_scan"
    denominator_basis: str = "aligned"

    def __post_init__(self) -> None:
        object.__setattr__(self, "sample_id", _validate_sample_id(self.sample_id))
        if not isinstance(self.source, str):
            raise ValueError(f"source must be a string, got {self.source!r}")
        if not isinstance(self.read_groups_json, str):
            raise ValueError("read_groups_json must be a JSON string")
        if not isinstance(self.count_policy_json, str):
            raise ValueError("count_policy_json must be a JSON string")
        object.__setattr__(self, "reads", _validate_nonnegative_int(self.reads, "reads"))
        object.__setattr__(self, "fragments", _validate_nonnegative_int(self.fragments, "fragments"))
        for field_name in (
            "total_reads",
            "total_fragments",
            "aligned_reads",
            "aligned_fragments",
            "unmapped_reads",
            "primary_duplicates",
        ):
            object.__setattr__(
                self,
                field_name,
                _validate_nonnegative_int(getattr(self, field_name), field_name, allow_none=True),
            )
        object.__setattr__(self, "mapping_rate", _validate_mapping_rate(self.mapping_rate))
        if (
            self.unmapped_records_unavailable is not None
            and not isinstance(self.unmapped_records_unavailable, bool)
        ):
            raise ValueError(
                "unmapped_records_unavailable must be a bool or None, "
                f"got {self.unmapped_records_unavailable!r}"
            )
        if self.library_layout is not None and not isinstance(self.library_layout, str):
            raise ValueError(f"library_layout must be a string or None, got {self.library_layout!r}")
        if not isinstance(self.count_method, str) or not self.count_method.strip():
            raise ValueError(f"count_method must be a nonempty string, got {self.count_method!r}")
        if self.denominator_basis not in _VALID_DENOMINATOR_BASES:
            raise ValueError(
                f"denominator_basis must be one of {sorted(_VALID_DENOMINATOR_BASES)}, "
                f"got {self.denominator_basis!r}"
            )

    @property
    def effective_aligned_reads(self) -> int:
        """Whole-library aligned read denominator (``N_aligned_reads``)."""
        if self.aligned_reads is not None:
            return self.aligned_reads
        return self.reads

    @property
    def effective_aligned_fragments(self) -> int:
        """Whole-library aligned fragment denominator (``N_aligned_fragments``)."""
        if self.aligned_fragments is not None:
            return self.aligned_fragments
        return self.fragments

    @classmethod
    def from_flagstat(
        cls,
        alignment_file,
        sample_id: str,
        *,
        threads: int = NUM_RNA_DECOMPRESSION_THREADS,
        reference_filename: str | os.PathLike | None = None,
        allow_incomplete_pairs: bool = False,
        denominator_basis: str = "total",
    ) -> VariantLibraryCounts:
        """Compute whole-library ``N_total`` and ``N_aligned`` counts via compiled htslib ``flagstat``.

        Runs in O(1) memory across BAM and CRAM files. For pure paired-end
        (``paired == primary``, ``read1 == read2``) and pure single-end
        (``paired == 0``) libraries, yields exact QC-pass primary totals
        (mapped + unmapped) and aligned totals alongside ``unmapped_reads``,
        ``mapping_rate``, and ``unmapped_records_unavailable``.

        Parameters
        ----------
        alignment_file : pysam.AlignmentFile, str, or os.PathLike
            Single-sample, single-library BAM or CRAM file on disk.
        sample_id : str
            Nonempty biological sample identifier matching ``@RG SM`` if set.
        threads : int, optional
            htslib decompression threads passed to ``flagstat -@`` (default 1).
        reference_filename : str or os.PathLike, optional
            Optional reference FASTA when reading CRAM header metadata.
        allow_incomplete_pairs : bool, optional
            If False (default), reject paired-end files with ``read1 != read2``
            or odd ``both_mapped`` (e.g. regional extracts). Set True only to
            permit approximate counts on partial paired extracts.
        denominator_basis : {"total", "aligned"}, optional
            Primary denominator exposed on ``reads``/``fragments`` and
            ``reads_per_million``/``fragments_per_million`` (default ``"total"``
            = mapped + unmapped QC-pass). Both ``N_total`` and ``N_aligned``
            are always recorded explicitly.
        """
        sample_id = _validate_sample_id(sample_id)
        if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
            raise ValueError(f"threads must be a positive integer, got {threads!r}")
        if denominator_basis not in _VALID_DENOMINATOR_BASES:
            raise ValueError(
                f"denominator_basis must be one of {sorted(_VALID_DENOMINATOR_BASES)}, "
                f"got {denominator_basis!r}"
            )
        source = _alignment_file_path(alignment_file)
        if source is None:
            raise ValueError(
                "VariantLibraryCounts.from_flagstat requires an existing BAM/CRAM file on disk"
            )
        if isinstance(alignment_file, (str, os.PathLike)):
            with open_alignment_file(
                source, threads=1, reference_filename=reference_filename
            ) as handle:
                rg_header = handle.header.to_dict().get("RG", [])
        else:
            rg_header = alignment_file.header.to_dict().get("RG", [])
        groups = _validate_read_groups(rg_header, sample_id)
        qc = _run_flagstat(source, threads=threads)
        stats = _flagstat_counts_from_qc(qc, allow_incomplete_pairs=allow_incomplete_pairs)
        policy = {
            "count_method": "flagstat",
            "denominator_basis": denominator_basis,
            "exclude_qc_fail": True,
            "exclude_unmapped": denominator_basis == "aligned",
            "include_primary_duplicates": True,
            "include_supplementary_alignments": True,
            "library_layout": stats["library_layout"],
            "min_mapping_quality": 0,
            "flagstat": stats["flagstat"],
        }
        primary_reads = (
            stats["total_reads"] if denominator_basis == "total" else stats["aligned_reads"]
        )
        primary_fragments = (
            stats["total_fragments"]
            if denominator_basis == "total"
            else stats["aligned_fragments"]
        )
        return cls(
            sample_id=sample_id,
            source=source,
            read_groups_json=json.dumps(groups, sort_keys=True),
            count_policy_json=json.dumps(policy, sort_keys=True),
            reads=primary_reads,
            fragments=primary_fragments,
            total_reads=stats["total_reads"],
            total_fragments=stats["total_fragments"],
            aligned_reads=stats["aligned_reads"],
            aligned_fragments=stats["aligned_fragments"],
            unmapped_reads=stats["unmapped_reads"],
            primary_duplicates=stats["primary_duplicates"],
            mapping_rate=stats["mapping_rate"],
            unmapped_records_unavailable=stats["unmapped_records_unavailable"],
            library_layout=stats["library_layout"],
            count_method="flagstat",
            denominator_basis=denominator_basis,
        )

    @classmethod
    def from_alignment(
        cls,
        alignment_file,
        read_collector,
        sample_id,
        *,
        scratch_dir: str | Path | None = None,
        in_memory_limit: int = DEFAULT_IN_MEMORY_TEMPLATE_LIMIT,
        reference_filename: str | os.PathLike | None = None,
    ):
        """Count eligible aligned segments and templates across one declared library.

        Parameters
        ----------
        alignment_file : pysam.AlignmentFile, str, or os.PathLike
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
        reference_filename : str or os.PathLike, optional
            Optional reference FASTA when ``alignment_file`` is a CRAM path.
        """
        sample_id = _validate_sample_id(sample_id)
        policy = _count_policy(read_collector)
        with ExitStack() as stack:
            if isinstance(alignment_file, (str, os.PathLike)):
                alignment_file = stack.enter_context(
                    open_alignment_file(
                        os.fspath(alignment_file),
                        threads=1,
                        reference_filename=reference_filename,
                    )
                )
            groups = _validate_read_groups(alignment_file.header.to_dict().get("RG", []), sample_id)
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
            sample_id=sample_id,
            source=source,
            read_groups_json=json.dumps(groups, sort_keys=True),
            count_policy_json=json.dumps(policy, sort_keys=True),
            reads=reads,
            fragments=fragments,
            aligned_reads=reads,
            aligned_fragments=fragments,
            count_method="exact_scan",
            denominator_basis="aligned",
        )

    @classmethod
    def from_alignment_auto(
        cls,
        alignment_file,
        read_collector,
        sample_id: str,
        *,
        method: str = "auto",
        threads: int = NUM_RNA_DECOMPRESSION_THREADS,
        reference_filename: str | os.PathLike | None = None,
        allow_incomplete_pairs: bool = False,
        require_policy_exact: bool = False,
        scratch_dir: str | Path | None = None,
        in_memory_limit: int = DEFAULT_IN_MEMORY_TEMPLATE_LIMIT,
    ) -> VariantLibraryCounts:
        """Select fast compiled ``flagstat`` counting or policy-exact scanning.

        Parameters
        ----------
        alignment_file : pysam.AlignmentFile, str, or os.PathLike
            Single-sample, single-library BAM or CRAM.
        read_collector : ReadCollector
            Built-in alignment eligibility policy.
        sample_id : str
            Nonempty biological sample identifier matching ``@RG SM`` if set.
        method : {"auto", "flagstat", "exact"}, optional
            - ``"flagstat"``: always use compiled htslib ``flagstat`` (fails
              fast on regional extracts with ``read1 != read2`` or mixed SE+PE).
            - ``"exact"``: always run policy-exact per-read QNAME deduplication.
            - ``"auto"`` (default): use ``flagstat`` whenever the file is a
              complete pure PE or pure SE BAM/CRAM and no non-default strict
              eligibility filters require per-read scanning; otherwise fall
              back cleanly to ``from_alignment()``.
        threads : int, optional
            htslib decompression threads for ``flagstat``.
        reference_filename : str or os.PathLike, optional
            Optional CRAM reference FASTA.
        allow_incomplete_pairs : bool, optional
            Forwarded to ``from_flagstat`` when ``method="flagstat"``.
        require_policy_exact : bool, optional
            If True in ``method="auto"``, require ``flagstat`` aligned counts
            to match ``read_collector`` bit-for-bit (``min_mapping_quality == 0``,
            ``use_reads_without_base_qualities == True``, and either
            ``use_duplicate_reads`` or zero primary duplicates).
        scratch_dir, in_memory_limit
            Forwarded to ``from_alignment`` when exact scanning is used.
        """
        if method not in _VALID_COUNT_METHODS:
            raise ValueError(
                f"method must be one of {sorted(_VALID_COUNT_METHODS)}, got {method!r}"
            )
        sample_id = _validate_sample_id(sample_id)
        if method == "flagstat":
            return cls.from_flagstat(
                alignment_file,
                sample_id,
                threads=threads,
                reference_filename=reference_filename,
                allow_incomplete_pairs=allow_incomplete_pairs,
            )
        # Validate built-in read_collector eligibility before any fallback.
        _count_policy(read_collector)
        if method == "exact":
            return cls.from_alignment(
                alignment_file,
                read_collector,
                sample_id,
                scratch_dir=scratch_dir,
                in_memory_limit=in_memory_limit,
                reference_filename=reference_filename,
            )

        # method == "auto": prefer fast compiled flagstat when safe.
        source = _alignment_file_path(alignment_file)
        can_try_flagstat = source is not None and bool(
            read_collector.use_reads_without_base_qualities
        )
        if require_policy_exact:
            can_try_flagstat = can_try_flagstat and read_collector.min_mapping_quality == 0
        else:
            can_try_flagstat = (
                can_try_flagstat
                and read_collector.min_mapping_quality <= MIN_READ_MAPPING_QUALITY
            )

        if can_try_flagstat:
            try:
                counts = cls.from_flagstat(
                    alignment_file,
                    sample_id,
                    threads=threads,
                    reference_filename=reference_filename,
                    allow_incomplete_pairs=False,
                )
            except ValueError as error:
                # Re-raise sample/read-group header validation errors immediately;
                # only fall back for layout/completeness incompatibilities.
                msg = str(error)
                if any(
                    marker in msg
                    for marker in ("SM values", "missing SM", "multiple LB", "sample ID")
                ):
                    raise
                logger.info(
                    "Falling back from fast flagstat to exact library scan (%s)", error
                )
            else:
                if require_policy_exact and (
                    (not read_collector.use_duplicate_reads and (counts.primary_duplicates or 0) > 0)
                    or (
                        read_collector.use_secondary_alignments
                        and json.loads(counts.count_policy_json)["flagstat"]["secondary"] > 0
                    )
                ):
                    logger.info(
                        "Falling back from fast flagstat to exact library scan "
                        "(policy-exact duplicate/secondary reconciliation requested)"
                    )
                else:
                    return counts

        return cls.from_alignment(
            alignment_file,
            read_collector,
            sample_id,
            scratch_dir=scratch_dir,
            in_memory_limit=in_memory_limit,
            reference_filename=reference_filename,
        )

    @classmethod
    def from_rna_library(cls, library, read_collector, sample_id):
        """Count eligible aligned segments and templates from a reusable RNA library index.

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
            sample_id=sample_id,
            source=fsdecode(library.prepared.source),
            read_groups_json=json.dumps(groups, sort_keys=True),
            count_policy_json=json.dumps(policy, sort_keys=True),
            reads=reads,
            fragments=fragments,
            aligned_reads=reads,
            aligned_fragments=fragments,
            count_method="exact_scan",
            denominator_basis="aligned",
        )

    def normalize_counts(
        self,
        *,
        reads: int | None = None,
        fragments: int | None = None,
    ) -> dict[str, float | None]:
        """Compute uniform RPM/FPM rates on both the primary and aligned denominators.

        When computed via ``from_flagstat`` (default ``denominator_basis="total"``),
        ``reads_per_million`` and ``fragments_per_million`` divide by ``N_total``
        (mapped + unmapped QC-pass), while ``aligned_reads_per_million`` and
        ``aligned_fragments_per_million`` divide by ``N_aligned``.
        """
        return {
            "reads_per_million": _rate_per_million(reads, self.reads),
            "fragments_per_million": _rate_per_million(fragments, self.fragments),
            "aligned_reads_per_million": _rate_per_million(reads, self.effective_aligned_reads),
            "aligned_fragments_per_million": _rate_per_million(
                fragments, self.effective_aligned_fragments
            ),
        }

    def to_dict(self) -> dict[str, Any]:
        """Serialize denominators and provenance into a plain JSON-safe dict."""
        return {
            "sample_id": self.sample_id,
            "source": self.source,
            "count_method": self.count_method,
            "denominator_basis": self.denominator_basis,
            "library_layout": self.library_layout,
            "reads": self.reads,
            "fragments": self.fragments,
            "total_reads": self.total_reads,
            "total_fragments": self.total_fragments,
            "aligned_reads": self.effective_aligned_reads,
            "aligned_fragments": self.effective_aligned_fragments,
            "unmapped_reads": self.unmapped_reads,
            "primary_duplicates": self.primary_duplicates,
            "mapping_rate": self.mapping_rate,
            "unmapped_records_unavailable": self.unmapped_records_unavailable,
            "read_groups": json.loads(self.read_groups_json),
            "count_policy": json.loads(self.count_policy_json),
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> VariantLibraryCounts:
        """Restore a :class:`VariantLibraryCounts` from :meth:`to_dict`."""
        if not isinstance(data, Mapping):
            raise ValueError("VariantLibraryCounts payload must be a mapping")
        for required in ("sample_id", "reads", "fragments"):
            if required not in data:
                raise ValueError(f"VariantLibraryCounts payload missing required field {required!r}")
        read_groups = data.get("read_groups")
        count_policy = data.get("count_policy")
        read_groups_json = (
            data["read_groups_json"]
            if "read_groups_json" in data
            else json.dumps(read_groups if read_groups is not None else [], sort_keys=True)
        )
        count_policy_json = (
            data["count_policy_json"]
            if "count_policy_json" in data
            else json.dumps(count_policy if count_policy is not None else {}, sort_keys=True)
        )
        source = data.get("source", "")
        if source is None:
            source = ""
        return cls(
            sample_id=data["sample_id"],
            source=source,
            read_groups_json=read_groups_json,
            count_policy_json=count_policy_json,
            reads=data["reads"],
            fragments=data["fragments"],
            total_reads=data.get("total_reads"),
            total_fragments=data.get("total_fragments"),
            aligned_reads=data.get("aligned_reads"),
            aligned_fragments=data.get("aligned_fragments"),
            unmapped_reads=data.get("unmapped_reads"),
            primary_duplicates=data.get("primary_duplicates"),
            mapping_rate=data.get("mapping_rate"),
            unmapped_records_unavailable=data.get("unmapped_records_unavailable"),
            library_layout=data.get("library_layout"),
            count_method=data.get("count_method", "exact_scan"),
            denominator_basis=data.get("denominator_basis", "aligned"),
        )

    def to_sampling_profile(
        self,
        alignment_file=None,
        *,
        max_sampled_records: int = 5000,
        max_insert_size: int = 2000,
        use_total_denominators: bool = True,
        reference_filename: str | os.PathLike | None = None,
    ):
        """Build an :class:`RNASamplingProfile` from these denominators and optional BAM sample.

        When ``alignment_file`` is supplied (or ``self.source`` is an existing
        file and ``alignment_file`` is passed explicitly), samples up to
        ``max_sampled_records`` primary mapped QC-pass records to estimate
        empirical read/insert geometries so ``normalize_rna_feature_support``
        can compute ``per_effective_kb_per_million`` without a hand-crafted
        ``library.json``.
        """
        from .rna_feature_support import RNASamplingGeometry, RNASamplingProfile

        if use_total_denominators and self.total_reads is not None and self.total_fragments is not None:
            lib_reads = self.total_reads
            lib_frags = self.total_fragments
            basis = "total"
        else:
            lib_reads = self.effective_aligned_reads
            lib_frags = self.effective_aligned_fragments
            basis = "aligned"

        geometries: tuple[RNASamplingGeometry, ...] = ()
        if alignment_file is not None:
            if max_sampled_records < 1:
                raise ValueError("max_sampled_records must be positive")
            if max_insert_size < 1:
                raise ValueError("max_insert_size must be positive")
            geometries = _estimate_sampling_geometries(
                alignment_file,
                library_layout=self.library_layout,
                max_sampled_records=max_sampled_records,
                max_insert_size=max_insert_size,
                reference_filename=reference_filename,
            )

        # Keep single-end geometry and denominator constraints consistent.
        if geometries and all(len(g.segments) == 1 for g in geometries) and lib_reads != lib_frags:
            geometries = ()

        provenance = (
            f"isovar:{self.count_method}:{basis}:sample={self.sample_id}:source={self.source}"
        )
        return RNASamplingProfile(
            provenance=provenance,
            geometries=geometries,
            library_reads=lib_reads if lib_reads > 0 else None,
            library_fragments=lib_frags if lib_frags > 0 else None,
            denominator_scope="whole_library" if (lib_reads > 0 or lib_frags > 0) else None,
        )

    def add_to_dataframe(self, frame):
        """Append denominators, provenance and unit-matched per-million values."""
        frame = frame.assign(
            library_sample_id=self.sample_id,
            library_source=self.source,
            library_read_groups=self.read_groups_json,
            library_count_policy=self.count_policy_json,
            library_count_method=self.count_method,
            library_denominator_basis=self.denominator_basis,
        )
        for unit, total in (("reads", self.reads), ("fragments", self.fragments)):
            frame["library_" + unit] = total
            for allele in ("total", "ref", "alt", "other"):
                column = f"num_{allele}_{unit}"
                if column in frame.columns:
                    frame[f"{allele}_{unit}_per_million"] = (
                        frame[column] * (1e6 / total) if total > 0 else float("nan")
                    )
        frame["library_total_reads"] = self.total_reads
        frame["library_total_fragments"] = self.total_fragments
        frame["library_aligned_reads"] = self.effective_aligned_reads
        frame["library_aligned_fragments"] = self.effective_aligned_fragments
        frame["library_unmapped_reads"] = self.unmapped_reads
        frame["library_mapping_rate"] = self.mapping_rate
        frame["library_unmapped_records_unavailable"] = self.unmapped_records_unavailable
        for unit, aligned_total in (
            ("reads", self.effective_aligned_reads),
            ("fragments", self.effective_aligned_fragments),
        ):
            for allele in ("total", "ref", "alt", "other"):
                column = f"num_{allele}_{unit}"
                if column in frame.columns:
                    frame[f"{allele}_aligned_{unit}_per_million"] = (
                        frame[column] * (1e6 / aligned_total) if aligned_total > 0 else float("nan")
                    )
        return frame


def _estimate_sampling_geometries(
    alignment_file,
    *,
    library_layout: str | None,
    max_sampled_records: int,
    max_insert_size: int,
    reference_filename: str | os.PathLike | None = None,
):
    """Estimate compact weighted ``RNASamplingGeometry`` tuples from a bounded BAM/CRAM sample."""
    from .rna_feature_support import RNASamplingGeometry

    counts: Counter[tuple[tuple[tuple[int, int], ...], int]] = Counter()
    with ExitStack() as stack:
        if isinstance(alignment_file, (str, os.PathLike)):
            handle = stack.enter_context(
                open_alignment_file(
                    os.fspath(alignment_file),
                    threads=1,
                    reference_filename=reference_filename,
                )
            )
            iterator = handle.fetch(until_eof=True)
        else:
            iterator = alignment_file.fetch(until_eof=True)
        sampled = 0
        for read in iterator:
            if (
                read.is_unmapped
                or read.is_secondary
                or read.is_supplementary
                or read.is_qcfail
            ):
                continue
            read_len = read.query_length
            if not read_len or read_len < 1:
                continue
            if read.is_paired:
                if library_layout == "single":
                    continue
                if not read.is_proper_pair or not read.is_read1 or read.mate_is_unmapped:
                    continue
                if read.reference_id != read.next_reference_id:
                    continue
                # Skip spliced alignments so genomic template_length matches cDNA insert length.
                if read.cigartuples and any(op == 3 for op, _ in read.cigartuples):
                    continue
                tlen = abs(int(read.template_length))
                if tlen < read_len or tlen > max_insert_size:
                    continue
                second_start = max(0, tlen - read_len)
                key = (((0, read_len), (second_start, tlen)), tlen)
            else:
                if library_layout == "paired":
                    continue
                key = (((0, read_len),), read_len)
            counts[key] += 1
            sampled += 1
            if sampled >= max_sampled_records:
                break
    return tuple(
        RNASamplingGeometry(segments=segments, template_length=tlen, weight=float(weight))
        for (segments, tlen), weight in sorted(counts.items())
    )


LibraryCounts = VariantLibraryCounts
