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

"""Explicit sample and technical-library grouping for multi-BAM/CRAM inputs (#91).

Biological samples and timepoints remain strictly separate by default: allele
counts, cDNA assemblies, and RNA phasing evidence are never pooled across
distinct ``sample_id`` values. Technical libraries belonging to the same
biological sample may be explicitly grouped under one :class:`SampleGroup`
(or loaded from a :class:`SampleManifest`), where reference compatibility is
validated and every alignment retains library-scoped read-group and fragment
provenance so repeated QNAMEs across files never collide.
"""

from __future__ import annotations

from collections import OrderedDict
from collections.abc import Iterable, Iterator, Mapping, Sequence
from contextlib import ExitStack, contextmanager
import csv
from dataclasses import dataclass, field
from functools import cached_property
import inspect
import json
import os
from pathlib import Path
from typing import Any

import pandas as pd
from pysam import AlignmentFile

from .contig_resolution import canonical_reference_name, reference_contig_key
from .default_parameters import NUM_RNA_DECOMPRESSION_THREADS


def _clean_label(value: Any, field_name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{field_name} must be a non-empty string")
    return value.strip()


def _normalize_reference_label(reference_name: str | None) -> str | None:
    if reference_name is None:
        return None
    text = str(reference_name).strip()
    if not text:
        return None
    canonical = canonical_reference_name(text)
    return canonical if canonical is not None else text.lower()


def _default_labels_from_inputs(inputs: Sequence[Any], prefix: str) -> list[str]:
    """Derive deterministic, unique labels from paths or open alignment handles."""
    raw_names: list[str] = []
    parents: list[str] = []
    for idx, item in enumerate(inputs, 1):
        if isinstance(item, (str, os.PathLike)):
            p = Path(item)
            stem = p.name
            for suffix in (".bam", ".cram", ".sam"):
                if stem.lower().endswith(suffix):
                    stem = stem[: -len(suffix)]
                    break
            raw_names.append(stem or f"{prefix}_{idx}")
            parents.append(p.parent.name)
        else:
            fname = getattr(item, "filename", None)
            if isinstance(fname, bytes):
                fname = fname.decode("utf-8", errors="replace")
            if fname:
                p = Path(str(fname))
                stem = p.stem or f"{prefix}_{idx}"
                raw_names.append(stem)
                parents.append(p.parent.name)
            else:
                raw_names.append(f"{prefix}_{idx}")
                parents.append("")

    if len(set(raw_names)) == len(raw_names):
        return raw_names

    qualified = [
        f"{parent}_{name}" if parent else name
        for parent, name in zip(parents, raw_names)
    ]
    if len(set(qualified)) == len(qualified):
        return qualified

    return [f"{name}_{idx}" for idx, name in enumerate(raw_names, 1)]


def _header_contig_maps(
    alignment_file: Any,
    *,
    reference_name: str | None = None,
) -> tuple[dict[str, int], dict[str, int]]:
    """Return ``(exact_lengths, canonical_lengths)`` from a BAM/CRAM header.

    Uses :func:`isovar.contig_resolution.reference_contig_key` so GRCh37/hg19
    keeps ``chrM`` (NC_001807, 16,571 bp) separate from ``MT`` (rCRS, 16,569 bp)
    instead of falsely collapsing them into one canonical contig (#1062).
    """
    references = getattr(alignment_file, "references", None)
    lengths = getattr(alignment_file, "lengths", None)
    if references is None or lengths is None:
        return {}, {}
    exact: dict[str, int] = {}
    canonical: dict[str, int] = {}
    for name, length in zip(references, lengths):
        cname = str(name)
        clen = int(length)
        exact[cname] = clen
        canon = reference_contig_key(cname, reference_name=reference_name)
        existing = canonical.get(canon)
        if existing is not None and existing != clen:
            raise ValueError(
                f"Alignment header declares conflicting lengths for canonical contig "
                f"{canon!r} ({existing} vs {clen})"
            )
        canonical[canon] = clen
    return exact, canonical


def alignment_source_identities(
    *,
    path: str | os.PathLike[str] | None = None,
    alignment_file: Any = None,
) -> tuple[tuple[Any, ...], ...]:
    """Return physical-file and open-handle identity keys for a pooled library source.

    Uses ``(st_dev, st_ino)`` whenever a backing file exists on disk so
    symlinks, hardlinks, two separate open handles to one file, and mixed
    path/handle inputs all resolve to the same physical file identity, while
    also tracking ``id(alignment_file)`` for anonymous or in-memory handles.
    """
    keys: list[tuple[Any, ...]] = []
    if alignment_file is not None:
        keys.append(("handle", id(alignment_file)))

    raw_paths: list[Any] = []
    if path is not None:
        raw_paths.append(path)
    if alignment_file is not None:
        handle_filename = getattr(alignment_file, "filename", None)
        if handle_filename is not None:
            raw_paths.append(handle_filename)
    for raw_path in raw_paths:
        if isinstance(raw_path, bytes):
            raw_path = os.fsdecode(raw_path)
        if isinstance(raw_path, (str, os.PathLike)):
            text = os.fspath(raw_path)
            if text:
                expanded = os.path.expanduser(text)
                if os.path.exists(expanded):
                    st = os.stat(expanded)
                    keys.append(("inode", st.st_dev, st.st_ino))
                else:
                    keys.append(("path", os.path.normcase(os.path.realpath(os.path.abspath(expanded)))))
    return tuple(dict.fromkeys(keys))


def validate_unique_pooled_sources(
    sample_id: str,
    entries: Sequence[tuple[str, str | os.PathLike[str] | None, Any]],
) -> None:
    """Reject pooling the same physical file or open alignment handle twice.

    Parameters
    ----------
    sample_id : str
        Biological sample identifier for error context.
    entries : sequence of (library_id, path, alignment_file)
        Libraries being pooled into one sample.

    Raises
    ------
    ValueError
        If two libraries reference the same open alignment handle, the same
        backing file (including symlinks, hardlinks, or separate open handles
        to one file), or mixed path and open-handle aliases of one file.
    """
    seen: dict[tuple[Any, ...], tuple[str, str]] = {}
    for lib_id, path, alignment_file in entries:
        raw_label = (
            os.fspath(path)
            if path is not None
            else getattr(alignment_file, "filename", None) or lib_id
        )
        label = os.fsdecode(raw_label) if isinstance(raw_label, (bytes, os.PathLike)) else str(raw_label)
        for key in alignment_source_identities(path=path, alignment_file=alignment_file):
            previous = seen.get(key)
            if previous is not None:
                prev_lib_id, _ = previous
                if key[0] == "handle":
                    raise ValueError(
                        f"Duplicate alignment handle pooled twice in sample {sample_id!r} "
                        f"under libraries {prev_lib_id!r} and {lib_id!r}"
                    )
                raise ValueError(
                    f"Duplicate alignment path {label} pooled twice in sample {sample_id!r} "
                    f"under libraries {prev_lib_id!r} and {lib_id!r}"
                )
            seen[key] = (lib_id, label)


def validate_unique_manifest_sources(
    entries: Sequence[tuple[str, str, str | os.PathLike[str] | None, Any]],
) -> None:
    """Reject assigning the same physical alignment file or open handle to multiple entries (#1016).

    Distinct files in different directories that merely share a basename remain
    valid; repeated paths, symlinks, hardlinks, and mixed path/handle aliases of
    one physical file are rejected.
    """
    seen: dict[tuple[Any, ...], tuple[str, str, str]] = {}
    for sample_id, lib_id, path, alignment_file in entries:
        raw_label = (
            os.fspath(path)
            if path is not None
            else getattr(alignment_file, "filename", None) or lib_id
        )
        label = (
            os.fsdecode(raw_label)
            if isinstance(raw_label, (bytes, os.PathLike))
            else str(raw_label)
        )
        for key in alignment_source_identities(path=path, alignment_file=alignment_file):
            previous = seen.get(key)
            if previous is not None:
                prev_sid, prev_lib_id, _ = previous
                if prev_sid == sample_id:
                    if key[0] == "handle":
                        raise ValueError(
                            f"Duplicate alignment handle pooled twice in sample {sample_id!r} "
                            f"under libraries {prev_lib_id!r} and {lib_id!r}"
                        )
                    raise ValueError(
                        f"Duplicate alignment path {label} pooled twice in sample {sample_id!r} "
                        f"under libraries {prev_lib_id!r} and {lib_id!r}"
                    )
                if key[0] == "handle":
                    raise ValueError(
                        f"Duplicate alignment handle assigned to multiple samples "
                        f"{prev_sid!r} (library {prev_lib_id!r}) and "
                        f"{sample_id!r} (library {lib_id!r})"
                    )
                raise ValueError(
                    f"Duplicate alignment path {label} assigned to multiple samples "
                    f"{prev_sid!r} (library {prev_lib_id!r}) and "
                    f"{sample_id!r} (library {lib_id!r})"
                )
            seen[key] = (sample_id, lib_id, label)


def validate_compatible_references(
    libraries: Sequence[tuple[str, Any]],
    *,
    declared_references: Mapping[str, str | None] | None = None,
) -> None:
    """Validate that pooled technical libraries share a compatible reference.

    Checks declared reference assembly labels (when supplied) and compares
    every pair of non-empty BAM/CRAM headers order-independently so
    incompatible assemblies or contig-length conflicts cannot depend on input
    order.

    Parameters
    ----------
    libraries : sequence of (str, AlignmentFile)
        Pairs of ``(library_id, alignment_file)`` to pool into one sample.
    declared_references : mapping of str to str or None, optional
        Optional declared reference/assembly name per ``library_id``.

    Raises
    ------
    ValueError
        If declared references conflict, any shared exact or canonical contigs
        disagree in length across any pair of libraries, or any pair of
        non-empty headers shares no compatible contigs.
    """
    if len(libraries) <= 1:
        return

    shared_declared_ref: str | None = None
    if declared_references:
        normalized_declared: dict[str, str] = {}
        raw_declared: dict[str, str] = {}
        for lib_id, _ in libraries:
            ref = declared_references.get(lib_id)
            norm = _normalize_reference_label(ref)
            if norm is not None:
                normalized_declared[lib_id] = norm
                raw_declared[lib_id] = str(ref).strip()
        if len(set(normalized_declared.values())) > 1:
            details = ", ".join(
                f"{lib_id}={raw_declared[lib_id]!r}" for lib_id in sorted(raw_declared)
            )
            raise ValueError(
                f"Cannot pool libraries with incompatible declared references: {details}"
            )
        if normalized_declared:
            shared_declared_ref = next(iter(normalized_declared.values()))

    maps = [
        (lib_id, *_header_contig_maps(bam, reference_name=shared_declared_ref))
        for lib_id, bam in libraries
    ]
    non_empty = [(lib_id, exact, canon) for lib_id, exact, canon in maps if exact]
    for idx, (left_id, left_exact, left_canon) in enumerate(non_empty):
        for right_id, right_exact, right_canon in non_empty[idx + 1 :]:
            shared_exact = sorted(set(left_exact) & set(right_exact))
            for contig in shared_exact:
                if left_exact[contig] != right_exact[contig]:
                    raise ValueError(
                        f"Cannot pool libraries {left_id!r} and {right_id!r}: contig "
                        f"{contig!r} has incompatible lengths "
                        f"({left_exact[contig]} vs {right_exact[contig]})"
                    )
            shared_canon = sorted(set(left_canon) & set(right_canon))
            if not shared_exact and not shared_canon:
                raise ValueError(
                    f"Cannot pool libraries {left_id!r} and {right_id!r}: headers share "
                    f"no compatible contigs"
                )
            for contig in shared_canon:
                if left_canon[contig] != right_canon[contig]:
                    raise ValueError(
                        f"Cannot pool libraries {left_id!r} and {right_id!r}: canonical "
                        f"contig {contig!r} has incompatible lengths "
                        f"({left_canon[contig]} vs {right_canon[contig]})"
                    )


@dataclass(frozen=True)
class LibraryInput:
    """One BAM/CRAM alignment library belonging to a biological sample.

    Parameters
    ----------
    sample_id : str
        Biological sample or timepoint identifier.
    library_id : str
        Unique technical-library/source identifier within ``sample_id``.
    path : str or Path or None
        Path to an indexed BAM/CRAM file (required unless ``alignment_file`` is
        supplied).
    reference_name : str or None
        Optional declared reference assembly name (e.g. ``"GRCh38"``).
    alignment_file : pysam.AlignmentFile or None
        Optional already-open alignment handle for programmatic callers.
    """

    sample_id: str
    library_id: str
    path: Path | None = None
    reference_name: str | None = None
    alignment_file: Any = None
    reference_filename: Path | None = None

    def __post_init__(self):
        object.__setattr__(self, "sample_id", _clean_label(self.sample_id, "sample_id"))
        object.__setattr__(self, "library_id", _clean_label(self.library_id, "library_id"))
        if self.path is not None:
            object.__setattr__(self, "path", Path(self.path))
        if self.reference_filename is not None:
            object.__setattr__(self, "reference_filename", Path(self.reference_filename))
        if self.reference_name is not None:
            ref = str(self.reference_name).strip()
            object.__setattr__(self, "reference_name", ref or None)
        if self.path is None and self.alignment_file is None:
            raise ValueError(
                f"LibraryInput {self.library_id!r} requires either path or alignment_file"
            )


class PooledAlignmentFiles:
    """Validated group of technical-library alignment files for one sample.

    Each library keeps a distinct ``library_id`` so downstream read collection,
    mate merging, assembly, and phasing scope segment/fragment identities by
    ``(library_id, read_group)`` and never merge unrelated reads that happen
    to share a QNAME across files.
    """

    def __init__(
        self,
        sample_id: str,
        libraries: Sequence[tuple[str, Any]],
        *,
        reference_names: Mapping[str, str | None] | None = None,
        owned_handles: Sequence[Any] = (),
    ):
        self.sample_id = _clean_label(sample_id, "sample_id")
        pairs = tuple((_clean_label(lib_id, "library_id"), bam) for lib_id, bam in libraries)
        if not pairs:
            raise ValueError("PooledAlignmentFiles requires at least one library")
        lib_ids = [lib_id for lib_id, _ in pairs]
        if len(set(lib_ids)) != len(lib_ids):
            raise ValueError(
                f"Duplicate library_id values in pooled sample {self.sample_id!r}: {lib_ids}"
            )
        self.libraries = pairs
        self.reference_names = dict(reference_names or {})
        self._owned_handles = tuple(owned_handles)
        validate_unique_pooled_sources(
            self.sample_id,
            [(lib_id, None, bam) for lib_id, bam in self.libraries],
        )
        validate_compatible_references(self.libraries, declared_references=self.reference_names)

    @cached_property
    def headers_by_library(self):
        """Cache read group and program tables once, omitting large sequence dictionaries."""
        return {
            library: {k: v for k, v in bam.header.to_dict().items() if k in ("RG", "PG")}
            for library, bam in self.libraries
        }

    @property
    def library_ids(self) -> tuple[str, ...]:
        """Tuple of library identifiers in declared order."""
        return tuple(lib_id for lib_id, _ in self.libraries)

    @property
    def filename(self) -> str:
        """Human-readable provenance string naming the sample and pooled libraries."""
        return f"pooled:{self.sample_id}[{','.join(self.library_ids)}]"

    def close(self) -> None:
        """Close any alignment handles opened by this pooled wrapper."""
        for handle in self._owned_handles:
            if hasattr(handle, "close"):
                handle.close()

    def __enter__(self) -> "PooledAlignmentFiles":
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()


def _open_library_alignment(
    library: LibraryInput,
    *,
    decompression_threads: int,
    reference_filename: str | os.PathLike[str] | None = None,
) -> tuple[Any, bool]:
    """Return ``(alignment_file, owned)`` for one :class:`LibraryInput`."""
    from .alignment_open import open_alignment_file

    if library.alignment_file is not None:
        return library.alignment_file, False
    assert library.path is not None
    effective_ref = library.reference_filename if library.reference_filename is not None else reference_filename
    bam = open_alignment_file(
        os.fspath(library.path),
        threads=decompression_threads,
        reference_filename=effective_ref,
        alignment_file_cls=AlignmentFile,
    )
    if not (bam.is_bam or bam.is_cram):
        bam.close()
        raise ValueError(
            f"{library.path} is not BAM or CRAM; region queries need an indexed BAM/CRAM file"
        )
    if not bam.has_index():
        bam.close()
        raise ValueError(
            f"{library.path} has no index; create one with 'samtools index'"
        )
    return bam, True


@dataclass(frozen=True)
class SampleGroup:
    """One biological sample and its declared alignment library (or technical libraries).

    When ``len(libraries) == 1``, the sample is backed by a single BAM/CRAM.
    When ``len(libraries) > 1``, the libraries are explicitly nominated
    technical libraries of the same sample and will be pooled with reference
    compatibility validation and library-scoped read/fragment provenance.
    """

    sample_id: str
    libraries: tuple[LibraryInput, ...]
    reference_name: str | None = None

    def __post_init__(self):
        sid = _clean_label(self.sample_id, "sample_id")
        object.__setattr__(self, "sample_id", sid)
        libs = tuple(self.libraries)
        if not libs:
            raise ValueError(f"SampleGroup {sid!r} must contain at least one LibraryInput")
        object.__setattr__(self, "libraries", libs)

        seen_ids: set[str] = set()
        declared_refs: dict[str, str] = {}
        raw_refs: dict[str, str] = {}
        group_ref_norm = _normalize_reference_label(self.reference_name)
        if group_ref_norm is not None:
            declared_refs["<sample>"] = group_ref_norm
            raw_refs["<sample>"] = str(self.reference_name).strip()

        for lib in libs:
            if lib.sample_id != sid:
                raise ValueError(
                    f"LibraryInput {lib.library_id!r} belongs to sample {lib.sample_id!r}, "
                    f"expected {sid!r}"
                )
            if lib.library_id in seen_ids:
                raise ValueError(
                    f"Duplicate library_id {lib.library_id!r} in sample {sid!r}"
                )
            seen_ids.add(lib.library_id)
            norm = _normalize_reference_label(lib.reference_name)
            if norm is not None:
                declared_refs[lib.library_id] = norm
                raw_refs[lib.library_id] = str(lib.reference_name).strip()

        validate_unique_pooled_sources(
            sid,
            [(lib.library_id, lib.path, lib.alignment_file) for lib in libs],
        )

        if len(set(declared_refs.values())) > 1:
            details = ", ".join(f"{k}={raw_refs[k]!r}" for k in sorted(raw_refs))
            raise ValueError(
                f"Sample {sid!r} declares incompatible references across libraries: {details}"
            )
        if self.reference_name is None and raw_refs:
            first_ref = next(iter(raw_refs.values()))
            object.__setattr__(self, "reference_name", first_ref)

    @property
    def is_pooled(self) -> bool:
        """Whether this sample pools multiple technical libraries."""
        return len(self.libraries) > 1

    @property
    def library_ids(self) -> tuple[str, ...]:
        """Tuple of library identifiers belonging to this sample."""
        return tuple(lib.library_id for lib in self.libraries)

    @contextmanager
    def open_alignments(
        self,
        *,
        decompression_threads: int = NUM_RNA_DECOMPRESSION_THREADS,
        always_pool: bool = False,
        reference_filename: str | os.PathLike[str] | None = None,
    ):
        """Open this sample's alignment handle(s) with deterministic cleanup.

        Yields a single ``pysam.AlignmentFile`` when the sample has one library
        (and ``always_pool=False``), or a validated :class:`PooledAlignmentFiles`
        when multiple technical libraries are pooled.
        """
        with ExitStack() as stack:
            opened: list[tuple[str, Any]] = []
            owned: list[Any] = []
            for lib in self.libraries:
                handle, is_owned = _open_library_alignment(
                    lib,
                    decompression_threads=decompression_threads,
                    reference_filename=reference_filename,
                )
                if is_owned:
                    stack.callback(handle.close)
                    owned.append(handle)
                opened.append((lib.library_id, handle))
            if len(opened) == 1 and not always_pool:
                yield opened[0][1]
            else:
                ref_map = {
                    lib.library_id: lib.reference_name or self.reference_name
                    for lib in self.libraries
                }
                yield PooledAlignmentFiles(
                    sample_id=self.sample_id,
                    libraries=opened,
                    reference_names=ref_map,
                )


@dataclass(frozen=True)
class SampleManifest:
    """Ordered collection of biological :class:`SampleGroup` definitions.

    Biological samples are kept strictly separate. Technical libraries are
    pooled only when explicitly assigned to the same ``sample_id``.
    """

    samples: tuple[SampleGroup, ...]
    source_path: Path | None = field(default=None, compare=False, hash=False, repr=False)

    def __post_init__(self):
        groups = tuple(self.samples)
        if not groups:
            raise ValueError("SampleManifest requires at least one SampleGroup")
        seen_samples: set[str] = set()
        for group in groups:
            if group.sample_id in seen_samples:
                raise ValueError(f"Duplicate sample_id in manifest: {group.sample_id!r}")
            seen_samples.add(group.sample_id)
        validate_unique_manifest_sources(
            [
                (group.sample_id, lib.library_id, lib.path, lib.alignment_file)
                for group in groups
                for lib in group.libraries
            ]
        )
        object.__setattr__(self, "samples", groups)

    @property
    def sample_ids(self) -> tuple[str, ...]:
        """Ordered tuple of biological sample identifiers."""
        return tuple(group.sample_id for group in self.samples)

    @classmethod
    def from_libraries(cls, libraries: Iterable[LibraryInput]) -> "SampleManifest":
        """Group :class:`LibraryInput` entries by ``sample_id`` in declaration order."""
        grouped: OrderedDict[str, list[LibraryInput]] = OrderedDict()
        for lib in libraries:
            if not isinstance(lib, LibraryInput):
                raise TypeError(f"Expected LibraryInput, got {type(lib).__name__}")
            grouped.setdefault(lib.sample_id, []).append(lib)
        if not grouped:
            raise ValueError("SampleManifest requires at least one LibraryInput")
        return cls(
            samples=tuple(
                SampleGroup(sample_id=sid, libraries=tuple(libs))
                for sid, libs in grouped.items()
            )
        )

    @classmethod
    def from_separate_samples(
        cls,
        inputs: Sequence[str | os.PathLike[str] | Any],
        *,
        sample_ids: Sequence[str] | None = None,
        reference_name: str | None = None,
    ) -> "SampleManifest":
        """Build a manifest where each BAM/CRAM is a distinct biological sample.

        Separate biological samples or timepoints are never pooled.
        """
        items = list(inputs)
        if not items:
            raise ValueError("from_separate_samples requires at least one alignment input")
        # Check physical source identities before disambiguating default sample labels (#1016).
        validate_unique_manifest_sources(
            [
                (
                    f"input[{idx}]",
                    f"input[{idx}]",
                    Path(item) if isinstance(item, (str, os.PathLike)) else None,
                    None if isinstance(item, (str, os.PathLike)) else item,
                )
                for idx, item in enumerate(items)
            ]
        )
        if sample_ids is not None:
            labels = [_clean_label(s, "sample_id") for s in sample_ids]
            if len(labels) != len(items):
                raise ValueError(
                    f"sample_ids length ({len(labels)}) must match inputs length ({len(items)})"
                )
        else:
            labels = _default_labels_from_inputs(items, "sample")

        libraries: list[LibraryInput] = []
        for sid, item in zip(labels, items):
            if isinstance(item, (str, os.PathLike)):
                libraries.append(
                    LibraryInput(
                        sample_id=sid,
                        library_id=sid,
                        path=Path(item),
                        reference_name=reference_name,
                    )
                )
            else:
                libraries.append(
                    LibraryInput(
                        sample_id=sid,
                        library_id=sid,
                        alignment_file=item,
                        reference_name=reference_name,
                    )
                )
        return cls.from_libraries(libraries)

    @classmethod
    def from_pooled_libraries(
        cls,
        sample_id: str,
        inputs: Sequence[str | os.PathLike[str] | Any],
        *,
        library_ids: Sequence[str] | None = None,
        reference_name: str | None = None,
    ) -> "SampleManifest":
        """Build a single-sample manifest pooling multiple technical libraries."""
        sid = _clean_label(sample_id, "sample_id")
        items = list(inputs)
        if not items:
            raise ValueError("from_pooled_libraries requires at least one alignment input")
        if library_ids is not None:
            labels = [_clean_label(lib_id, "library_id") for lib_id in library_ids]
            if len(labels) != len(items):
                raise ValueError(
                    f"library_ids length ({len(labels)}) must match inputs length ({len(items)})"
                )
        else:
            labels = _default_labels_from_inputs(items, "library")

        libraries: list[LibraryInput] = []
        for lib_id, item in zip(labels, items):
            if isinstance(item, (str, os.PathLike)):
                libraries.append(
                    LibraryInput(
                        sample_id=sid,
                        library_id=lib_id,
                        path=Path(item),
                        reference_name=reference_name,
                    )
                )
            else:
                libraries.append(
                    LibraryInput(
                        sample_id=sid,
                        library_id=lib_id,
                        alignment_file=item,
                        reference_name=reference_name,
                    )
                )
        return cls(
            samples=(
                SampleGroup(
                    sample_id=sid,
                    libraries=tuple(libraries),
                    reference_name=reference_name,
                ),
            )
        )

    @classmethod
    def load(cls, path: str | os.PathLike[str]) -> "SampleManifest":
        """Load a sample/library manifest from a JSON, TSV, or CSV file.

        Relative BAM/CRAM paths are resolved relative to the manifest's parent
        directory.

        JSON formats accepted:
        - ``{"samples": [{"sample_id": "...", "reference": "...", "libraries": [{"library_id": "...", "path": "..."}]}]}``
        - Flat list of library records ``[{"sample_id": "...", "library_id": "...", "path": "...", "reference": "..."}]``

        TSV/CSV columns:
        - Required: ``sample_id`` and either ``bam`` or ``path``
        - Optional: ``library_id`` (defaults to a unique stem per sample) and
          ``reference`` / ``reference_name``
        """
        manifest_path = Path(path).expanduser()
        if not manifest_path.is_file():
            raise FileNotFoundError(f"Sample manifest not found: {manifest_path}")
        base_dir = manifest_path.parent
        suffix = manifest_path.suffix.lower()
        if suffix == ".json":
            loaded = cls._load_json(manifest_path, base_dir)
        else:
            loaded = cls._load_delimited(manifest_path, base_dir)
        object.__setattr__(loaded, "source_path", manifest_path)
        return loaded

    @classmethod
    def _load_json(cls, manifest_path: Path, base_dir: Path) -> "SampleManifest":
        payload = json.loads(manifest_path.read_text(encoding="utf-8"))
        if isinstance(payload, dict):
            if "samples" not in payload or not isinstance(payload["samples"], list):
                raise ValueError(
                    f"JSON sample manifest {manifest_path} must contain a 'samples' list"
                )
            if not payload["samples"]:
                raise ValueError(f"JSON sample manifest {manifest_path} contains no samples")
            rows: list[ManifestRow] = []
            seen_samples: set[str] = set()
            for sample_idx, entry in enumerate(payload["samples"], 1):
                if not isinstance(entry, dict):
                    raise ValueError(
                        f"JSON sample manifest {manifest_path} sample entry {sample_idx} "
                        f"must be an object, got {type(entry).__name__}"
                    )
                sample_ctx = f"JSON sample manifest {manifest_path} sample entry {sample_idx}"
                try:
                    sid = _clean_label(entry.get("sample_id"), "sample_id")
                except ValueError as error:
                    raise ValueError(f"{sample_ctx}: {error}") from error
                if sid in seen_samples:
                    raise ValueError(f"Duplicate sample_id in manifest: {sid!r}")
                seen_samples.add(sid)
                sample_ref = (
                    entry.get("reference")
                    if entry.get("reference") is not None
                    else entry.get("reference_name")
                )
                sample_ref_fasta = (
                    entry.get("reference_filename")
                    if entry.get("reference_filename") is not None
                    else (
                        entry.get("cram_reference")
                        if entry.get("cram_reference") is not None
                        else entry.get("genome_fasta")
                    )
                )
                raw_libs = entry.get("libraries")
                if not isinstance(raw_libs, list) or not raw_libs:
                    raise ValueError(
                        f"{sample_ctx} (sample {sid!r}) must declare a non-empty 'libraries' list"
                    )
                for lib_idx, lib in enumerate(raw_libs, 1):
                    lib_ctx = (
                        f"JSON sample manifest {manifest_path} sample {sid!r} "
                        f"library entry {lib_idx}"
                    )
                    if not isinstance(lib, dict):
                        raise ValueError(
                            f"{lib_ctx} must be an object, got {type(lib).__name__}"
                        )
                    raw_path = lib.get("path") if lib.get("path") is not None else lib.get("bam")
                    raw_lib_id = (
                        lib.get("library_id")
                        if lib.get("library_id") is not None
                        else lib.get("source_id")
                    )
                    lib_ref = (
                        lib.get("reference")
                        if lib.get("reference") is not None
                        else lib.get("reference_name")
                    )
                    raw_ref_fasta = (
                        lib.get("reference_filename")
                        if lib.get("reference_filename") is not None
                        else (
                            lib.get("cram_reference")
                            if lib.get("cram_reference") is not None
                            else (
                                lib.get("genome_fasta")
                                if lib.get("genome_fasta") is not None
                                else sample_ref_fasta
                            )
                        )
                    )
                    rows.append(
                        normalize_manifest_row(
                            sample_id=sid,
                            raw_path=raw_path,
                            base_dir=base_dir,
                            context=lib_ctx,
                            library_id=raw_lib_id,
                            reference_name=lib_ref,
                            reference_filename=raw_ref_fasta,
                            sample_reference_name=sample_ref,
                        )
                    )
            return manifest_from_rows(rows)

        if isinstance(payload, list):
            if not payload:
                raise ValueError(f"JSON sample manifest {manifest_path} is empty")
            rows = []
            for row_idx, row in enumerate(payload, 1):
                row_ctx = f"JSON sample manifest {manifest_path} row {row_idx}"
                if not isinstance(row, dict):
                    raise ValueError(f"{row_ctx} must be an object, got {type(row).__name__}")
                raw_path = row.get("path") if row.get("path") is not None else row.get("bam")
                raw_lib_id = (
                    row.get("library_id")
                    if row.get("library_id") is not None
                    else row.get("source_id")
                )
                ref = (
                    row.get("reference")
                    if row.get("reference") is not None
                    else row.get("reference_name")
                )
                raw_ref_fasta = (
                    row.get("reference_filename")
                    if row.get("reference_filename") is not None
                    else (
                        row.get("cram_reference")
                        if row.get("cram_reference") is not None
                        else row.get("genome_fasta")
                    )
                )
                rows.append(
                    normalize_manifest_row(
                        sample_id=row.get("sample_id"),
                        raw_path=raw_path,
                        base_dir=base_dir,
                        context=row_ctx,
                        library_id=raw_lib_id,
                        reference_name=ref,
                        reference_filename=raw_ref_fasta,
                    )
                )
            return manifest_from_rows(rows)

        raise ValueError(
            f"JSON sample manifest {manifest_path} must be an object with 'samples' or a list"
        )

    @classmethod
    def _load_delimited(cls, manifest_path: Path, base_dir: Path) -> "SampleManifest":
        text = manifest_path.read_text(encoding="utf-8")
        non_empty_lines = [line for line in text.splitlines() if line.strip()]
        if not non_empty_lines:
            raise ValueError(f"Sample manifest {manifest_path} is empty")
        delimiter = "\t" if "\t" in non_empty_lines[0] else ","
        raw_rows = list(csv.reader(non_empty_lines, delimiter=delimiter))
        header = [col.strip() for col in raw_rows[0]]
        if len(set(header)) != len(header):
            raise ValueError(f"Sample manifest {manifest_path} contains duplicate headers: {header}")
        col_index = {name: idx for idx, name in enumerate(header)}
        if "sample_id" not in col_index:
            raise ValueError(f"Sample manifest {manifest_path} is missing required 'sample_id' column")
        path_col = "path" if "path" in col_index else ("bam" if "bam" in col_index else None)
        if path_col is None:
            raise ValueError(
                f"Sample manifest {manifest_path} is missing required 'path' or 'bam' column"
            )
        lib_col = (
            "library_id"
            if "library_id" in col_index
            else ("source_id" if "source_id" in col_index else None)
        )
        ref_col = (
            "reference"
            if "reference" in col_index
            else ("reference_name" if "reference_name" in col_index else None)
        )
        ref_fasta_col = (
            "reference_filename"
            if "reference_filename" in col_index
            else ("cram_reference" if "cram_reference" in col_index
                  else ("genome_fasta" if "genome_fasta" in col_index else None))
        )

        data_rows = raw_rows[1:]
        if not data_rows:
            raise ValueError(f"Sample manifest {manifest_path} contains no library rows")

        rows: list[ManifestRow] = []
        for line_num, row in enumerate(data_rows, 2):
            row_ctx = f"Sample manifest {manifest_path} row {line_num}"
            if len(row) != len(header):
                raise ValueError(
                    f"{row_ctx} has {len(row)} columns, expected {len(header)}"
                )
            rows.append(
                normalize_manifest_row(
                    sample_id=row[col_index["sample_id"]],
                    raw_path=row[col_index[path_col]],
                    base_dir=base_dir,
                    context=row_ctx,
                    library_id=row[col_index[lib_col]] if lib_col is not None else None,
                    reference_name=row[col_index[ref_col]] if ref_col is not None else None,
                    reference_filename=(
                        row[col_index[ref_fasta_col]] if ref_fasta_col is not None else None
                    ),
                )
            )
        return manifest_from_rows(rows)


@dataclass(frozen=True)
class ManifestRow:
    """Validated intermediate row shared across JSON, TSV, and CSV manifest loaders."""

    sample_id: str
    raw_path: str
    path: Path
    library_id: str | None = None
    reference_name: str | None = None
    reference_filename: Path | None = None
    sample_reference_name: str | None = None


def normalize_manifest_row(
    *,
    sample_id: Any,
    raw_path: Any,
    base_dir: Path,
    context: str,
    library_id: Any = None,
    reference_name: Any = None,
    reference_filename: Any = None,
    sample_reference_name: Any = None,
) -> ManifestRow:
    """Validate and resolve one raw manifest entry into a :class:`ManifestRow`."""
    def optional_text(value: Any, field_name: str) -> str | None:
        if value is None:
            return None
        if not isinstance(value, str):
            raise ValueError(
                f"{context}: {field_name} must be a string, got {type(value).__name__}"
            )
        stripped = value.strip()
        return stripped or None

    try:
        sid = _clean_label(sample_id, "sample_id")
        path_text = _clean_label(raw_path, "path")
    except ValueError as error:
        raise ValueError(f"{context}: {error}") from error
    candidate = Path(path_text).expanduser()
    resolved_path = candidate if candidate.is_absolute() else (base_dir / candidate).resolve()
    explicit_lib = optional_text(library_id, "library_id")
    ref_name = optional_text(reference_name, "reference")
    sample_ref = optional_text(sample_reference_name, "reference")
    ref_fasta_text = optional_text(reference_filename, "reference_filename")
    if ref_fasta_text is not None:
        ref_candidate = Path(ref_fasta_text).expanduser()
        resolved_ref_fasta: Path | None = (
            ref_candidate if ref_candidate.is_absolute() else (base_dir / ref_candidate).resolve()
        )
    else:
        resolved_ref_fasta = None
    return ManifestRow(
        sample_id=sid,
        raw_path=path_text,
        path=resolved_path,
        library_id=explicit_lib,
        reference_name=ref_name or sample_ref,
        reference_filename=resolved_ref_fasta,
        sample_reference_name=sample_ref,
    )


def manifest_from_rows(rows: Sequence[ManifestRow]) -> "SampleManifest":
    """Group validated manifest rows by sample and derive implicit library IDs per sample."""
    if not rows:
        raise ValueError("Sample manifest contains no library rows")
    grouped: OrderedDict[str, list[ManifestRow]] = OrderedDict()
    sample_refs: dict[str, str | None] = {}
    for row in rows:
        grouped.setdefault(row.sample_id, []).append(row)
        if row.sample_reference_name is not None:
            sample_refs.setdefault(row.sample_id, row.sample_reference_name)

    groups: list[SampleGroup] = []
    for sid, group_rows in grouped.items():
        default_ids = _default_labels_from_inputs(
            [row.raw_path for row in group_rows],
            "library",
        )
        libs = tuple(
            LibraryInput(
                sample_id=sid,
                library_id=row.library_id or default_ids[idx],
                path=row.path,
                reference_name=row.reference_name,
                reference_filename=row.reference_filename,
            )
            for idx, row in enumerate(group_rows)
        )
        groups.append(
            SampleGroup(
                sample_id=sid,
                libraries=libs,
                reference_name=sample_refs.get(sid),
            )
        )
    return SampleManifest(samples=tuple(groups))


def normalize_reusable_variant_input(value: Any) -> Any:
    """Keep scalar and metadata-bearing inputs intact; materialize one-shot iterables once.

    Parameters
    ----------
    value : Any
        Somatic, structural-variant, or germline input passed to a multi-sample
        workflow.

    Returns
    -------
    Any
        ``value`` unchanged when it is ``None``, a path, a single variant/record,
        a metadata-bearing collection (such as ``VariantCollection`` or
        ``GermlineContext``), or a sequence; otherwise a ``tuple`` materialized
        once so every sample receives identical inputs.
    """
    if value is None or isinstance(value, (str, bytes, os.PathLike, list, tuple)):
        return value
    if isinstance(value, Iterator):
        return tuple(value)
    if (
        hasattr(value, "source_to_metadata_dict")
        or hasattr(value, "variants_in_window")
        or isinstance(value, (Sequence, Mapping))
        or not isinstance(value, Iterable)
    ):
        return value
    return tuple(value)


def run_isovar_samples(
    variants,
    manifest: SampleManifest | str | os.PathLike[str],
    *,
    normal_bam=None,
    normal_cram_reference=None,
    **run_isovar_kwargs,
) -> OrderedDict[str, list]:
    """Run :func:`isovar.run_isovar` per biological sample in ``manifest``.

    Separate biological samples never pool allele counts, cDNA assemblies, or
    phasing evidence. Technical libraries grouped under the same ``sample_id``
    in ``manifest`` are validated for reference compatibility and pooled with
    library-scoped read-group and fragment provenance.

    Parameters
    ----------
    variants : varcode.VariantCollection, iterable of varcode.Variant or str
        Somatic variants or VCF path evaluated consistently across all samples.
    manifest : SampleManifest or path-like
        Declared biological samples and their alignment libraries.
    normal_bam, normal_cram_reference : path-like or None
        Normal RNA alignment and optional reference. For independent samples
        include ``{sample_id}`` in the alignment path.
    **run_isovar_kwargs
        Additional keyword arguments forwarded to :func:`isovar.run_isovar`.

    Returns
    -------
    OrderedDict[str, list[IsovarResult]]
        Mapping from ``sample_id`` to that sample's list of ``IsovarResult``
        objects in variant order.
    """
    from .main import run_isovar
    from .variant_library_counts import VariantLibraryCounts

    raw_manifest_path: Path | None = None
    if isinstance(manifest, (str, os.PathLike)):
        raw_manifest_path = Path(os.fspath(manifest)).expanduser()
        manifest = SampleManifest.load(raw_manifest_path)
    elif isinstance(manifest, SampleManifest):
        raw_manifest_path = manifest.source_path
    else:
        raise TypeError(f"Expected SampleManifest or path, got {type(manifest).__name__}")

    kwargs = dict(run_isovar_kwargs)
    supplied_sample_id = kwargs.pop("sample_id", None)
    supplied_library_ids = kwargs.pop("library_ids", None)
    supplied_library_counts = kwargs.pop("library_counts", None)

    if supplied_sample_id is not None:
        cleaned_sid = _clean_label(supplied_sample_id, "sample_id")
        if len(manifest.samples) > 1 or cleaned_sid != manifest.samples[0].sample_id:
            raise ValueError(
                f"Cannot override manifest sample_id values {manifest.sample_ids!r} "
                f"with sample_id={supplied_sample_id!r}"
            )
    if supplied_library_ids is not None:
        if isinstance(supplied_library_ids, (str, bytes)):
            raise ValueError(
                "library_ids must be a sequence of strings, not a single string: "
                f"{supplied_library_ids!r}"
            )
        cleaned_lib_ids = tuple(_clean_label(lib_id, "library_id") for lib_id in supplied_library_ids)
        if len(manifest.samples) > 1 or cleaned_lib_ids != manifest.samples[0].library_ids:
            raise ValueError(
                "Cannot override manifest library_ids with "
                f"library_ids={supplied_library_ids!r}"
            )

    counts_by_sample: dict[str, VariantLibraryCounts] = {}
    if supplied_library_counts is not None:
        if isinstance(supplied_library_counts, Mapping):
            known_sids = set(manifest.sample_ids)
            for sid, counts in supplied_library_counts.items():
                if sid not in known_sids:
                    raise ValueError(
                        f"library_counts key {sid!r} is not present in manifest samples "
                        f"{manifest.sample_ids!r}"
                    )
                if counts is None:
                    continue
                if not isinstance(counts, VariantLibraryCounts):
                    raise TypeError(
                        f"library_counts[{sid!r}] must be a VariantLibraryCounts instance or None"
                    )
                if counts.sample_id != sid:
                    raise ValueError(
                        f"library_counts[{sid!r}] has mismatched sample_id {counts.sample_id!r}"
                    )
                counts_by_sample[sid] = counts
        elif isinstance(supplied_library_counts, VariantLibraryCounts):
            if len(manifest.samples) > 1:
                raise ValueError(
                    "Cannot reuse a single VariantLibraryCounts across multiple independent "
                    f"samples {manifest.sample_ids!r}; pass a mapping keyed by sample_id"
                )
            only_sid = manifest.samples[0].sample_id
            if supplied_library_counts.sample_id != only_sid:
                raise ValueError(
                    f"library_counts sample_id {supplied_library_counts.sample_id!r} disagrees "
                    f"with manifest sample_id {only_sid!r}"
                )
            counts_by_sample[only_sid] = supplied_library_counts
        else:
            raise TypeError(
                "library_counts must be a VariantLibraryCounts instance, a mapping of "
                "sample_id to VariantLibraryCounts, or None"
            )

    # Preserve metadata-bearing collections and scalar paths; materialize one-shot iterators once.
    variants = normalize_reusable_variant_input(variants)
    for replay_key in ("sv_variants", "germline_variants"):
        if replay_key in kwargs:
            kwargs[replay_key] = normalize_reusable_variant_input(kwargs[replay_key])
    if "transcript_id_whitelist" in kwargs and isinstance(
        kwargs["transcript_id_whitelist"], Iterator
    ):
        kwargs["transcript_id_whitelist"] = frozenset(kwargs["transcript_id_whitelist"])
    if "filter_flags" in kwargs and isinstance(kwargs["filter_flags"], Iterator):
        kwargs["filter_flags"] = tuple(kwargs["filter_flags"])

    from .normal_rna import normal_rna_paths

    controls = normal_rna_paths(
        normal_bam, normal_cram_reference, sample_ids=manifest.sample_ids,
        tumor_paths=(lib.path or getattr(lib.alignment_file, "filename", None)
                     for group in manifest.samples for lib in group.libraries),
    )

    output_varcode_effects = kwargs.pop("output_varcode_effects", None)
    output_phase_refined_effects = kwargs.pop("output_phase_refined_effects", None)
    phase_refined_paths: dict[str, Path] = {}
    if output_phase_refined_effects is not None:
        if isinstance(output_phase_refined_effects, Mapping):
            unknown_keys = [
                sid for sid in output_phase_refined_effects if sid not in set(manifest.sample_ids)
            ]
            if unknown_keys:
                raise ValueError(
                    f"output_phase_refined_effects keys {unknown_keys!r} are not in manifest "
                    f"samples {manifest.sample_ids!r}"
                )
            for sid, raw_path in output_phase_refined_effects.items():
                if raw_path is not None:
                    phase_refined_paths[sid] = Path(os.fspath(raw_path)).expanduser()
        elif isinstance(output_phase_refined_effects, (str, os.PathLike)):
            template = os.fspath(output_phase_refined_effects)
            if len(manifest.samples) > 1 and "{sample_id}" not in template:
                raise ValueError(
                    "output_phase_refined_effects must contain '{sample_id}' or be a per-sample "
                    "mapping when running multiple samples"
                )
            for sid in manifest.sample_ids:
                phase_refined_paths[sid] = Path(
                    template.replace("{sample_id}", sid)
                ).expanduser()
        else:
            raise TypeError(
                "output_phase_refined_effects must be a path-like template, a per-sample mapping, "
                f"or None; got {type(output_phase_refined_effects).__name__}"
            )
    planned_dna: dict[str, Path] = {
        f"phase_refined:{sid}": p for sid, p in phase_refined_paths.items()
    }
    if output_varcode_effects is not None:
        planned_dna["varcode_effects"] = Path(os.fspath(output_varcode_effects)).expanduser()
    if planned_dna:
        from .live_export import ExportOutputPlan

        resolved_normal_bams = [
            ctrl["normal_bam"]
            for ctrl in controls.values()
            if ctrl.get("normal_bam") is not None
        ]
        resolved_normal_refs = [
            ctrl["normal_cram_reference"]
            for ctrl in controls.values()
            if ctrl.get("normal_cram_reference") is not None
        ]
        ExportOutputPlan.for_run(
            planned_dna,
            variants=variants,
            alignment_file=manifest,
            germline_variants=kwargs.get("germline_variants"),
            sv_variants=kwargs.get("sv_variants"),
            reference_filename=kwargs.get("reference_filename"),
            normal_bam=[normal_bam, *resolved_normal_bams],
            normal_cram_reference=[normal_cram_reference, *resolved_normal_refs],
            nc_orf_catalog=kwargs.get("nc_orf_catalog"),
            sample_ids=manifest.sample_ids,
            extra_inputs=raw_manifest_path,
        )
    share_inputs = len(manifest.samples) > 1 or output_varcode_effects is not None
    if share_inputs:
        from varcode import (
            DEFAULT_GERMLINE_OVERLAP,
            DEFAULT_GERMLINE_WINDOW_BP,
            StructuralVariant,
            Variant,
            VariantCollection,
            load_vcf,
        )

        from .default_parameters import DEFAULT_NC_ORF_CATALOG, DEFAULT_SV_SOURCE_PROFILE
        from .dna_annotation import annotate_input_dna_effects
        from .main import matched_germline_context
        from .variant_nomination import nominate_sv_inputs, nominate_variants

        loaded_variants = (
            load_vcf(os.fspath(variants), parse_structural_variants=True)
            if isinstance(variants, (str, os.PathLike))
            else variants
        )
        primary_noms, primary_genome = nominate_variants(
            loaded_variants,
            genome=kwargs.get("sv_genome"),
        )
        extra_sv_noms, sv_genome_resolved = (
            nominate_sv_inputs(
                kwargs["sv_variants"],
                genome=primary_genome,
                sv_source_profile=kwargs.get("sv_source_profile", DEFAULT_SV_SOURCE_PROFILE),
            )
            if kwargs.get("sv_variants") is not None
            else ((), primary_genome)
        )
        all_primary = tuple(n.variant for n in primary_noms)
        effective_genome = primary_genome if primary_genome is not None else sv_genome_resolved
        shared_germline = matched_germline_context(
            kwargs.get("germline_variants"),
            all_primary,
            effective_genome,
            window_bp=kwargs.get("germline_window_bp", DEFAULT_GERMLINE_WINDOW_BP),
            overlap_policy=kwargs.get("germline_overlap", DEFAULT_GERMLINE_OVERLAP),
        )
        variants = loaded_variants
        if kwargs.get("sv_variants") is not None:
            kwargs["sv_variants"] = extra_sv_noms
        if shared_germline is not None:
            kwargs["germline_variants"] = shared_germline
        if kwargs.get("dna_annotation") is None:
            if isinstance(loaded_variants, VariantCollection) and not extra_sv_noms:
                shared_dna_variants = loaded_variants
            else:
                base = (
                    list(loaded_variants)
                    if isinstance(loaded_variants, VariantCollection)
                    else list(all_primary)
                )
                shared_dna_variants = VariantCollection(
                    [*base, *(n.variant for n in extra_sv_noms)]
                )
            should_precompute_dna = output_varcode_effects is not None
            if (
                not should_precompute_dna
                and len(shared_dna_variants) > 0
                and all(isinstance(v, (Variant, StructuralVariant)) for v in shared_dna_variants)
            ):
                has_sv = any(getattr(v, "is_structural", False) for v in shared_dna_variants)
                if not has_sv:
                    should_precompute_dna = True
                else:
                    sv_effects_params = inspect.signature(StructuralVariant.effects).parameters
                    should_precompute_dna = (
                        "raise_on_error" in sv_effects_params
                        or any(
                            p.kind == inspect.Parameter.VAR_KEYWORD
                            for p in sv_effects_params.values()
                        )
                    )
            if should_precompute_dna:
                kwargs["dna_annotation"] = annotate_input_dna_effects(
                    shared_dna_variants,
                    options=kwargs.get("dna_annotation_options"),
                    germline=shared_germline,
                    stage="input",
                    nc_orf_catalog=kwargs.get("nc_orf_catalog", DEFAULT_NC_ORF_CATALOG),
                    output_effects_json=output_varcode_effects,
                )
        elif output_varcode_effects is not None:
            from .dna_annotation import write_dna_annotation_archive

            write_dna_annotation_archive(kwargs["dna_annotation"], output_varcode_effects)

    results_by_sample: OrderedDict[str, list] = OrderedDict()
    for group in manifest.samples:
        sample_kwargs = dict(kwargs)
        if group.sample_id in counts_by_sample:
            sample_kwargs["library_counts"] = counts_by_sample[group.sample_id]
        if group.sample_id in phase_refined_paths:
            sample_kwargs["output_phase_refined_effects"] = phase_refined_paths[group.sample_id]
        results_by_sample[group.sample_id] = run_isovar(
            variants=variants,
            alignment_file=group,
            **controls.get(group.sample_id, {}),
            **sample_kwargs,
        )
    return results_by_sample


def sample_results_to_dataframe(results_by_sample: Mapping[str, Sequence[Any]]) -> pd.DataFrame:
    """Convert per-sample ``IsovarResult`` lists into one comparison DataFrame.

    Prepends ``sample_id`` and ``library_ids`` columns while preserving stable
    ``variant``, ``chr``, ``pos``, ``ref``, ``alt`` and all standard
    :meth:`IsovarResult.to_record` columns for cross-sample treatment/timepoint
    comparisons. When results carry ``library_counts``, attaches row-matched
    whole-library denominators and RPM/FPM columns.
    """
    from .dataframe_helpers import attach_library_counts_to_dataframe
    from .isovar_result import IsovarResult

    records = []
    flat_results = []
    for sample_id, results in results_by_sample.items():
        for result in results:
            embedded_sample_id = getattr(result, "sample_id", None)
            if embedded_sample_id is not None and embedded_sample_id != sample_id:
                raise ValueError(
                    f"Result sample_id {embedded_sample_id!r} disagrees with "
                    f"mapping sample_id {sample_id!r}"
                )
            counts = getattr(result, "library_counts", None)
            if counts is not None and counts.sample_id != sample_id:
                raise ValueError(
                    f"Result library_counts sample_id {counts.sample_id!r} disagrees with "
                    f"mapping sample_id {sample_id!r}"
                )
            lib_ids = getattr(result, "library_ids", None)
            if isinstance(lib_ids, (str, bytes)):
                raise ValueError(
                    f"Result library_ids must be a sequence of strings, not {lib_ids!r}"
                )
            rec = result.to_record()
            lib_str = ";".join(lib_ids) if lib_ids else ""
            row = OrderedDict([
                ("sample_id", sample_id),
                ("library_ids", lib_str),
            ])
            row.update(rec)
            records.append(row)
            flat_results.append(result)
    base_columns = ["sample_id", "library_ids"] + list(IsovarResult.record_columns())
    if not records:
        return pd.DataFrame(columns=base_columns)
    seen_columns = set(base_columns)
    extra_columns = []
    for row in records:
        for col in row:
            if col not in seen_columns:
                seen_columns.add(col)
                extra_columns.append(col)
    frame = pd.DataFrame.from_records(records, columns=base_columns + extra_columns)
    return attach_library_counts_to_dataframe(frame, flat_results)


def sample_allele_counts_to_dataframe(
    variants,
    manifest: SampleManifest | str | os.PathLike[str],
    *,
    read_collector=None,
    decompression_threads: int = NUM_RNA_DECOMPRESSION_THREADS,
    reference_filename: str | os.PathLike[str] | None = None,
    base_quality_policy=None,
) -> pd.DataFrame:
    """Collect allele read/fragment counts per sample in ``manifest``.

    Separate biological samples remain distinct rows labelled by ``sample_id``
    and ``library_ids``; technical libraries within the same ``sample_id`` are
    pooled with library-scoped fragment provenance. Raw counts are preserved
    without cross-sample normalization (see :class:`VariantLibraryCounts` for
    explicit denominator-matched CPM). When ``base_quality_policy`` is given,
    attaches the same reported base-quality summary columns as single-BAM
    ``allele-counts``.
    """
    from .dataframe_helpers import allele_counts_dataframe
    from .read_collector import ReadCollector

    if isinstance(manifest, (str, os.PathLike)):
        manifest = SampleManifest.load(manifest)
    elif not isinstance(manifest, SampleManifest):
        raise TypeError(f"Expected SampleManifest or path, got {type(manifest).__name__}")

    if read_collector is None:
        read_collector = ReadCollector()
    variants = normalize_reusable_variant_input(variants)

    frames: list[pd.DataFrame] = []
    for group in manifest.samples:
        with group.open_alignments(
            decompression_threads=decompression_threads,
            reference_filename=reference_filename,
        ) as alignments:
            gen = read_collector.read_evidence_generator(
                variants=variants,
                alignment_file=alignments,
            )
            df = allele_counts_dataframe(gen, base_quality_policy=base_quality_policy)
        df.insert(0, "library_ids", ";".join(group.library_ids))
        df.insert(0, "sample_id", group.sample_id)
        frames.append(df)
    if not frames:
        return pd.DataFrame(columns=["sample_id", "library_ids"])
    return pd.concat(frames, ignore_index=True)
