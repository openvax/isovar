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

"""Helpers for resolving CRAM reference FASTAs and opening BAM/CRAM handles."""

from __future__ import annotations

import os
from typing import Any


def is_cram_path(path: Any) -> bool:
    """Return True when ``path`` looks like a CRAM path (``.cram`` suffix)."""
    if path is None:
        return False
    if isinstance(path, bytes):
        text = os.fsdecode(path)
    elif isinstance(path, (str, os.PathLike)):
        text = os.fspath(path)
    else:
        return False
    return text.lower().endswith(".cram")


def alignment_reference_filename(alignment_file: Any) -> str | None:
    """Extract the decoded ``reference_filename`` from an open alignment handle, if set."""
    raw = getattr(alignment_file, "reference_filename", None)
    if not raw:
        return None
    if isinstance(raw, bytes):
        text = os.fsdecode(raw)
    elif isinstance(raw, (str, os.PathLike)):
        text = os.fspath(raw)
    else:
        return None
    return text or None


def installed_genome_fasta_path(genome: Any) -> str | None:
    """Return a locally installed FASTA path from a pyensembl/varcode Genome, without downloading."""
    if genome is None:
        return None
    for attr in ("genome_fasta_path", "reference_fasta_path"):
        try:
            candidate = getattr(genome, attr, None)
        except Exception:
            candidate = None
        if candidate and isinstance(candidate, (str, os.PathLike)):
            text = os.fspath(candidate)
            if text and os.path.isfile(text):
                return text
    return None


def resolve_cram_reference(
    path: Any = None,
    *,
    reference_filename: str | os.PathLike[str] | None = None,
    genome_fasta: str | os.PathLike[str] | None = None,
    genome: Any = None,
    alignment_file: Any = None,
) -> str | None:
    """Resolve an optional reference FASTA for decoding CRAM inputs.

    Resolution order:
    1. Explicit ``reference_filename`` (e.g. ``--cram-reference`` or API arg).
    2. Explicit ``genome_fasta`` (e.g. ``--genome-fasta``).
    3. ``reference_filename`` already attached to an open ``alignment_file``.
    4. Locally installed ``genome.genome_fasta_path`` when ``path`` (or
       ``alignment_file``) is a CRAM input (never triggers downloads).
    5. ``None`` — lets ``htslib`` use embedded slice references, ``@SQ UR:``,
       or ``REF_CACHE`` / ``REF_PATH``.
    """
    if reference_filename is not None:
        text = os.fspath(reference_filename)
        if text:
            return text
    if genome_fasta is not None:
        text = os.fspath(genome_fasta)
        if text:
            return text
    handle_ref = alignment_reference_filename(alignment_file)
    if handle_ref is not None:
        return handle_ref
    is_cram = is_cram_path(path) or bool(getattr(alignment_file, "is_cram", False))
    if is_cram and genome is not None:
        return installed_genome_fasta_path(genome)
    return None


def open_alignment_file(
    path: str | os.PathLike[str] | bytes,
    *,
    mode: str | None = None,
    threads: int | str | None = None,
    reference_filename: str | os.PathLike[str] | None = None,
    alignment_file_cls: Any = None,
) -> Any:
    """Open a BAM/CRAM/SAM alignment file without clobbering CRAM auto-detection.

    Only forwards ``reference_filename`` when non-None so monkeypatched
    ``AlignmentFile`` callables in unit tests remain compatible.
    """
    if alignment_file_cls is None:
        from pysam import AlignmentFile as alignment_file_cls

    path_str = os.fsdecode(path) if isinstance(path, bytes) else os.fspath(path)
    effective_mode = mode
    if effective_mode == "rb" and is_cram_path(path_str):
        effective_mode = "rc"

    kwargs: dict[str, Any] = {}
    if threads is not None:
        from .worker_budget import resolve_decompression_threads

        kwargs["threads"] = resolve_decompression_threads(threads)
    if reference_filename is not None:
        kwargs["reference_filename"] = os.fspath(reference_filename)

    if effective_mode is not None:
        return alignment_file_cls(path_str, effective_mode, **kwargs)
    return alignment_file_cls(path_str, **kwargs)


def resolve_worker_alignment_spec(alignment_file: Any) -> Any:
    """Return a picklable path or ``SampleGroup`` for worker processes, or ``None``."""
    from .sample_manifest import SampleGroup

    if isinstance(alignment_file, (str, os.PathLike)):
        return os.fspath(alignment_file)
    if isinstance(alignment_file, SampleGroup):
        if all(lib.path is not None for lib in alignment_file.libraries):
            return alignment_file
        return None
    raw_name = getattr(alignment_file, "filename", None)
    if isinstance(raw_name, bytes):
        raw_name = raw_name.decode("utf-8", errors="replace")
    if isinstance(raw_name, str) and raw_name and os.path.isfile(raw_name):
        return raw_name
    return None


def open_worker_alignment(
    alignment_spec: Any,
    *,
    stack: Any,
    reference_filename: str | os.PathLike[str] | None = None,
    threads: int | str = 1,
    alignment_file_cls: Any = None,
) -> Any:
    """Open a persistent per-worker alignment handle registered on ``stack``."""
    from .sample_manifest import SampleGroup

    if isinstance(alignment_spec, SampleGroup):
        open_kwargs: dict[str, Any] = {"decompression_threads": threads}
        if reference_filename is not None:
            open_kwargs["reference_filename"] = reference_filename
        return stack.enter_context(alignment_spec.open_alignments(**open_kwargs))
    return stack.enter_context(
        open_alignment_file(
            alignment_spec,
            threads=threads,
            reference_filename=reference_filename,
            alignment_file_cls=alignment_file_cls,
        )
    )
