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

"""
Reject bad command-line input with a one-line error before any reads are
processed: argparse types for numeric ranges, and loaders which report
missing or unusable inputs as CommandInputError.
"""

from argparse import ArgumentTypeError
import logging
import os

logger = logging.getLogger(__name__)


class CommandInputError(ValueError):
    """A problem with a command's inputs, reported as a usage error."""


def _bounded(cast, check, description):
    def parse(text):
        try:
            value = cast(text)
        except ValueError:
            raise ArgumentTypeError("invalid %s value: %r" % (cast.__name__, text)) from None
        if not check(value):
            raise ArgumentTypeError("%r is not %s" % (text, description))
        return value
    parse.__name__ = cast.__name__
    return parse


positive_int = _bounded(int, lambda value: value > 0, "a positive integer")
non_negative_int = _bounded(int, lambda value: value >= 0, "a non-negative integer")
non_negative_float = _bounded(float, lambda value: value >= 0, "a non-negative number")
fraction = _bounded(float, lambda value: 0 <= value <= 1, "between 0 and 1")
open_fraction = _bounded(float, lambda value: 0 < value < 1, "strictly between 0 and 1")
dpi = _bounded(int, lambda value: value >= 72, "a resolution of at least 72 dpi")


def variant_collection_from_args(args, *, allow_structural=False):
    """Load requested variants, reporting input problems as CommandInputError.

    When ``allow_structural`` is ``False`` (default, for small-variant-only
    commands), structural-variant records (symbolic or breakend ALTs) are
    skipped with a warning and rejected if no small variants remain.
    Commands that support unified SV-RNA reconstruction (``isovar run``,
    ``isovar protein-sequences``) pass ``allow_structural=True``.
    """
    from varcode.cli import variant_collection_from_args as load_varcode_variants

    try:
        variants = load_varcode_variants(args)
    except (OSError, ValueError) as error:
        message = str(error)
        if "genome" in message.lower() and "--genome" not in message:
            message += " (specify the reference with --genome)"
        raise CommandInputError(message) from error
    if allow_structural:
        return variants
    structural = [v for v in variants if getattr(v, "is_structural", False)]
    if not structural:
        return variants
    examples = ", ".join(v.short_description for v in structural[:3])
    if len(structural) == len(variants):
        raise CommandInputError(
            "All %d input variants are structural variants (%s); use isovar run, "
            "isovar protein-sequences, isovar sv-source, or isovar sv-audit for them"
            % (len(structural), examples))
    logger.warning(
        "Skipping %d structural variant record(s) (%s%s); use isovar run, "
        "isovar protein-sequences, isovar sv-source, or isovar sv-audit for them",
        len(structural), examples, ", ..." if len(structural) > 3 else "")
    return variants.filter(lambda v: not getattr(v, "is_structural", False))


def germline_variants_from_args(args, variants):
    """Load the scoped GermlineContext, including completeness, genotypes and phase sets."""
    raw = getattr(args, "germline_vcf", None)
    if not raw:
        return None
    from varcode.cli import germline_context_from_args

    genome = next(iter(variants)).genome if len(variants) else getattr(args, "genome", None)
    try:
        context = germline_context_from_args(args, genome=genome, somatic_variants=variants)
    except (OSError, ValueError) as error:
        paths = raw if isinstance(raw, str) else ", ".join(str(p) for p in raw)
        raise CommandInputError(
            "Cannot load --germline-vcf %s: %s" % (paths, error)
        ) from error
    return context


def _expand_path(path):
    return os.path.expanduser(os.fspath(path))


def alignment_index_paths(path):
    """Return existing index files associated with an alignment, VCF, or FASTA input.

    Checks standard htslib/samtools sidecar conventions (``.bai``, ``.crai``,
    ``.csi``, ``.tbi``, ``.fai``, ``.gzi``) beside both the given path and its
    symlink target so outputs cannot clobber required indexes.
    """
    expanded = _expand_path(path)
    bases = [expanded]
    resolved = os.path.realpath(expanded)
    if resolved != expanded:
        bases.append(resolved)
    found = []
    seen = set()
    for base in bases:
        lower = base.lower()
        candidates = [base + suffix for suffix in (".bai", ".crai", ".csi", ".tbi", ".fai", ".gzi")]
        if lower.endswith(".bam"):
            stem = base[:-4]
            candidates.extend((stem + ".bai", stem + ".csi"))
        elif lower.endswith(".cram"):
            stem = base[:-5]
            candidates.extend((stem + ".crai", stem + ".csi"))
        for candidate in candidates:
            if candidate not in seen and os.path.isfile(candidate):
                seen.add(candidate)
                found.append(candidate)
    return found


def protected_input_paths(args, *, manifest=None, sample_ids=None):
    """Resolve indirect input files not directly visible as plain paths on ``args``.

    Includes alignment libraries and CRAM references declared inside a
    :class:`SampleManifest`, expanded ``--normal-bam`` and
    ``--normal-cram-reference`` templates, and their associated index files.
    """
    paths = []
    if manifest is not None:
        source_path = getattr(manifest, "source_path", None)
        if source_path is not None:
            paths.append(os.fspath(source_path))
        for group in manifest.samples:
            for lib in group.libraries:
                if lib.path is not None:
                    paths.append(os.fspath(lib.path))
                if lib.reference_filename is not None:
                    paths.append(os.fspath(lib.reference_filename))

    normal_bam = getattr(args, "normal_bam", None)
    normal_cram_ref = getattr(args, "normal_cram_reference", None)
    if normal_bam is not None or normal_cram_ref is not None:
        if sample_ids is not None:
            resolved_sample_ids = tuple(sample_ids)
        elif manifest is not None:
            resolved_sample_ids = manifest.sample_ids
        else:
            explicit = getattr(args, "sample_id", None)
            resolved_sample_ids = (explicit,) if explicit else ("sample",)
        for sid in resolved_sample_ids:
            if normal_bam is not None:
                paths.append(_expand_path(normal_bam).replace("{sample_id}", str(sid)))
            if normal_cram_ref is not None:
                paths.append(_expand_path(normal_cram_ref).replace("{sample_id}", str(sid)))

    existing = [p for p in paths if isinstance(p, (str, os.PathLike)) and os.path.isfile(_expand_path(p))]
    expanded_existing = [_expand_path(p) for p in existing]
    for path in list(expanded_existing):
        expanded_existing.extend(alignment_index_paths(path))
    return expanded_existing


def genome_from_variants(variants):
    """Return the first non-None ``genome`` attached to any variant in ``variants`` (#996)."""
    if variants is None:
        return None
    direct = getattr(variants, "genome", None)
    if direct is not None:
        return direct
    for variant in variants:
        genome = getattr(variant, "genome", None)
        if genome is not None:
            return genome
    return None


def check_output_path(path, *, allow_stdout=False, allow_missing_parent=False):
    text = str(path)
    if allow_stdout and text == "-":
        return
    expanded = _expand_path(text)
    directory = os.path.dirname(os.path.abspath(expanded))
    if not allow_missing_parent and not os.path.isdir(directory):
        raise CommandInputError("Output directory does not exist: %s" % directory)
    if os.path.isdir(expanded):
        raise CommandInputError("Output is a directory, not a file: %s" % path)


def _named_files(value):
    if isinstance(value, (list, tuple, set)):
        found = []
        for item in value:
            found.extend(_named_files(item))
        return found
    if isinstance(value, (str, os.PathLike)):
        expanded = _expand_path(value)
        if os.path.isfile(expanded):
            return [expanded]
    return []


def _output_identity(path):
    """Canonical destination identity catching symlinks, aliased parents, and hardlinks."""
    expanded = _expand_path(path)
    if os.path.exists(expanded):
        st = os.stat(expanded)
        return ("inode", st.st_dev, st.st_ino)
    return ("path", os.path.normcase(os.path.realpath(os.path.abspath(expanded))))


def check_outputs(
    args,
    *outputs,
    directories=(),
    output_attrs=(),
    extra_inputs=(),
    allow_stdout=False,
    allow_missing_parent=False,
):
    """Check output paths before any work, so a run never fails or clobbers at the end.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed command arguments scanned for existing input file paths.
    *outputs : str or os.PathLike or None
        Output file paths or ``args`` attribute names holding them.
    directories : iterable of str or os.PathLike, optional
        Output directories or ``args`` attribute names holding them.
    output_attrs : iterable of str, optional
        Explicit ``args`` attribute names that represent output destinations
        (excluded from the input scan even when resolved ``Path`` objects are
        passed in ``outputs``).
    extra_inputs : iterable of str or os.PathLike, optional
        Additional resolved input paths (for example from a sample manifest or
        expanded path templates) that must not be overwritten.
    allow_stdout : bool, optional
        When True, ``"-"`` is accepted as standard output.
    """
    def resolve(value):
        return getattr(args, value) if isinstance(value, str) and hasattr(args, value) else value

    names = {
        name
        for name in outputs + tuple(directories) + tuple(output_attrs)
        if isinstance(name, str) and hasattr(args, name)
    }
    raw_files = [path for path in map(resolve, outputs) if path is not None]
    files = [
        "-" if (allow_stdout and str(path) == "-") else _expand_path(path)
        for path in raw_files
    ]
    folders = [_expand_path(path) for path in map(resolve, directories) if path is not None]
    for path in files:
        check_output_path(
            path,
            allow_stdout=allow_stdout,
            allow_missing_parent=allow_missing_parent,
        )
    for path in folders:
        if os.path.exists(path) and not os.path.isdir(path):
            raise CommandInputError("Output directory is an existing file: %s" % path)
    disk_files = [path for path in files if not (allow_stdout and path == "-")]
    all_outputs = disk_files + folders
    identities = [_output_identity(path) for path in all_outputs]
    if len(set(identities)) != len(identities):
        raise CommandInputError("Outputs must be distinct files: %s" % ", ".join(all_outputs))
    inputs = [
        path
        for name, value in sorted(vars(args).items())
        if name not in names
        for path in _named_files(value)
    ]
    inputs.extend(_named_files(list(extra_inputs)))
    index_inputs = []
    for path in inputs:
        index_inputs.extend(alignment_index_paths(path))
    inputs.extend(index_inputs)
    input_identities = set()
    input_realpaths = set()
    for path in inputs:
        if os.path.exists(path):
            input_identities.add(_output_identity(path))
            input_realpaths.add(os.path.normcase(os.path.realpath(os.path.abspath(path))))
    for output in disk_files:
        if not os.path.exists(output):
            continue
        out_identity = _output_identity(output)
        if out_identity in input_identities or (
            os.path.normcase(os.path.realpath(os.path.abspath(output))) in input_realpaths
        ):
            raise CommandInputError("Output %s would overwrite an input file" % output)


def input_error(parser, error):
    """Report a problem with a command's inputs: one line, exit status 2, no usage block."""
    parser.exit(2, "%s: error: %s\n" % (parser.prog, error))
