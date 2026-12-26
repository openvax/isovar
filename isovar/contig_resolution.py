"""Resolve input names against immutable alignment reference vocabularies.

Varcode owns spelling rules, including keeping GRCh37's two mitochondria apart
(``ContigResolver``, varcode 11.14.0). This module owns alignment-context
lifetime and unresolved-name diagnostics. Name resolution does not establish
sequence identity or perform liftover.
"""

from __future__ import annotations

from collections import OrderedDict
from dataclasses import asdict
import os

from pysam import AlignmentFile
from varcode import ContigResolution, ContigResolver, Variant, normalize_contig_name
from varcode.reference import infer_genome


def canonical_reference_name(reference_name: str | None) -> str | None:
    """Normalize a known assembly name without opening annotation data.

    Known genome aliases (e.g. ``hg38`` -> ``GRCh38``, ``hg19`` -> ``GRCh37``)
    resolve to Varcode's canonical reference name. Custom or synthetic labels
    are returned stripped unchanged. ``None`` remains ``None`` so custom
    alignments never default to ``GRCh38``.
    """
    if reference_name is None:
        return None
    if not isinstance(reference_name, str) or not reference_name.strip():
        raise ValueError("reference_name must be a non-empty string or None")
    cleaned = reference_name.strip()
    try:
        genome, _ = infer_genome(cleaned)
    except ValueError:
        return cleaned
    return genome.reference_name


def resolve_declared_reference_context(
    declared: str | None,
    requested: str | None = None,
) -> str | None:
    """Reconcile a library's declared reference context with a task request.

    Parameters
    ----------
    declared : str or None
        Reference context declared for the alignment library (for example,
        ``GRCh38`` or ``GRCh37`` for a combined human/viral BAM).
    requested : str or None
        Reference context required by a task, or ``None`` when a task does not
        require a fixed assembly profile.

    Returns
    -------
    str or None
        Shared canonical reference context, or ``None`` when neither side
        declares one. Conflicting non-empty declarations raise ``ValueError``.
    """
    left = canonical_reference_name(declared)
    right = canonical_reference_name(requested)
    if left is None:
        return right
    if right is None:
        return left
    if left != right:
        raise ValueError(
            f"Declared reference context {declared!r} differs from {requested!r}; "
            "contig alias conversion does not perform liftover"
        )
    return left


def alignment_contig_lengths(alignment_file) -> dict[str, int] | None:
    """Header lengths by contig name, or None when the reader lists no lengths.

    BAM and CRAM headers always carry them (``@SQ LN``); header-less reader
    adapters that expose only ``references`` do not.
    """
    references = getattr(alignment_file, "references", None)
    lengths = getattr(alignment_file, "lengths", None)
    if references is None or lengths is None or len(references) != len(lengths):
        return None
    return dict(zip(references, lengths))


def variant_reference_name(variant: Variant) -> str | None:
    """Return assembly spelling context without opening annotation data."""
    genome = getattr(variant, "genome", None)
    return getattr(genome, "assembly", None) or getattr(variant, "reference_name", None)


def variant_source_contig(variant: Variant) -> str | int:
    """Retain the supplied name so exact source matches precede aliases."""
    return getattr(variant, "original_contig", variant.contig)


def _grch37_mitochondrial_group(name: str | int, reference_name: str | None) -> str | None:
    if (reference_name or "").strip().lower() in {"grch37", "hg19", "b37", "ncbi37"}:
        return {"M": "chrM", "CHRM": "chrM", "MT": "MT", "CHRMT": "MT"}.get(str(name).upper())
    return None


def reference_contig_key(name: str | int, *, reference_name: str | None = None) -> str:
    """Normalize allele identity without merging GRCh37's two mitochondria.

    Parameters
    ----------
    name : str or int
        Source contig spelling.
    reference_name : str, optional
        Assembly context. GRCh37/hg19/b37/NCBI37 keeps M/chrM separate from
        MT/chrMT; other names follow Varcode's spelling normalization.

    Returns
    -------
    str
        Comparison key, not a resolved target name or proof of sequence identity.
    """
    normalized = normalize_contig_name(name, reference_name=reference_name)
    return _grch37_mitochondrial_group(name, reference_name) or normalized


def resolve_reference_contig(resolver: ContigResolver, name: str | int) -> ContigResolution:
    """Resolve coordinate names without aliasing distinct GRCh37 mitochondria.

    Parameters
    ----------
    resolver : varcode.ContigResolver
        Reusable vocabulary index with the input's assembly context.
    name : str or int
        Source contig spelling. An exact target match always takes precedence.

    Returns
    -------
    varcode.ContigResolution
        Exact, alias, ambiguous, missing or reference-unavailable result. For
        GRCh37/hg19/b37/NCBI37, aliases stay within M/chrM (NC_001807) or
        MT/chrMT (rCRS, NC_012920), case-insensitively. Other builds retain
        Varcode's spelling rules. No sequence validation or liftover occurs.

    Notes
    -----
    UCSC documents the distinct hg19 sequences at
    https://genome.ucsc.edu/FAQ/FAQgenes.html. Unless the resolver was given
    ``contig_lengths``, a GRCh37 chrM already using rCRS coordinates needs an
    explicitly reconciled source name; a name alone does not establish
    sequence identity.
    """
    return resolver.resolve(name)


class UnresolvedContigError(ValueError):
    """An alignment contig was missing, ambiguous or unavailable.

    Attributes
    ----------
    resolution : varcode.ContigResolution
        Supplied name, reference context, status and ambiguous candidates.
    source : str or None
        Alignment filename when available. This is not an RNA assessment.
    """

    def __init__(self, resolution: ContigResolution, source: str | None = None) -> None:
        self.resolution = resolution
        self.source = source
        suffix = " (alignment %r)" % source if source is not None else ""
        super().__init__("unresolved_chromosome: %s%s" % (resolution.diagnostic, suffix))

    def to_dict(self) -> dict[str, object]:
        """Return JSON-ready diagnostics for an unassessed input record."""
        return dict(asdict(self.resolution), source=self.source)


def require_resolved_contig(resolution: ContigResolution, alignment_file: AlignmentFile | None = None) -> str:
    """Return an actual target name or raise without implying zero reads."""
    if resolution.resolved_name is None:
        filename = getattr(alignment_file, "filename", None)
        source = None if filename is None else os.fsdecode(filename)
        raise UnresolvedContigError(resolution, source)
    return resolution.resolved_name


class AlignmentContigCache:
    """Reuse Varcode indexes for up to eight active header/assembly contexts.

    With ``mitochondrion_by_length``, header lengths are passed to Varcode, so
    under GRCh37 a ``chrM``/``M`` of 16,569 bp is the rCRS and matches ``MT``.

    Pysam headers are immutable and have stable identity, including when two
    open files have different vocabularies. The cache retains headers, not file
    handles. Reopening a file supplies a new header and therefore a new index.
    Header-less reader adapters use their object identity and must expose an
    immutable ``references`` vocabulary for their lifetime. The bounded cache
    prevents a long-lived collector from retaining every historical header.
    """

    def __init__(self, *, mitochondrion_by_length: bool = False) -> None:
        self._mitochondrion_by_length = mitochondrion_by_length
        self._indexes: OrderedDict[tuple[int, str | None], tuple[object, ContigResolver]] = OrderedDict()

    def __getstate__(self) -> dict[str, bool]:
        """Serialize configuration only; cached pysam headers are process-local (#999)."""
        return {"_mitochondrion_by_length": self._mitochondrion_by_length}

    def __setstate__(self, state: dict[str, bool]) -> None:
        self._mitochondrion_by_length = bool(state["_mitochondrion_by_length"])
        self._indexes = OrderedDict()

    def resolver(self, alignment_file: AlignmentFile, reference_name: str | None) -> ContigResolver:
        """Index the vocabulary once per active input/reference context."""
        if getattr(alignment_file, "closed", False):
            raise ValueError("Cannot resolve contigs from a closed alignment file")
        header = getattr(alignment_file, "header", None)
        identity = alignment_file if header is None else header
        key = (id(identity), reference_name)
        if key in self._indexes:
            self._indexes.move_to_end(key)
            return self._indexes[key][1]
        resolver = ContigResolver(
            getattr(alignment_file, "references", None), reference_name=reference_name,
            contig_lengths=alignment_contig_lengths(alignment_file) if self._mitochondrion_by_length else None)
        self._indexes[key] = (identity, resolver)
        if len(self._indexes) > 8:
            self._indexes.popitem(last=False)
        return resolver
