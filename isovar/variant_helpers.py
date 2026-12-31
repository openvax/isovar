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
Helper functions for normalizing and working with genomic variants
"""

from dataclasses import dataclass

from varcode import Variant, allele_key as varcode_allele_key, local_edit
from varcode.genome_sequence import reference_range
from varcode.string_helpers import trim_shared_flanking_strings

from .default_parameters import SV_BREAKPOINT_WINDOW
from .logging import get_logger
from .dna import reverse_complement_dna

logger = get_logger(__name__)


class NoExonicReferenceBases(ValueError):
    """A variant's affected reference bases or insertion anchor are not exonic."""


def variant_allele_key(variant):
    """Return Varcode's representation-independent canonical allele key, or ``None``.

    Identical biological edits nominated as a literal ``Variant`` (e.g. a
    1,300 bp insertion from a normal/long-read caller) or a sequence-resolved
    ``StructuralVariant`` (e.g. ``<INS>`` with ``alt_assembly``) produce equal
    keys (#1092). Returns ``None`` for non-Varcode test stubs lacking standard
    variant attributes.
    """
    if variant is None:
        return None
    try:
        return varcode_allele_key(variant)
    except (AttributeError, TypeError, ValueError):
        return None


def same_biological_allele(first, second) -> bool:
    """Return whether ``first`` and ``second`` denote the same genomic edit."""
    if first == second:
        return True
    first_key = variant_allele_key(first)
    if first_key is None:
        return False
    return first_key == variant_allele_key(second)


@dataclass(frozen=True)
class LiteralVariantLocus:
    """Normalized literal alleles with one shared genomic interval convention.

    ``base1_position`` is the trimmed Varcode position. For an insertion it
    names the base before the insertion; ``start == end`` is that interbase
    boundary. Other alleles use the zero-based REF interval ``[start, end)``.
    Contig resolution belongs to the alignment context, not this coordinate
    conversion. No reference sequence or annotation is consulted.
    """

    base1_position: int
    ref: str
    alt: str

    def __post_init__(self) -> None:
        if (not isinstance(self.ref, str) or not isinstance(self.alt, str) or
                type(self.base1_position) is not int or self.base1_position < (1 if self.ref else 0)):
            raise ValueError("A literal locus requires string alleles and a valid integer position")
        _require_literal_alleles(self.ref, self.alt)

    @classmethod
    def from_variant(cls, variant) -> "LiteralVariantLocus":
        """Use the same literal validation and trimming as ordinary collection."""
        return cls(*trim_variant(variant))

    @classmethod
    def from_fields(cls, position, ref, alt):
        """Trim a literal REF/ALT pair, including a right padding base."""
        _require_literal_alleles(ref, alt)
        deleted, inserted, prefix, _ = trim_shared_flanking_strings(ref, alt)
        start = position + len(prefix)
        if ref and not deleted and inserted:
            start -= 1
        return cls(start, deleted, inserted)

    @property
    def start(self) -> int:
        return self.base1_position if not self.ref else self.base1_position - 1

    @property
    def end(self) -> int:
        return self.start + len(self.ref)

    def collection_arguments(self) -> dict:
        """Arguments for the shared collector's normalized locus extraction."""
        return dict(base0_start_inclusive=self.start, base0_end_exclusive=self.end,
                    trimmed_base1_start=self.base1_position, trimmed_ref=self.ref, trimmed_alt=self.alt)


# Match the existing SV inventory threshold. This nominates a second
# reconstruction route, never a read or a supported junction.
MIN_INDEL_JUNCTION_SIZE = 50


def literal_indel_for_junction(variant):
    """Return a normalized literal indel with two retained flanking bases, if eligible.

    Covers pure deletions, pure insertions, and compound indels (both ``ref``
    and ``alt`` non-empty) of at least :data:`MIN_INDEL_JUNCTION_SIZE` bases
    so large literal indels share the same dual-route local and
    breakpoint-junction reconstruction path.
    """
    if not isinstance(variant, Variant) or getattr(variant, "is_structural", False):
        return None
    if variant.ref == variant.alt or max(len(variant.ref), len(variant.alt)) < MIN_INDEL_JUNCTION_SIZE:
        return None
    # Varcode already normalized this literal. Revalidating all of REF at
    # each handoff would make even a two-base query scale with deletion size.
    edit = local_edit(variant)
    return edit if edit is not None and edit.retained_flanks is not None else None


def precise_deletion_interval(variant, info=None):
    """Return the half-open interval between retained bases for a simple DEL."""
    if not getattr(variant, "is_structural", False):
        edit = local_edit(variant)
        return (edit.start0, edit.end0) if edit is not None and edit.alt == "" else None
    if variant.sv_type != "DEL" or len(variant.junctions) != 1:
        return None
    info = {**(info or {}), **(variant.info or {})}
    if (variant.alt_assembly or info.get("INSSEQ") or info.get("SVINSSEQ")
            or getattr(variant, "imprecise", False)
            or info.get("imprecise") or info.get("IMPRECISE")
            or any(ci and any(ci) for ci in (variant.ci_start, variant.ci_end, getattr(variant, "ci_len", None)))):
        return None
    left, right = variant.junctions[0]
    if (left.contig != right.contig or (left.keeps, right.keeps) != ("left", "right")
            or right.position <= left.position + 1
            or variant.junction_inserted_sequence((left, right)) != ""):
        return None
    return left.position, right.position - 1


def bounded_deletion_reference(genome, contig, interval):
    """Return exact REF for a small deletion, or None if unavailable."""
    start, end = interval
    if end - start > SV_BREAKPOINT_WINDOW:
        return None
    try:
        ref = reference_range(genome, contig, start + 1, end)
    except (AttributeError, KeyError, ValueError, OSError) as error:
        logger.debug("Reference unavailable for %s:%s-%s: %s", contig, start + 1, end, error)
        return None
    return ref if ref and len(ref) == end - start and set(ref) <= set("ACGT") else None


def reconstruction_inputs(variants):
    """Return local and junction nominations, including bounded indels in both.

    An insertion has zero reference span. A long deletion must never trigger
    a whole-interval RNA fetch just because its REF was supplied explicitly.
    """
    local, junctions = [], []
    for variant in variants:
        if getattr(variant, "is_structural", False):
            junctions.append(variant)
            continue
        edit = literal_indel_for_junction(variant)
        if edit is not None:
            junctions.append(variant)
            if edit.end0 - edit.start0 > SV_BREAKPOINT_WINDOW:
                continue
        require_literal_variant(variant)
        local.append(variant)
    return tuple(local), tuple(junctions)


def require_literal_variant(variant):
    """Reject SV placeholder alleles before using the small-variant pipeline.

    StructuralVariant inherits literal ref/alt placeholders from Variant.
    Testing the strings alone therefore cannot identify these objects.
    Explicit-sequence indels remain supported regardless of their length.
    """
    if getattr(variant, "is_structural", False):
        raise ValueError(
            "Isovar's small-variant pipeline does not support structural variants; "
            "a sequence-resolved fusion requires a separate reconstruction path.")
    _require_literal_alleles(variant.ref, variant.alt)


def _require_literal_alleles(ref, alt):
    if any(c in ref or c in alt for c in "<>[]*."):
        raise ValueError(
            "Isovar requires literal nucleotide alleles, not symbolic SVs, "
            "breakends, spanning-deletion markers or missing alleles.")


def trim_variant(variant):
    """Return normalized ``(start, ref, alt)`` for a literal variant.

    ``varcode.Variant`` already trims shared flanking prefix/suffix bases and
    anchors insertions on the base preceding the inserted sequence, so Variant
    instances return ``(variant.start, variant.ref, variant.alt)`` directly.
    Duck-typed variant objects (e.g. lightweight test records with raw VCF
    alleles) are normalized with Varcode's ``trim_shared_flanking_strings``
    using the same offset convention.

    Parameters
    ----------
    variant : varcode.Variant or variant-like object

    Returns
    -------
    tuple of (int, str, str)
        Normalized ``(location, ref, alt)`` triplet.
    """
    require_literal_variant(variant)
    if isinstance(variant, Variant):
        return variant.start, variant.ref, variant.alt
    locus = LiteralVariantLocus.from_fields(variant.start, variant.ref, variant.alt)
    return locus.base1_position, locus.ref, locus.alt


def base0_interval_for_variant_fields(base1_location, ref, alt):
    """
    Interval of interbase offsets of the affected reference positions for a
    particular variant's primary fields (pos, ref, alt).

    Parameters
    ----------
    base1_location : int
        First reference nucleotide of variant or, for insertions, the base
        before the insertion.

    ref : str
        Reference nucleotides

    alt : str
        Alternative nucleotides

    Returns (base0_start, base0_end)
    """
    _require_literal_alleles(ref, alt)
    if len(ref) == 0:
        # in interbase coordinates, the insertion happens
        # at the same start/end offsets, since those are already between
        # reference bases. Furthermore, since the convention for base-1
        # coordinates is to locate the insertion *after* the position,
        # in this case the interbase and base-1 positions coincide.
        base0_start = base1_location
        base0_end = base1_location
    else:
        # substitution or deletion
        base0_start = base1_location - 1
        base0_end = base0_start + len(ref)
    return base0_start, base0_end


def base0_interval_for_variant(variant):
    """
    Interval of interbase offsets of the affected reference positions for a
    particular variant.

    Parameters
    ----------
    variant : varcode.Variant

    Returns (base0_start, base0_end)
    """
    base1_location, ref, alt = trim_variant(variant)
    return base0_interval_for_variant_fields(
        base1_location=base1_location,
        ref=ref,
        alt=alt)


def interbase_range_affected_by_variant_on_transcript(variant, transcript):
    """
    Convert from a variant's position in global genomic coordinates on the
    forward strand to an interval of interbase offsets on a particular
    transcript's mRNA.

    Parameters
    ----------
    variant : varcode.Variant

    transcript : pyensembl.Transcript

    Assumes that the transcript overlaps the variant.

    Returns (start, end) tuple of offsets into the transcript's cDNA sequence
    which indicates which bases in the reference sequence are affected by a
    variant.

    For example, the insertion of "TTT" into the middle of an exon would result in an
    offset pair such as (100,100) since no reference bases are changed or deleted by
    an insertion. On the other hand, deletion the preceding "CGG" at that same locus could
    result in an offset pair such as (97, 100)

    Raises
    ------
    NoExonicReferenceBases
        No affected reference base, or the insertion's genomic anchor, maps
        to an exon of this transcript.
    """
    require_literal_variant(variant)
    if variant.is_insertion:
        try:
            anchor_offset = transcript.spliced_offset(variant.start)
        except ValueError as error:
            raise NoExonicReferenceBases(
                "Couldn't find insertion anchor %d from %s on exons of %s" % (
                    variant.start, variant, transcript)) from error
        if transcript.strand == "+":
            # base-1 position of an insertion is the genomic nucleotide
            # before any inserted mutant nucleotides, so the start offset
            # of the actual inserted nucleotides is one past that reference
            # position
            start_offset = anchor_offset + 1
        else:
            # on the negative strand the genomic base-1 position actually
            # refers to the transcript base *after* the insertion, so we can
            # use that as the interbase coordinate for where the insertion
            # occurs
            start_offset = anchor_offset
        # an insertion happens *between* two reference bases
        # so the start:end offsets coincide
        end_offset = start_offset
    else:
        # reference bases affected by substitution or deletion defined by
        # range starting at first affected base
        offsets = []
        assert len(variant.ref) > 0
        for dna_pos in range(variant.start, variant.start + len(variant.ref)):
            try:
                offsets.append(transcript.spliced_offset(dna_pos))
            except ValueError:
                logger.debug(
                    "Couldn't find position %d from %s on exons of %s",
                    dna_pos,
                    variant,
                    transcript)
        if len(offsets) == 0:
            raise NoExonicReferenceBases(
                "Couldn't find any exonic reference bases affected by %s on %s" % (
                    variant,
                    transcript))
        start_offset = min(offsets)
        end_offset = max(offsets) + 1
    return (start_offset, end_offset)


def variant_matches_reference_sequence(variant, ref_seq_on_transcript, strand):
    """
    Make sure that reference nucleotides we expect to see on the reference
    transcript from a variant are the same ones we encounter.
    """
    if strand == "-":
        ref_seq_on_transcript = reverse_complement_dna(ref_seq_on_transcript)
    return ref_seq_on_transcript == variant.ref


def rebind_unpickled_genome(obj, target_genome):
    """Rebind freshly unpickled ``Variant`` genome wrappers onto ``target_genome``.

    Across ``ProcessPoolExecutor`` (``spawn``) boundaries, each separate pickle
    stream constructs a fresh ``varcode.Genome`` (or custom genome wrapper)
    instance. When that genome wrapper compares by object identity (``is``),
    unpickled ``Variant`` objects no longer compare equal to variants in the
    parent process or worker state, breaking dictionary lookups and
    ``IsovarResult`` / ``MutationEffect`` equality (#1036).

    Walks small domain objects and containers reachable from ``obj`` while
    skipping heavy leaf types (reads, ``ReadEvidence``, ``VariantSequence``,
    PyEnsembl annotation objects, ``GermlineContext``, and genomes themselves).

    Parameters
    ----------
    obj : object
        Freshly unpickled object graph received over worker IPC.
    target_genome : object or None
        Canonical genome instance for the current process. When ``None``, this
        function is a no-op.
    """
    if target_genome is None or obj is None:
        return

    from pyensembl import Exon, Gene, Genome as PyEnsemblGenome, Transcript
    from varcode import GermlineContext
    from varcode import Genome as VarcodeGenome

    from .allele_read import AlleleRead
    from .read_evidence import ReadEvidence
    from .variant_sequence import VariantSequence

    stop_types = (
        str,
        bytes,
        bytearray,
        int,
        float,
        bool,
        type(None),
        Transcript,
        Gene,
        Exon,
        PyEnsemblGenome,
        VarcodeGenome,
        GermlineContext,
        AlleleRead,
        ReadEvidence,
        VariantSequence,
    )
    target_type = type(target_genome)
    target_ref = getattr(target_genome, "reference_name", None)

    def matches_unpickled_twin(candidate) -> bool:
        if candidate is None or candidate is target_genome:
            return False
        if type(candidate) is not target_type:
            return False
        if candidate == target_genome:
            return False
        return getattr(candidate, "reference_name", None) == target_ref

    seen: set[int] = set()
    stack = [obj]
    while stack:
        current = stack.pop()
        if isinstance(current, stop_types):
            continue
        obj_id = id(current)
        if obj_id in seen:
            continue
        seen.add(obj_id)

        if isinstance(current, Variant):
            v_genome = getattr(current, "genome", None)
            if matches_unpickled_twin(v_genome):
                current.genome = target_genome
                orig = getattr(current, "original_genome", None)
                if orig is v_genome or matches_unpickled_twin(orig):
                    current.original_genome = target_genome
            continue

        if isinstance(current, dict):
            # Read raw dict storage so lazy dict subclasses like _DeferredFilterValues
            # do not trigger _materialize_all() during genome rebinding (#1074).
            stack.extend(dict.keys(current))
            stack.extend(dict.values(current))
            continue

        if isinstance(current, (list, tuple, set, frozenset)):
            stack.extend(current)
            continue

        obj_dict = getattr(current, "__dict__", None)
        if isinstance(obj_dict, dict):
            stack.extend(obj_dict.values())

        for cls in type(current).__mro__:
            slots = getattr(cls, "__slots__", ())
            if isinstance(slots, str):
                slots = (slots,)
            for slot in slots:
                if slot in ("__dict__", "__weakref__"):
                    continue
                val = getattr(current, slot, None)
                if val is not None:
                    stack.append(val)
