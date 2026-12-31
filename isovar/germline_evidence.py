"""Reads at matched germline variants on the fragments behind a somatic alt allele.

Isovar collects reads only at its input variants, so on its own it cannot say
that a matched germline variant is on the other copy from a somatic variant.
`germline_read_evidence` finds the germline variants inside the aligned blocks
of each somatic variant's alt reads, never inside a skipped intron, and
collects their reads with the same `ReadCollector`, keeping only reads from
fragments that also carry the somatic alt allele.

Only those fragments say which copy the somatic variant is on: the germline
allele beside it is that copy's allele. A fragment with the somatic reference
allele is not evidence either way, because the germline alt allele also comes
from cells without the somatic variant (normal contamination, other subclones)
and from both copies of a homozygous variant. `IsovarReadPhasing.in_cis`
therefore counts somatic-alt fragments carrying the germline alt (cis) against
those carrying the germline reference (trans).

Unmerged mates contribute candidate loci through their declared primary
placement. Their actual alleles still come from the same read collector.
"""

from bisect import bisect_left
from collections import defaultdict
import re

from .contig_resolution import require_resolved_contig
from .read_evidence import ReadEvidence
from .read_identity import fragment_ids, segment_identity, source_alignments_from_pysam
from .variant_helpers import (
    base0_interval_for_variant,
    base0_interval_for_variant_fields,
    variant_allele_key,
)

_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def _reference_blocks(start, cigar):
    """[start, end) reference intervals a placement spans, split at skipped introns."""
    blocks, block_start, position = [], start, start
    for length, operation in _CIGAR.findall(cigar or ""):
        if operation in "MD=X":
            position += int(length)
        elif operation == "N":
            if position > block_start:
                blocks.append((block_start, position))
            position += int(length)
            block_start = position
    if position > block_start:
        blocks.append((block_start, position))
    return blocks


def _source_belongs_to_library(source, library_id):
    if library_id is None:
        return True
    group = source[0][0]
    return isinstance(group, tuple) and len(group) == 2 and group[0] == library_id


_MATE_FETCH_WINDOW_GAP = 4096


def _result_locus_base0_interval(result):
    """Return ``(start, end)`` 0-based reference span for literal or literal-assembled results."""
    if not getattr(result.variant, "is_structural", False):
        return base0_interval_for_variant(result.variant)
    sv_res = getattr(result, "sv_rna_result", None)
    if isinstance(sv_res, dict) and sv_res.get("resolution_mode") != "literal_alt_assembly":
        return None
    evidence = getattr(result, "read_evidence", None)
    if evidence is None:
        return None
    trimmed_ref = getattr(evidence, "trimmed_ref", None)
    trimmed_alt = getattr(evidence, "trimmed_alt", None)
    trimmed_start = getattr(evidence, "trimmed_base1_start", None)
    if (
        not isinstance(trimmed_ref, str)
        or not isinstance(trimmed_alt, str)
        or (not trimmed_ref and not trimmed_alt)
        or type(trimmed_start) is not int
        or any(c in trimmed_ref or c in trimmed_alt for c in "<>[]*.")
    ):
        return None
    return base0_interval_for_variant_fields(trimmed_start, trimmed_ref, trimmed_alt)


def _mate_reference_blocks(result, alignment_file, *, library_id=None, by_reference=None):
    """Aligned blocks of primary mates not already represented in ``result.read_evidence.alt_reads``."""
    interval = _result_locus_base0_interval(result)
    if interval is None:
        return
    present_merged_segments = set()
    present_placements = set()
    paired_sources = set()
    for read in result.read_evidence.alt_reads:
        is_sec = bool(getattr(read, "is_secondary", False))
        read_mate_sources = [
            source
            for source in getattr(read, "source_alignments", ())
            if source[0][2] in (0x40, 0x80)
            and _source_belongs_to_library(source, library_id)
            and isinstance(source[1], tuple)
            and len(source[1]) == 4
        ]
        if not read_mate_sources:
            continue
        mate_bits_in_read = set()
        for source in read_mate_sources:
            paired_sources.add(source)
            if not is_sec:
                # source[1] is (reference_id, reference_start, cigar, is_reverse) — not is_secondary.
                present_placements.add((source[0], source[1][0], source[1][1]))
                mate_bits_in_read.add(source[0][2])
        # A merged primary pair already embeds both mates' aligned blocks (merge_locus_read_pair
        # requires both inputs to be primary).
        if not is_sec and mate_bits_in_read == {0x40, 0x80}:
            for source in read_mate_sources:
                present_merged_segments.add(source[0])
    # Skip locus re-fetch when both primary mates were already merged in alt_reads (#1025, #1061).
    sources = {
        source
        for source in paired_sources
        if (source[0][:2] + (0x80 if source[0][2] == 0x40 else 0x40,)) not in present_merged_segments
    }
    if not sources:
        return
    start, end = interval
    # Materialize the source records before fetching mates: another fetch on
    # this handle must not move the iterator that is discovering the sources.
    records = [
        read
        for reference_id in sorted({placement[0] for _, placement in sources})
        for read in alignment_file.fetch(
            alignment_file.references[reference_id], max(0, start - 1), max(start + 1, end))
        if not read.is_secondary and not read.is_supplementary
        and source_alignments_from_pysam(read, read.query_name, library_id=library_id)[0] in sources
    ]
    seen = set()
    pending_by_ref = defaultdict(list)
    for read in records:
        if read.mate_is_unmapped or read.next_reference_id < 0 or read.next_reference_start < 0:
            continue
        mate_reference = alignment_file.references[read.next_reference_id]
        if by_reference is not None and mate_reference not in by_reference:
            continue
        mate_start = read.next_reference_start
        segment = segment_identity(read, library_id=library_id)
        mate_segment = segment[:2] + (0x80 if segment[2] == 0x40 else 0x40,)
        key = (mate_segment, read.next_reference_id, mate_start)
        if key in seen or key in present_placements:
            continue
        seen.add(key)
        # SAM v1 RNEXT/PNEXT identify the primary mate; SAMtags defines MC.
        # https://samtools.github.io/hts-specs/SAMtags.pdf
        # Never use TLEN: the unsequenced insert and skipped introns do not
        # establish coverage of a germline allele.
        cigar = read.get_tag("MC") if read.has_tag("MC") else None
        if isinstance(cigar, str) and re.fullmatch(r"(?:[1-9][0-9]*[MIDNSHP=X])+", cigar):
            yield mate_reference, _reference_blocks(mate_start, cigar)
            continue
        pending_by_ref[mate_reference].append((mate_start, mate_segment))

    # Batch remaining un-MC'd mate fetches by sorted coordinate window (#1025).
    for mate_reference, items in pending_by_ref.items():
        items.sort(key=lambda item: item[0])
        win_start = items[0][0]
        win_end = win_start
        wanted = {(items[0][0], items[0][1])}
        windows = []
        for mate_start, mate_segment in items[1:]:
            if mate_start - win_end <= _MATE_FETCH_WINDOW_GAP:
                win_end = max(win_end, mate_start)
                wanted.add((mate_start, mate_segment))
            else:
                windows.append((win_start, win_end, wanted))
                win_start = win_end = mate_start
                wanted = {(mate_start, mate_segment)}
        windows.append((win_start, win_end, wanted))
        for w_start, w_end, wanted_keys in windows:
            for mate in alignment_file.fetch(mate_reference, w_start, w_end + 1):
                if mate.is_secondary or mate.is_supplementary or mate.is_unmapped:
                    continue
                m_start = mate.reference_start
                if m_start < w_start or m_start > w_end:
                    continue
                if (m_start, segment_identity(mate, library_id=library_id)) in wanted_keys:
                    yield mate_reference, _reference_blocks(m_start, mate.cigarstring)


def _covers(block_start, block_end, start, end):
    """Whether a block covers a variant's reference interval (both flanks of an insertion)."""
    if start == end:
        return block_start < start < block_end
    return start < block_end and block_start < end


class _GermlineIndex:
    """Germline variants by alignment reference name, sorted by start."""

    def __init__(self, germline_variants, alignment_file, read_collector):
        rows_by_reference = defaultdict(list)
        for variant in germline_variants:
            resolution = read_collector.resolve_variant_contig(variant, alignment_file)
            reference = require_resolved_contig(resolution, alignment_file)
            rows_by_reference[reference].append(base0_interval_for_variant(variant) + (variant,))
        self.by_reference = {}
        for reference, rows in rows_by_reference.items():
            rows.sort(key=lambda row: (row[0], row[1]))
            longest = max(end - start for start, end, _ in rows)
            self.by_reference[reference] = ([row[0] for row in rows], rows, longest)

    def covered(self, reference, blocks):
        """Germline variants inside any of these blocks on one reference."""
        if reference not in self.by_reference:
            return set()
        starts, rows, longest = self.by_reference[reference]
        found = set()
        for block_start, block_end in blocks:
            i = bisect_left(starts, block_start - longest)
            while i < len(rows) and rows[i][0] < block_end:
                start, end, variant = rows[i]
                if _covers(block_start, block_end, start, end):
                    found.add(variant)
                i += 1
        return found


def filter_read_evidence_by_fragments(evidence, fragments):
    """Return ``evidence`` restricted to reads originating from ``fragments``."""
    def keep(reads):
        return [read for read in reads if fragment_ids((read,)) & fragments]
    return ReadEvidence(
        trimmed_base1_start=evidence.trimmed_base1_start, trimmed_ref=evidence.trimmed_ref,
        trimmed_alt=evidence.trimmed_alt, ref_reads=keep(evidence.ref_reads),
        alt_reads=keep(evidence.alt_reads), other_reads=keep(evidence.other_reads))


def _fragment_query_names(fragments):
    """Extract SAM QNAME strings from fragment keys (scoped or legacy)."""
    names = set()
    for frag in fragments:
        if isinstance(frag, tuple) and len(frag) >= 2:
            names.add(frag[1])
        elif isinstance(frag, str):
            names.add(frag)
    return names


def discover_covered_germline_variants(results, germline_variants, alignment_file, read_collector):
    """Return per-result covered germline variants and per-variant somatic-alt fragment sets.

    Parameters
    ----------
    results : sequence of IsovarResult
        Phase-1 somatic results with collected ``read_evidence``.
    germline_variants : sequence of varcode.Variant
        Candidate matched-normal germline variants (exact somatic calls are skipped).
    alignment_file : pysam.AlignmentFile or PooledAlignmentFiles
        Alignment source matching ``results``.
    read_collector : ReadCollector
        Collector used for contig resolution.

    Returns
    -------
    tuple[list[list[Variant]], list[set], dict[Variant, frozenset[str]]]
        ``(covered_by_result, fragments_by_result, needed_qnames_by_variant)``.
    """
    from .sample_manifest import PooledAlignmentFiles

    in_run = {result.variant for result in results}
    in_run_keys = {
        key for result in results
        if (key := variant_allele_key(result.variant)) is not None
    }
    germline_variants = [
        v for v in germline_variants
        if v not in in_run and (
            (g_key := variant_allele_key(v)) is None or g_key not in in_run_keys
        )
    ]
    if not germline_variants:
        return [[] for _ in results], [set() for _ in results], {}
    if isinstance(alignment_file, PooledAlignmentFiles):
        library_entries = alignment_file.libraries
    else:
        library_entries = ((None, alignment_file),)
    indexed_libraries = [
        (lib_id, lib_bam, _GermlineIndex(germline_variants, lib_bam, read_collector))
        for lib_id, lib_bam in library_entries
    ]
    cigar_blocks_cache = {}
    covered_by_result = []
    fragments_by_result = []
    needed_qnames = defaultdict(set)
    for result in results:
        covered = set()
        alt_reads = result.read_evidence.alt_reads
        fragments = fragment_ids(alt_reads) if alt_reads else set()
        fragments_by_result.append(fragments)
        if not alt_reads:
            covered_by_result.append([])
            continue
        for lib_id, lib_bam, index in indexed_libraries:
            references = lib_bam.references
            by_reference = index.by_reference
            blocks = defaultdict(set)
            seen_placements = set()
            for read in alt_reads:
                for source in getattr(read, "source_alignments", ()):
                    if not _source_belongs_to_library(source, lib_id):
                        continue
                    placement = source[1]
                    if not (isinstance(placement, tuple) and len(placement) == 4):
                        continue
                    reference_id, start, cigar, _ = placement
                    ref_name = references[reference_id]
                    if ref_name not in by_reference:
                        continue
                    placement_key = (reference_id, start, cigar)
                    if placement_key in seen_placements:
                        continue
                    seen_placements.add(placement_key)
                    parsed = cigar_blocks_cache.get((start, cigar))
                    if parsed is None:
                        parsed = tuple(_reference_blocks(start, cigar))
                        cigar_blocks_cache[(start, cigar)] = parsed
                    blocks[ref_name].update(parsed)
            for reference, mate_blocks in _mate_reference_blocks(
                result, lib_bam, library_id=lib_id, by_reference=by_reference
            ):
                blocks[reference].update(mate_blocks)
            for reference, reference_blocks in blocks.items():
                covered |= index.covered(reference, sorted(reference_blocks))
        ordered_covered = sorted(covered, key=lambda v: (v.contig, v.start, v.ref, v.alt))
        covered_by_result.append(ordered_covered)
        if ordered_covered:
            qnames = _fragment_query_names(fragments)
            for variant in ordered_covered:
                needed_qnames[variant].update(qnames)
    needed_qnames_frozen = {
        variant: frozenset(qnames)
        for variant, qnames in needed_qnames.items()
    }
    return covered_by_result, fragments_by_result, needed_qnames_frozen


def germline_read_evidence(results, germline_variants, alignment_file, read_collector):
    """
    Reads at the matched germline variants each result's alt reads cover.

    Parameters
    ----------
    results : list of IsovarResult
    germline_variants : sequence of varcode.Variant
        Variants from a matched normal sample. Exact input alleles are
        skipped since their own results hold their reads.
    alignment_file : pysam.AlignmentFile
        The alignments the results were collected from.
    read_collector : ReadCollector
        The collector the results were collected with.

    Returns
    -------
    list of dict
        One per result: each covered germline variant to a ReadEvidence of
        its reads from fragments that also carry the result's alt allele.
        Reads without alignment metadata cover nothing.

    Raises
    ------
    UnresolvedContigError
        A supplied germline contig cannot be resolved against the alignment
        header. An unavailable background must not silently become reference.
    """
    covered_by_result, fragments_by_result, needed_qnames = (
        discover_covered_germline_variants(
            results, germline_variants, alignment_file, read_collector
        )
    )
    if not needed_qnames:
        return [{} for _ in results]

    unique_variants = sorted(
        needed_qnames,
        key=lambda v: (v.contig, v.start, v.ref, v.alt),
    )
    use_windowed = (
        hasattr(read_collector, "supports_windowed_evidence_fetch")
        and read_collector.supports_windowed_evidence_fetch()
    )
    if use_windowed:
        collected = dict(
            read_collector.read_evidence_generator(
                unique_variants,
                alignment_file,
                allowed_query_names_by_variant=needed_qnames,
                include_consensus_clips=False,
            )
        )
        return [
            {
                variant: filter_read_evidence_by_fragments(collected[variant], fragments)
                for variant in covered
            }
            for covered, fragments in zip(covered_by_result, fragments_by_result)
        ]

    # Preserve exact single-fetch-per-variant contract when ReadCollector hooks
    # are overridden or consensus soft-clip screening requires all locus reads.
    remaining = defaultdict(int)
    for covered in covered_by_result:
        for variant in covered:
            remaining[variant] += 1
    collected, evidence = {}, []
    for covered, fragments in zip(covered_by_result, fragments_by_result):
        kept = {}
        for variant in covered:
            if variant not in collected:
                collected[variant] = read_collector.read_evidence_for_variant(variant, alignment_file)
            kept[variant] = filter_read_evidence_by_fragments(collected[variant], fragments)
            remaining[variant] -= 1
            if not remaining[variant]:
                del collected[variant]
        evidence.append(kept)
    return evidence
