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
from .variant_helpers import base0_interval_for_variant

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


def _mate_reference_blocks(result, alignment_file, *, library_id=None):
    """Aligned blocks of primary mates of the collected somatic-alt segments."""
    sources = {
        source for read in result.read_evidence.alt_reads
        for source in getattr(read, "source_alignments", ())
        if source[0][2] in (0x40, 0x80) and _source_belongs_to_library(source, library_id)
    }
    if not sources:
        return
    start, end = base0_interval_for_variant(result.variant)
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
    for read in records:
        if read.mate_is_unmapped or read.next_reference_id < 0 or read.next_reference_start < 0:
            continue
        mate_reference = alignment_file.references[read.next_reference_id]
        mate_start = read.next_reference_start
        segment = segment_identity(read, library_id=library_id)
        mate_segment = segment[:2] + (0x80 if segment[2] == 0x40 else 0x40,)
        key = (mate_segment, read.next_reference_id, mate_start)
        if key in seen:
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
        for mate in alignment_file.fetch(mate_reference, mate_start, mate_start + 1):
            if (mate.reference_start == mate_start and not mate.is_secondary
                    and not mate.is_supplementary and not mate.is_unmapped
                    and segment_identity(mate, library_id=library_id) == mate_segment):
                yield mate_reference, _reference_blocks(mate_start, mate.cigarstring)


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


def _on_fragments(evidence, fragments):
    """``evidence`` restricted to reads from these fragments."""
    def keep(reads):
        return [read for read in reads if fragment_ids((read,)) & fragments]
    return ReadEvidence(
        trimmed_base1_start=evidence.trimmed_base1_start, trimmed_ref=evidence.trimmed_ref,
        trimmed_alt=evidence.trimmed_alt, ref_reads=keep(evidence.ref_reads),
        alt_reads=keep(evidence.alt_reads), other_reads=keep(evidence.other_reads))


def germline_read_evidence(results, germline_variants, alignment_file, read_collector):
    """
    Reads at the matched germline variants each result's alt reads cover.

    Parameters
    ----------
    results : list of IsovarResult
    germline_variants : sequence of varcode.Variant
        Variants from a matched normal sample. (`run_isovar` rejects a
        germline variant that is also an input; called directly, such
        variants are skipped, since their own results hold their reads.)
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
    from .sample_manifest import PooledAlignmentFiles

    in_run = {result.variant for result in results}
    germline_variants = [v for v in germline_variants if v not in in_run]
    if not germline_variants:
        return [{} for _ in results]
    if isinstance(alignment_file, PooledAlignmentFiles):
        library_entries = alignment_file.libraries
    else:
        library_entries = ((None, alignment_file),)
    indexed_libraries = [
        (lib_id, lib_bam, _GermlineIndex(germline_variants, lib_bam, read_collector))
        for lib_id, lib_bam in library_entries
    ]
    covered_by_result = []
    for result in results:
        covered = set()
        for lib_id, lib_bam, index in indexed_libraries:
            references = lib_bam.references
            blocks = defaultdict(set)
            for read in result.read_evidence.alt_reads:
                for source in getattr(read, "source_alignments", ()):
                    if not _source_belongs_to_library(source, lib_id):
                        continue
                    _, (reference_id, start, cigar, _) = source
                    blocks[references[reference_id]].update(_reference_blocks(start, cigar))
            for reference, mate_blocks in _mate_reference_blocks(result, lib_bam, library_id=lib_id):
                blocks[reference].update(mate_blocks)
            for reference, reference_blocks in blocks.items():
                covered |= index.covered(reference, sorted(reference_blocks))
        covered_by_result.append(sorted(covered, key=lambda v: (v.contig, v.start, v.ref, v.alt)))
    # Collect each locus once, and release its reads after the last result that needs them.
    remaining = defaultdict(int)
    for covered in covered_by_result:
        for variant in covered:
            remaining[variant] += 1
    collected, evidence = {}, []
    for result, covered in zip(results, covered_by_result):
        fragments = fragment_ids(result.read_evidence.alt_reads)
        kept = {}
        for variant in covered:
            if variant not in collected:
                collected[variant] = read_collector.read_evidence_for_variant(variant, alignment_file)
            kept[variant] = _on_fragments(collected[variant], fragments)
            remaining[variant] -= 1
            if not remaining[variant]:
                del collected[variant]
        evidence.append(kept)
    return evidence
