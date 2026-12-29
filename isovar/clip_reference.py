"""Batch competition of nominated RNA clips against a pinned reference FASTA."""

from collections import defaultdict
from dataclasses import dataclass, replace
from hashlib import sha256
from pathlib import Path
import re

import ahocorasick  # ty: ignore[import-not-found]
import pysam
from pyensembl.common import file_fingerprint
from varcode import ContigResolver

from .contig_resolution import resolve_reference_contig
from .dna import reverse_complement_dna
from .file_identity import file_sha256
from .soft_clip_screening import poly_a_tail_length


def contiguous_reference_span_for_query_interval(cigartuples, ref_start, lo, hi):
    """Return ``(ref_lo, ref_hi)`` if query ``[lo, hi)`` lies in one ungapped aligned block.

    Walks ``cigartuples`` in O(len(cigartuples)) without allocating a per-base
    ``get_reference_positions(full_length=True)`` list.
    """
    if not cigartuples or ref_start is None or ref_start < 0 or lo < 0 or hi <= lo:
        return None
    q_pos = 0
    r_pos = ref_start
    block_q_start = None
    block_q_end = None
    block_r_start = None
    for op, length in cigartuples:
        if op in (0, 7, 8):
            if length > 0:
                if block_q_end == q_pos and block_r_start is not None:
                    block_q_end = q_pos + length
                else:
                    block_q_start = q_pos
                    block_q_end = q_pos + length
                    block_r_start = r_pos
                if block_q_start <= lo and hi <= block_q_end:
                    ref_lo = block_r_start + (lo - block_q_start)
                    return ref_lo, ref_lo + (hi - lo)
                q_pos += length
                r_pos += length
        elif op in (5, 6):
            continue
        else:
            if block_q_end is not None and block_q_end > lo:
                return None
            block_q_start = block_q_end = block_r_start = None
            if op in (1, 4):
                q_pos += length
            elif op in (2, 3):
                r_pos += length
        if q_pos >= hi:
            break
    return None


def clip_queries(reads, collector):
    """Yield original soft clips and candidate motifs for a batch of alignments.

    Parameters
    ----------
    reads : iterable of pysam.AlignedSegment
        Nominated records, in SAM orientation.
    collector : ReadCollector
        Collection policy carrying the library's optional adapter profile.

    Yields
    ------
    str
        Candidate sequences for a single ClipReference scan.
    """
    for read in reads:
        sequence = read.query_sequence
        if not sequence:
            continue
        if not read.is_unmapped:
            if read.query_alignment_start:
                yield sequence[:read.query_alignment_start]
            if read.query_alignment_end < len(sequence):
                yield sequence[read.query_alignment_end:]
        for hit in collector.read_sequence_view(read).annotations:
            if hit.kind != "poly_a":
                yield sequence[hit.start:hit.end]


_ACGT = frozenset("ACGT")


def find_clip_matches(fasta, queries):
    """Find a best witness per clip, scanning both orientations in bounded chunks.

    A string with one substitution must have an exact first or second half.
    Shorter clips are searched exactly. No seed is evidence on its own.
    """
    unique_queries = list(dict.fromkeys(q.upper() for q in queries if q))
    seeds = defaultdict(list)
    for query in unique_queries:
        for strand, target in (("+", query), ("-", reverse_complement_dna(query))):
            cut = len(query) // 2 if len(query) >= 20 else len(query)
            seeds[target[:cut]].append((query, strand, target, 0))
            if cut < len(target):
                seeds[target[cut:]].append((query, strand, target, cut))
    hits = {}
    if not seeds:
        return hits
    trie = ahocorasick.Automaton()
    for seed, candidates in seeds.items():
        trie.add_word(seed, (len(seed), candidates))
    trie.make_automaton()
    overlap = max(map(len, unique_queries)) - 1
    chunk = 1 << 20
    exact_remaining = len(unique_queries)
    for contig, size in zip(fasta.references, fasta.lengths):
        if exact_remaining <= 0:
            break
        for base in range(0, size, chunk):
            if exact_remaining <= 0:
                break
            text = fasta.fetch(contig, base, min(size, base + chunk + overlap)).upper()
            for end, (length, candidates) in trie.iter(text):
                for query, strand, target, offset in candidates:
                    prev = hits.get(query)
                    if prev is not None and prev[-1] == 0:
                        continue
                    qlen = len(query)
                    start = end + 1 - length - offset
                    if start < 0 or start >= chunk or start + qlen > len(text):
                        continue
                    window = text[start : start + qlen]
                    max_err = 1 if qlen >= 20 else 0
                    errors = sum(a != b for a, b in zip(window, target))
                    if errors > max_err:
                        continue
                    if not _ACGT.issuperset(window):
                        continue
                    if prev is None or errors == 0:
                        hits[query] = (contig, base + start, strand, errors)
                        if errors == 0:
                            exact_remaining -= 1
                            if exact_remaining <= 0:
                                return hits
    return hits


@dataclass(frozen=True, slots=True)
class ThreePrimeEnd:
    """Evidence at a proposed RNA 3′ end on the supplied transcript strand.

    The position is the last aligned base in transcript order, one-based.
    Context describes the genomic site, even when a library has already
    removed the tail. A matching clip prefix is measured in transcript order.
    None means unavailable. No field asserts transcript maturity.
    """

    strand: str
    position: int | None = None
    context: str = "unassessed"
    intronic: bool | None = None
    annotated_end: bool | None = None
    signal: str | None = None
    downstream_a_count: int | None = None
    longest_a_run: int | None = None
    matching_clip_bases: int | None = None
    candidate_tail_bases: int | None = None


class ClipReference:
    """Search a batch of candidate sequences against one indexed FASTA.

    Parameters
    ----------
    fasta : str or Path
        Indexed, local genome or transcriptome FASTA.
    sequences : iterable of str
        Candidate strings from `clip_queries` or explicit sequences. Only
        unambiguous, non-homopolymer sequences of 12 to 512 bases are searched.
    name, sha256sum : str
        Versioned reference label and expected SHA-256 of the FASTA file.
    genome : pyensembl.Genome, optional
        Matching genome annotation for local polyadenylation context. Omit
        for a transcriptome or if genomic context is unavailable.
    """

    def __init__(self, fasta, sequences, *, name, sha256sum, genome=None):
        self.path = Path(fasta).resolve()
        if not name.strip() or not Path(str(self.path) + ".fai").is_file():
            raise ValueError("Clip competition requires a named, indexed FASTA")
        self.files = self.file_identity()
        if file_sha256(self.path) != sha256sum:
            raise ValueError("Clip reference SHA-256 mismatch")
        self.genome = genome
        self.annotation_contigs = (ContigResolver(genome.contigs(), reference_name=genome.reference_name)
                                   if hasattr(genome, "contigs") else None)
        self.source = f"{name}:sha256:{sha256sum}"
        self.queries = frozenset(s.upper() for s in sequences if 12 <= len(s) <= 512
                                 and len(set(s.upper())) > 1 and not set(s.upper()) - set("ACGT"))
        digest = sha256()
        for sequence in sorted(self.queries):
            digest.update((sequence + "\n").encode("ascii"))
        self.identity = dict(reference=self.source, queries_sha256=digest.hexdigest(),
                             annotation=None if genome is None else str(genome))
        self._fasta: pysam.FastaFile | None = None
        with pysam.FastaFile(str(self.path)) as reference:
            self.contigs = (None if genome is None else
                            ContigResolver(reference.references, reference_name=genome.reference_name))
            self.matches = find_clip_matches(reference, self.queries)
        self.verify_files()

    def _fasta_handle(self) -> pysam.FastaFile:
        """Return a lazily opened reusable ``pysam.FastaFile`` handle (pickling-safe)."""
        if self._fasta is None or self._fasta.closed:
            self._fasta = pysam.FastaFile(str(self.path))
        return self._fasta

    def close(self) -> None:
        """Close the cached FASTA handle if open."""
        handle = getattr(self, "_fasta", None)
        if handle is not None and not handle.closed:
            handle.close()
        self._fasta = None

    def __del__(self) -> None:
        try:
            self.close()
        except Exception:
            pass

    def __getstate__(self):
        state = dict(self.__dict__)
        state["_fasta"] = None
        return state

    def __setstate__(self, state):
        self.__dict__.update(state)
        self._fasta = None

    def file_identity(self):
        """Identify FASTA and index replacements during this run."""
        return tuple(file_fingerprint(str(self.path) + suffix)
                     for suffix in ("", ".fai", ".gzi") if Path(str(self.path) + suffix).exists())

    def verify_files(self):
        if self.files != self.file_identity():
            raise ValueError("Clip reference changed after verification")

    def evidence(self, read, annotations, evidence):
        """Associate search results with intervals on this specific SAM query."""
        self.verify_files()
        sequence = read.query_sequence.upper()
        intervals = {(a.start, a.end) for a in annotations if a.kind != "poly_a"}
        if not read.is_unmapped:
            intervals.update(((0, read.query_alignment_start), (read.query_alignment_end, len(sequence))))
        searched, hits = [], []
        for lo, hi in sorted(intervals):
            query = sequence[lo:hi]
            if query in self.queries:
                searched.append((lo, hi))
                if query in self.matches:
                    hits.append((lo, hi, *self.matches[query]))
        return replace(evidence, external_matches=tuple(hits), searched_intervals=tuple(searched),
                       sources=evidence.sources + (self.source,))

    def three_prime_end(self, read, *, strand: str) -> ThreePrimeEnd:
        """Check a nominated aligned endpoint for internal oligo(dT) priming.

        Parameters
        ----------
        read : pysam.AlignedSegment
            Original alignment. A soft clip or a poly(A) tag is optional.
        strand : str
            Transcript strand, "+" or "-". SAM orientation alone cannot
            identify the transcript strand of a paired or unstranded library.

        Returns
        -------
        ThreePrimeEnd
            Site context and independent evidence from any visible clip.
            A fragment boundary alone cannot establish cleavage.
        """
        if strand not in ("+", "-"):
            raise ValueError("Expected transcript strand '+' or '-'")
        self.verify_files()
        unavailable = ThreePrimeEnd(strand, context="reference_unavailable")
        if self.genome is None or self.contigs is None or read.is_unmapped or not read.cigartuples or not read.query_sequence:
            return unavailable
        left = strand == "-"
        ops = [op for op, _ in read.cigartuples if op != 4]
        if not ops or ops[0 if left else -1] not in (0, 7, 8):
            return ThreePrimeEnd(strand)
        contig = resolve_reference_contig(self.contigs, read.reference_name).resolved_name
        if contig is None:
            return unavailable
        anchor = read.reference_start if left else read.reference_end
        position = anchor + 1 if left else anchor
        clip = (reverse_complement_dna(read.query_sequence[:read.query_alignment_start]) if left
                else read.query_sequence[read.query_alignment_end:]).upper()
        length = max(20, len(clip))
        start, end = (anchor - length, anchor + 40) if left else (anchor - 40, anchor + length)
        fasta = self._fasta_handle()
        if start < 0 or end > fasta.get_reference_length(contig):
            return unavailable
        sequence = fasta.fetch(contig, start, end).upper()
        if left:
            sequence = reverse_complement_dna(sequence)
        if set(sequence) - set("ACGT"):
            return unavailable
        downstream = sequence[40:60]
        count = downstream.count("A")
        longest = max((len(run) for run in re.findall("A+", downstream)), default=0)
        signal = next((m for m in ("AATAAA", "ATTAAA") if m in sequence[:36]), None)
        matching = next((i for i, base in enumerate(clip) if sequence[40+i] != base), len(clip))
        residual = clip[matching:]
        tail = len(residual) if poly_a_tail_length(residual[::-1]) == len(residual) else 0

        # FASTA and annotation vocabularies can differ (e.g. chr1 and 1).
        name = (contig if self.annotation_contigs is None else
                resolve_reference_contig(self.annotation_contigs, contig).resolved_name)
        transcripts = [] if name is None else [
            t for t in self.genome.transcripts_at_locus(name, position) if t.strand == strand]
        at_end = [(t.start if left else t.end) == position for t in transcripts]
        intronic = None
        if transcripts and all(getattr(t, "exons", None) for t in transcripts):
            intronic = not any(e.start <= position <= e.end for t in transcripts for e in t.exons)
        context = "reference_unavailable" if name is None else "unassessed"
        if transcripts:
            if longest >= 6 or count >= 14:
                if not any(at_end):
                    context = "internal_priming_risk"
            elif all(at_end) or signal:
                context = "polyadenylation_candidate"
        return ThreePrimeEnd(
            strand, position, context, intronic=intronic, annotated_end=any(at_end) if transcripts else None,
            signal=signal, downstream_a_count=count, longest_a_run=longest,
            matching_clip_bases=matching, candidate_tail_bases=tail)

    def tail_context(self, read, annotation):
        """Classify an A/T tail using the actual placement, never the sequence cache."""
        if self.genome is None or self.contigs is None or read.is_unmapped or not read.cigartuples:
            return "reference_unavailable"
        left = annotation.side == "left"
        if annotation.ambiguous or annotation.name != ("poly-T" if left else "poly-A"):
            return "unassessed"
        boundary = read.query_alignment_start if left else read.query_alignment_end
        lo, hi = annotation.start, annotation.end
        if (hi < boundary if left else lo > boundary):
            return "unassessed"
        if lo >= read.query_alignment_start and hi <= read.query_alignment_end:
            contig = resolve_reference_contig(self.contigs, read.reference_name).resolved_name
            if contig is None:
                return "reference_unavailable"
            ref_span = contiguous_reference_span_for_query_interval(
                read.cigartuples, read.reference_start, lo, hi
            )
            if ref_span is not None:
                fasta = self._fasta_handle()
                if fasta.fetch(contig, ref_span[0], ref_span[1]).upper() == read.query_sequence[lo:hi].upper():
                    return "templated"
            return "unassessed"
        site = self.three_prime_end(read, strand="-" if left else "+")
        if site.matching_clip_bases is not None and site.matching_clip_bases >= (boundary - lo if left else hi - boundary):
            return "templated"
        return site.context
