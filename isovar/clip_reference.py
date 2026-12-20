"""Batch competition of nominated RNA clips against a pinned reference FASTA."""

from collections import defaultdict
from dataclasses import replace
from hashlib import sha256
from pathlib import Path

import ahocorasick  # ty: ignore[import-not-found]
import pysam
from pyensembl.common import file_fingerprint
from varcode import ContigResolver

from .contig_resolution import resolve_reference_contig
from .dna import reverse_complement_dna
from .file_identity import file_sha256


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


def find_clip_matches(fasta, queries):
    """Find a best witness per clip, scanning both orientations in bounded chunks.

    A string with one substitution must have an exact first or second half.
    Shorter clips are searched exactly. No seed is evidence on its own.
    """
    seeds = defaultdict(list)
    for query in queries:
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
    overlap = max(map(len, queries)) - 1
    chunk = 1 << 20
    for contig, size in zip(fasta.references, fasta.lengths):
        for base in range(0, size, chunk):
            text = fasta.fetch(contig, base, min(size, base + chunk + overlap)).upper()
            for end, (length, candidates) in trie.iter(text):
                for query, strand, target, offset in candidates:
                    if query in hits and hits[query][-1] == 0:
                        continue
                    start = end + 1 - length - offset
                    if start < 0 or start >= chunk or start + len(query) > len(text):
                        continue
                    window = text[start:start+len(query)]
                    if set(window) - set("ACGT"):
                        continue
                    errors = sum(a != b for a, b in zip(window, target))
                    if errors <= int(len(query) >= 20) and (query not in hits or errors == 0):
                        hits[query] = (contig, base + start, strand, errors)
    return hits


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
        self.source = f"{name}:sha256:{sha256sum}"
        self.queries = frozenset(s.upper() for s in sequences if 12 <= len(s) <= 512
                                 and len(set(s.upper())) > 1 and not set(s.upper()) - set("ACGT"))
        digest = sha256()
        for sequence in sorted(self.queries):
            digest.update((sequence + "\n").encode("ascii"))
        self.identity = dict(reference=self.source, queries_sha256=digest.hexdigest(),
                             annotation=None if genome is None else str(genome))
        with pysam.FastaFile(str(self.path)) as reference:
            self.contigs = (None if genome is None else
                            ContigResolver(reference.references, reference_name=genome.reference_name))
            self.matches = find_clip_matches(reference, self.queries)
        self.verify_files()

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
        contig = resolve_reference_contig(self.contigs, read.reference_name).resolved_name
        if contig is None:
            return "reference_unavailable"
        anchor = read.reference_start if left else read.reference_end
        with pysam.FastaFile(str(self.path)) as fasta:
            if lo >= read.query_alignment_start and hi <= read.query_alignment_end:
                positions = read.get_reference_positions(full_length=True)[lo:hi]
                if (positions and positions[0] is not None
                        and positions == list(range(positions[0], positions[0] + hi - lo))
                        and fasta.fetch(contig, positions[0], positions[-1]+1).upper() == read.query_sequence[lo:hi].upper()):
                    return "templated"
                return "unassessed"
            # Demand a contiguous aligned boundary. A terminal insertion or
            # reference skip leaves the cleavage coordinate uncertain.
            operations = [op for op, length in read.cigartuples if op not in (4, 5)]
            if not operations or operations[0 if left else -1] not in (0, 7, 8):
                return "unassessed"
            length = max(20, boundary - lo if left else hi - boundary)
            start, end = (anchor - length, anchor + 40) if left else (anchor - 40, anchor + length)
            if start < 0 or end > fasta.get_reference_length(contig):
                return "reference_unavailable"
            context = fasta.fetch(contig, start, end).upper()
        if left:
            context = reverse_complement_dna(context)
        if set(context) - set("ACGT"):
            return "reference_unavailable"
        downstream = context[40:]
        clip = read.query_sequence[lo:boundary] if left else read.query_sequence[boundary:hi]
        if clip and downstream.startswith(reverse_complement_dna(clip) if left else clip):
            return "templated"
        position = anchor + 1 if left else anchor
        transcripts = [t for t in self.genome.transcripts_at_locus(contig, position)
                       if t.strand == ("-" if left else "+")]
        if not transcripts:
            return "unassessed"
        at_end = [(t.start if left else t.end) == position for t in transcripts]
        rich = "AAAAAA" in downstream[:20] or downstream[:20].count("A") >= 14
        if rich:
            return "internal_priming_risk" if not any(at_end) else "unassessed"
        pas = any(motif in context[:36] for motif in ("AATAAA", "ATTAAA"))
        if all(at_end) or pas:
            return "polyadenylation_candidate"
        return "unassessed"
