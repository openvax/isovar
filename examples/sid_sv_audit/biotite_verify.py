"""Independent Biotite-based DNA translation, reverse complement, and FASTA parsing.

Provides explicit NCBI genetic code selection (e.g. table 1 standard nuclear,
table 2 vertebrate mitochondrial), complete vs partial codon handling, stop
retention/truncation, and explicit ambiguous-codon ('X') handling independently
of Isovar's own translation machinery.
"""

from functools import lru_cache
import gzip
from pathlib import Path

from biotite.sequence import CodonTable, NucleotideSequence
from biotite.sequence.io.fasta import FastaFile

_UNAMBIGUOUS_DNA = frozenset("ACGT")


@lru_cache(maxsize=None)
def _codon_table(table: int) -> CodonTable:
    return CodonTable.load(table)


def reverse_complement(dna: str) -> str:
    """Return the reverse complement of an uppercase/IUPAC DNA string."""
    if not dna:
        return ""
    return str(NucleotideSequence(dna.upper(), ambiguous=True).reverse().complement())


def translate_dna(
    dna: str,
    *,
    table: int = 1,
    to_stop: bool = False,
    drop_partial_codon: bool = True,
    allow_ambiguous: bool = True,
) -> str:
    """Translate DNA with Biotite's NCBI codon tables and explicit edge handling.

    Parameters
    ----------
    dna : str
        Nucleotide sequence (DNA, T or U).
    table : int, optional
        NCBI genetic code table ID (1 = standard nuclear, 2 = vertebrate
        mitochondrial; default 1).
    to_stop : bool, optional
        Stop translation before the first stop codon (default False, keeping ``*``).
    drop_partial_codon : bool, optional
        Ignore trailing 1-2 nt incomplete codon when True (default); raise
        ``ValueError`` when False.
    allow_ambiguous : bool, optional
        Translate codons containing IUPAC ambiguous bases (such as ``N``) to
        ``X`` when True (default); raise ``ValueError`` when False.
    """
    seq = dna.upper().replace("U", "T")
    remainder = len(seq) % 3
    if remainder:
        if not drop_partial_codon:
            raise ValueError("Incomplete trailing codon (%d nt)" % remainder)
        seq = seq[:-remainder]
    if not seq:
        return ""
    codon_table = _codon_table(table)
    if set(seq) <= _UNAMBIGUOUS_DNA:
        protein = str(NucleotideSequence(seq).translate(complete=True, codon_table=codon_table))
    else:
        if not allow_ambiguous:
            raise ValueError("Ambiguous nucleotide base in translation input")
        amino_acids = []
        for offset in range(0, len(seq), 3):
            codon = seq[offset:offset + 3]
            if set(codon) <= _UNAMBIGUOUS_DNA:
                amino_acids.append(codon_table[codon])
            else:
                amino_acids.append("X")
        protein = "".join(amino_acids)
    if to_stop:
        return protein.split("*", 1)[0]
    return protein


def iter_fasta_records(path):
    """Stream ``(record_id, sequence)`` pairs from plain or gzipped FASTA via Biotite."""
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        for header, sequence in FastaFile.read_iter(handle):
            record_id = header.split(None, 1)[0] if header else ""
            yield record_id, sequence
