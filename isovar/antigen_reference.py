"""Explicit alignment references and PyEnsembl annotations for antigen RNA.

GDC's combined FASTA is a recommended alignment profile, not an Ensembl
release. No function here downloads data or changes existing genome defaults.
"""

import gzip
import json
import logging
import re
from dataclasses import dataclass
from hashlib import md5, sha256
from importlib.resources import files
from pathlib import Path

from pyensembl import Genome
from pyensembl.download_cache import cache_root
from varcode import ContigResolver

from .contig_resolution import (
    UnresolvedContigError,
    require_resolved_contig,
    resolve_reference_contig,
)
from .dna import reverse_complement_dna
from .file_identity import file_sha256
from .fusion import FusionReference

from .default_parameters import GDC_REFERENCE


def gtf_annotation_identity(gtf, *, name=None, version=None):
    """Resolve annotation provenance from explicit values and GTF comments.

    Parameters
    ----------
    gtf : str or pathlib.Path
        Plain or gzipped annotation. Only leading comments are scanned.
    name, version : optional
        Explicit provider and release. An assembly build or gene build date
        alone identifies neither the annotation provider nor its release.

    Returns
    -------
    tuple of str and str or int
        Provider and release. An unidentified provider is recorded as
        "unknown" with a warning. An unresolved release requires a value.
    """
    providers = set()
    releases = set()
    ambiguous_release = False
    genebuild = False
    if name is None or version is None:
        path = Path(gtf).expanduser()
        opener = gzip.open if path.suffix in (".gz", ".bgz") else open
        with opener(path, "rt", encoding="utf-8-sig") as stream:
            for line in stream:
                line = line.strip()
                if not line:
                    continue
                if not line.startswith("#"):
                    break
                key, _, value = line.lstrip("#").partition(":")
                key, value = key.strip().lower(), value.strip()
                if key == "provider" and value:
                    providers.add(value.casefold())
                elif key == "description":
                    if re.match(r"GENCODE\b", value, re.I):
                        providers.add("gencode")
                    # Only accept a release in a GENCODE description. A
                    # separate Ensembl release can follow in parentheses.
                    match = re.fullmatch(
                        r"(?:GENCODE|(?:evidence-based annotation of the )?(?:human|mouse) genome"
                        r"(?: \([^()]+\))?,)\s+version\s+(M?\d+)"
                        r"(?:\s+\(Ensembl\s+(?:version\s+)?\d+\))?", value, re.I)
                    if match:
                        releases.add(match[1].upper())
                    elif re.search(r"\bversion\b", value, re.I):
                        ambiguous_release = True
                elif line.startswith("#!genebuild-version "):
                    genebuild = True
    if name is None:
        if providers == {"gencode"}:
            name = "GENCODE"
        elif providers == {"ensembl"} or (not providers and genebuild):
            name = "Ensembl"
        else:
            name = "unknown"
            logging.getLogger(__name__).warning(
                "No unambiguous provider in %s. Recording unknown. Set --annotation-name explicitly.", gtf)
    if version is None:
        if (name.casefold() != "gencode" or providers != {"gencode"}
                or len(releases) != 1 or ambiguous_release):
            raise ValueError("Supply --annotation-version when the GTF has no unambiguous GENCODE release")
        version = releases.pop()
    return name, version


def gdc_reference_dictionary():
    """Return GDC's published contig lengths/MD5s and acquisition provenance."""
    return json.loads(files("isovar").joinpath("data/references/gdc-grch38.d1.vd1.json").read_text())


def gdc_viral_panel():
    """Return GDC's explicitly listed viral contigs and historical source IDs."""
    return json.loads(files("isovar").joinpath("data/references/gdc-grch38.d1.vd1-viruses.json").read_text())


def annotation_cache(gtf, transcript_fasta=None, protein_fasta=None, *, directory=None):
    """Reuse identical local annotations without same-basename index collisions.

    Parameters
    ----------
    gtf : path-like
        Local annotation file whose content determines cache identity.
    transcript_fasta, protein_fasta : path-like, optional
        Companion sequence inputs included in that identity.
    directory : path-like, optional
        Cache root; otherwise use the existing PyEnsembl default.

    Returns
    -------
    str
        Content-addressed annotation cache directory.
    """
    identities = [file_sha256(Path(path).expanduser()) if path is not None else None
                  for path in (gtf, transcript_fasta, protein_fasta)]
    key = sha256(json.dumps(identities).encode()).hexdigest()
    base = Path(directory).expanduser() if directory is not None else Path(cache_root()) / "isovar"
    return str(base / key)


def gdc_genome(*, genome_fasta, gtf, annotation_version, cache_directory=None,
               annotation_name="GENCODE", transcript_fasta=None, protein_fasta=None):
    """Create a custom PyEnsembl genome using local GDC DNA and human GTF.

    ``annotation_version`` is the supplied GENCODE release, independently of
    the GDC alignment profile. Call ``index()`` before querying transcripts.
    The annotation need not describe every viral/decoy contig in the FASTA.
    ``cache_directory`` is a cache root; annotation content selects its child
    directory, so samples can reuse indexes without reusing stale source data.
    """
    return Genome(
        reference_name="GRCh38", annotation_name=annotation_name, annotation_version=annotation_version,
        gtf_path_or_url=str(Path(gtf).expanduser().resolve()),
        genome_fasta_path_or_url=str(Path(genome_fasta).expanduser().resolve()),
        transcript_fasta_paths_or_urls=[] if transcript_fasta is None else [str(Path(transcript_fasta).expanduser().resolve())],
        protein_fasta_paths_or_urls=[] if protein_fasta is None else [str(Path(protein_fasta).expanduser().resolve())],
        cache_directory_path=annotation_cache(gtf, transcript_fasta, protein_fasta, directory=cache_directory))


def contig_in_reference(contig, names):
    """Resolve an exact name or unambiguous alias through the shared vocabulary.

    ``names`` accepts a reused ContigResolver or an iterable of reference names.
    Missing and ambiguous contigs raise the common UnresolvedContigError;
    resolving a name does not establish sequence identity or perform liftover.
    """
    resolver = names if isinstance(names, ContigResolver) else ContigResolver(names)
    return require_resolved_contig(resolve_reference_contig(resolver, contig))


def validate_alignment_reference(bam, genome, *, profile=None, contigs=()):
    """Check BAM/FASTA lengths and MD5s without guessing the alignment assembly.

    A named GDC profile requires its complete sequence dictionary in the BAM
    and FASTA. Target contig DNA is checked against GDC's published MD5, and
    target BAM M5 values are checked wherever supplied. Custom references use
    exact names or unique Varcode aliases and retain both spellings. Missing
    target BAM M5 remains explicitly unverified; equal lengths and name aliases
    do not prove sequence identity.
    """
    fasta = genome.fasta
    if fasta is None:
        raise ValueError("A local genomic FASTA is required for isoform reconstruction")
    header = bam.header.to_dict()
    rows = header.get("SQ", [])
    lengths = {row["SN"]: row["LN"] for row in rows}
    if len(lengths) != len(rows):
        raise ValueError("Duplicate BAM reference contig names")
    expected = None
    if profile is not None:
        if profile != GDC_REFERENCE:
            raise ValueError("Unknown alignment profile %r; omit profile for a custom reference" % profile)
        if genome.reference_name != "GRCh38":
            raise ValueError("The GDC profile requires GRCh38 annotation")
        expected = {row["name"]: row for row in gdc_reference_dictionary()["contigs"]}
        if lengths != {name: row["length"] for name, row in expected.items()}:
            raise ValueError(
                "BAM sequence dictionary does not match GDC GRCh38.d1.vd1; "
                "use --alignment-reference custom for non-GDC alignments"
            )
        if set(fasta.keys()) != set(expected):
            raise ValueError(
                "FASTA contigs do not match GDC GRCh38.d1.vd1; "
                "use --alignment-reference custom for non-GDC alignments"
            )
    fasta_resolver = ContigResolver(fasta.keys(), reference_name=genome.reference_name)
    fasta_names, resolutions = {}, []
    bam_names_by_fasta = {}
    for row in rows:
        name = row["SN"]
        resolution = resolve_reference_contig(fasta_resolver, name)
        fasta_name = require_resolved_contig(resolution)
        if fasta_name in bam_names_by_fasta:
            raise ValueError("Distinct BAM contigs %r and %r resolve to the same FASTA contig: %s" % (
                bam_names_by_fasta[fasta_name], name, fasta_name))
        bam_names_by_fasta[fasta_name] = name
        fasta_names[name] = fasta_name
        resolutions.append(dict(bam_contig=name, fasta_contig=fasta_name, status=resolution.status))
        if len(fasta[fasta_name]) != row["LN"]:
            raise ValueError("BAM/FASTA contig length mismatch: %s -> %s" % (name, fasta_name))
        if expected and row.get("M5") and row["M5"].lower() != expected[name]["md5"]:
            raise ValueError("BAM/GDC sequence checksum mismatch: %s" % name)
    checked, unverified = [], []
    resolver = ContigResolver(lengths, reference_name=genome.reference_name)
    by_name = {row["SN"]: row for row in rows}
    selected_names = {contig_in_reference(contig, resolver) for contig in contigs}
    for name in sorted(selected_names):
        checksum = md5()
        for start in range(0, lengths[name], 1024 * 1024):
            sequence = fasta[fasta_names[name]][start:min(lengths[name], start + 1024 * 1024)]
            checksum.update(str(sequence).upper().encode("ascii"))
        actual = checksum.hexdigest()
        required = expected[name]["md5"] if expected else by_name[name].get("M5")
        if required and actual != required.lower():
            raise ValueError("Reference sequence checksum mismatch: %s" % name)
        (checked if required else unverified).append(name)
    return dict(profile=profile, assembly=genome.reference_name,
                annotation=dict(name=genome.annotation_name, version=genome.annotation_version),
                checked_sequence_contigs=checked, bam_sequence_identity_unverified=unverified,
                alignment_contig_resolutions=resolutions,
                viral_annotation_inferred=False)


@dataclass(frozen=True)
class IsoformTarget:
    """One annotated competitor, with a gene identity and explicit coding status."""

    gene_id: str
    gene_name: str
    reference: FusionReference
    coding_status: str = "complete"

    def __post_init__(self):
        if not self.gene_id or not self.gene_name:
            raise ValueError("Isoform targets need a gene ID and name")
        if self.reference.cds_start is None and self.coding_status == "complete":
            object.__setattr__(self, "coding_status", "no_complete_annotated_CDS")


def isoform_targets_from_genome(genome, genes, *, contig_names):
    """Load every annotated transcript of explicit gene IDs or names.

    Reference cDNA is extracted from the selected genome's exons, avoiding a
    second potentially incompatible transcript FASTA. Missing sequence and
    unsupported coding models are returned as explicit ``unavailable`` rows.
    """
    selected, unavailable = {}, []
    resolver = ContigResolver(contig_names, reference_name=genome.reference_name)
    fasta = genome.fasta
    fasta_resolver = ContigResolver(None if fasta is None else fasta.keys(),
                                    reference_name=genome.reference_name)
    for name in genes:
        try:
            found = [genome.gene_by_id(name)]
        except ValueError:
            found = genome.genes_by_name(name)
        if not found:
            raise ValueError("Gene %r is absent from the supplied annotation" % name)
        for gene in found:
            selected[gene.id] = gene
    if not selected:
        raise ValueError("At least one explicit antigen target is required")
    targets = []
    for gene in sorted(selected.values(), key=lambda g: g.id):
        for transcript in sorted(gene.transcripts, key=lambda t: t.id):
            try:
                resolution = resolve_reference_contig(resolver, transcript.contig)
                contig = require_resolved_contig(resolution)
                fasta_contig = contig_in_reference(contig, fasta_resolver)
                exons = tuple(sorted((a - 1, b) for a, b in transcript.exon_intervals))
                sequence = "".join(genome.sequence(fasta_contig, a + 1, b) for a, b in exons)
                if transcript.strand == "-":
                    sequence = reverse_complement_dna(sequence)
                annotation = "%s:%s" % (genome.annotation_name, genome.annotation_version)
                reference = FusionReference(
                    transcript_id=transcript.versioned_transcript_id,
                    reference_name=genome.reference_name,
                    annotation=annotation,
                    contig=contig,
                    strand=transcript.strand,
                    exons=exons,
                    sequence=sequence,
                )
                status = "no_complete_annotated_CDS"
                if resolution.normalized_name == 'MT':
                    status = "unsupported_mitochondrial_genetic_code"
                elif transcript.start_codon_complete and transcript.stop_codon_complete:
                    try:
                        reference = FusionReference(
                            transcript_id=transcript.versioned_transcript_id,
                            reference_name=genome.reference_name,
                            annotation=annotation,
                            contig=contig,
                            strand=transcript.strand,
                            exons=exons,
                            sequence=sequence,
                            cds_start=transcript.first_start_codon_spliced_offset,
                            cds_end=transcript.last_stop_codon_spliced_offset + 1,
                        )
                        status = "complete"
                    except ValueError as error:
                        status = "unsupported_CDS: " + str(error)
                targets.append(IsoformTarget(gene.id, gene.name or gene.id, reference, status))
            except UnresolvedContigError as error:
                unavailable.append(dict(gene_id=gene.id, transcript_id=transcript.id,
                                        reason=str(error), contig_resolution=error.to_dict()))
            except ValueError as error:
                unavailable.append(dict(gene_id=gene.id, transcript_id=transcript.id, reason=str(error)))
    return targets, unavailable


def reference_file_identity(genome_fasta, gtf):
    """Hash the supplied bytes; historical identities never follow live releases."""
    return {kind: dict(path=str(Path(path).resolve()), sha256=file_sha256(path))
            for kind, path in (("genome_fasta", genome_fasta), ("gtf", gtf))}
