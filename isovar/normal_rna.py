"""Separate matched-normal RNA observations for literal tumor variants."""

from dataclasses import dataclass
import os
from pathlib import Path

from .contig_resolution import UnresolvedContigError
from .default_parameters import SV_BREAKPOINT_WINDOW
from .read_identity import count_reads


@dataclass(frozen=True, slots=True)
class NormalRNAEvidence:
    """Counts from a single normal library, independent of the tumor read sets.

    Parameters
    ----------
    source : str
        Name of the control alignment file.
    status : str
        Observation status. Unassessed loci have null counts.
    alt, ref, other : int or None
        Eligible reads in each allele group, counted as in the tumor sample.
    """

    source: str
    status: str
    alt: int | None = None
    ref: int | None = None
    other: int | None = None

    def to_record(self):
        """Return flat fields shared by tabular and portable evidence."""
        return {
            "normal_rna_source": self.source,
            "normal_rna_status": self.status,
            "num_normal_alt_reads": self.alt,
            "num_normal_ref_reads": self.ref,
            "num_normal_other_reads": self.other,
        }

    @classmethod
    def collect(cls, result, alignment_file, read_collector):
        """Measure one locus without retaining normal read sequences or IDs."""
        source = Path(os.fsdecode(alignment_file.filename)).name

        if (getattr(result.variant, "is_structural", False)
                or (result.sv_rna_result is not None and len(result.variant.ref) > SV_BREAKPOINT_WINDOW)):
            return cls(source, "unsupported_variant")
        try:
            reads = read_collector.read_evidence_for_variant(result.variant, alignment_file)
        except UnresolvedContigError:
            return cls(source, "unresolved_contig")
        alt = count_reads(reads.alt_reads)
        ref = count_reads(reads.ref_reads)
        other = count_reads(reads.other_reads)
        if alt:
            status = "alt_observed"
        elif ref:
            status = "ref_observed"
        elif other:
            status = "other_only"
        else:
            status = "no_coverage"
        return cls(source, status, alt, ref, other)


def normal_rna_paths(normal_bam, normal_cram_reference, *, sample_ids, tumor_paths):
    """Resolve one normal per sample and reject implicit sharing or tumor reuse.

    Parameters
    ----------
    normal_bam, normal_cram_reference : path-like or None
        Indexed normal alignment and optional independent decoding reference.
        The alignment path must contain ``{sample_id}`` for multiple samples.
    sample_ids : sequence of str
        Biological sample identifiers, each used for literal substitution.
    tumor_paths : iterable of path-like
        All tumor libraries across the run.

    Returns
    -------
    dict
        Keyword arguments for each sample's call to ``run_isovar``.
    """
    if normal_bam is None:
        if normal_cram_reference is not None:
            raise ValueError("--normal-cram-reference requires --normal-bam")
        return {}
    template = os.fsdecode(normal_bam)
    if len(sample_ids) > 1 and "{sample_id}" not in template:
        raise ValueError("--normal-bam must include {sample_id} for separate RNA samples")
    # Compare file identities once per library, including links across samples.
    tumor_files = set()
    for path in tumor_paths:
        if path and os.path.isfile(path):
            info = os.stat(path)
            tumor_files.add((info.st_dev, info.st_ino))
    paths = {}
    for sid in sample_ids:
        if sid in ("", ".", "..") or Path(sid).name != sid:
            raise ValueError(f"Unsafe RNA sample ID for --normal-bam: {sid!r}")
        control = template.replace("{sample_id}", sid)
        if not Path(control).is_file():
            raise ValueError(f"--normal-bam is not a file for sample {sid!r}: {control}")
        info = os.stat(control)
        if (info.st_dev, info.st_ino) in tumor_files:
            raise ValueError(f"--normal-bam must be distinct from every tumor library: {control}")
        inputs = {"normal_bam": control}
        if normal_cram_reference is not None:
            reference = os.fsdecode(normal_cram_reference).replace("{sample_id}", sid)
            if not Path(reference).is_file():
                raise ValueError(f"--normal-cram-reference is not a file: {reference}")
            inputs["normal_cram_reference"] = reference
        paths[sid] = inputs
    return paths
