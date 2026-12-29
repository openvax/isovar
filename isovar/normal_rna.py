"""Separate matched-normal RNA observations for local alleles and precise deletions."""

from dataclasses import dataclass
import os
from pathlib import Path

from varcode import Variant, as_literal_variant

from .allele_read_helpers import allele_reads_from_locus_reads, split_reads_into_ref_alt_other
from .contig_resolution import UnresolvedContigError, require_resolved_contig
from .default_parameters import SV_BREAKPOINT_WINDOW
from .read_identity import count_reads
from .sv_rna_collection import SVBudgetExceeded, SVSearchBudget
from .variant_helpers import bounded_deletion_reference, precise_deletion_interval


def _deletion_counts(variant, interval, bam, collector, options):
    """Count exact deletion alleles in a single indexed boundary query.

    A callable alignment must cover the preceding retained base or the first
    deleted base, and reach the far boundary. Use the complete interval for
    CIGAR interpretation, without expanding a deletion into reference bases.
    """
    start, end = interval
    chrom = require_resolved_contig(collector.resolve_variant_contig(variant, bam), bam)
    budget = SVSearchBudget(
        flank=SV_BREAKPOINT_WINDOW,
        **{k: v for k, v in (options or {}).items()
           if k in ("max_scanned_records", "max_read_groups", "max_query_bases", "timeout_seconds")},
    )

    def spanning_records():
        for read in bam.fetch(chrom, max(0, start - 1), start + 1):
            budget.scan()
            # Charge all scans, but exclude spliced-out loci before spending
            # the sequence budget on long reads that cannot call this allele.
            if (read.reference_end or 0) < end or collector.interval_overlaps_reference_skip(read, start, end):
                continue
            budget.account_group(read.query_length or 0)
            yield read

    locus_reads = collector.collect_locus_reads_with_optional_compaction(
        bam, chrom, start, end, compact=True, records=spanning_records())
    alleles = list(allele_reads_from_locus_reads(locus_reads))
    budget.check()
    ref = None if getattr(variant, "is_structural", False) else variant.ref
    # A symbolic deletion needs no REF for an empty observed ALT. Only a
    # full-length competing allele can require a reference comparison.
    unknown = ref is None and any(len(r.allele) == end - start for r in alleles)
    if unknown:
        ref = bounded_deletion_reference(variant.genome, variant.contig, interval)
        unknown = ref is None
    refs, alts, others = split_reads_into_ref_alt_other(ref, "", alleles)
    budget.check()
    return count_reads(alts), None if unknown else count_reads(refs), None if unknown else count_reads(others)


def _normal_local_variant(variant, vcf_info=None):
    """Return a bounded literal ``Variant`` for normal RNA counting, or ``None``.

    Sequence-resolved structural insertions map via ``varcode.as_literal_variant``
    (or VCF ``INSSEQ``/``SVINSSEQ``) to the same local insertion allele as a
    literal caller so normal RNA counts match regardless of representation (#1092).
    """
    if not getattr(variant, "is_structural", False):
        return None if len(variant.ref) > SV_BREAKPOINT_WINDOW else variant
    if getattr(variant, "sv_type", None) != "INS":
        return None
    info = {**(vcf_info or {}), **(getattr(variant, "info", None) or {})}
    if (
        info.get("imprecise")
        or info.get("IMPRECISE")
        or any(ci and any(ci) for ci in (getattr(variant, "ci_start", None), getattr(variant, "ci_end", None)))
    ):
        return None
    literal = as_literal_variant(variant, max_ref_bases=0)
    if literal is not None:
        return literal
    raw_seq = info.get("INSSEQ") or info.get("SVINSSEQ")
    if isinstance(raw_seq, (list, tuple)) and len(raw_seq) == 1:
        raw_seq = raw_seq[0]
    if isinstance(raw_seq, str):
        upper = raw_seq.strip().upper()
        if upper and set(upper) <= set("ACGT"):
            return Variant(
                variant.contig,
                variant.start,
                "",
                upper,
                genome=variant.genome,
                normalize_contig_names=False,
                convert_ucsc_contig_names=False,
            )
    return None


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
    def collect(cls, result, alignment_file, read_collector, *, sv_options=None, vcf_info=None):
        """Measure one locus without retaining normal read sequences or IDs."""
        source = Path(os.fsdecode(alignment_file.filename)).name

        variant = result.variant
        try:
            local_variant = _normal_local_variant(variant, vcf_info)
            if local_variant is None:
                interval = precise_deletion_interval(variant, vcf_info)
                if interval is None:
                    return cls(source, "unsupported_variant")
                alt, ref, other = _deletion_counts(
                    variant, interval, alignment_file, read_collector, sv_options)
            else:
                reads = read_collector.read_evidence_for_variant(local_variant, alignment_file)
                alt = count_reads(reads.alt_reads)
                ref = count_reads(reads.ref_reads)
                other = count_reads(reads.other_reads)
        except UnresolvedContigError:
            return cls(source, "unresolved_contig")
        except SVBudgetExceeded:
            return cls(source, "unassessed")
        if alt:
            status = "alt_observed"
        elif ref is None:
            status = "unresolved_reference"
        elif ref:
            status = "ref_observed"
        elif other:
            status = "other_only"
        else:
            status = "no_coverage"
        return cls(source, status, alt, ref, other)

    @classmethod
    def collect_batch(
        cls,
        results,
        alignment_file,
        read_collector,
        *,
        sv_options=None,
        vcf_info_by_variant=None,
    ):
        """Measure matched-normal RNA across all ``results`` using windowed BAM fetches for small variants (#1027)."""
        source = Path(os.fsdecode(alignment_file.filename)).name
        info_map = vcf_info_by_variant or {}
        small_indices = []
        small_variants = []
        resolved_indices = []
        resolved_variants = []
        outputs = [None] * len(results)

        for idx, result in enumerate(results):
            variant = result.variant
            local_variant = _normal_local_variant(variant, info_map.get(variant))
            if local_variant is None:
                outputs[idx] = cls.collect(
                    result,
                    alignment_file,
                    read_collector,
                    sv_options=sv_options,
                    vcf_info=info_map.get(variant),
                )
                continue
            small_indices.append(idx)
            small_variants.append(local_variant)

        if small_variants:
            for idx, variant in zip(small_indices, small_variants):
                try:
                    require_resolved_contig(
                        read_collector.resolve_variant_contig(variant, alignment_file),
                        alignment_file,
                    )
                except UnresolvedContigError:
                    outputs[idx] = cls(source, "unresolved_contig")
                else:
                    resolved_indices.append(idx)
                    resolved_variants.append(variant)

        if resolved_variants:
            evidence_stream = read_collector.read_evidence_generator(
                resolved_variants,
                alignment_file,
                include_consensus_clips=False,
            )
            for idx, (_variant, reads) in zip(resolved_indices, evidence_stream):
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
                outputs[idx] = cls(source, status, alt, ref, other)
        return outputs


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
