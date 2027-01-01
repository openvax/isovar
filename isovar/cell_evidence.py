"""Cell barcodes and UMIs behind each small variant's allele reads.

Single-cell libraries tag reads with a cell barcode (``CB``) and a UMI (``UB``,
or an attributable Iso-Seq ``XM``). `CellUmiAlleles` gives, for each variant,
the RNA support record (reads, fragments, UMIs and cells; see
`isovar.rna_evidence.rna_support`) of the reference, alternate and other
alleles and of each protein hypothesis. Labels are resolved with the same
policy as SV reconstruction (``isovar.cell_umi_labels.v1``; see
docs/cell-umi-evidence.md). Sample-level reconstruction is unchanged: this only
counts labels on reads Isovar already used.
"""

from collections import OrderedDict

from .cell_umi import CellUmiEvidence, identity_sort_key
from .contig_resolution import require_resolved_contig, variant_reference_name, variant_source_contig
from .default_parameters import NUM_RNA_DECOMPRESSION_THREADS
from .logging import get_logger
from .read_collector import ReadCollector
from .read_identity import segment_identity, source_read_ids
from .rna_evidence import EvidenceSets
from .sample_manifest import PooledAlignmentFiles, SampleManifest
from .variant_helpers import base0_interval_for_variant

logger = get_logger(__name__)

ALLELES = ("ref", "alt", "other")

# Tags the label policy reads; keeping only these avoids holding whole records.
_LABEL_TAGS = ("CB", "UB", "XM", "CR", "XC", "UR", "RX", "OX", "PG")


class _Tags:
    """The label-relevant tags of one record, with pysam's has_tag/get_tag."""

    __slots__ = ("tags",)

    def __init__(self, record):
        self.tags = {tag: record.get_tag(tag) for tag in _LABEL_TAGS if record.has_tag(tag)}

    def has_tag(self, tag):
        return tag in self.tags

    def get_tag(self, tag):
        return self.tags[tag]


def _identities(reads):
    return sorted({key for read in reads for key in source_read_ids(read)}, key=identity_sort_key)


class CellUmiAlleles:
    """
    Resolve cell/UMI labels for reads at variant loci in one alignment input
    (a single ``pysam.AlignmentFile`` or a `PooledAlignmentFiles` group of
    explicitly pooled technical libraries for one biological sample).

    Parameters
    ----------
    alignment_file : pysam.AlignmentFile or PooledAlignmentFiles
    sample_id, source : str
        The explicit evidence scope; labels never merge across it.
    read_collector : ReadCollector, optional
        The collector the reads came from, for record eligibility. A read
        whose record this collector rejects is unlabelled
        (``metadata_unavailable``).
    """

    def __init__(self, alignment_file, *, sample_id, source, read_collector=None):
        self.alignment_file = alignment_file
        if isinstance(alignment_file, PooledAlignmentFiles):
            self._pooled_libraries = alignment_file.libraries
            self.headers_by_library = alignment_file.headers_by_library
            self.header = {}
        else:
            self._pooled_libraries = None
            self.headers_by_library = None
            self.header = alignment_file.header.to_dict()
        self.scope = [sample_id, source]
        self.read_collector = read_collector or ReadCollector()

    def labels(self, variant, identities):
        """
        The label resolver (`isovar.cell_umi.CellUmiEvidence`) for these reads
        at a variant. Its ``support(identities)`` gives RNA support records.
        """
        start, end = base0_interval_for_variant(variant)
        return self.labels_at(variant_source_contig(variant), start, end, identities,
                              reference_name=variant_reference_name(variant))

    def labels_at(self, contig, start, end, identities, *, reference_name=None):
        """
        The label resolver for these reads over the 0-based interval [start, end).

        Logs a warning when some of the reads have no eligible record there,
        which usually means they were collected with a different ReadCollector.
        ``reference_name`` supplies assembly-specific spelling context, not
        coordinate conversion. Unresolved contigs raise UnresolvedContigError
        when there are identities to look up.
        """
        identities = {tuple(identity) for identity in identities}
        if not identities:
            # An export with cell labels must not re-fetch a skipped locus.
            return CellUmiEvidence({}, self.header, *self.scope, headers_by_library=self.headers_by_library)
        templates = {identity[:2] for identity in identities}
        groups = {}
        if self._pooled_libraries is not None:
            for lib_id, af in self._pooled_libraries:
                resolution = self.read_collector.resolve_contig(
                    af, contig, reference_name=reference_name)
                chromosome = require_resolved_contig(resolution, af)
                for record in af.fetch(chromosome, max(0, start - 1), end + 1):
                    identity = segment_identity(record, library_id=lib_id)
                    if identity[:2] in templates and self.read_collector.alignment_filter_reason(record) is None:
                        groups.setdefault(identity, []).append(_Tags(record))
        else:
            resolution = self.read_collector.resolve_contig(
                self.alignment_file, contig, reference_name=reference_name)
            chromosome = require_resolved_contig(resolution, self.alignment_file)
            # The window ReadCollector fetches, so reads ending at an insertion are included.
            for record in self.alignment_file.fetch(chromosome, max(0, start - 1), end + 1):
                identity = segment_identity(record)
                if identity[:2] in templates and self.read_collector.alignment_filter_reason(record) is None:
                    groups.setdefault(identity, []).append(_Tags(record))
        missing = len(identities - groups.keys())
        if missing:
            logger.warning(
                "%d read(s) at %s:%d-%d had no eligible record for cell/UMI labels; pass the ReadCollector "
                "the reads were collected with", missing, contig, start + 1, end)
        return CellUmiEvidence(
            groups, self.header, *self.scope, headers_by_library=self.headers_by_library
        )

    def evidence(self, variant, read_evidence, protein_sequences=(), base_quality_policy=None):
        """
        RNA support records, with cell/UMI counts, for one variant's alleles and proteins.

        Parameters
        ----------
        variant : varcode.Variant
        read_evidence : ReadEvidence
        protein_sequences : sequence of ProteinSequence
            Proteins to summarize, in order.
        base_quality_policy : BaseQualityPolicy, optional
            Also summarize reported focal-allele quality, without changing counts.

        Returns
        -------
        dict
            ``policy``; ``alleles``, the record of each of ``ref``, ``alt`` and
            ``other``; ``cells_with_ref_and_alt``, cells with reads of both
            alleles; and ``protein_hypotheses``, one record per protein. Counts
            are not molecules or cell prevalence, and must not be added across
            alleles or proteins that share cells.
        """
        by_allele = {allele: _identities(getattr(read_evidence, allele + "_reads")) for allele in ALLELES}
        by_protein = [_identities(protein.supporting_reads) for protein in protein_sequences]
        labels = self.labels(variant, [i for identities in [*by_allele.values(), *by_protein] for i in identities])
        alleles = {allele: labels.support(by_allele[allele]) for allele in ALLELES}
        protein_hypotheses = [labels.support(identities) for identities in by_protein]
        if base_quality_policy is not None:
            evidence = EvidenceSets(self.scope, base_quality_policy)
            for allele in ALLELES:
                alleles[allele]["base_quality"] = evidence.quality_support(
                    getattr(read_evidence, allele + "_reads"), labels, store_sets=False)
            for protein, support in zip(protein_sequences, protein_hypotheses):
                support["base_quality"] = evidence.quality_support(protein.supporting_reads, labels, store_sets=False)
        return dict(
            policy=CellUmiEvidence.policy,
            alleles=alleles,
            cells_with_ref_and_alt=labels.shared_cells(by_allele["ref"], by_allele["alt"]),
            protein_hypotheses=protein_hypotheses)


def warn_if_unlabelled(supports):
    """
    Log a warning when reads with a record carried no usable cell barcode:
    likely not single-cell data. ``supports`` are RNA support records.
    """
    supports = list(supports)
    with_record = sum(s["reads"] - s["label_statuses"].get("metadata_unavailable", 0) for s in supports)
    if with_record and not any(s["cells"] for s in supports):
        logger.warning("No read carried a usable CB cell barcode; cell counts are all zero")


def cell_umi_allele_evidence(isovar_results, alignment_file, *, sample_id, source, read_collector=None):
    """
    RNA support records with cell/UMI counts for each result's alleles and proteins.

    Parameters
    ----------
    isovar_results : iterable of IsovarResult
    alignment_file : pysam.AlignmentFile or PooledAlignmentFiles
        The alignments the results were collected from.
    sample_id, source : str
        Evidence scope, as in `export_protein_hypotheses`.
    read_collector : ReadCollector, optional
        The collector used for the results.

    Returns
    -------
    list of dict
        One `CellUmiAlleles.evidence` per result, in order.
    """
    labels = CellUmiAlleles(alignment_file, sample_id=sample_id, source=source, read_collector=read_collector)
    evidence = [labels.evidence(r.variant, r.read_evidence, r.sorted_protein_sequences) for r in isovar_results]
    warn_if_unlabelled(support for e in evidence for support in e["alleles"].values())
    return evidence


def cell_umi_allele_evidence_for_samples(
    results_by_sample,
    manifest,
    *,
    read_collector=None,
    base_quality_policy=None,
    decompression_threads=NUM_RNA_DECOMPRESSION_THREADS,
):
    """
    Resolve cell/UMI allele evidence independently for each sample in a manifest.

    Biological samples and timepoints remain strictly separate: each sample's
    evidence is resolved within its own ``sample_id`` and source namespace,
    and explicitly pooled technical libraries inside a sample retain distinct
    ``input_library`` scopes so matching barcode strings never merge across
    libraries or samples.

    Parameters
    ----------
    results_by_sample : mapping of str to iterable of IsovarResult
        Output of `run_isovar_samples` (keyed by ``sample_id``).
    manifest : SampleManifest or sequence of SampleGroup
        Declared biological samples and their libraries.
    read_collector : ReadCollector, optional
        Collector used to build ``results_by_sample``.
    base_quality_policy : BaseQualityPolicy, optional
        Optional focal-allele quality assessment policy.
    decompression_threads : int, optional
        Threads per opened BAM/CRAM handle.

    Returns
    -------
    OrderedDict of str to list of dict
        Ordered mapping from ``sample_id`` to per-variant `CellUmiAlleles.evidence`.
    """
    sample_manifest = manifest if isinstance(manifest, SampleManifest) else SampleManifest(manifest)
    output = OrderedDict()
    for group in sample_manifest.samples:
        if group.sample_id not in results_by_sample:
            raise KeyError(
                f"Sample {group.sample_id!r} in manifest is missing from results_by_sample"
            )
        sample_results = list(results_by_sample[group.sample_id])
        source_label = (
            f"pooled:{group.sample_id}[{','.join(group.library_ids)}]"
            if group.is_pooled
            else group.library_ids[0]
        )
        with group.open_alignments(decompression_threads=decompression_threads) as alignment_file:
            labels = CellUmiAlleles(
                alignment_file,
                sample_id=group.sample_id,
                source=source_label,
                read_collector=read_collector,
            )
            evidence = [
                labels.evidence(
                    r.variant,
                    r.read_evidence,
                    r.sorted_protein_sequences,
                    base_quality_policy=base_quality_policy,
                )
                for r in sample_results
            ]
            warn_if_unlabelled(support for e in evidence for support in e["alleles"].values())
            output[group.sample_id] = evidence
    return output
