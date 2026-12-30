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

"""Default bundled ORFdata ncORF/uORF catalog resolution and assessment."""

from functools import lru_cache
from pathlib import Path
from typing import Any

from .evidence_report import (
    catalog_coding_index,
    changed_reference_interval,
    overlapping_catalog_orfs,
)
from .variant_rna_orfs import reconstruct_variant_orfs


@lru_cache(maxsize=1)
def _bundled_catalog_and_index():
    """Load and index the bundled ORFdata catalog once per process."""
    import orfdata

    catalog = orfdata.load_catalog()
    return catalog, catalog_coding_index(catalog.records)


def _genome_matches_catalog(genome, catalog):
    """Return whether ``genome`` shares the species and assembly of ``catalog``."""
    if genome is None:
        return False
    ref_name = getattr(genome, "reference_name", None)
    if ref_name != catalog.genome_build:
        return False
    species = getattr(genome, "species", None)
    if species is None:
        return True
    species_name = getattr(species, "latin_name", None) or str(species)
    normalized = species_name.strip().lower().replace(" ", "_")
    cat_species = str(catalog.species).strip().lower().replace(" ", "_")
    return normalized == cat_species or (
        cat_species == "homo_sapiens" and normalized in ("human", "homo_sapiens")
    )


NC_ORF_CATALOG_OPT_OUT_VALUES = frozenset(("", "none", "false", "off", "disabled"))


def is_nc_orf_catalog_disabled(nc_orf_catalog: Any) -> bool:
    """Return True when ``nc_orf_catalog`` explicitly disables ncORF assessment (#989)."""
    if nc_orf_catalog is None or nc_orf_catalog is False:
        return True
    if isinstance(nc_orf_catalog, str):
        return nc_orf_catalog.strip().lower() in NC_ORF_CATALOG_OPT_OUT_VALUES
    return False


def resolve_nc_orf_catalog(nc_orf_catalog, genome=None):
    """Resolve an ncORF catalog specification and its coding-block index.

    Parameters
    ----------
    nc_orf_catalog : {"bundled", True, False, None, "none"} or path-like or orfdata.ORFCatalog
        - ``"bundled"`` or ``True``: use the bundled ``orfdata`` human GRCh38
          catalog whenever ``genome`` matches its species and assembly; return
          ``(None, None)`` gracefully on non-matching genomes (such as GRCh37,
          mouse, or synthetic fixtures).
        - ``None``, ``False``, or ``"none"``: disable ncORF assessment.
        - ``str`` or ``Path``: load an explicit ``orfdata`` catalog JSON/JSON.gz.
        - ``orfdata.ORFCatalog``: use the supplied catalog directly.
    genome : pyensembl.Genome or None
        Genome used to validate species/assembly compatibility.

    Returns
    -------
    tuple of (catalog or None, index or None)
    """
    if is_nc_orf_catalog_disabled(nc_orf_catalog):
        return None, None
    if nc_orf_catalog in ("bundled", True):
        if genome is not None:
            ref_name = getattr(genome, "reference_name", None)
            if ref_name != "GRCh38":
                return None, None
            species = getattr(genome, "species", None)
            if species is not None:
                species_name = getattr(species, "latin_name", None) or str(species)
                normalized = species_name.strip().lower().replace(" ", "_")
                if normalized not in ("human", "homo_sapiens"):
                    return None, None
        catalog, index = _bundled_catalog_and_index()
        if genome is not None and not _genome_matches_catalog(genome, catalog):
            return None, None
        return catalog, index
    if isinstance(nc_orf_catalog, (str, Path)):
        import orfdata

        catalog = orfdata.load_catalog(path=nc_orf_catalog)
    else:
        catalog = nc_orf_catalog
    if genome is not None and getattr(genome, "reference_name", None) != catalog.genome_build:
        raise ValueError(
            "ncORF catalogue (%s) and variant reference (%s) differ"
            % (catalog.genome_build, getattr(genome, "reference_name", None))
        )
    return catalog, catalog_coding_index(catalog.records)


def bind_nc_orf_record(record, genome):
    """Bind an ORFdata catalog record to ``genome``'s matching transcript.

    Delegates to :func:`varcode.bind_orf_reference`, which allows
    cross-annotation-release placement on the same assembly (e.g. an Ensembl
    107 catalog record evaluated against Ensembl 115) while still requiring a
    matching base transcript ID, identical assembly, species, taxon, strain,
    contig, strand, spliced coding path, and translated reference protein +
    stop codon.
    """
    from varcode import bind_orf_reference

    transcript = genome.transcript_by_id(record.transcript_id.split(".")[0])
    return bind_orf_reference(
        record, transcript, getattr(genome, "reference_name", None)
    )


def variant_nc_orf_overlap_keys(index, variant) -> tuple[str, ...]:
    """Return catalog record keys whose coding blocks overlap ``variant``."""
    orig_ref = getattr(variant, "original_ref", None)
    orig_alt = getattr(variant, "original_alt", None)
    if (
        orig_ref is not None
        and orig_alt is not None
        and orig_ref != orig_alt
        and (orig_ref or orig_alt)
    ):
        begin, end, _ = changed_reference_interval(
            variant.original_start, orig_ref, orig_alt
        )
        overlap_begin, overlap_end = begin - 1, end
    else:
        start = int(variant.start)
        end = int(getattr(variant, "end", start))
        overlap_begin = max(0, start - 1)
        overlap_end = max(start, end)
    return tuple(overlapping_catalog_orfs(index, variant.contig, overlap_begin, overlap_end))


def subset_nc_orf_catalog_for_variants(catalog, index, variants):
    """Return a minimal ``ORFCatalog`` restricted to records overlapping ``variants``, or ``None``.

    Used before spawning multiprocessing workers so each worker does not
    independently re-parse all ~7,000 bundled JSON ORF records when only a
    small handful (or zero) overlap the run's somatic variants (#1100).
    """
    if catalog is None or index is None or not variants:
        return None
    matched_keys = []
    seen = set()
    for variant in variants:
        for key in variant_nc_orf_overlap_keys(index, variant):
            if key not in seen:
                seen.add(key)
                matched_keys.append(key)
    if not matched_keys:
        return None
    if len(matched_keys) >= len(catalog.records):
        return catalog
    from orfdata import ORFCatalog

    records = [catalog.get(key) for key in matched_keys]
    return ORFCatalog(records, catalog.metadata)


def assess_variant_nc_orfs(
    variant,
    read_evidence,
    catalog,
    index,
    creator,
    *,
    sample_id="sample",
    source="rna",
    assembly_mode="configured",
    known_variants=None,
):
    """Assess a single variant against overlapping ORFdata ncORF models.

    Returns ``None`` immediately when the variant does not overlap any coding
    block in ``index`` so canonical-only variants pay negligible overhead.
    """
    if catalog is None or index is None:
        return None
    overlapping_ids = variant_nc_orf_overlap_keys(index, variant)
    if not overlapping_ids:
        return None
    records = [catalog.get(key) for key in overlapping_ids]
    if not read_evidence.alt_reads:
        return dict(
            status="no_alt_reads",
            overlapping_models=len(records),
            bound_models=None,
            unresolved_models=[],
            result=None,
        )
    references, unresolved = [], []
    for record in records:
        try:
            references.append(bind_nc_orf_record(record, variant.genome))
        except (ValueError, KeyError) as error:
            unresolved.append(
                dict(
                    orf_id=record.orf_id,
                    transcript_id=record.transcript_id,
                    source_ids=list(record.source_ids),
                    reason=str(error),
                )
            )
    result = (
        reconstruct_variant_orfs(
            variant,
            read_evidence,
            references,
            sample_id=sample_id,
            source=source,
            protein_sequence_creator=creator,
            assembly_mode=assembly_mode,
            known_variants=known_variants,
        )
        if references
        else None
    )
    return dict(
        status="assessed",
        overlapping_models=len(records),
        bound_models=len(references),
        unresolved_models=unresolved,
        result=result,
    )
