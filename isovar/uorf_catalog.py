"""Compatibility wrappers for the shared orfdata upstream-ORF reference.

Built directly on canonical ``orfdata`` types (``ORFCatalog``, ``ORFRecord``,
``PeptideEvidence``, ``load_catalog``) so ``isovar`` does not depend on
``orfdata``'s deprecated ``UORF*`` aliases scheduled for removal in ``1.0.0``.
"""

from dataclasses import dataclass

from orfdata import ORFCatalog, ORFRecord, PeptideEvidence, load_catalog
from orfdata.catalog import EVIDENCE_METHODS  # noqa: F401

_UORF_BIOTYPES = ("uORF", "uoORF")

UORFPeptide = PeptideEvidence


@dataclass(frozen=True)
class UORFRecord(ORFRecord):
    """Human upstream-ORF compatibility subclass of ``orfdata.ORFRecord``."""

    taxon_id: int = 9606
    species: str = "homo_sapiens"
    source: str = "gencode_phase1"


class UORFCatalog(ORFCatalog):
    """Human upstream-ORF compatibility subclass of ``orfdata.ORFCatalog``."""

    def __init__(self, records, metadata):
        records = tuple(records)
        if any(record.biotype not in _UORF_BIOTYPES for record in records):
            raise ValueError("Invalid upstream ORF/evidence")
        super().__init__(records, {"taxon_id": 9606, "species": "homo_sapiens", **metadata})

    def query(self, *, biotype=None, **kwargs):
        if biotype is not None and biotype not in _UORF_BIOTYPES:
            raise ValueError(f"Unknown upstream ORF biotype: {biotype}")
        return super().query(biotype=biotype, **kwargs)


def load_uorf_catalog(path=None, *, expected_sha256=None):
    """Load human upstream ORFs (``uORF``, ``uoORF``) via ``orfdata.load_catalog``."""
    catalog = load_catalog(path, expected_sha256=expected_sha256)
    records = tuple(record for record in catalog.records if record.biotype in _UORF_BIOTYPES)
    return UORFCatalog(records, catalog.metadata)
