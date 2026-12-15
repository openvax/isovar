# Multi-source SV inventory reconciliation

When expanding a sample's structural variant inventory with newer long-read DNA
studies (for example, combining older curated benchmarks with newer ONT/PacBio
read-based callers and personal-assembly or pangenome-filtered call sets),
`isovar.sv_inventory` reconciles call sets using **oriented, sequence-aware
adjacencies** rather than collapsing nearby breakpoints indiscriminately.

## Key guarantees

- **Orientation and class are preserved:** two breakend pairs match only when
  both canonical contigs and retained orientations (`left`/`right`) agree
  within `tolerance_bp`. Insertions (`INS`) match only against insertions with
  compatible length/position and never collapse into deletions or translocations.
- **Evidence classes remain distinct:** every `SVSource` declares its
  `evidence_class` (`dna_benchmark`, `dna_read`, `dna_assembly_filtered`,
  `dna_pangenome_filtered`, `rna_polished`, `rna_original`), checksum
  (`sha256`), platform, caller, culture, library, and matched normal ID.
- **Ambiguity and unavailable definitions stay explicit:** multi-cluster
  matches are flagged (`ambiguous_multi_match`), unresolved/malformed rows stay
  in `unresolved_records`, and published studies without downloadable
  coordinates stay in `unavailable_sources` (`UnavailableSource`) rather than
  being manufactured.

## Example

```python
from isovar import SVSource, UnavailableSource, reconcile_sv_inventory, write_sv_inventory_tsv

sources = [
    SVSource("valle_inclan_2022", "colo829-sv-2022-hg38lifted.vcf", "GRCh38",
             "dna_benchmark", "benchmark", "multi", is_baseline=True),
    SVSource("gigadb102811_severus", "severus_somatic.vcf", "GRCh38",
             "dna_read", "Severus", "ONT_R10_SUP"),
    SVSource("mminisv_hifi_severus_ls", "ensembl__COLO829_hifi1__severus_l+s_3_filtered.vcf",
             "GRCh38", "dna_assembly_filtered", "Severus+l+s", "PacBio_HiFi"),
]
unavailable = [
    UnavailableSource(
        source_id="peng_chong_aacr2025_5056",
        citation="Peng & Chong, AACR 2025 abstract 5056",
        reason="coordinates_not_published",
        reported_count=19,
    ),
]
report = reconcile_sv_inventory(sources, tolerance_bp=50, unavailable_sources=unavailable)
write_sv_inventory_tsv(report, "colo829_reconciled_sv_inventory.tsv")
```
