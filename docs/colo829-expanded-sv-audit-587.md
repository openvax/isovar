# COLO829 expanded 2026 long-read SV inventory & RNA audit (#587)

This audit expands the COLO829 somatic structural-variant inventory beyond the
two older curated benchmarks (Valle-Inclan et al. 2022 and Paulin Paz v2 2024)
using newer 2026 long-read DNA studies, reconciles all call sets via oriented,
sequence-aware breakend adjacencies (`isovar.sv_inventory.reconcile_sv_inventory`),
and tests every eligible event through the shared `isovar` SV-RNA workflow
(`reconstruct_sv_rna` → `assess_sv_rna_paths` → `reconcile_sv_rna_hypotheses`)
against full-transcriptome COLO829 RNA and separate PacBio polished
representatives.

Related issues: [#587](https://github.com/openvax/isovar/issues/587),
[#305](https://github.com/openvax/isovar/issues/305),
[#563](https://github.com/openvax/isovar/issues/563),
[#574](https://github.com/openvax/isovar/issues/574),
[#575](https://github.com/openvax/isovar/issues/575),
[#811](https://github.com/openvax/isovar/issues/811).

## DNA SV sources and provenance (22 call sets + 2 explicitly unassessed)

All call sets use GRCh38 coordinates and are validated by SHA-256 before
reconciliation (`tolerance_bp = 50`, `ins_tolerance_bp = 50`). DNA benchmarks,
DNA read-based callers, DNA personal-assembly-filtered callers (`l+s`), and
HPRC-v2 pangenome-filtered callers (`l+g`) remain distinct `evidence_class`
categories.

| Source group | Citation / Accession | Platform / Culture / Matched Normal | Evidence class | Call sets | License |
| --- | --- | --- | --- | ---: | --- |
| Valle-Inclan et al. 2022 | Zenodo `7515830` (`colo829-sv-2022-hg38lifted.vcf`, SHA256 `a8f38454367c...`) | Multi-platform benchmark / UMCU / COLO829BL | `dna_benchmark` (baseline) | 1 (134 rows: 132 resolved, 2 unresolved) | CC-BY-4.0 |
| Paulin Paz v2 2024 | Zenodo `13917379` (`colo829-sv-grch38.vcf`, SHA256 `8ad075bf43aa...`) | ONT + PacBio HiFi / Paulin Paz v2 / COLO829BL | `dna_benchmark` (baseline) | 1 (60 obs: 52 resolved, 7 unresolved, 1 invalid) | CC-BY-4.0 |
| Zhang et al., *GigaScience* 2026 | GigaDB `102811` (`doi:10.5524/102811`; 100%-purity `COLO829.COLO829_BL`) | 60× ONT PromethION R10.4.1 SUP / QIMR Berghofer / COLO829_BL | `dna_read` | 4 (Severus 107, SAVANA 168, Delly 115, nanomonsv 65) | CC0-1.0 |
| *mminisv* 2026-08-12 (`l+s`) | Zenodo `21852833` | PacBio HiFi (`hifi1`) & ONT (`ont1`) filtered with de novo personal genome assembly (`l+s`) / COLO829BL | `dna_assembly_filtered` | 8 (Severus, SAVANA, Sniffles2, nanomonsv × HiFi/ONT) | CC-BY-4.0 |
| *mminisv* 2026-08-12 (`l+g`) | Zenodo `21852833` | PacBio HiFi (`hifi1`) & ONT (`ont1`) filtered with HPRC v2 pangenome (`l+g`) / COLO829BL | `dna_pangenome_filtered` | 8 (Severus, SAVANA, Sniffles2, nanomonsv × HiFi/ONT) | CC-BY-4.0 |

### Explicitly unassessed published sources (never manufactured)

| Source ID | Citation | Status / Reason |
| --- | --- | --- |
| `peng_chong_aacr2025_5056` | Peng & Chong, AACR 2025 abstract 5056 (`doi:10.1158/1538-7445.AM2025-5056`) | `coordinates_not_published_in_abstract` (reports 19 additional somatic SVs: 10 DEL, 4 INS, 3 DUP, 2 INV; no coordinates or downloadable VCF published). |
| `clairs_natmethods2026` | ClairS, *Nature Methods* 2026 (`doi:10.1038/s41592-026-03152-4`; Zenodo `18974512`) | `snv_indel_phasing_not_sv_caller` (long-read somatic SNV/indel phasing benchmark, not an SV call set). |

## Reconciled oriented-adjacency inventory

- **Total reconciled events:** **408** (`0` ambiguous multi-cluster matches; `44` unresolved/invalid source rows explicitly retained without silent repair, linking [#575](https://github.com/openvax/isovar/issues/575)).
- **Baseline events:** **78** (30 BND, 30 DEL, 6 DUP, 12 INV).
- **Novel to baseline (2026 long-read additions):** **330** (65 BND, 89 DEL, 5 DUP, 168 sequence-resolved INS, 3 INV).
  - **76** novel events supported by ≥2 independent sources.
  - **109** novel events with de novo personal-assembly (`l+s`) support.
  - **21** novel events supported by **both** independent ONT read-based callers (GigaDB `102811`) **and** personal-assembly-filtered long-read callers (`mminisv l+s`).
- **Annotation (Ensembl GRCh38 release 115 + bundled ORFdata GRCh38 ncORF catalog):**
  - **75** exon-involved events (**40** baseline, **35** novel 2026).
  - **8** ncORF coding-block overlapping events (**7** baseline, **1** novel 2026: `svinv_0eaf6589c2157bc3`, `BND chr12:72273111 -> chr3:25359111` overlapping `c12norep124`, supported by 5 Severus read/assembly/pangenome sources).

## RNA assessment funnel (sources kept strictly separate)

Two RNA sources were assessed independently without pooling DNA, polished RNA,
or original RNA:

1. **`SRR8615617_full_STAR_cram`** (`rna_original_dedup_mq30`): full-transcriptome
   COLO829 Illumina RNA-seq SRR8615617 aligned with STAR 2.7.10b
   (`--chimOutType WithinBAM HardClip`, `min-MQ 30`, `markdup -r`, 145.7M mapped
   reads, 752k supplementary, 409k inter-chromosomal discordant pairs; separate
   culture from benchmark DNA).
2. **`PacBio2019_COLO829T_polished_representatives`** (`rna_polished`):
   `tests/data/colo829_polished/representatives.bam` (polished Iso-Seq
   representatives covering only 3 alignments on chr1 — NOT original reads;
   missing original COLO829T/BL Iso-Seq reads remain tracked in
   [#574](https://github.com/openvax/isovar/issues/574)).

| Funnel stage (`SRR8615617_full_STAR_cram`, Ensembl 115) | All 408 events | Baseline (78) | Novel 2026 (330) |
| --- | ---: | ---: | ---: |
| Total reconciled DNA events | 408 | 78 | 330 |
| Eligible rearrangement adjacencies (non-INS) | 240 | 78 | 162 |
| Sequence-resolved insertions (screened separately) | 168 | 0 | 168 |
| Exon-involved (Ensembl 115) | 75 | 40 | 35 |
| Bundled ORFdata ncORF coding-block overlap | 8 | 7 | 1 |
| Assessed in full STAR RNA | 238 | 78 | 160 |
| With local RNA reads (±1 kb around either breakend) | 196 | 64 | 132 |
| With candidate RNA paths (regional or event-linked) | 146 | 52 | 94 |
| Event-linked RNA candidate paths | 17 | 10 | 7 |
| Direct or event-compatible RNA junction support (>0 fragments) | 13 | 8 | 5 |
| Justified event-linked annotated-frame protein candidates | 5 | 3 | 2 |
| Event-linked exploratory / cryptic-splice ORF candidates | 9 | 6 | 3 |

In `PacBio2019_COLO829T_polished_representatives`, 0/240 eligible adjacencies
had local polished alignments because the committed fixture contains only 3
selected chr1 representatives.

## Highlighted novel 2026 & expanded RNA-supported events

| Event ID | Status | Class & Oriented Adjacency (GRCh38) | Sources & Evidence Classes | Genes / ncORFs | Full STAR RNA Outcome |
| --- | --- | --- | --- | --- | --- |
| `svinv_7bcc1c2bf81a9b17` | **Novel 2026** | `DUP chr13:59982892:right → chr13:59986269:left` | **7** (`dna_read` + `dna_assembly_filtered`: GigaDB Delly/nanomonsv/SAVANA/Severus + mminisv HiFi/ONT `l+s`) | **DIAPH3** (exon-involved) | `event_compatible_junction` (1 frag), 101-bp path, stop-terminated annotated-frame translation `MDPDFTYRKRLDLDLTQFVGNNTSN*` |
| `svinv_fa5cf55311905ed6` | **Novel 2026 (ONT -337 bp shift vs baseline)** | `BND chr15:41328760:right → chr15:41336313:left` | **7** (all ONT GigaDB + mminisv `l+s`/`l+g`; companion baseline/HiFi `svinv_cbf06b7404433edc` at `41329097`) | **NUSAP1 / OIP5 / OIP5-AS1** | `event_compatible_junction` (3 frags), 322-bp path, stop-terminated translation `KSLGLRANLRVMNLHLEKNQVVLSCAIS*` |
| `svinv_7f3e59215552158f` | **Novel 2026 (resolves `#575` SV25 partner)** | `INV chr9:28031838:right → chr9:28059149:right` | **5** (`dna_read` + `dna_assembly_filtered` + `dna_pangenome_filtered`) | **LINGO2** | `event_compatible_junction` (9 frags), 3.37–3.52 kb paths, 52 exploratory/cryptic-splice ORFs (0 annotated-frame proteins) |
| `svinv_ef001df1a4ce23cd` | **Novel 2026** | `BND chr7:144241249:left → chr7:144393373:left` | **4** (`dna_assembly_filtered`: HiFi/ONT SAVANA + Severus `l+s`) | ARHGEF35-AS1 / NOBOX / OR2A1-AS1 | `event_compatible_junction` (1 frag), 0 annotated/exploratory ORFs |
| `svinv_26ebcc9c83d9d1b8` | **Novel 2026** | `BND chr7:144239442:right → chr7:144240113:right` | **3** (`dna_assembly_filtered`: HiFi/ONT `l+s`) | ARHGEF35-AS1 / OR2A1-AS1 | `event_compatible_junction` (1 frag), 0 annotated/exploratory ORFs |
| `svinv_0eaf6589c2157bc3` | **Novel 2026 (ncORF)** | `BND chr12:72273111 → chr3:25359111` | **5** (Severus `dna_read` + `dna_assembly_filtered` + `dna_pangenome_filtered`) | ncORF `c12norep124` | `regional_candidates_only` (no event-linked junction observed) |
| `svinv_7f50fa08cdd9e496` | Baseline (re-enabled by `#618`) | `BND chr10:7592410:right → chr18:9868620:right` | **11** (benchmark + read + assembly + pangenome) | **ITIH5 / RAB31** | `event_compatible_junction` (4 frags), 614–916 bp paths, stop-terminated annotated-frame translations |
| `svinv_d0c89e043c1ef467` | Baseline | `INV chr15:23586515:left → chr15:23747557:left` | **21** (benchmark + read + assembly + pangenome) | **MKRN3 / MAGEL2 / NDN** | `event_compatible_junction` (1 frag), 1,742 bp path, stop-terminated annotated-frame translations |

### Limitations and continuity with `#563` / `#574` / `#575`

- **RNA evidence does not establish translation or somatic causation:** every
  `event_compatible_junction` path retains `somatic_causation_proven = False`
  and must be checked against matched-normal RNA when original COLO829BL long
  reads become recoverable ([#574](https://github.com/openvax/isovar/issues/574)).
- **STAR `min-MQ 30` / `HardClip` sensitivity limit (`CNIH3` SV3):** baseline
  `CNIH3` SV3 (`svinv_7a971259475566f1`, `DEL chr1:224595102-224598323`, 22/22
  DNA sources) had 1,779/2,894 local reads and 21 chimeric bridge qnames in the
  MQ30/HardClip STAR CRAM (`regional_candidates_only`), whereas the unfiltered
  selected-site `SRR8615617` replay in [#563](https://github.com/openvax/isovar/issues/563)
  retains the 5 raw exact-window spots without a transferred CNIH3 coding frame.
- **Reproducibility:** run `examples/colo829_expanded_sv_audit_587.py` against
  the pinned GigaDB `102811` and Zenodo `21852833` call sets and an indexed
  GRCh38 COLO829 RNA alignment.
