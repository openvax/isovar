# Optional reported base-quality evidence

Isovar preserves reported per-base qualities from Illumina, ONT, PacBio and
unspecified inputs through RNA allele collection. Reconstruction uses the same
pipeline whether qualities are present or missing. There is no default base
quality threshold or platform-specific cutoff.

`BaseQualityPolicy` adds a separate assessment of the **observed focal allele**.
It does not filter reconstruction, alter raw support or rank protein hypotheses.
It does not score the whole ORF or estimate a cell's expression probability.

```python
from isovar import BaseQualityPolicy, export_protein_hypotheses

export = export_protein_hypotheses(
    results, sample_id="sample-T1", source="rna.bam",
    base_quality_policy=BaseQualityPolicy(min_base_quality=20),
)
```

The threshold here is an example, not a recommended cross-platform value.
`reconstruct_cell_groups` and `CellUmiAlleles.evidence` accept the same optional
policy. Omit it to retain the existing output structure.

The CLI offers the same assessment on allele counts and protein/cell exports:

```sh
isovar allele-counts --vcf variants.vcf --bam rna.bam \
    --min-base-quality 20 --output counts.csv

isovar protein-hypotheses --vcf variants.vcf --bam rna.bam \
    --sample-id sample-T1 --cell-reconstruction sample \
    --min-base-quality 20 --output hypotheses.json
```

## What the categories mean

| Category | Meaning |
| --- | --- |
| `passed` | Every assessed original base has a reported quality at least the requested threshold. |
| `failed` | At least one assessed original base has a reported quality below the threshold. |
| `unassessed` | Quality, an anchor or provenance is missing, without a known failure; or the source mate's allele differs from the merged allele. |

Q0 is a reported value. Missing QUAL, missing entries and BAM's 255 sentinel
are unknown. A partial observation containing both a known failure and a
missing score fails the threshold. Known scores are not filled in from MAPQ,
PacBio `rq`, other reads, or a platform name. Constant reported qualities are
preserved as reported; passing does not establish that they are calibrated.

For an insertion, the assessment uses the **actually inserted bases** in the
original CIGAR, including after repeat normalization shifts the logical allele
interval. For an empty allele (a deletion or reference support at an insertion),
only mapped flanking anchor qualities can be assessed. This is explicitly
labelled `mapped_flanking_anchor_quality_only`, not deletion confidence. An
absent anchor remains unknown; a nearby soft clip cannot replace it.

Overlapping mates keep separate footprints. The existing sequence consensus
still prefers the higher-quality base when mates disagree. An original mate
with a different focal allele is unassessed for the consensus allele; it never
borrows the winning mate's score. Alternative placements of a segment count once:
any known quality failure fails; otherwise every placement must pass to qualify.

## Outputs and counting

Protein-hypothesis and cell-reconstruction JSON add `base_quality_policy` at
the top level and `base_quality` beside raw RNA support. Its `passed`, `failed`
and `unassessed` entries contain RNA support records. Where raw support has an
evidence set, category evidence sets retain hashed, sample/source-scoped read
IDs. Legacy objects without original alignment provenance remain unassessed;
they never receive invented read identities.

Cell candidates and protein attribution also report per-category unique and
ambiguous cell IDs/counts under `base_quality`. These qualify original focal
allele observations already compatible with that candidate. A one-read cell
can appear even when pooled reconstruction needed several reads. Its observed
quality cannot establish the correctness of unobserved ORF bases or distinguish
candidates using only unassessed flanking differences.

Read categories partition the raw support within each record. A fragment, UMI
or cell can have reads in several categories, so those counts are **not
additive**. Raw unique/ambiguous attribution remains visible for cells with
missing quality. Raw protein-hypothesis TSV columns are unchanged; assessments
are in JSON.

Allele-count CSV adds `min_base_quality` and columns such as
`alt_base_quality_passed_reads`, `alt_base_quality_failed_fragments` and
`alt_base_quality_unassessed_reads`. With `--cell-umi-labels --sample-id ...`,
each category also has cell/UMI counts and label completeness fields. Without
the quality option, existing columns and streaming behavior are unchanged.

## Preserved evidence and validation

`AlleleRead.quality_scores` follows its retained sequence. Optional
`source_allele_qualities` contains immutable `AlleleQualityFootprint` records
with original SAM alignment identity, normalized allele, original and canonical
query intervals, original quality indices/scores and base-versus-anchor role.
Those indices always refer to original SAM SEQ/QUAL orientation, including
reverse alignments; they are not offsets into a trimmed or merged read.
`BaseQualityPolicy.assess(read)` exposes the per-source assessments.
Quality metadata does not change observation equality or default read tables.

Offline tests use independently recorded CIGAR/quality ledgers from public
Illumina/STAR, ONT/minimap2 and PacBio/minimap2 reads, including a real insertion
whose original Q35 would incorrectly become Q28 if canonical coordinates were
used. Tests also remove QUAL, compare unchanged alleles and reconstructed ORFs,
and verify sparse cell attribution, both strands, trimming, indels and mates.
Removing QUAL cannot preserve an existing quality-dependent mate conflict
resolution when the deciding evidence itself is removed.

The [SAM specification](https://samtools.github.io/hts-specs/SAMv1.pdf),
[PacBio BAM specification](https://github.com/PacificBiosciences/PacBioFileFormats/blob/13.0/BAM.rst#qual)
and [Dorado Q-score documentation](https://software-docs.nanoporetech.com/dorado/latest/basecaller/qscore/)
distinguish reported per-base qualities from alignment or aggregate read
quality.

## Opt-in reconstruction filtering and before/after comparison

When you explicitly want to evaluate how filtering low-quality focal-allele
observations changes reconstructed RNA and protein sequences—without modifying
default `run_isovar()` behavior or conflating missing QUAL or deletion anchors
with low base quality—use the separate `QualityFilter` contract:

```python
from isovar import QualityFilter, compare_quality_filter

qf = QualityFilter(
    min_base_quality=20,
    unknown_quality="keep",        # missing QUAL is unknown, not Q0
    deletion_anchors="keep",       # anchor Q != deletion posterior
    weight_mode="phred",           # 1 - 10**(-Q/10); calibrated_probability=False
    calibration_label="Illumina_STAR_example",
)
comparison = compare_quality_filter(results, qf)
```

Key guarantees of `QualityFilter`:

- **Assessment vs. filtering stay separate:** `BaseQualityPolicy` remains
  strictly assessment-only (`reconstruction_filtered=False`), whereas
  `QualityFilter` sets `reconstruction_filtered=True` and outputs complete
  before/after protein sequences alongside untouched raw integer counts.
- **Missing QUAL is never coerced to Q0:** under default
  `unknown_quality="keep"`, reads without QUAL (or with BAM sentinel 255)
  are retained and counted under `unweighted_unknown_or_anchor_reads` rather
  than silently scored as Q0 or dropped; set `unknown_quality="drop"` to
  exclude them explicitly.
- **Deletion-anchor semantics are preserved:** under default
  `deletion_anchors="keep"`, empty-allele observations (deletions or reference
  support at insertions) are never dropped on flanking anchor Phred scores and
  never receive a deletion posterior weight.
- **No claim of calibrated cross-platform probability:** `weight_mode="phred"`
  records `calibrated_probability=False` and carries explicit
  `calibration_limits` noting that Illumina, ONT, and PacBio Q-scores are not
  interchangeably calibrated probabilities. Automatic calibration against
  validated controls remains tracked separately in
  [#411](https://github.com/openvax/isovar/issues/411).

## Flank quality trimming and cross-platform tail effects

During cDNA assembly, `ProteinSequenceCreator` applies outward flank quality
trimming (`min_flank_base_quality=10` by default, `trim_low_quality_flanks()`
in `isovar/allele_read_helpers.py`) before consensus assembly. Walking outward
from the variant locus and stopping before the first flanking base with Phred
score below `min_flank_base_quality` prevents Illumina Q2–Q9 read-end decay and
ONT cDNA error bursts from fracturing consensus support
([#825](https://github.com/openvax/isovar/pull/825)). The variant allele itself
is never trimmed, and reads without reported `quality_scores` are returned
unchanged.

Four modality-agnostic safeguards
([#834](https://github.com/openvax/isovar/issues/834) and unified terminal/column
trimming) ensure default Q10 trimming keeps its gains on Illumina and ONT cDNA
without truncating native ONT direct-RNA, modified-base RNA004 sites,
homopolymer-adjacent windows, or Illumina `Q=2` B-tail loci:

### 1. Native ONT direct-RNA interior pore-context oscillations

Unlike Illumina terminal decay, native ONT direct-RNA reads (for example,
HCC1395 `SRR23456709`) contain frequent isolated Q5–Q9 pore-context dips every
10–25 bases across valid coding sequence, immediately recovering back above Q10.
Stopping at the first Q<10 base amputates the usable flank to 10–21 bases
(shorter than a single 8–9 aa peptide) and manufactures high-count short stumps
that win `balanced` selection over full-length consensus windows.

Several simpler heuristics were evaluated across Illumina, ONT Kit14 cDNA,
SEQC2 ONT cDNA, and native ONT direct-RNA benchmarks and rejected because they
broke other platforms:

- **Sliding-window or consecutive-run trimming:** requiring 2–5 consecutive
  low-Q bases or a low window mean failed to remove isolated Q2–Q7 errors in
  Q35 Illumina reads (`EPHB4`), collapsed `NTF3` (49 to 20 aa), and still
  truncated direct-RNA `OSTC` (5–16 aa).
- **Consensus-corroborated base retention:** preserving low-Q bases matched by
  a high-Q majority still left noisy reads trimmed into short 10–16 aa stumps
  (40–71 fragments) that outcompeted 20–25 aa full-length sequences under the
  0.85 support-retention budget.
- **Fixed median-Q cutoff:** disabling trimming below a fixed locus median Q
  would misclassify 4-bin NovaSeq Illumina runs (whose Q25 plateau sits close
  to ONT cDNA) and ties behavior to uncalibrated Phred scales.

Instead, `trim_low_quality_flanks()` counts distinct interior low-Q runs within
±75 bases of the variant that recover outward back to at least
`min_flank_base_quality`. Monotonic read-end decay never recovers outward and
contributes zero interior dips. When at least half of quality-bearing reads at
a locus have 7 or more interior dips (roughly one pore-context dip every ~21
bases across the coding window), outward single-base trimming is skipped for
that locus:

| Dataset and chemistry | Median interior dips (±75 bp) | Reads with ≥7 dips | Trimming behavior |
| --- | --- | --- | --- |
| Illumina (`COLO829 NAXD`, `EPHB4`, `SF3B1`) | 0 | 0–1% | Trims normally (full 49 aa) |
| Sid ONT Kit14 cDNA (44 osteosarc loci, `NTF3`) | 0–2 | 0% | Trims normally |
| SEQC2 ONT cDNA (`HCC1395 PRDX5`, `SRR23456710`) | 6 | 46% | Trims normally (33 → 36 aa) |
| Native ONT direct-RNA (`SRR23456709` `OSTC`, `PRDX5`, `C8orf76`) | 8–13 | 67–100% | Skips single-base trim (recovers 25 aa, 20 aa, 25 aa) |

### 2. Dangling post-indel homopolymer tails poisoning reference alignment

On ONT cDNA, low-Q bases frequently follow a 1–2 base homopolymer CIGAR indel
(for example, Sid ONT `H1_2-chr6-26055824`, where 0/48 reads are oscillating).
Slicing strictly at the low-Q base can leave a 1–12 base post-indel block whose
nucleotide characters match clean consensus reads while disagreeing in genomic
`reference_blocks`. When those reads merge into the same candidate sequence,
`aligned_reference_prefix()` detects conflicting genomic placements and returns
`None`, collapsing the surviving window (for example, `H1_2` 36 → 24 aa, `BTD`
49 → 37 aa, `SMC5` 49 → 46 aa, `ZNF764` 49 → 44 aa).

Whenever a flank is trimmed at a low-Q base, `_trim_back_dangling_indel()`
pulls the trimmed edge back past any trailing short non-intron CIGAR indel
block (block length at most 12 bases and reference gap below 20 bases).
Annotated exon–exon splice junctions (reference gap at least 20 bases) are
never pulled back.

### 3. Terminal low-Q B-tails covering the variant allele

On Illumina HiSeq RNA-seq (for example, `COLO829 EPHB4 p.P346L` in
`SRR8615617`), 3'-end Read Segment Quality Control Indicator (`Q=2` B-tail)
runs can begin *upstream* of the variant and extend across both the variant
allele and the entire 3' suffix. Returning those reads completely untrimmed
leaves scattered `Q=2` tail errors attached: they match short 6-aa stubs
(inflating `best_support` in `balanced` mode) while disagreeing with the
clean 49-aa consensus, truncating `EPHB4` 3 aa short of the Biognosys MS
peptide `LLESGGREDLTY`.

`trim_low_quality_flanks()` runs Mott/BWA inward terminal quality trimming from
both read ends (`argmax Σ(T - q)`) to distinguish reads whose focal variant
allele sits inside a dead terminal tail from reads with an isolated low-Q
allele flanked by high-Q sequence. For isolated low-Q alleles, flanks trim
outward normally. For terminal-tail-consumed alleles, when clean
variant-spanning reads exist at the locus, those dead-tail reads are excluded
from cDNA consensus assembly (never laundered into consensus support and never
allowed to veto full-length windows)—recovering full 49-aa `EPHB4` (`57` clean
fragments, `LLESGGREDLTY`) and full 49-aa `SF3B1` (`387` clean fragments) while
leaving all-low-Q loci and raw `ReadEvidence.alt_reads` counts untouched.

### 4. Systematic site-specific modified-base low-Q columns

Newer higher-Q direct-RNA chemistries (such as Dorado RNA004 SUP) raise
baseline quality above Q15–Q20 while still producing isolated Q5–Q9 dips at
specific modified ribonucleotides (m6A, pseudouridine) — fewer than 7 dips per
±75 bp window. `_systematic_low_quality_columns()` identifies aligned genomic
coordinates where at least 3 independent fragments cover the site, at least 50%
show `Q < min_flank_base_quality` at that exact coordinate, and at least 90%
agree on the same base. Outward flank trimming steps over those reproducible
modified-base columns while continuing to trim stochastic single-read errors.

### Remaining edge cases and future considerations

The four safeguards above cover current Illumina, PacBio, ONT cDNA, and
RNA002/RNA004 direct-RNA datasets, while leaving several edge cases worth
monitoring as chemistries evolve:

- **Very low-depth or short-flank direct-RNA loci:** loci with only 1–2 reads,
  or reads ending within 30–40 bases of the variant, have a smaller window in
  which to accumulate 7 interior dips; normalizing dip density by observed
  window length may be needed if short-clipped direct-RNA reads become common.
- **Mixed-chemistry pooled libraries:** when Illumina and ONT direct-RNA reads
  are pooled into a single locus via `SampleGroup`, the 50% oscillation gate
  evaluates the pooled read set together; evaluating oscillation per read group
  or library would keep each chemistry's trimming behavior independent.
- **Soft-clip rescued complex-variant flanks:** under `soft_clip_policy="screened"`,
  rescued soft-clipped indel tails retain their reported base qualities, so
  terminal low-Q bases inside rescued clips still interact with
  `min_flank_base_quality` if a caller lowers clip-end quality around long
  insertions.
- **Alternative calibration policies:** callers running strictly native
  direct-RNA cohorts who want deterministic, zero-heuristic behavior can always
  pass `ProteinSequenceCreator(min_flank_base_quality=0)` explicitly.
