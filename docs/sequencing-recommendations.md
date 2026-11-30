# Sequencing recommendations

This page is for anyone planning or choosing RNA-seq data for Isovar: what
kind of library works best, what paired-end depth units mean, and how read
length and platform limit the protein it can reconstruct.

## Library preparation and depth units

Isovar works best with high-quality, poly-A-selected mRNA sequencing on a
low-error short-read platform (such as Illumina) or full-length long-read RNA
(PacBio Iso-Seq, Oxford Nanopore) when resolving distant phasing or structural
variants.

As a starting point for bulk tumor mRNA, aim for **at least 100 million
paired-end fragments (read pairs)** per library — which equals **200 million
individual mate reads** (100 million R1 + 100 million R2) before adapter
trimming, alignment, or duplicate filtering. Always confirm whether a
sequencing facility quotes **read pairs (fragments)** or **individual reads
(mates)**, because the two differ by a factor of two.

This figure is a practical planning target, not a universal recovery threshold.
Total library depth does not guarantee callable support at any individual
somatic variant. Recovery at a locus depends on:

- **Tumor purity and clonality**: normal-cell RNA dilutes mutant allele
  fraction.
- **Gene and isoform expression**: a lowly expressed gene can still have zero
  reads at 200 million pairs, whereas a highly expressed transcript can be
  recovered at far lower depth.
- **RNA integrity (RIN / DV200)** and library duplication rate: degraded or
  over-amplified libraries lose usable fragments before locus counting.

Keep four distinct depth quantities separate when auditing a run:

| Stage | Unit | What it measures |
|---|---|---|
| Requested sequencing yield | Read pairs (fragments) or individual mate reads | Raw FASTQ output before alignment |
| Mapped alignments | Primary / secondary BAM records | Aligned segments in the BAM; multi-mappers and duplicates can inflate record counts |
| Eligible fragments | Deduplicated template fragments | Distinct templates passing [read collection](read-collection.md) filters (MAPQ, duplicate, secondary, QC flags) |
| Callable locus support | `num_alt_fragments` / `num_alt_reads` | Fragments overlapping the nominated variant whose bases match the mutant allele (see [reading and filtering results](results.md)) |

## Read length and assembly limits

With short reads, read length bounds the recoverable protein. Assembly only uses
reads overlapping the variant, so 100 bp reads give at most 199 bp of sequence
around a somatic SNV, about 66 amino acids. Without assembly, one 100 bp read
determines at most 33.

Overlap assembly requires exact sequence matches, which suits short reads with
low error rates. Long reads (PacBio, Oxford Nanopore) often span the whole
context without assembly, but noisy reads may not join by exact overlap; SV
reconstruction (`isovar sv-rna`) uses noise-tolerant extension. Coverage
trimming assumes that read coverage falls off away from the variant, which reads
spanning splice junctions can violate.

See [read eligibility across platforms](read-processing-audit.md) for which
alignments Isovar uses from Illumina, ONT and PacBio data.
