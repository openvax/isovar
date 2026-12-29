# Sid read-end regression records

The packaged Sid bundle contains four unchanged primary records selected from the
cached T1 BAM subsets below, under `read_ends/osteosarc.sam#<read-name>`.
Tests use `tests.sid_data.export` to read them with their source headers.
Sequence, flags, CIGAR, qualities (including missing
QUAL), tags and read names are unchanged. These are not simulated adapter reads.

- ONT: `a81a7468-ebc9-440f-a8de-e5f6c6591852_0` and
  `231d999d-c208-47d7-9133-57b07ae7f5cf_0`. Their terminal clips are `CT` + 24 A's
  and 26 A's. The latter has five additional A bases inside the alignment: those
  must not be trimmed. Chemistry and biological full-length status are unknown.
  [Source BAM](https://sid-sijbrandij-osteosarc-dataset.s3.us-west-2.amazonaws.com/ONT/IPISRC044_ONT_upload/IPISRC044_ONT/processed/IPISRC044_T1_sclrs_ONT/IPISRC044_T1_sclrs_ONT/IPISRC044_T1_sclrs_ONT.tagged.bam)
- Illumina read 2: `A01231:888:HGH32DSXC:3:1373:1163:22889`, `5S105M41S`.
  The right clip contains the reported Illumina adapter motif; matching the
  TruSeq R2 trimming sequence requires one edit. This is a sequence-consistent
  adapter assignment, not proof of the preparation's kit identity.
  [Source BAM](https://sid-sijbrandij-osteosarc-dataset.s3.us-west-2.amazonaws.com/kamil/oncoanalyser/IPISRC044_T1_ucla/alignments/rna/IPISRC044_tumor_T1_ucla_rna.md.bam)
- PacBio `molecule/10052202`, RG `e4927d21`: a processed group-deduplicated
  transcript with absent QUAL. Retained as a negative/preservation test, not a
  validated adapter-positive or full-length transcript.
  [Source BAM](https://sid-sijbrandij-osteosarc-dataset.s3.us-west-2.amazonaws.com/pacbio/IPISRC044_T1_sclrs_live_pbmm2_mapped.bam)

See [#302](https://github.com/openvax/isovar/issues/302) for the investigation
and the broader platform-aware design. Regression tests require no network.

## Replaying the multi-kit terminal and internal-linker benchmark

From the checkout with Isovar installed, run the following commands.

```sh
python tests/data/read_ends/benchmark.py > /tmp/isovar-read-ends.tsv
diff -u tests/data/read_ends/benchmark.tsv /tmp/isovar-read-ends.tsv
```

The benchmark fetches checksum-pinned 4 MiB Range prefixes (via `datacache`)
and full primer FASTAs across seven public libraries covering Illumina TruSeq
(`SRR29091014`), Illumina Nextera XT (`SRR30246354`), Illumina KAPA HyperPrep
mRNA (`SRR40335151`), PacBio Kinnex v1 terminal primers (`DATA-Revio-UHRR`),
PacBio Kinnex v2 8-fold unsegmented HiFi internal MAS-8 linkers
(`DATA-Kinnex_v2-RevioSPRQNx-UHRR_SIRV_8fold`), ONT Kit14 barcoded cDNA
(`SQK-PCB114-24`, `ont-open-data/UHRR_HG002_2026.06`), and ONT direct RNA
(`SQK-RNA004`, `ont-open-data/UHRR_HG002_2026.06`). A mismatched SHA-256 or
short input fails the replay. A missing BAM EOF warning is expected for each
prefix; only complete records are used and no full raw library is bundled or
retained. See
[methods and comparator definitions](../../../docs/read-end-inference.md#independent-terminal-sequence-checks).

## Offline checksum-pinned truth panels

CI exercises compact, checksum-verified extracts of these public datasets with
zero network access:

- `truseq_pairs.tsv`: four SRR29091014 pairs (including spot 15 read-through
  and all three single-end false-cut cases protected by `mate_sequence`).
- `nextera_pairs.tsv`: 60 real paired-end 2x100 NovaSeq 6000 pairs from
  `SRR30246354` (`GSE274944`, Smart-seq2 + Illumina Nextera XT): 30 read-through
  positives and 30 long-insert negatives (including all 5 single-end false-cut
  edge cases from the 4 MiB prefix).
- `kapa_pairs.tsv`: 60 real paired-end 2x150 NovaSeq pairs from `SRR40335151`
  (`GSM9992497`, KAPA HyperPrep mRNA): 30 read-through positives and 30
  long-insert negatives (including the single-end false-cut edge case from the
  4 MiB prefix).
- `kinnex_v2_mas8.json.gz`: 20 real unsegmented 8-fold PacBio Revio SPRQ-Nx
  HiFi arrays (135 real internal MAS-8 joins, 155 independent Skera+Lima+Refine
  FLNC ground-truth segments) and the official `mas8_primers.fasta` sequences
  from `DATA-Kinnex_v2-RevioSPRQNx-UHRR_SIRV_8fold`.
- `ont_pcs114_hg002.bam`, `ont_pcb114_hg002.bam`, and `ont_rna004_hg002.bam`:
  60 primary HG002 alignments each (10 reads across 6 human chromosomes: `chr1`,
  `chr6`, `chr7`, `chr12`, `chr17`, `chr19`) from `ont-open-data/UHRR_HG002_2026.06`
  for `SQK-PCS114`, `SQK-PCB114-24` (barcode01), and `SQK-RNA004`, pinned in
  `regression.tsv` alongside the eight existing alignment subsets.
