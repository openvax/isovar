# Sid read-end regression records

The packaged Sid bundle contains four unchanged primary records selected from the
cached T1 BAM subsets below, under `read_ends/osteosarc.sam#<read-name>`.
Tests use `isovar.sid_data.export` to read them with their source headers.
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

## Replaying the terminal benchmark

From the checkout with Isovar installed, run the following commands.

```sh
python tests/data/read_ends/benchmark.py > /tmp/isovar-read-ends.tsv
diff -u tests/data/read_ends/benchmark.tsv /tmp/isovar-read-ends.tsv
```

The benchmark reads the first 4 MiB from each of four public files and
the PacBio v2 primer FASTA. A mismatched SHA-256 or short input fails
the replay. A missing BAM EOF warning is expected for each prefix.
Only complete records are used. No raw library is bundled or retained.
See [methods and comparator definitions](../../../docs/read-end-inference.md#independent-terminal-sequence-checks).

`truseq_pairs.tsv` contains the complete R1 and R2 sequences from the
four indicated SRR29091014 spots in the pinned prefixes. Spot 15 shows
read-through on both ends. The others reproduce all three false cuts.
The length column uses the independent exhaustive overlap calculation
in `benchmark.py`. The paired rows use that same selection criterion,
so they test consistency with the assumed overlap model.
