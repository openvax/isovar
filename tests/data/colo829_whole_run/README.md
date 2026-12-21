# COLO829 full-run selected-site fixture

`SRR8615617.all_sites.grch38.bam` contains original read alignments retained
after the entire 115,269,780-spot (230,539,560-read) SRA run was decoded and
aligned to GRCh38. The filtering BED covers every SMaHT COLO829 SNV/indel
source locus and 500 bases around both benchmark SV ends. This 10 MB BAM is
indexed and sufficient to regenerate the atlas tables offline; it is not a
whole-genome RNA alignment and cannot be used to discover unlisted events.
The BAM contains 129,534 alignment records, of which 125,980 are primary.

The two VCFs are unmodified public SV benchmark files. Their exact source
links, methods, and SHA-256 values are in
[`reports/hcc1395_colo829/README.md`](../../../reports/hcc1395_colo829/README.md).

| File | SHA-256 |
|---|---|
| BAM | `cbe534d21f80b5ffab35a55c6edbd4cdddf80f1c8505ec9b8d2e4b36867b3f44` |
| BAM index | `fac75a006a0c7681ea39dffd05186930d308cc38849e3d1d32047c3bd95fd8f2` |
| SV v2 VCF | `8ad075bf43aa71d89c591396569e813959ada44a30f171982c2d299411290bac` |
| SV 2022 lifted VCF | `a8f38454367cf8837a7dba1d29c9bc338a8e62cadfee6d2489931f8105f0dcdc` |

See [`COLO829_ATLAS.md`](../../../reports/hcc1395_colo829/COLO829_ATLAS.md)
for the source accession, SRA archive checksum, tool versions, alignment
commands, evidence definitions, and culture limitations.

## Kinnex SV3 comparison

`SMAFI23EHXSO.sv3.bam` contains six original alignments in coordinate
order from the [SMaHT COLO829T FLNC BAM](https://smaht-open-data-public.s3.amazonaws.com/smaht-production/wfoutput/3963ee5d-8307-4a4a-ade9-6e0ac4594b9f/SMAFI23EHXSO.bam)
(source MD5 `bb188fb45d1b307f1378913a77b6928b`). From GRCh38 chr1
[224585102, 224608323), retain the four exact 319-base matches to the
selected-site Illumina reconstruction, the first nonmatching record
sharing an outer 100-base flank and the first record with the annotated
224734706–224739328 skip. The latter overlaps the query through another
skip. Both comparison records have annotated splices. The selected
subset tests counting and geometry. Full regional numbers are in the
[SV RNA guide](../../../docs/sv-rna.md#colo829-sv3).

`SMAFI23EHXSO.sv3-splice.bam` is a separate five-alignment replay from
the same source. Retain the four exact 319-base matches above plus
`m84046_240327_205511_s2/95753954/ccs/18098_20383` in coordinate order,
with unchanged header and records. This read crosses the GRCh38 chr1
224566264 to 224583163 splice. Its suffix matches the first 1,087 bases
of `m84046_240327_205511_s2/36836605/ccs/10627_16980`. These records
test a two-fragment sequence path and its absent coding anchor.
