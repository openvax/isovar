# Isovar

Isovar reconstructs candidate mutant protein sequences from tumor RNA around
each somatic mutation. Given variant calls (VCF) and aligned tumor RNA-seq reads
(BAM), it assembles reads carrying each mutation into cDNA and translates that
cDNA in the reading frames of annotated transcripts.

The assembled sequence can include nearby variants and splice junctions
observed in the reads. Where
coverage runs out or no reading frame can be established, the result is shorter
or empty: Isovar never fills gaps with reference sequence.

In the OpenVax stack, [Varcode](https://github.com/openvax/varcode) predicts
transcript hypotheses and coding consequences, Isovar reconstructs RNA-supported
sequences and reconciles evidence, and
[Vaxrank](https://github.com/openvax/vaxrank) evaluates protein and peptide
candidates. See [library responsibilities](library-responsibilities.md).

## Install

Isovar requires Python 3.11 or later. Install Isovar and the
[PyEnsembl](https://github.com/openvax/pyensembl) annotation release that
matches your alignments:

```sh
pip install isovar
```

The B16 melanoma example below uses release 102 (mouse GRCm38). For
human GRCh37 alignments, install e.g. `pyensembl install --release 75 --species human`;
see [choosing the reference annotation](reference-annotation.md) to select
another release or supply your own GTF.

## Quick start

Try the B16 mouse melanoma example with mouse Ensembl release 102. From
the repository root, use the three files in
[tests/data/b16.f10](https://github.com/openvax/isovar/tree/master/tests/data/b16.f10).
If you installed with pip, run these commands in an empty directory to get
the VCF, coordinate-sorted BAM and its index.

```sh
pyensembl install --release 102 --species mouse
mkdir -p tests/data/b16.f10
for file in b16.vcf b16.combined.sorted.bam b16.combined.sorted.bam.bai; do
    curl -fL "https://raw.githubusercontent.com/openvax/isovar/v2.40.0/tests/data/b16.f10/$file" -o "tests/data/b16.f10/$file"
done
```

```python
from isovar import run_isovar, isovar_results_to_dataframe

isovar_results = run_isovar(
    variants="tests/data/b16.f10/b16.vcf",
    alignment_file="tests/data/b16.f10/b16.combined.sorted.bam",
)
df = isovar_results_to_dataframe(isovar_results)
for result in isovar_results:
    protein = result.top_protein_sequence
    print(result.variant.contig, result.num_alt_fragments,
          protein.amino_acids if protein is not None else "-")
```

The columns below show chromosome, distinct fragments supporting the
alternate allele and the highest-ranked RNA-derived protein sequence.

```text
13 53 PCYVSASEIKFDSQEDLWTKFILARGGEEGGIRTEDFF
4 0 -
9 15 GIEDKITKMKVTMVAWDRHDNTVIHAVNNMTLKVWNSYTGQLIHVLMGH
X 21 FDVERAAKAAVNKLQGHSAPVLDVIVNCDESLLASSDASGMVIVWRREQ
```

The Klf6 insertion on chromosome 13 yields a frameshift protein. The variant
on chromosome 4 has no alternate fragments and `top_protein_sequence` is
`None`. It stays in the table with `passes_all_filters` set to `False`.
Match results by variant identity because loading a VCF can change row order.

See [reading and filtering results](results.md) for the full table and filter
definitions. RNA evidence supports transcription. It cannot establish protein
expression.

## Command line

```sh
isovar run \
    --vcf somatic-variants.vcf \
    --bam rnaseq.bam \
    --output isovar-results.csv
```

For a VCF with small variants, the CSV has the same result rows as the
Python DataFrame. Use [the command guide](command-line.md) to choose an
output or [look up an option](cli-reference.md) for a specific command.

## Follow a variant through the pipeline

Isovar collects reads at a locus, identifies the alternate allele, assembles
overlapping sequences into cDNA and finds compatible transcript reading frames.
It translates those sequences, ranks the proteins, then flags results that
fail the filters. When the protein is missing, inspect the stages in order
using the same input files and read settings.

| Question | Command | What to check |
|---|---|---|
| Are there usable reads? | `isovar allele-reads` | Contig names, mapping quality and missing base qualities |
| Do they carry the variant? | `isovar allele-counts` | Compare alternate reads with distinct supporting fragments |
| Is there enough overlap? | `isovar variant-sequences` | Coverage across the assembled sequence, including flanks |
| Can the cDNA be translated? | `isovar translations` | Reference annotation, matching prefix and transcript mismatches |
| Did another protein rank higher? | `isovar protein-sequences --max-protein-sequences-per-variant 0` | Compare all candidates and their support |
| Why did a row fail? | `isovar run` | Inspect each `filter:` column and `passes_all_filters` |

`run_isovar`, `isovar run` and `isovar protein-sequences` accept mixed VCFs
with small variants, [supported symbolic structural variants and breakends](sv-rna.md).
Small-variant results come first, followed by resolved structural events.
`isovar evidence-report` covers small variants only. For a fusion called
by another tool, use [`isovar fusion-rna`](fusion.md).

Without a variant list, use [`isovar isoforms reconstruct`](antigen-isoforms.md)
for selected genes or [`isovar viral-rna`](viral-sequences.md) for viral contigs.
For transcript abundance, use `isovar isoforms quantify` with short reads
or `isovar isoforms quantify-long-reads` with long-read evidence.
[`isovar cohort-report`](cohort-reports.md) replays analyses from a manifest.

## Choose a guide

| Task | Guide |
|---|---|
| Interpret result properties, table columns, and filters | [Reading and filtering results](results.md) |
| Run CLI commands and inspect output tables | [Command line](command-line.md) |
| Match `--genome`, Ensembl releases, or custom GTFs | [Choosing the reference annotation](reference-annotation.md) |
| Plan RNA-seq depth, library type, and read length | [Sequencing recommendations](sequencing-recommendations.md) |
| Control read collection, assembly, and protein context | [Collecting and counting RNA reads](read-collection.md), [Assembly and translation](assembly-and-translation.md), and [Protein context selection](protein-selection.md) |
| Phase variants in RNA or assess matched-normal evidence | [Phasing](phasing.md) and [Matched-normal evidence](matched-normal-evidence.md) |
| Export protein hypotheses, RNA proteomes, or baseline pairs | [Protein hypotheses](protein-hypotheses.md), [RNA Proteomes](rna-proteome.md), and [Patient-background peptide pairs](patient-background-pairs.md) |
| Reconstruct or audit structural variants and fusions | [SV RNA reconstruction](sv-rna.md), [Unified SV RNA audit](sv-rna-audit.md), and [Supplied fusion RNA](fusion.md) |
| Recover viral RNA, CTA isoforms, or cohort reports | [Viral sequence recovery](viral-sequences.md), [CTA and other antigen isoforms](antigen-isoforms.md), and [Reproducible RNA cohort reports](cohort-reports.md) |
| Plot mutation-evidence figures | [Mutation-evidence figures](visualization.md) |

## Start here

Read the [Isovar white paper](white-paper.md) for a high-level overview with
architecture diagrams and public-data benchmarks across antigen categories, or
see [library responsibilities](library-responsibilities.md) and
[internal design](internal-design.md) for how reads become protein sequences.
Project records and contributor guides:

- [Changelog](https://github.com/openvax/isovar/blob/master/CHANGELOG.md) and
  [Releasing](https://github.com/openvax/isovar/blob/master/RELEASING.md)
- [Documentation style](dev/documentation-style.md)
- [Tumor-RNA audit](https://github.com/openvax/isovar/blob/master/tests/data/osteosarc/SAMPLE_AUDIT.md)
  (sample-by-sample audit of six osteosarc loci)
- [WLOS_0001 canine TP53 example](https://github.com/openvax/isovar/blob/master/tests/data/wlos0001_tp53/README.md)
  (offline matched-normal tumor DNA call replayed against tumor RNA reads)
