# Isovar

Isovar finds the mutant protein sequence that tumor RNA actually encodes around
each somatic mutation. Given variant calls (VCF) and aligned tumor RNA-seq reads
(BAM), it assembles reads carrying each mutation into cDNA and translates that
cDNA in the reading frames of annotated transcripts.

The protein comes from the reads, not from the reference plus one edit, so it
can include nearby variants and splice junctions that the reads show. Where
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
pyensembl install --release 102 --species mouse
```

Release 102 (mouse GRCm38) matches the bundled B16 melanoma example below. For
human GRCh37 alignments, install e.g. `pyensembl install --release 75 --species human`;
see [choosing the reference annotation](reference-annotation.md) to select
another release or supply your own GTF.

## Quick start

Run `run_isovar` with a VCF and aligned RNA-seq BAM, then inspect each variant's
fragment support and reconstructed protein:

```python
from isovar import run_isovar, isovar_results_to_dataframe

isovar_results = run_isovar(
    variants="tests/data/b16.f10/b16.vcf",
    alignment_file="tests/data/b16.f10/b16.combined.sorted.bam",
)

for result in isovar_results:
    protein = result.top_protein_sequence
    if protein is not None:
        print(result.variant, result.num_alt_fragments, protein.amino_acids)

df = isovar_results_to_dataframe(isovar_results)
```

With the repository's B16 mouse melanoma test files, this prints:

```text
Variant(contig='9', start=82927102, ref='G', alt='T', reference_name='GRCm38') 15 GIEDKITKMKVTMVAWDRHDNTVIHAVNNMTLKVWNSYTGQLIHVLMGH
Variant(contig='X', start=8125624, ref='C', alt='A', reference_name='GRCm38') 21 FDVERAAKAAVNKLQGHSAPVLDVIVNCDESLLASSDASGMVIVWRREQ
```

How to read the output:

- `run_isovar` returns one `IsovarResult` per input variant, in input order.
- `num_alt_fragments` counts distinct sequenced fragments supporting the mutant
  allele; `top_protein_sequence` is the highest-ranked RNA-assembled protein,
  or `None` when no supporting reads or valid reading frame were established.
- The other two variants in `b16.vcf` have no supporting RNA fragments and
  `top_protein_sequence is None`. They remain in `isovar_results` and `df`,
  where filters mark them rather than removing them.
- Reconstructed RNA supports transcription of the allele, not protein
  expression. See [reading and filtering results](results.md) for every
  property, table column, and filter flag.

## Command line

```sh
isovar run \
    --vcf somatic-variants.vcf \
    --bam rnaseq.bam \
    --output isovar-results.csv
```

The CSV has one row per variant, matching `isovar_results_to_dataframe`. Run
`isovar --help` or see the [command-line guide](command-line.md) for all
subcommands (`sv-rna`, `sv-audit`, `fusion`, `viral`, `isoforms`, `plot`,
`evidence-report`, and `cohort`).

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

`run_isovar` accepts literal nucleotide alleles, including sequence-resolved
indels. Symbolic structural variants (`<DEL>`, `<DUP>`, etc.), breakends, and
`varcode.StructuralVariant` objects are rejected rather than treated as small
variants; use [SV RNA reconstruction](sv-rna.md),
[Unified SV RNA audit](sv-rna-audit.md), or
[Supplied fusion RNA](fusion.md) instead.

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
