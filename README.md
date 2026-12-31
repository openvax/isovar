[![Tests](https://github.com/openvax/isovar/actions/workflows/tests.yml/badge.svg)](https://github.com/openvax/isovar/actions/workflows/tests.yml)
[![Coverage Status](https://coveralls.io/repos/openvax/isovar/badge.svg?branch=master&service=github)](https://coveralls.io/github/openvax/isovar?branch=master)
[![Docs](https://github.com/openvax/isovar/actions/workflows/docs.yml/badge.svg)](https://openvax.github.io/isovar/)
[![PyPI](https://img.shields.io/pypi/v/isovar.svg?maxAge=1000)](https://pypi.org/project/isovar/)

# Isovar

Isovar finds the mutant protein sequence that tumor RNA actually encodes around
each somatic mutation. Given variant calls (VCF) and aligned tumor RNA-seq reads
(BAM), it assembles the reads that carry each mutation into cDNA and translates
that cDNA in the reading frames of annotated transcripts.

The protein comes from the reads, not from the reference plus one edit, so it
can include nearby variants and splice junctions that the reads show. Where
coverage runs out or no reading frame can be established, the result is shorter
or empty: Isovar never fills gaps with reference sequence.

Isovar is one of three OpenVax libraries that share this work.
[Varcode](https://github.com/openvax/varcode) generates transcript hypotheses
and predicts coding consequences; Isovar reconstructs RNA-supported sequences
and reconciles the evidence; [Vaxrank](https://github.com/openvax/vaxrank)
evaluates protein and peptide candidates. See
[library responsibilities](https://openvax.github.io/isovar/library-responsibilities/).

## Install

```sh
pip install isovar
```

<a id="installation"></a>Isovar requires Python 3.11 or later. Reference annotation comes from
[PyEnsembl](https://github.com/openvax/pyensembl); install the Ensembl release
that matches your alignments before the first run, for example:

```sh
pyensembl install --release 75 --species human
```

To choose a specific release or use your own GTF, see
[choosing the reference annotation](https://openvax.github.io/isovar/reference-annotation/).
Figures and PDF reports are included in the standard installation.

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

<a id="reading-the-results"></a>
<a id="filtering-results"></a>

Each result holds the RNA evidence at one variant's locus and the proteins
assembled from it. Filters mark results but never remove them. See
[reading and filtering results](https://openvax.github.io/isovar/results/)
for every property, table column and filter option.

Isovar logs through the standard `logging` module under the `isovar` logger and
never configures logging itself; configure it in your application to see
progress.

## Command line

```sh
isovar run \
    --vcf somatic-variants.vcf \
    --bam rnaseq.bam \
    --output isovar-results.csv
```

The CSV has one row per variant, with the same columns as the DataFrame.
`isovar --help` lists the other commands: table exports, RNA hypotheses,
structural variants and fusions, viral and antigen-isoform evidence, proteomes,
reports and figures, and audits. The
[command-line guide](https://openvax.github.io/isovar/command-line/)
describes each one and its output. The [option reference](https://openvax.github.io/isovar/cli-reference/) lists flags by command.

### Shell tab completion

`isovar` supports shell tab completion for subcommands and flags via
`argcomplete`. Enable it once for every OpenVax command-line tool:

```sh
activate-global-python-argcomplete
```

Or enable it for `isovar` alone in your shell session or profile:

```sh
eval "$(register-python-argcomplete isovar)"
```

## Documentation

<a id="project-reports-and-test-data"></a>The [documentation site](https://openvax.github.io/isovar/)
lists every guide in reading order. Start with:

- [Reading and filtering results](https://openvax.github.io/isovar/results/)
- <a id="sequencing-recommendations"></a>[Choosing the reference annotation](https://openvax.github.io/isovar/reference-annotation/)
  and [sequencing recommendations](https://openvax.github.io/isovar/sequencing-recommendations/)
- [Collecting and counting RNA reads](https://openvax.github.io/isovar/read-collection/)
  and [protein context selection](https://openvax.github.io/isovar/protein-selection/)
- <a id="structural-variants-and-fusions"></a>`run_isovar` accepts mixed VCFs with supported symbolic SVs and breakends.
  For a nominated junction or a source inventory, see
  [`isovar sv-rna`](https://openvax.github.io/isovar/sv-rna/),
  [`isovar sv-audit`](https://openvax.github.io/isovar/sv-rna-audit/)
  or, for a fusion assembled by another tool,
  [`isovar fusion-rna`](https://openvax.github.io/isovar/fusion/)
- <a id="how-it-works"></a>[Internal design](https://openvax.github.io/isovar/internal-design/):
  how reads become proteins
- [Changelog](https://github.com/openvax/isovar/blob/master/CHANGELOG.md)

## Development

```sh
./develop.sh   # editable install with the selected Python
./lint.sh      # ruff
./test.sh      # pytest
./docs.sh      # mkdocs build --strict
```

`./test.sh` needs the Ensembl releases that
[`.github/scripts/install_ensembl_data.sh`](https://github.com/openvax/isovar/blob/master/.github/scripts/install_ensembl_data.sh)
installs (human 75, 87 and 95, mouse 102). See
[RELEASING.md](https://github.com/openvax/isovar/blob/master/RELEASING.md) for
version bumps and releases, and the
[documentation style guide](https://openvax.github.io/isovar/dev/documentation-style/)
when writing or updating docs.

The development installer uses `python` from the active environment. Set
`PYTHON=/path/to/python ./develop.sh` to select an interpreter explicitly;
additional arguments are passed to pip.

## Citation

<a id="citing-isovar"></a>Isovar is part of the OpenVax pipeline described in:

> Rubinsteyn, A., Kodysh, J., Hodes, I., et al.
> [Computational Pipeline for the PGV-001 Neoantigen Vaccine Trial.](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2017.01807/full)
> *Frontiers in Immunology* 8, 1807 (2018).

> Kodysh, J. & Rubinsteyn, A.
> [OpenVax: An Open-Source Computational Pipeline for Cancer Neoantigen Prediction.](https://link.springer.com/protocol/10.1007/978-1-0716-0327-7_10)
> *Methods Mol. Biol.* 2120, 147–160 (2020).

## License

Isovar is released under the [Apache License 2.0](https://github.com/openvax/isovar/blob/master/LICENSE).
