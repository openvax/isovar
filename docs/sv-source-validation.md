# Validating SV source definitions

`isovar sv-source` checks the original structural-variant calls (VCF rows,
caller claims and PCR results) before any RNA analysis. Use it first when SV
calls come from several callers or sources. Inspect source rows before
interpreting their RNA support:

```bash
isovar sv-source --vcf original.vcf --sha256 SOURCE_SHA256 \
  --reference-name GRCh38 --profile standard --output source-report.json.gz
```

`isovar-sv-source` is the equivalent standalone entry point.
`read_sv_source` is the corresponding typed Python API. Each `SVSourceRecord`
retains the original row and line number, explicit PCR state, caller identifiers,
unverified coordinate claims, interpretation reasons and any resolved Varcode
adjacency. `sv_source_report` creates the same JSON returned by the CLI. States
are `resolved_adjacency`, `unresolved` and `invalid`. They describe the input
definition, not RNA coverage, translation or tumor specificity.

A **breakpoint position** locates a boundary on the reference. A **breakend**
also specifies which side of the boundary is retained. A **genomic adjacency**
specifies which two oriented DNA ends join, as defined in
[VCF 4.5 §5.4](https://samtools.github.io/hts-specs/VCFv4.5.pdf).
The **reconstruction target** is the input to an RNA search. Isovar can use
a single breakend when its partner is unknown. A splice junction joins RNA
segments and by itself cannot establish a genomic adjacency.
See [SV RNA reconstruction](sv-rna.md) for the evidence reported per path.

`pcr_validation` is true, false or null. Null means no recorded PCR result. The
source filename and number of callers never change that value. Supplied sample
genotypes remain intact, including a benchmark nomination with genotype `0/0`.
An absent insertion sequence or endpoint is not assigned zero RNA support.

## Explicit source profiles

The default `standard` profile applies strict VCF 4.5 parsing and never repairs
malformed or non-standard definitions. Format-level profiles must be selected
explicitly and remain independent of filenames, cell-line names, or specific
benchmark checksums.

| Profile | Format convention |
|---|---|
| `standard` | Strict VCF 4.5 breakend and symbolic interval interpretation. Unanchored consensus alleles and malformed `END` fields stay `unresolved` or `invalid`. |
| `embedded_bnd_end` | Interprets symbolic `ALT=<BND>` rows whose `INFO/END` stores a literal oriented VCF breakend allele, requiring `INFO/SVTYPE=BND` and matching `INFO/CHR2`, and records `literal_breakend_from_END` in `transformations`. |

Do not reconstruct missing endpoints as `POS + SVLEN`, and do not silently
re-anchor consensus `REF`/`ALT` alleles whose `POS` does not match the local
reference sequence. Caller-ID coordinate strings are retained separately under
`coordinate_claims` as unverified source metadata rather than promoted to
resolved endpoints.

## Annotation and RNA workflow

Source objects preserve their original contig spellings. Before predicting
annotation effects, use one resolver for the chosen annotation context:

```python
from pyensembl import EnsemblRelease
from varcode import ContigResolver
from isovar import read_sv_source

genome = EnsemblRelease(87)
resolver = ContigResolver(genome.contigs(), reference_name=genome.reference_name)
records = read_sv_source("original.vcf", sha256=source_digest,
                         reference_name="GRCh38", profile="standard")
for record in records:
    if record.variant is not None:
        annotation_variant = record.for_annotation(genome, resolver)
        effects = annotation_variant.effects()
```

Missing or ambiguous annotation contigs raise an explicit error. The original
source coordinates stay intact; aliases do not imply a liftover. Exact custom,
viral and decoy names are preserved during source parsing.

The COLO829 manifest preparer
uses this library interpretation and embeds it in each event's provenance. Its
resolved events enter the ordinary [SV RNA audit](sv-rna-audit.md); unresolved
rows retain explicit unassessed reasons. Source-specific interpretation does not
add a separate reconstruction or protein-inference path.

## Primary source conventions

- [VCF 4.5 specification](https://samtools.github.io/hts-specs/VCFv4.5.pdf):
  literal breakend orientation and symbolic interval fields.

## Shared manifest preparation

`prepare_sv_source_record(record, genome, resolver, annotation="Ensembl 87")`
returns a typed `PreparedSVSourceRecord`: reference transcript models, every
Varcode hypothesis, both orientations of each adjacency, gene names, nominal
IGV loci and explicit annotation limitations. It performs no RNA reconstruction.
Its `SVSourceView.to_dict(reference_name)` and `reference_payload()` methods emit
the existing audit schemas. Reuse the same annotation resolver for the inventory.

Models and search views retain the original source contigs, including exact
custom names. A missing annotation contig leaves that RNA nomination available,
with no Varcode prediction and an explicit limitation. In contrast, the direct
`record.for_annotation` method raises when the requested annotation adaptation
cannot be completed. Neither path silently identifies an unknown contig as
intergenic. The helper selects all transcripts of genes in a declared breakpoint
window; reference completeness and observed assembly coverage remain separate.

The general manifest preparer uses
this same helper for HCC1395 or another single source inventory. Supply a JSON
file with the audit schema's `files` and `sources` for the separate RNA libraries:

```bash
python reports/sv_sources/build_sv_manifest.py \
  --vcf original.vcf --sha256 SOURCE_SHA256 --reference-name GRCh38 \
  --profile standard --sample-id SAMPLE1 \
  --libraries libraries.json --ensembl-release 87 \
  --region-flank 10000 --output prepared-inventory
isovar sv-audit --manifest prepared-inventory/manifest.json --output-dir rna-audit
```

The library file paths are relative to `libraries.json`; output manifests pin
absolute resolved paths and file digests. The report script only selects source
files and budgets and serializes library results. It retains every source row,
including unsupported definitions, and never pools cultures or processed libraries.
