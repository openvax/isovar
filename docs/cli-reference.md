# Options by command

Use the [command guide](command-line.md) to pick an output. The pages below
are generated from each command's parser when the site builds. For an
installed release, run `isovar run --help` or replace `run` with a command
such as `isoforms reconstruct`. The same flag can have different defaults
across commands.

## Which settings belong together?

| Setting | How Isovar resolves it |
|---|---|
| Sample identity | For `run`, supply `--sample-id` once for a single or explicitly pooled sample. A manifest or separate-sample mode supplies its own IDs. |
| CRAM reference | Use `--cram-reference` to specify the decoding FASTA. Commands with `--genome-fasta` can use it as a fallback. `--normal-cram-reference` needs `--normal-bam`. |
| Whole-library counts | Declare a complete library with `--library-cpm`. See [counting methods and denominator choice](results.md#counts-per-million-for-one-library). |
| Read ends | `--read-end-profile auto` or a profile file enables annotation. Use `--infer-read-ends` on its own for annotation without a profile. |
| Protein length | `--protein-context-peptide-length 25` requests 49 residues unless `--protein-sequence-length` overrides the target. |
| Isoforms and viral RNA | `--max-error-rate 0` keeps exact differences. Use `auto` for calibration or a positive rate below 0.5 for explicit tolerance. The allele support and fraction gates apply to polishing. |
| Protein hypothesis export | TSV is compact by default. Use full JSON for cell reconstruction. `--cell-groups` implies group mode. |

## Map CLI options to Python

For a pipeline run, set read policy on `ReadCollector` and reconstruction
parameters on `ProteinSequenceCreator`. Pass those objects to `run_isovar`.
The [support filter table](results.md#filtering-results) maps result flags to
`filter_thresholds` keys.

| Command-line setting | Python setting | Unit or effect |
|---|---|---|
| `--min-mapping-quality` | `ReadCollector.min_mapping_quality` | Minimum alignment MAPQ |
| `--require-base-qualities` | `use_reads_without_base_qualities=False` | Discard reads lacking quality scores |
| `--no-merge-overlapping-fragments` | `merge_overlapping_fragments=False` | Keep overlapping mates as separate reads |
| `--min-flank-base-quality` | `min_flank_base_quality` | Phred cutoff when extending flanks |
| `--min-variant-sequence-coverage` | `min_variant_sequence_coverage` | Minimum per-base support during reconstruction |
| `--disable-variant-sequence-assembly` | `variant_sequence_assembly=False` | Use individual read sequences |
| `--max-reference-transcript-mismatches` | `max_transcript_mismatches` | Mismatch budget for frame matching |
| `--min-transcript-prefix-length` | `min_transcript_prefix_length` | Required upstream matching sequence in nucleotides |
| `--max-protein-sequences-per-variant` | `max_protein_sequences_per_variant` | Ranked candidate limit, with zero retaining all |
| `--max-error-rate auto` | `max_error_rate="auto"` | Per-read-group calibration for isoform or viral reconstruction |

See [read collection](read-collection.md), [assembly and translation](assembly-and-translation.md)
and [protein selection](protein-selection.md) for worked Python examples.
