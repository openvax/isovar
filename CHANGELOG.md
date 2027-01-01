# Changelog

## 2.47.1

- Preserve `rna_fetch_skip_reason` in full and compact protein hypotheses,
  their tables and replayable RNA candidates. Skipped candidates report
  `rna_fetch_skipped` with no measured allele support (#1162).
- Require a boolean for `skip_non_coding_bam_fetch` in the Python helper
  and run configuration. Strings such as `"false"` now raise `TypeError` (#1163).

## 2.47.0

- Honor requested BAM and CRAM decompression threads in worker processes.
  Each handle uses its pool's CPU share at most, with a minimum of one.
  The default remains one thread. `auto` requests up to four (#1151).
- Add `--skip-non-coding-bam-fetch` and optional gene-level TPM filtering in
  Python. Skipped rows retain DNA annotation and report
  `rna_fetch_skip_reason`. Their read counts do not measure coverage (#1152).
- Start independent structural variants alongside local batches. Deep
  long-read searches can now explore fewer regional seeds and extenders.
  Check `long_read_segment_limit` and `regional_seed_base_limit` in the
  search limitations when comparing results across versions (#1153).

## 2.41.0

- Generate a searchable reference for every CLI workflow. Correct the B16
  example and the mixed structural variant input guide (#1134, #1135, #1142).
- Remove unused SV settings from `evidence-report`. Use the same CRAM reference
  for direct and cached `variant-rna-paths` reads (#1136, #1137).
- Resolve one sample ID for pooled exports, support `--sample-id` with
  `--library-cpm`, and reject conflicting or ineffective sample and counting
  options before processing (#1138, #1139).
- Infer group reconstruction from `--cell-groups` and allow the viral and
  antigen isoform commands to infer a single sample from complete read group
  metadata. Use the GTF provider and unambiguous GENCODE release when
  available. Unidentified providers are recorded as `unknown` (#1141).

## 2.34.8

- Implement `__getstate__` / `__setstate__` on `AlignmentContigCache` in `isovar.contig_resolution` so a `ReadCollector` whose contig cache was populated by a `pysam.AlignmentHeader` remains picklable for `iter_nomination_reconstructions(..., num_workers > 1)` instead of falling back to `num_workers=1` (#999).

## 2.34.7

- Fix `changed_reference_interval` in `isovar.evidence_report` and `assess_variant_nc_orfs` in `isovar.ncorf_catalog` to accept already-trimmed `varcode.Variant` insertions and deletions symmetrically with VCF-padded indels (#975).
- Fix `VariantReadAssessment.to_dict()` in `isovar.variant_read_assessment` to preserve candidate `frame_state` and `frame_transcript_ids` links when `filter_to_consensus_alignment()` filters outlier reads into a new `VariantSequence` (#976).
- Fix `reference_completion_hypotheses` in `isovar.reference_completion` to anchor 3' completion on `len(obs_suffix)` rather than untrimmed `len(ref_suffix)`, preserve non-AUG start translation semantics when observed RNA spans the start codon, and bound `observed_aa_interval` by observed cDNA codons when `obs_aa` is length-capped (#978).
- Add `reference_codon_offset` in `isovar.variant_orf` and fix `isovar.protein_reference_comparison` and `isovar.protein_differences` to slice reference cDNA with the reference codon offset rather than the observed offset, preventing garbled reference frames and false frameshifts on 5' UTR indels (#981).
- Fix `sample_results_to_dataframe` in `isovar.sample_manifest` to retain dynamic `filter:*`, `sv_*`, and per-sample record columns instead of silently dropping them (#982).
- Fix parallel `num_workers > 1` Phase-1 coding transcript lookup in `isovar.main`, `isovar.reference_context_helpers`, `isovar.protein_sequence_creator`, and `isovar.effect_prediction` to resolve precomputed coding transcript IDs directly and honor custom `dna_annotation` / `dna_annotation_options.annotator` identically to serial execution (#984).

## 2.34.6

- Fix `_from_fusion` observation uniqueness validation in `isovar.rna_candidates` to include `mate_number` (matching `isovar.fusion`), preventing crashes on paired-end fusions where both mates overlap the fusion (#979).
- Fix `_from_sv_native` departure-to-junction matching in `isovar.rna_candidates` to check full `query_interval` membership (and open-ended clip range when `right is None`) rather than intersecting with the 2-element endpoint list (#980).
- Fix `match_nominations_to_path` in `isovar.transcript_path_evidence` to match SNVs, MNVs, pure insertions, deletions, and delins accurately against observed path sequences and genomic coordinates on both strands (#983).
- Fix `sv_rna_dense._support` and `SvSupportStream` to pass `deletion=` when rebuilding `DEL` SV junctions (preserving `splice_ambiguous_event_junction` consistency) and to admit and witness unspliced `regional_retained_intron` reads across complete-input `direct_support` and `full_interval_support` (#985).

## 2.34.5

- Require `orfdata>=0.81.0,<1` (TIS terminology, separate annotation/prediction/evidence labeling, reporting-only experimental TITER default, and `ReferenceORF` deprecation; `openvax/orfdata#268`, `#270`, `#273`, `#274`).
- Decouple `isovar.uorf_catalog` (`UORFCatalog`, `UORFRecord`, `UORFPeptide`, `load_uorf_catalog`) from `orfdata`'s deprecated `UORF*` compatibility aliases by backing them directly on canonical `orfdata.ORFCatalog`, `ORFRecord`, `PeptideEvidence`, and `load_catalog`, eliminating `orfdata 1.0.0` deprecation warnings.
- Adopt consistent translation initiation site (TIS) terminology and document/verify `orfdata 0.81.0`'s reporting-only experimental TITER behavior (`SiteScore.affects_selection=False` preserving baseline leading TIS while recording `experimental_model_conflict:...` vs opt-in `affects_selection=True`) across `isovar.rna_initiation`, `docs/sv-rna-audit.md`, and tests; update stale `ReferenceORF` / `ProteomeEntry` / `isovar uorf-evidence` references.

## 2.34.4

- Parallelize breakpoint-window SV RNA reconstruction (`iter_nomination_reconstructions`, `run_nomination_junctions`, `run_sv_variants`, `iter_nomination_proteins`, `sv_protein_sequences_generator`, and `run_isovar`) across a persistent `spawn` `ProcessPoolExecutor` with one BAM/CRAM handle per worker, LPT-priority per-nomination dynamic work-stealing, deterministic index restoration, `local_evidence` identity preservation, Linux worker memory budgeting, and clean picklability fallback (#972).
- Implement `VariantNomination.__reduce__` so `MappingProxyType` `vcf_info` roundtrips cleanly across worker processes (#972).

## 2.34.3

- Forward locus-level `events[*]["allele_support"]` read and fragment counts (`overlapping_reads`, `alt_reads`, `ref_reads`, `other_reads`, `overlapping_fragments`, `alt_fragments`, `ref_fragments`, `other_fragments`) into `RNACandidate.rna_support.extra` inside `_from_protein_hypotheses` via `locus_allele_support_counts` so `build_live_candidate_set`, `candidates_from_result`, and saved `hypotheses.json` / `candidates.json` preserve full locus-level RNA count parity with live `IsovarResult` objects (#967).

## 2.34.2

- Replace O(N^4) quadruple-nested loop in `isovar.alignment_score.alignment_score` with an exact O(N^2) maximal-diagonal overlap algorithm (with exact substring fast path, branch-and-bound early exit, and NumPy `uint8` vectorization for longer ASCII sequences), fixing multi-hour single-core hangs during `IsovarResult.to_record()` on long SV/fusion protein sequences (#968).

## 2.34.1

- Cache per-path transcript compatibility in `annotate_reads_with_transcript_compatibility` and use O(1) `len(read)` plus early block bounds pruning in `_local_path` instead of allocating full 3 kb `read.sequence` strings (#922).
- Deduplicate per-window `(reference_start, cigarstring)` CIGAR decoding in `ReadCollector` (sharing canonical `reference_blocks` tuples across identical placements) and short-circuit repeated tuple identities in `VariantSequence.aligned_positions` (#922).
- Convert `array('B')` base qualities to shared immutable `bytes` once per fetched alignment in `ReadCollector`, binary-search `_query_pos_from_blocks` on long multi-block CIGARs, skip indel left-alignment for equal-length SNVs in `_compact_locus_read_from_pysam_aligned_segment`, add a single-base SNV fast path in `AlleleQualityFootprint`, and scan `"N" in sequence` once in `AlleleRead.from_locus_read` (#922).
- Require `pyensembl>=2.48.0,<3` (single-pass chunked GTF metadata streaming and FASTA cold-start speedup, `openvax/pyensembl#593`) and `varcode>=15.21.1,<16` (strict symbolic `END <= POS` validation, `openvax/varcode#989`).

## 2.34.0

- Replace static whole-contig worker chunking and serial post-pool steps in `run_isovar` with a persistent `ProcessPoolExecutor` (`initializer=` reusing open BAM/CRAM handles and ncORF catalog per worker), dynamic locality-preserving work-stealing batches (`partition_variant_batches`, LPT-ordered by `.bai` contig mapped-read counts via `alignment_contig_mapped_counts`), and in-pool parallel germline read collection and phasing effect refinement (#922).
- Add `FragmentAlleleIndex` in `isovar/phasing.py` and wire it into `annotate_phased_variants` and `IsovarReadPhasing` (avoiding per-read single-key constraint dicts in `phasing_support`) so each variant is indexed once and only shared fragments are intersected per pair, matching `allele_fragment_table` bit-for-bit (#922).
- Forward precomputed coding transcript IDs to worker processes when `precomputed_dna_effects` (`dna_annotation`, `output_varcode_effects`, or `retain_varcode_effects=True`) is supplied so `num_workers > 1` matches serial behavior even with `germline_overlap="keep"`.

## 2.33.0

- Optimize long-read RNA collection, quality trimming, alignment partitioning, and germline discovery hot paths (#922):
  - Pre-filter intronic-skip reads via C `AlignedSegment.get_overlap` before CIGAR/sequence decoding in `ReadCollector._collect_windowed_variant_batch` and extract `query_sequence`/`query_qualities` once per alignment instead of twice.
  - Convert pysam `array('B')` qualities directly via `.tobytes()` in `AlleleRead.quality_scores`, reuse untrimmed `reference_blocks` and binary-search splice junctions in `AlleleRead.from_locus_read`, and avoid duplicating full read concatenation inside `AlleleRead.__hash__`.
  - Accelerate `trim_low_quality_flanks` and `_systematic_low_quality_columns` using raw `bytes` + NumPy `uint8` SIMD scans and block binary search instead of per-base Python loops and full-read coordinate dictionaries.
  - Add conflict-free fast paths in `partition_read_alignments`, `split_reads_into_ref_alt_other`, and single-end `merge_overlapping_locus_reads`, plus early block bounds pruning in `VariantSequence.aligned_positions`.
  - Deduplicate placement CIGAR parsing and add `discover_covered_germline_variants` + `allowed_query_names_by_variant` windowed filtering for `germline_read_evidence`.

## 2.32.6

- Move `isovar/sid_data.py` out of the installed `isovar` package to checkout-only `tests/sid_data.py`, update all test, example, fixture-builder, and CI callers (including the GitHub Actions osteosarc cache key and `python -m tests.sid_data check`), and verify built wheels exclude `sid_data.py` and fixture-only changes leave `cohort.reconstruction_identity()` and `file_identity.software_identity()` unchanged (#943).

## 2.32.5

- Retire test-only `_top_phased_effect_for_variant` (`isovar/effect_prediction.py`) and unused `ProteinComparisonFlowable` (`isovar/evidence_pdf.py`), migrating unresolved cis-haplotype checks onto live `refine_predicted_effects_with_phasing` and protein-comparison validation onto live `evidence_report` functions (#944).

## 2.32.4

- Remove 13 unused import-time `parser = make_parser()` singletons across `isovar/cli/isovar_*.py` and remove monkeypatch-only `= None` module globals in `isovar/cli/{main_args,rna_args,reference_context_args,isovar_sv_rna,isovar_plot,validation}.py`, keeping lazy local imports and preserving all public parser factories (#942).

## 2.32.3

- Add shared `resolve_assembly_route` (`isovar.variant_read_assessment`) used by both `isovar.cohort` and `isovar evidence-report` so exported `assembly_route` provenance accurately distinguishes `overlap_assembly`, `direct_read_contexts_disabled`, `direct_read_contexts_high_depth`, and `not_assessed` for canonical variants and ncORF branches (#940).

## 2.32.2

- Make `isovar allele-counts` validate and apply `--min-base-quality` and forward `--cram-reference` consistently across direct BAM, `--sample-manifest`, `--rna-multiple-samples`, and `--rna-combine-alignment-files` modes while preserving explicit per-library manifest CRAM references (#926).
- Reject repeated `--bam` options on every single-library CLI command with exit status 2 instead of silently keeping the last file, replacing runtime argparse `action.__class__` mutation with an explicit `BamPathAction(allow_multiple=...)` while preserving `enable_multi_bam_args` compatibility for `isovar run`, `isovar allele-counts`, and Vaxrank (#936).

## 2.32.1

- Restore genuinely independent exhaustive differential tests for read-support trimming, adaptive contexts, conflict-free and conflicting-segment index paths, and the real-read osteosarcoma expansion corpus with execution assertions and a discrepancy self-test, then remove the unused `_variant_sequences_with_shared_read_support` wrapper and `_FlankIndex` / `flank_index_class` test aliases (#938).

## 2.32.0

- Add unified transcript-path evidence linking (`isovar.transcript_path_evidence`: `ObservedTranscriptPath`, `ScopedRNAObservation`, `DNAHypothesisLink`, `LinkedProductConsequence`, `TranscriptPathRecord`, `match_nominations_to_path`, `reconcile_observed_path_hypotheses`, `assess_path_consequence_with_varcode`, `link_fusion_to_nominations`, `observed_path_from_varcode_product`, `attach_transcript_paths`) and persist validated `transcript_paths` through live and saved `RNACandidateSet` exports (#948).
- Separate path structure from sample/library-scoped RNA observations (distinguishing junction vs assembled-sequence support, zero vs missing counts, and uncovered gaps vs reference-completed sequence), competitively classify covered regions as `supported`, `contradicted`, `indistinguishable`, `no_coverage`, or `unexamined` in order- and duplicate-invariant form, delegate protein consequences to `varcode.path_consequence.transcript_consequence` while keeping frame-unresolved paths for review, and document all four OpenVax library roles (`Varcode`, `Isovar`, `Topiary`, `Vaxrank`) in `docs/library-responsibilities.md` (#948).

## 2.31.0

- Add reusable live-run configuration (`IsovarRunConfig`, `IsovarLiveExport`, `build_live_candidate_set`, `write_live_exports`, `run_isovar_with_exports`) and shared CLI flags (`add_live_export_args`, `run_config_from_args`, `--output-rna-candidates`, `--sample-id`, `--source`) on `isovar run` so standalone CLI and embedded downstream callers write one replayable `RNACandidateSet` alongside the variant table from the same execution (#947).
- Preserve effective retention policy, run settings, catalog identity, library IDs, representative vs alternative rank distinction, amino-acid-changing ncORF disposition, and explicit zero-protein/no-support/SV unresolved records in replayable live-run exports without altering hypothesis ranking (#947).

## 2.30.0

- Adopt Varcode 15.16.0's shared pre-selection DNA annotation options (`--extra-orfs`, `--output-effects-json`, `--skip-errors`) and `varcode.annotate_variants` / `DNAAnnotation` writer across the Python API (`DNAAnnotationOptions`, `annotate_input_dna_effects`, `annotate_phase_refined_dna_effects`, `catalog_comparison_summary`, `run_isovar_with_dna_effects`, `run_isovar(..., dna_annotation_options=..., dna_annotation=..., output_varcode_effects=..., output_phase_refined_effects=..., retain_varcode_effects=...)`) and `isovar run` CLI (#946).
- Preserve original pre-phasing DNA effects (`IsovarResult.dna_predicted_effect`, `original_dna_predicted_effect`, `predicted_effect_stage`) separately from RNA-phase-refined effects, reuse the same annotation options during phase refinement, report explicit differences between Varcode's DNA `extra_orfs` catalog and Isovar's RNA `nc_orf_catalog`, and require `varcode>=15.16.0` (#946).

## 2.29.3

- Validate supplied `sample_id` and `source` labels against all recorded scopes (including `IsovarResult.sample_id`, attached SV views, attached ncORF assessments, and library counts) before merging or writing an `RNACandidateSet`, infer consistent recorded scopes when omitted, and forward `sample_id`/`source` from `reconstruct_candidates` into `run_isovar` (#931, #954).
- Enforce order-independent provenance merging in `RNACandidateSet.merge`: reject conflicting non-empty `species`, `reference_name`, `isovar_version`, and single-valued metadata fields while taking deterministic unions of `declared_builds`, `ensembl_releases`, `model_reference_contexts`, and `selected_contigs` (#932).
- Require every non-null `rna_support.evidence_set_id` to resolve in `evidence_sets` across `RNACandidateSet.__post_init__`, `RNACandidateSet.from_dict`, and `rna_proteome` conversion while continuing to accept counts-only exports where `evidence_set_id` is `None` (#933).

## 2.29.2

- Reject pooling the same physical alignment file or open handle twice under different library IDs across `SampleGroup` and `PooledAlignmentFiles`, catching repeated handles, two handles to one file, symlinks, hardlinks, and mixed path/handle aliases while keeping independent BAMs sharing read names supported (#929).
- Validate technical-library reference compatibility order-independently across all pairs of non-empty BAM/CRAM headers in `validate_compatible_references`, catching contig-length conflicts regardless of input order (#928).
- Normalize nested JSON, flat JSON, CSV, and TSV sample manifests through one validated row pipeline grouped by `sample_id` before deriving implicit `library_id` stems per sample, keeping IDs stable across formats and unrelated sample additions while reporting sample/row context on malformed entries (#941).

## 2.29.1

- Preserve metadata-bearing `VariantCollection` (VCF record `ID` and `INFO`) and `GermlineContext` objects across `run_isovar_samples`, `sample_allele_counts_to_dataframe`, and manifest-based CLI runs instead of flattening them into tuples (#924).
- Materialize one-shot iterators passed as `variants`, `sv_variants`, `germline_variants`, `transcript_id_whitelist`, or `filter_flags` once at the `run_isovar_samples` boundary so every sample receives identical inputs regardless of sample order (#927).

## 2.29.0

- Expose RNA reconstruction defaults and reusable CLI options for downstream callers. Use Varcode’s public germline defaults and support --nc-orf-catalog on live runs.

## 2.28.2

- Enforce `SampleManifest` / `SampleGroup` / `PooledAlignmentFiles` sample and library identity authority in `run_isovar`, `run_isovar_samples`, and `sample_results_to_dataframe`: reject conflicting `sample_id` or `library_ids`, reject bare strings passed as `library_ids`, prevent reusing one `VariantLibraryCounts` across multiple independent samples, validate `library_counts.sample_id`, and share row-matched denominator/RPM/FPM export across `isovar_results_to_dataframe` and `sample_results_to_dataframe` (#934).
- Validate `VariantLibraryCounts` invariants once in `__post_init__` (and without silent `int()`/`float()` coercion in `from_dict`) so negative, boolean, or non-integer denominators are rejected consistently while preserving `0` as a valid count with unavailable rates across scalar and DataFrame APIs (#935).
- Forward `--sample-id` in `run_isovar_from_parsed_args` before resolving `--normal-bam` and `--normal-cram-reference` `{sample_id}` templates so `isovar protein-hypotheses` (and `isovar patient-background-pairs`) selects the requested sample's matched normal rather than falling back to `"sample"` (#937).

## 2.28.1

- Prevent `isovar run`, `isovar allele-counts`, and `isovar protein-hypotheses` from overwriting alignment files, CRAM references, sidecar alignment/VCF/FASTA indexes, or expanded `--normal-bam` / `--normal-cram-reference` files referenced directly or through `--sample-manifest`, catching direct paths, symlinks, and hardlinks (#923).
- Route `isovar rna-candidates` (and `isovar rna-proteome`) through shared file-identity checks in `isovar.cli.validation.check_outputs` so exports, derived TSVs, and `--output-fasta` cannot overwrite `--input`, `--bam`, `--cram-reference`, or hardlinked output pairs (#930).
- Separate explicit output attribute names (`output_attrs`) from literal/derived output paths in `check_outputs` so rerunning `isovar evidence-report` or `isovar antigen-report` with existing `--output-tsv` or `--output-json` sidecars succeeds while retaining input/symlink/hardlink safeguards (#939).

## 2.28.0

- Introduce `VariantNomination` and `nominate_variants` (`isovar.variant_nomination`) as one immutable internal representation for variants of any size (SNVs, MNVs, short indels, bounded and long literal indels, symbolic structural variants, breakends, `SVSourceRecord` entries, and SV VCF paths), eliminating duplicate VCF ID/INFO extraction and ad-hoc small-variant vs SV partitioning across `run_isovar` and CLI entrypoints.
- Move `SVTranslation` and `SVReferenceContext` into `isovar.translation` alongside `Translation`, add a shared `reading_frame_keys` property on `Translation`, and extract unmapped-read rescue target/path construction into `isovar.rescue_paths`.
- Slim `isovar.sv_integration` into a focused orchestration bridge over `VariantNomination` with public non-private functions (`reconstruct_nomination`, `run_nomination_junctions`, `iter_nomination_proteins`, `limit_sv_proteins`, `group_and_rank_sv_proteins`, `reconstruct_literal_sv_allele`).

## 2.27.0

- Screen terminal soft clips before default SV reconstruction. Poly(A/T) clips alone could create insertion support and spurious protein extensions. Preserve aligned sequence and report screened clips per SV view (#920).
- Pass screened soft-clip admission explicitly via `include_screened_soft_clips` on `reconstruct_sv_rna`, `SvObservationStore`, and `build_segment_observations` rather than shallow-copying or mutating `ReadCollector`; keep `parameters["read_collection"]` round-trippable through `ReadCollector.from_dict`. Clean up `sv_integration` contig resolution and remove shallow-copy/post-init mutation patterns across SV, CPX, and CLI modules.
- Use `ClipReference.three_prime_end(read, strand="+")` to check an RNA endpoint for internal priming even after tail trimming. Report intronic location, A-rich genomic context, and visible tail evidence separately (#838, #920).

## 2.26.2

- Use the SAMtools library bundled with pysam for independent Sid BAM recounts.
  The test extra requires Osteosarc 0.15.18 so CI can extract reads and verify
  witnesses without a separate SAMtools installation.

## 2.26.1

- Import `SourceRNA` from `orfdata.rna` and `viral_orfs` / `viral_references` from `orfdata.viral` in `isovar.viral_coding` and its tests, eliminating `DeprecationWarning` noise under `orfdata 0.78+` while remaining compatible with earlier `orfdata` releases.

## 2.23.0

- Follow observed RNA across skipped exons, inserted sequence, cryptic exons and split partners with Varcode 15.10's ordered boundaries. Share the search budget across models and keep direct fragment support separate from overlap assembly. Preserve completed paths when extension reaches the deadline (#902, #905).
- Compare observed paths with Varcode predictions, paired baselines and supplied normal products in `reconcile_sv_rna_hypotheses`. Retain ambiguous placements and missing normal coverage. Local and structural protein reports now share Varcode's origin-aware peptide comparison (#903).

## 2.22.0

- Recover deletion junctions across pooled tumor RNA libraries, including literal and symbolic deletions longer than 1,000 bases. Keep library identities distinct and share search limits across the pool (#900).
- Count exact deletion alleles in matched-normal RNA with a separate indexed boundary query. Leave counts unavailable when a search stops early or the reference cannot be resolved (#900).
- Require Varcode 15.9 or later in the 15.x series to reuse normalized literal coordinates without rescanning megabase alleles.

## 2.21.0

- Recover junction translations for large literal indels in `run` and `protein-sequences`. Precise symbolic deletions can also use local assembly. Deletions over 1,000 bases go directly to breakpoint windows. Preserve the original allele and count each result once (#897).
- Trim shared sequence at both ends of literal SV inventory alleles and keep the remaining replacement bases (#897).
- Preserve the splice ambiguity of exact forward skips supported only by CIGAR `N` in deletion searches, including unannotated sites (#899).

## 2.20.1

- Preserve SV splice overlap lengths, read names, compatible transcripts and exact-window assessments once per oriented junction in `RNACandidateSet.sv_path_rows`. These survive export, replay and merging without changing RNA support (#894).

## 2.20.0

- Compare RNA and focal-reference AUG contexts on the same observed background. Report predictions in `run`, `protein-hypotheses` and `rna-candidates`, and use them only to break ranking ties. Supplied ORF models also report separate DNA predictions using Varcode 15.8 or later.
- Write `rna-candidates` directly to a CSV or TSV file without generating an exchange file.

## 2.19.0

- Score exploratory SV AUGs with ORFdata and order the deduplicated ORF export by RNA support, start tier and predicted initiation efficiency. Keep unscored and conflicting starts, original candidate IDs and reconstruction limits (#563).

## 2.9.1

- Include matched-normal RNA counts and coverage status in `isovar protein-hypotheses` tables when `--normal-bam` is supplied (#851).

## 2.9.0

- Report optional matched-normal RNA counts from a separate BAM or CRAM for small variants in `isovar run` and the Python API (#851, item 4).

## 1.107.1

- Add ``ty`` static type checking (``[tool.ty]`` in ``pyproject.toml``) to
  ``./lint.sh`` and CI (``.github/workflows/tests.yml``), and resolve all type
  diagnostics across ``isovar/`` (explicit kwargs, container/return type
  annotations, ``None`` narrowing, and ``Generator`` annotations on
  ``@contextmanager`` functions).

## 1.107.0

Fixes #650.

- Reuse declared library reference contexts and persistent original-RNA indexes
  across compatible cohort and antigen task families:
  - Added ``canonical_reference_name`` and ``resolve_declared_reference_context``
    in ``isovar.contig_resolution`` so declared source reference contexts
    (``source.reference_name`` / ``source.provenance.assembly``) are reconciled
    strictly across ``isoforms``, ``viral``, and ``variant_rna_paths`` without
    assuming ``GRCh38`` for undeclared custom viral alignments.
  - Added optional ``reference_name`` to ``reconstruct_viral_sequences`` and
    ``--assembly`` to ``isovar viral-rna``, enabling assembly-dependent
    BAM/FASTA aliases (including GRCh37 accession aliases and mitochondrial
    separation) and shared ``--library-cache`` reuse across viral and isoform
    workflows.
  - Routed ``isovar.cohort`` library preparation through ``prepare_rna_library``
    with source SHA-256 verification and eligibility-based index sharing, and
    added ``library_cache_dir`` to ``run_cohort`` (``--library-cache`` /
    ``--library-cache-dir`` on ``isovar cohort-report``), forwarded to nested
    ``sv_audits`` tasks.
  - Tightened ``original_library_context`` reference-context validation so an
    untyped (``None``) index cannot silently satisfy an assembly-specific
    (e.g. ``GRCh37``) task.

## 1.106.0

- Raise dependency bounds in ``requirements.txt`` to ``orfdata>=0.63.4,<1``
  (picks up ``openvax/orfdata#230`` so ``ORFRecord.bind()`` and
  ``extra_orfs()`` work natively on versioned PyEnsembl genomes) and
  ``varcode>=14.1.0,<15`` (unblocking ``varcode 14.1.0``).
- Enable bundled ``orfdata`` human GRCh38 ncORF/uORF screening by default
  (with clean opt-out and automatic graceful skip on non-GRCh38 / non-human
  genomes):
  - Added ``isovar.ncorf_catalog`` (``resolve_nc_orf_catalog`` and
    ``assess_variant_nc_orfs``) with process-cached coding-block indexing.
  - Added ``nc_orf_catalog="bundled"`` to ``run_isovar(...)`` and
    ``IsovarResult.nc_orf_result`` / ``IsovarResult.nc_orf_protein_candidates``
    (preserving backward compatibility with ``sorted_protein_sequences``,
    ``to_record()``, and ``vaxrank``).
  - Defaulted ``isovar evidence-report`` (with ``--no-nc-orf-catalog`` opt-out)
    and ``isovar.cohort.run_small_variant_source`` (with ``nc_orf_catalog=None``
    / ``False`` opt-out) to the bundled ``orfdata`` catalog on matching GRCh38
    genomes.

## 1.105.0

Fixes #768.

- Accept optional ``germline_variants``, ``co_somatic_variants`` (iterables,
  ``VariantCollection``, or VCF paths), and ``known_variants`` on
  ``isovar.reconstruct_variant_orfs`` (#768, unblocking ``openvax/vaxrank#1012``).
- Record JSON-serializable phasing provenance on each reconstructed ORF
  candidate (``observed_edits``, ``phased_germline_variants``,
  ``phased_co_somatic_variants``, ``unexplained_edit_count``) and in top-level
  ``phasing_context``.
- Forward cohort ``KnownVariants`` into ``reconstruct_variant_orfs`` from
  ``isovar.cohort``.

## 1.104.1

Fixes #770.

- Anchor RNA-to-predicted-protein alignment using the variant's genomic coding
  codon index alongside Varcode's 3'-shifted ``aa_mutation_start_offset`` in
  both ``IsovarResult._trimmed_predicted_protein_pairs`` and
  ``isovar.full_protein_verification``, fixing false mismatches on homopolymer
  frameshifts such as COLO829 ``MT-ND5 p.N30fs`` (#770).
- Add end-to-end mitochondrial VCF (`chrM` 16,569-bp rCRS) + `chrM` BAM
  regression tests covering COLO829 ``MT-ND5 p.N30fs`` and HCC1395
  ``MT-ND6 p.A142V``.

## 1.104.0

Fixes #762 and #759.

- Stamp explicit ``evidence["protein_completeness"]`` (``"start_to_stop"``,
  ``"partial_end"``, ``"partial_start"``, ``"partial_both"``, or ``"unknown"``)
  in ``IsovarMutantTranscript.mutant_transcript()`` via new public helpers
  ``isovar.translation_helpers.starts_at_annotated_start_codon`` and
  ``translation_protein_completeness`` (#762).
- Add ``isovar.full_protein_verification`` (exported as
  ``verify_full_protein_against_rna_contexts`` and
  ``phased_full_protein_hypotheses``) so full-protein MS builders deduplicate
  cis co-somatic MNVs (``PTBP3``, ``KATNA1``, ``FKTN``), apply RNA-phased cis
  germline edits (``PRC1``), and reject unphased full-protein candidates when a
  longer observed RNA translation contradicts them rather than promoting via a
  truncated short snippet (#759).

## 1.103.1

Fixes #766.

- Preserve `varcode.VariantCollection` metadata (including `GT=1/1` homozygous
  genotypes from `--germline-vcf` or pre-loaded germline collections) when
  constructing `GermlineContext.from_variants(...)` inside `run_isovar` (#766).
- Support Varcode 14's unified `EffectCandidate.outcomes` alongside Varcode 13's
  `RealizedEffectCandidate` in `isovar.effect_prediction.effect_protein_comparisons`.

## 1.103.0

Fixes #763.

- Add unified per-interval provenance for differences from reference in protein
  sequences (`isovar/protein_differences.py`: `ProteinDifference`,
  `ProteinDifferenceSummary`, `protein_differences_from_translation`,
  `protein_difference_from_junction`, `summarize_protein_differences`, and
  `format_protein_differences`):
  - Classifies every altered interval by canonical cause (`somatic`,
    `co_somatic`, `germline`, `splicing`, `structural_variant`, `unexplained`)
    and interaction (`none`, `same_codon`, `frameshift_x_variant`,
    `splice_x_variant`, plus window-level `cis_haplotype`).
  - Fixes silent omission of same-codon multi-origin interactions (e.g. `PTBP3`
    `CCT>TTT`), in-frame deletions (`alt_bases == ""`), frameshift tails,
    frameshift-rescue blocks, and downstream variants inside shifted frames.
- Surface `protein_differences` / `difference_summary` additively in
  `export_protein_hypotheses` (`reference_comparison` and hypothesis records,
  preserved into ORFdata `Proteome`), `protein_report_record()`, and flat
  `IsovarResult.to_record()` columns (`top_protein_difference_causes`,
  `top_protein_difference_interactions`, `top_protein_differences`).

## 1.102.0

Fixes #760.

- Refine `IsovarResult.predicted_effect` after `annotate_phased_variants` using
  Varcode's `MolecularPhaseResolver(IsovarReadPhasing(results))` for phased
  co-somatic clusters and germline-phased loci (`refine_predicted_effects_with_phasing`):
  - Cis MNVs (`PTBP3 p.P43F`, `KATNA1 p.P241L`, `FKTN p.D225K`), multi-codon cis
    haplotypes, and frameshift-rescuing indel pairs resolve to their joint
    haplotype effect on each constituent result.
  - Cis/trans germline ambiguity collapses to the RNA-proven patient phase,
    restoring unique `trimmed_predicted_mutant_protein_sequence` and
    `trimmed_reference_protein_sequence` windows.
  - Variants with no phasing evidence pay no extra re-annotation cost.
- Anchor `IsovarResult._trimmed_predicted_protein_pairs` to `self.variant`'s own
  residue coordinate inside multi-variant haplotype effects so downstream
  constituent variants align with zero spurious mismatches.

## 1.101.0

Fixes #758. Relates to #759.

- Forward `GermlineContext` to `predicted_effects_for_variant` and
  `top_varcode_effect` (via a new optional `germline=None` parameter), and pass
  `GermlineContext.from_variants(germline_variants)` inside `run_isovar` when
  matched germline variants are supplied so cis-germline outcomes are included
  in `predicted_effect` and matched by
  `protein_sequence_matches_predicted_mutation_effect` (#758).
- Add regression tests covering COLO829 `PRC1` cis-germline matching (#758) and
  cis-phased multi-nucleotide codon translation and patient-baseline reversion
  across COLO829 `PTBP3`, COLO829 `KATNA1`, and HCC1395 `FKTN` (#759).

## 1.100.1

- Expand regression coverage and documentation for
  `IsovarResult.predicted_mutant_protein_interval` across Varcode coding,
  frameshift, truncation, stop-loss, start-loss, silent, intronic, `None`,
  and germline-indel `RealizedEffectCandidate` outcomes (#81).

## 1.100.0

- Harden and scale single-library CPM counting (`VariantLibraryCounts`):
  replace random-order SQLite upserts with a bounded-memory two-tier
  hash-partitioned counter, add `--scratch-dir` and `--library-cache` reuse
  (`VariantLibraryCounts.from_rna_library`) to `isovar run`, export
  `VariantLibraryCounts` at top-level `isovar`, reject partially labelled
  `@RG SM`, multi-library `@RG LB`, whitespace-padded sample IDs, and
  instance-overridden eligibility filters, and support unindexed alignments in
  `VariantLibraryCounts.from_alignment`.

## 1.99.0

- Add optional single-library CPM columns to the ordinary variant export.
  Count eligible sequenced segments and templates separately and record the
  sample, alignment source, read groups, policy and denominators (#112).

## 1.98.1

- Expose the full mutant protein interval when the retained DNA predictions
  agree on sequence and placement. Preserve the local RNA interval separately
  for ambiguous splice and start-loss predictions (#81).

## 1.98.0

Fixes #84.

- Add `ExcludedReferenceContext`,
  `ReferenceSequenceKey.from_variant_and_transcript_with_reason`,
  `ReferenceCodingSequenceKey.from_variant_and_transcript_with_reason`, and
  `reference_contexts_and_exclusions_for_variant` to expose structured
  per-transcript exclusion diagnostics (distinguishing
  `spans_splice_junction`, `reference_sequence_mismatch`,
  `no_exonic_reference_bases`, `variant_before_or_in_start_codon`, and
  `variant_in_three_prime_utr`) while preserving source coordinates and
  reference provenance.
- Document how to inspect excluded reference contexts in
  `docs/reference-annotation.md`.

## 1.97.7

- Add the Isovar white paper (`docs/white-paper.md`) covering Isovar's
  scientific purpose, Mermaid architecture and mechanism diagrams across the
  small-variant and unified RNA-path engines, evidence-unit and confounder
  safeguards, and verified public-data benchmarks across somatic SNVs/indels,
  cross-species calls, structural variants and fusions, viral RNA, CTA
  isoforms, and non-canonical/mitochondrial ORFs.
- Enable Mermaid diagram rendering via `pymdownx.superfences` in `mkdocs.yml`
  and link the white paper from `docs/README.md`.

## 1.97.6

Fixes #120 and #88.

- Clarify paired-end sequencing depth units (read pairs/fragments vs individual
  mate reads, with 100M pairs = 200M mates) and separate sequencing yield,
  mapped alignments, eligible fragments, and callable locus support in
  `docs/sequencing-recommendations.md` (#120).
- Clarify raw allele/protein support counts versus normalized abundance
  (RPKM/FPKM/TPM, Salmon isoform quantification, and local feature counts) in
  `docs/results.md`, and document BAM/annotation compatibility verification and
  the warning against transcriptome-coordinate BAMs in
  `docs/reference-annotation.md` (#88).

## 1.97.5

Fixes #579.

- Migrate independent sequence translation, reverse-complement, and proteome
  FASTA checks in `examples/` (`check_sid_sv_pilot.py`,
  `check_sid_coding_windows.py`, `check_sid_sv_recovery.py`,
  `screen_sid_non_snv_orfs.py`, `screen_sid_orf_candidates.py`) and
  `tests/test_antigen_isoforms.py` from Biopython to Biotite (`biotite>=1.0,<3`),
  with explicit NCBI standard/mitochondrial genetic codes, partial-codon
  handling, stop retention/truncation, and IUPAC ambiguity handling.
- Add `biotite>=1.0,<3` to `requirements.txt` and remove the misleading
  `isovar[data]` Biopython extra from `pyproject.toml`.

## 1.97.4

Fixes #668 (usability improvements across `calibrate-phasing`, `isoforms`, and `viral-rna`).

- `isovar calibrate-phasing`: check control BAM SHA-256 content hashes against
  the target BAM in addition to resolved paths so copies of the target BAM
  cannot pass as independent controls.
- `isovar isoforms`:
  - Include gene, transcript, status, length, and fragment-support metadata in
    `transcripts.fa` and `proteins.fa` headers, omit unobserved reference models
    from `transcripts.fa` by default (`include_unobserved=False`), and add
    `--min-protein-length` (default 8) and `--min-protein-fragments` (default 1)
    FASTA export filters while preserving all models in `isoforms.json`.
  - Compact all-zero per-base `coverage` arrays to `[]` for unobserved
    reference models (`sequence_status == "not_observed"`).
  - Reject obvious GRCh37/GRCh38 primary chromosome length conflicts against
    `--assembly`, infer `--annotation-name` (`Ensembl` vs `GENCODE`) from GTF
    headers when omitted, warn when `--sample-id` differs from BAM `@RG SM`,
    and log run summaries and truncation warnings.
- `isovar viral-rna`:
  - Suggest `--alignment-reference custom` (and `--contig`) when default GDC
    reference/contig validation fails.
  - Exclude tiny coding fragments below `--min-protein-length` (default 8 aa)
    from `proteins.fa` while keeping them in `viral.json`, include `length` and
    `supporting_fragments` in `proteins.fa` headers, warn on `--sample-id` vs
    BAM `@RG SM` mismatch, and log summaries for empty or truncated runs.

## 1.97.2

- Adopt the mhctools documentation style (`#432`):
  - Updated `mkdocs.yml` to the quiet Material white/blue palette with system
    fonts (`font: false`), added `docs/stylesheets/docs.css`, enabled
    `search.suggest`, and added `workflow_dispatch` and read-only default
    permissions to `.github/workflows/docs.yml`.
  - Replaced the sidebar-duplicating index in `docs/README.md` with a concise
    entry page covering installation, a B16 VCF/BAM-to-protein quick start with
    support and empty-result interpretation, CLI usage, and a compact guide
    table.
  - Added `docs/dev/documentation-style.md` and linked contributor documentation
    conventions from `AGENTS.md` and `README.md`, cleaned bold inline code in
    `docs/fusion.md` and `docs/sv-rna.md`, included `docs/**/*.css` in
    `MANIFEST.in`, and expanded `tests/test_docs.py` to check nested docs pages.

## 1.97.0

- Adopt `varcode>=13.0.2,<14` (#741):
  - Extend `hypotheses_from_varcode(effects, *, sequence_provider=None)` in
    `isovar/sv_rna_reconciliation.py` to retain `EffectCandidate` metadata
    (`mechanisms`, `phase`, `uncertainty`) and `MutantTranscript` junction and
    open-template metadata (`is_complete`, `novel_junctions`, `back_junctions`,
    `wildtype_junctions`, `mate_region`, `exit_frame`), plus optional
    pre-mRNA `template_sequence` materialization via
    `MutantTranscript.template_sequence(sequence_provider)` without overwriting
    spliced `sequence=None`.
  - Update candidate provenance assertions in `tests/test_splice_outcome_filter.py`
    and `tests/test_mutant_transcript_source.py` for `varcode>=13.0.2`'s default
    `"dna"` `EffectCandidate` output, and add unit tests covering novel/back
    junctions and open rearrangement templates in `tests/test_sv_rna_audit.py`.

## 1.96.0

- Deduplicate `isovar/cli/help.py` onto the shared `datacache.cli_help` module
  (requiring `datacache>=1.38.0,<2`), align the `pyensembl` dependency floor to
  `pyensembl>=2.36.0,<3`, honor `OPENVAX_OFFLINE` in `isovar.sid_data.open_dataset`,
  and enable `strict: true` in `mkdocs.yml`.

## 1.95.0

Fixes #241, #544, #661 (#654, #655, #656, #658, #663), and adds forward-compatibility for orfdata#201.

- Share equal built-in coordinate integers inline while building `LocusRead` in
  `ReadCollector.locus_read_from_pysam_aligned_segment` (avoiding the post-hook
  list rebuild on the stock path), expose the public
  `ReadCollector.share_reference_positions` helper for subclasses overriding the
  read hook, and release the per-call coordinate table before
  `_merge_overlapping_locus_reads` (#241).
- Reduce repeated translation support work at high-depth multi-transcript loci
  (#544): cache immutable hashes and add fast equality paths on `AlleleRead`
  and `VariantSequence`, introduce `SharedReadSupportIndex` using bitmask
  coverage and C-level `frozenset` intersection to reuse flank/read-pool
  indexing across pre-/post-trim passes, context lengths, and transcript read
  groups while preserving every candidate sequence, read identity, support
  count, alignment placement, and transcript compatibility identically.
- Standardize the `isovar` CLI surface with backward-compatible aliases (#661):
  - Adopt artifact/domain command names (`fusion-rna`, `viral-rna`,
    `rna-proteome`, `cohort-report`), keeping `fusion`, `viral`, `proteome`,
    and `cohort` as deprecated aliases emitting a one-line stderr warning (#654).
  - Unify output options via shared helpers in `isovar/cli/output_args.py`:
    `-o`/`--output FILE` always denotes a single output file, `--output-dir DIR`
    always denotes a directory, companion files use `--output-tsv` /
    `--output-json` / `--output-fasta`, and `-f`/`--force` controls overwrite on
    overwrite-guarded commands, with legacy spellings (`--plot-dir`,
    `--summary-json`, `--evidence-json`, `--per-call`, `--fasta`) preserved as
    hidden aliases (#655, #658).
  - Unify shared input flags in `isovar/cli/input_args.py` (`--bam`, `--input`,
    `--manifest`, `--genome-fasta`, `--gtf`, `--sample-id`, `--source`,
    `--library-cache`, `--scratch-dir`), keeping legacy spellings
    (`--reference-fasta`, `--source-id`, `--library-cache-dir`,
    `--sv-scratch-dir`) as hidden aliases (#656).
  - Add `-q`/`--quiet` alongside `--log-level` across all commands, add explicit
    help text to `--version`, and document all CLI conventions and sibling
    OpenVax tool alignment decisions in `docs/command-line.md` (#663).
- Update `tests/test_uorf_catalog.py` to prefer `orfdata`'s `data/orf-evidence`
  directory with fallback to `data/uorf-evidence` for forward-compatibility with
  `orfdata` 0.61.0 (orfdata#201).

## 1.94.0

Fixes #679 and #669.

- Remove remaining repository bloat (`figures/`, `notebook/`, and unreferenced
  Sid dense-audit scripts in `examples/`), move `isovar_design.png` to
  `docs/images/isovar_design.png` with a relative link in
  `docs/internal-design.md`, and remove stale local figure bundle links.
- Unify table export column names (`gene_names`, `transcript_ids`,
  `transcript_names`, `num_supporting_reads`, `num_supporting_fragments`) and
  replace alphabetical `dir(cls)` ordering in `IsovarResult.to_record()` with
  explicit logical grouping (`IsovarResult.RECORD_PROPERTY_NAMES`).
- Add `allele_class`, `mate`, and `is_secondary` columns to `allele-reads` and
  `variant-reads` so per-read exports reconcile with `allele-counts`.
- Default `isovar variant-sequences` to the protein pipeline's context-length
  ladder (`ProteinSequenceCreator.variant_sequences_from_read_evidence_generator`)
  when `--variant-sequence-length` is omitted.
- Have `--min-alt-rna-fraction` update both `min_fraction_alt_fragments` and
  `min_fraction_alt_reads`, with `--min-alt-rna-read-fraction` to tune read
  fraction separately.
- Retain variants with no reconstructed protein hypothesis in the
  `protein-hypotheses` TSV alongside event-level allele counts, `filter:*`, and
  `passes_all_filters` columns (LF line endings).
- Record per-event `filters` and per-pair `mutant_equals_baseline` in
  `patient-background-pairs` exports.
- Standardize default table filenames to `isovar-<command>.csv` (keeping
  `isovar-results.csv` for `isovar run`), infer TSV delimiter for `.tsv`/`.tab`
  outputs, and support `--output -` for stdout.

## 1.91.2

Fixes #730.

- Lift the `varcode<12` cap and require `varcode>=12.0.1,<13`, adopting Varcode
  12.x (which removes deprecated 11.x aliases already migrated out of Isovar
  and makes `make_variants_parser` `--version` opt-in for downstream CLIs).

## 1.90.8

- Make the development installer directly executable, select its interpreter
  with `PYTHON` (default `python`), and forward pip arguments.

## 1.90.7

- Remove the unused pylint configuration; Ruff remains the lint gate.

## 1.90.6

Fixes #718.

- Add `ReadCollector(match_mitochondrion_by_length=True)`, and the
  `--match-mitochondrion-by-length` option on the RNA commands, to read a GENCODE
  GRCh37 BAM. Its rCRS is called `chrM`, so by name it is hg19's mitochondrion
  and an `MT` variant never found it. With the option, a GRCh37 `chrM` or `M`
  of 16,569 bp in the BAM header is the rCRS and matches `MT`; one of 16,571 bp
  stays hg19's. Off by default, so results are unchanged unless it is set. It
  applies to read collection, `reconstruct_variant_rna_paths` and
  `PreparedRnaLibrary.open(mitochondrion_by_length=...)`, and is recorded in
  `ReadCollector.collection_parameters()` when set, so existing results and
  provenance are unchanged. A reader adapter that lists no
  lengths falls back to names. Needs Varcode 11.14.0.

## 1.90.5

Part of #718.

- Keep GRCh37's two mitochondria apart with Varcode's `ContigResolver` instead
  of a second copy of the rule. Varcode 11.14.0 does by name what
  `resolve_reference_contig` used to add on top of it: `M`/`chrM` (hg19,
  NC_001807) and `MT`/`chrMT` (rCRS, NC_012920) never match each other under
  GRCh37/hg19/b37/NCBI37. `resolve_reference_contig` now returns the
  resolver's result, and Isovar requires `varcode>=11.14.0`.
- Results are unchanged: an `MT` variant still does not find a BAM's `chrM`
  under GRCh37, whatever its length.

## 1.90.4

Fixes #710.

- Store each distinct read set once per export. `EvidenceSets` now remembers
  the evidence set ID of a set of read identities, so hypotheses that share
  reads no longer re-hash every read ID. Support counts, cell/UMI fields and
  base-quality partitions are still computed per call.
- Results are unchanged. On a synthetic locus with 400 identity-carrying
  reads, 60 ORF models and 177 RNA alternatives, `reconstruct_variant_orfs`
  takes 7.9 s instead of 49.5 s with byte-identical output.

## 1.90.3

Fixes #707.

- Place supporting reads on an RNA sequence once instead of once per ORF
  model. The new `AlleleReadTiling` records where each allele observation
  lies on a candidate cDNA and where it disagrees with it, then answers
  `interval_support` for any coding interval. `reconstruct_variant_orfs`
  shares one tiling per RNA sequence and strand across its ORF models.
  `coding_interval_support` remains as the single-interval form.
- Results are unchanged and no RNA or model alternative is dropped or capped.
  A read that mismatches the cDNA outside an interval still supports that
  interval, as before. On a synthetic locus with 400 reads, 60 ORF models and
  177 RNA alternatives, `reconstruct_variant_orfs` takes 7.5 s instead of 38 s
  with byte-identical output.

## 1.90.2

Fixes #690.

- Reuse read alignment geometry across coding models. `VariantSequence`
  now memoizes `aligned_positions()`, the genomic placements its reads observe
  at each offset, so frame transfer no longer rescans every supporting read
  for each RNA alternative and ORF model. Transcript offsets use a binary
  search over exon starts instead of summing all exons per aligned base.
- Results are unchanged and no RNA or model alternative is dropped or capped.
  One RNA alternative against 100 models on a 60-exon transcript takes about
  20 ms instead of 0.8 s with 500 reads, and 94 ms instead of 6.3 s with 5,000.

## 1.90.1

Fixes #691.

- Use varcode's `genome=` keyword and `.genome` attribute instead of
  `ensembl=` and `.ensembl`, which varcode 12 removes (openvax/varcode#693).
  Both names have existed since varcode 6, so the varcode floor is unchanged.
- Add a source check that fails on any reintroduced removed varcode name,
  because the `varcode<12` pin would otherwise hide such uses until the upgrade.

## 1.90.0

Fixes #704.

- Add `assess_rna_origin`, `RNAOriginHypothesis`, `RNAOriginPolicy` and
  `isovar rna-origin` for an opt-in nuclear/mitochondrial context heuristic.
  Compare target-bearing original RNA against explicit competing paths, with
  quality masking, anchored context alignment and conservative fragment counts.
- Preserve ambiguous, conflicting and unassessed evidence without letting
  uninformative fragments veto a sample's favored origin; record the panel,
  thresholds, input provenance and scoped evidence sets. Reuse shared original
  observations and supplementary-link validation. This is not genome-wide NuMT
  discovery or calibrated origin inference, and does not change translation,
  candidate filtering or other exports' counts.

## 1.89.0

Fixes #700; coordinated with openvax/vaxrank#830.

- Native annotated ORF candidates, reference windows and focal-allele
  counterfactuals now use the same resolved reference-context genetic code.
  This restores missing MT-ND5 candidates and corrects MT-ND6 decoding while
  preserving nuclear translation and original RNA support.
- `isovar.variant_rna_orfs.v2` records each candidate's effective translation
  table and provenance, separately from the unchanged source declaration.
  `variant_orf_translation_table` is the shared public reader used by native
  proteome export and Vaxrank. V1 replay retains its historical semantics.
- Test nuclear NuMT-like carriers without inferring mitochondrial origin from
  sequence similarity or gene names. NuMT detection remains outside code
  selection; `translate_cdna` continues to default to standard table 1.

## 1.88.1

Fixes #701.

- Restore the standard genetic code (NCBI table 1, including mammalian nuclear
  translation) as the default for `translate_cdna`. The `translation_table`
  keyword is optional; explicit alternative codes and explicit None retain their
  behavior. All paths continue using Varcode's shared NCBI registry.

## 1.88.0

Fixes #682.

- Build the standard genetic code from Varcode's offline NCBI registry, shared
  with explicit-code translation. Remove hand-maintained codon tables and the
  implicit expanded-start table; retain model-specific initiation handling.
- `translate_cdna` now requires `translation_table=`. Replace the removed
  `mitochondrial=True` shorthand with `translation_table=2`, and specify table 1
  for standard-code calls. Explicit `None` retains standard decoding for
  annotated ORFs with undeclared codes, preserving their source metadata and
  released Vaxrank validation. The `standard_genetic_code` and `genetic_code_by_id`
  interfaces used by Vaxrank remain available with the same decoding behavior.
- Fusion report translations use each reference's declared genetic code.

## 1.87.1

Fixes #689.

- Classify nonexonic insertion anchors with the shared `NoExonicReferenceBases`
  outcome. Retain the unresolved ORF model and continue reconstructing other
  supplied models, preserving original RNA counts and strand-specific offsets.

## 1.87.0

Fixes #667 and #695.

- Name genes, effects, calls, viral contigs and antigen isoforms in report tables.
  Show source-specific original read/fragment counts and exact span support from
  native producer contracts, preserving unavailable values and measured zeros.
  Fix evidence-report read counts after overlapping mates are merged.
- Accept repeated small-variant inputs and explicit input-sample mappings in
  antigen-report; retain each original source identity. Flow and paginate all
  named rows without forced category pages or truncated tables.
- Select a variant from multi-variant plot inputs, prioritize RNA-supported
  transcript rows, label protein groups with all covered ranks, and show allele
  denominators and reconstruction failure reasons.
- Improve sparse count axes, bar labels and fusion depth traces. Make cohort PDF
  rerenders deterministic and their artifact listings relative to the output root.

## 1.86.0

Fixes #681.

- Publish documented shared RNA observation, placement, assembly and original-input
  support contracts used by literal alleles, SVs, CTA isoforms and viral paths.
  Keep event interpretation in adapters and preserve native evidence schemas.
- Split the SV orchestration module by responsibility and remove cross-module
  private imports, including shared audit and file-identity modules. Migrate
  package, example and benchmark consumers to their public owners.
- Document read/fragment units, ambiguous assignments, discovery budgets,
  whole-interval witnesses, half-open coordinates and library/cache ownership.
  Add public-consumer regressions and shared-engine dependency checks.

## 1.83.0

Fixes #685 and #687.

- Keep GRCh37/hg19 mitochondrial coordinate lookups within `M`/`chrM` or
  `MT`/`chrMT`. These references have different sequences and coordinates;
  a cross-reference match now remains unresolved instead of collecting reads
  or assigning evidence at the wrong position. Apply the same rule to RNA
  paths and indexes, normal-source regions, and reference/SV preparation.
- Keep matched-normal allele identities on hg19 `chrM` separate from rCRS
  `MT`, using the same assembly policy while preserving allele trimming.
- Preserve exact-name priority, ambiguity within each group, and the existing
  aliases for other builds. No coordinate conversion or sequence validation
  is inferred from a name match.
- Require Varcode 11.8.0, which preserves hg19 `chrM` in variants and rejects
  annotation against Ensembl's different mitochondrial reference. Label the
  pinned Isovar 1.8.1 osteosarc audit's old normalization as historical.

## 1.82.4

Fixes #670.

- `isovar.protein_hypotheses.v2` and `isovar.patient_background_pairs.v1`
  exports record `annotation` (species, reference name, Ensembl release of the
  variants), `read_collection` (the `ReadCollector` policy, including read-end
  profile and adapter trimming) and `filter_thresholds`, when the library
  call is given them. `isovar protein-hypotheses`,
  `isovar patient-background-pairs`, `isovar evidence-report` and `isovar
  cohort` always record the read policy.
- `isovar proteome` and `from_protein_hypotheses` reject a reference context
  whose Ensembl release contradicts the recorded one. The docs example no
  longer hard-codes a release.
- `ReadCollector.collection_parameters()` replaces the private
  `sv_rna._collection_parameters`, which five modules imported.
- `isovar proteome --help` names the accepted schemas and the commands that
  produce them; its unsupported-schema, `normal-evidence` manifest-schema and
  merge-conflict errors name what is expected and what to do.
- `docs/variant-rna-paths.md` names the `reference_name` field, not "assembly".

## 1.82.3

Documentation only:

- The README is now a short front door: purpose, Install, Quick start with the
  output it prints on the B16 test data, Command line, Documentation,
  Development, Citation and License.
- `docs/README.md` indexes every guide in reading order, separating user
  guides from maintainer design specifications. The README's results and
  filtering reference moved to `docs/results.md`, its sequencing advice to
  `docs/sequencing-recommendations.md`, and its five-step overview to
  `docs/internal-design.md`.
- Version-stamped dependency notes now state the current minimums (Varcode
  11.1, ORFdata 0.45).

## 1.82.2

- JSON evidence/summary files now go through `isovar.json_files.write_json` (atomic; new `sort_keys` option) instead of ad-hoc `write_text(json.dumps(...))`; duplicate `read_json` copies in `sv_rna_audit` and `sid_data` are now re-exports of `isovar.json_files.read_json`. Output bytes are unchanged.

## 1.82.1

- Every option of every command, including nested subcommands such as
  `isoforms reconstruct` and `audit-bundle replay`, has help text and states
  its non-trivial default. That finishes #657: `sv-source`, `sv-audit`,
  `cohort`, `isoforms`, `viral`, `variant-rna-paths`, `antigen-report` and
  `patient-background-pairs` were missing some.
- A test enforces this for every command, together with lowercase-hyphenated
  long options and `--log-level` everywhere (#660).
- A mistyped top-level option is named with a suggestion
  (`isovar --verison`: did you mean '--version'?) instead of being passed to
  the pipeline, which reported a missing `--bam`.
- `isovar help` shows the command listing and `isovar help COMMAND` a
  command's help, as in sibling tools.

## 1.82.0

Quieter, consistent progress messages (found running the CLI on Sid data, #661):

- At the default INFO level a pipeline run logs one line per variant
  (`Gathering reads for chr7 g.133274996G>T`) and what it wrote: 7 lines for
  the six Sid variants instead of 306. Per-sequence, per-transcript and
  per-read details, including 748 "Couldn't find position" lines for a MAP2
  deletion, are DEBUG.
- Every command takes `--log-level`; `sv-source`, `sv-audit`, `viral`,
  `isoforms`, `audit-bundle`, `calibrate-phasing`, `proteome`,
  `normal-evidence`, `evidence-report`, `antigen-report` and
  `variant-rna-paths` didn't. All use the same stderr format.
- Commands that wrote silently now log what they wrote. `sv-audit` logs its
  per-run progress to stderr instead of printing it to stdout.
- `audit-bundle` options and positionals have help text (part of #657).

## 1.81.0

Every command checks its outputs before doing any work and never overwrites
its inputs (found running the CLI on Sid data, #661):

- One shared check runs first. An output's directory must exist; a file
  output can't be a directory, nor an output directory a file; outputs must
  be distinct; and no output may be a file named in any other option.
  `protein-hypotheses` used to replace `--vcf`, `allele-interpretations` its
  `--input`, `patient-background-pairs` a `--maf` or read-end profile, and
  `antigen-report --summary-json` its TSV. `run --output DIR` and
  `plot --output-dir FILE` used to fail only after the analysis.
- Problems with inputs are reported in one line, `isovar COMMAND: error: ...`,
  with exit status 2 and without the full usage block.
- `.json.gz` outputs are gzip-compressed and `.json.gz` inputs are read in
  `protein-hypotheses`, `allele-interpretations`, `fusion` and `sv-rna`. JSON
  outputs are replaced atomically. The protein-hypotheses TSV is named after
  the JSON stem (`x.json.gz` gives `x.tsv`) and uses `\n` line endings.
- `cohort --source-id` requires `--no-render`, so a partial selection can no
  longer replace the complete cohort PDF; `--render-only` can't be combined
  with `--resume` or `--no-render`. `cohort` takes `--log-level`.
- `sv-audit --event-id` writes `report-events-<digest>.json`/`.tsv` instead of
  truncating the complete `report.json`/`.tsv`. Unknown reconstruction
  settings in a manifest fail before any work, and manifest errors name the
  field, event or source.
- `sv-source` rejects an unknown `--reference-name` up front (it used to mark
  all 639 Sid rows invalid and exit 0).
- `antigen-report` counts blank evidence-report counts (unresolved
  chromosomes) as unmeasured instead of failing, and reports them.
- `isoforms reconstruct` creates its output directory only after success, so a
  failed run can be repeated; an unreadable GTF is a usage error.
- `evidence-report` checks `--self-fasta` and `--nc-orf-catalog` before the
  analysis and names the right program in errors.

## 1.80.0

Fixes for wrong or failed outputs found by running every command on Sid data:

- In-frame deletions in repeats no longer count as mismatches against the
  predicted protein. Varcode places them 3' in the repeat, as HGVS does; the
  RNA protein may mark an equivalent placement. Sid GTF3C5 p.Glu503_Glu506del
  reported 4 (bulk T0) and 8 (ONT T1) mismatches and H1-2 p.Ala197_Lys201del 1;
  all now report 0 and match. Windows are cut at the equivalent placement that
  best matches the RNA protein, preferring Varcode's.
- `protein-hypotheses` no longer fails with "Invalid protein mutation interval"
  on frames that stop before the variant (Sid ONT at coverage 1): the focal
  allele changes none of their residues. A stop gained inside the affected
  codons is compared as a stop change.
- Transcript ID lists come out in the same order on every run; transcripts at
  one locus used to follow set iteration order.
- Isoform and viral discovery report `truncated` only when a discovery budget
  was reached. Retained alternative placements no longer mark it, which had
  blocked dominant isoforms (Sid H1-2) and could not be cleared with larger
  budgets. Paths stopped at a repeated genomic position still block dominance.
- `allele-interpretations` accepts `chr7` contigs like `7`. A UCSC name used to
  skip annotation and the REF check silently. Non-object JSON input is a usage
  error instead of a traceback.
- `--phasing-error-rates` accepts rows written by `calibrate-phasing` on
  `chr`-prefixed references and VCF-style alleles; bad rows are usage errors
  naming the row. `--phasing-error-rate` and `--max-p-value-for-phasing` are
  checked when parsed.
- Small-variant commands skip structural-variant records in `--vcf` with one
  warning naming them, instead of failing with a traceback; a VCF of only SVs
  is a usage error pointing to `sv-source` and `sv-audit`.

## 1.79.1

- `isovar uorf-evidence` runs only orfdata's query command, through
  `orfdata.cli.query` (orfdata 0.45.0 or later). Since orfdata 0.44 its help
  had shown orfdata's whole data/viral/setup command guide. Output follows
  orfdata: a table by default, `--json` for JSON. An unknown ORF ID or a REF
  mismatch exits 1, a rejected command line 2. `--species` is not offered,
  since this command reads one catalogue.

## 1.79.0

- Group `isovar --help` into sections with `run` first, replacing the flat
  27-command list, wrapped to the terminal width. Command names and options
  are unchanged (#653).
- Suggest the closest command for a mistyped name instead of printing all 27,
  and list every command, by the same groups, in `docs/command-line.md`.

## 1.78.0

- Adopt Varcode 11's shared transcript-model default and public candidate
  traversal (#651). Retain coding alternatives attached to ordinary intronic
  or synonymous selected effects, including nested legacy outcome sets.
- Compare observed RNA proteins with each candidate's own patient baseline and
  mutant product. Preserve phase/RNA provenance and unavailable sequence;
  selected-effect summary flags continue to describe only that comparison.
- Include coding alternatives in evidence-report annotation funnels. Require
  Varcode 11.1 or later within major version 11.

## 1.75.2

- Preserve supplied genomic competitors to candidate poly-A/T tails. Origin
  annotations and opt-in trimming now assess the actual removed interval;
  partial exact evidence remains a competitor rather than disappearing (#638).

## 1.75.1

- Render nested source provenance as readable tables that can split across
  pages, retaining source URLs, scope, file paths and checksum identifiers.
  Full metadata remains unchanged in native receipts (#636).

## 1.75.0

- Add original ALT/REF RNA path reconstruction before coding annotation, shared
  across API, CLI and source-separated cohort tasks (#583). Retain original
  allele/CIGAR witnesses, noncoding competitors, conditional frames and limits.
- Centralize literal-locus coordinates and reuse the existing path engine,
  technical-sequence policy, Varcode resolver and complete original-read index.
- Separate contributor/per-base, single-read, paired-template and feature-link
  support. Keep stops before the allele explicit; conditional frames do not
  become verified mutant proteins. Reuse cohort indexes across compatible tasks.

## 1.74.2

- Reuse candidate genomic block maps throughout original-RNA support recounts,
  removing repeated whole-path work for each read comparison. Exact matching,
  original identities and output placements are unchanged (#633).

## 1.74.1

- Bind whole-observation RNA assembly seeds to their original segment placement
  through both extension directions. Alternative alignments of one read cannot
  extend each other into an unsupported longer path; independent overlapping
  reads remain eligible (#629). Junction-core SV seeding is unchanged.

## 1.74.0

- Centralize transcript coordinate indexes and CDS-anchor readings in typed,
  immutable path-frame assessments shared by SV reconstruction and assessment.
  Preserve existing SV JSON and default frame/linkage outcomes.
- Assess model-relative exon-to-intron continuations on supplied observed RNA,
  with explicit partial frames and focal-allele coverage, including stops before
  the allele. Keep collinear/substituted readings and unresolved models separate.
- Document the shared API, coordinate requirements and original-read/linkage
  scope. This is the frame-layer follow-up for #583, not automatic RNA discovery.

## 1.73.2

- Close cohort checkpoint connections before publishing results and on resume
  errors. Finished report directories no longer retain WAL/SHM files until
  garbage collection, which could race with copying or archiving results.

## 1.73.1

- Report missing ncORF catalogue scope as unassessed, measured zero as zero,
  and incomplete per-nomination assessment as partial (#624).
- Use sparse integer depth ticks and keep funnel legends outside the data area
  so narrow support ranges and small inventories remain readable (#623).

## 1.73.0

- Retain local ALT RNA when ordinary coding annotation supplies no frame, using
  typed `VariantReadAssessment` and `VariantRNAAssembly` containers (#583).
- Share coding-compatible/unmatched assembly across ordinary CDS and supplied
  ORFdata models. Rank existing assessments without repeated assembly; keep
  coverage, original placements and mismatch safeguards unchanged.
- Export per-path RNA/frame outcomes through results, protein-hypotheses JSON,
  cohort and evidence-report commands. Older/unassessed results remain explicit.
- Route high-depth read contexts through the same assessment and selection
  policy, including its protein-count cap. Preserve custom list-only creators.
- Derive original-RNA audit stage counts from the explicit assessment instead
  of overwriting them with the last assembly call (#626).
- Resolve supplied ORF contigs with Varcode once per model vocabulary; retain
  exact custom/viral/decoy names and unresolved ambiguity instead of replacing
  arbitrary mitochondrial-name substrings (#622).

## 1.72.0

- Match explicit full internal technical motifs with noisy/indel and ambiguous
  boundaries; preserve supplied motif order, upstream tail failures and original
  query coordinates. Profiles and opt-in defaults remain shared across inputs.
- Compare technical candidates with source-labelled CIGAR/MD and supplied exact
  reference claims. Missing or conflicting context remains unresolved. An internal
  candidate can withhold spanning inference without deleting its original bases.
- Apply the same usable intervals to local alleles, SV observations, CIGAR counts,
  raw FASTQ and original-path assessment; pin policy when evidence is reused (#302).
- Keep one original segment placement across both extension directions; retain
  incompatible alternatives as separate paths under one budget (#620).


## 1.71.0

- Keep explicit library preparation, kit revision, processing and sequence sources
  in typed, fingerprinted read-end profiles; preserve unknown metadata.
- Support checksum-pinned adapter/primer/linker FASTA through the same JSON/API
  profile loader. Do not infer kits or orientations from instrument names.
- Accept inline or pinned profile files in both cohort and SV manifests; verify
  referenced FASTA even on resume and preserve per-source SV policies (#617).
- Reuse bounded sequence-only end annotations across variants and placements,
  while applying each alignment's QUAL, hard clips and CIGAR-safe cuts separately.
- Centralize profile definitions and separate matching from derived-view trimming;
  existing imports and opt-in defaults remain supported. Internal concatemer and
  genomic competition work remains tracked in #302.

Behavior changes that can alter results or break callers, by release. Patch
releases that only fix bugs or add fixtures are omitted; see the
[commit history](https://github.com/openvax/isovar/commits/master) for those.

## 1.70.0

- Add one typed SV source interpretation API and `sv-source` CLI. Preserve raw
  rows, source checksums, caller-coordinate claims and record-specific PCR state.
  Named source profiles require exact originals and record every transformation.
- Recover four explicit COLO829 breakend alleles from their documented END
  encoding. Keep invalid intervals, unknown inserted sequences and unanchored
  HCC1395 consensus alleles explicit. Feed interpreted events through the shared
  manifest/RNA workflow; resolve annotation contigs with Varcode's resolver.

## 1.69.0

- Route all retained SV paths through one original-sequence pass per source and
  reference context. Assess complete template alternatives and every reference
  exon through the same collector as exhaustive direct assessment. Preserve
  source-wide denominators and skip sequence scans for pathless inventories.
- Decompose the audit into planning, reconstruction, routing and assessment.
  Verify staged reconstruction checkpoints on resume and remove them only after
  final receipts are durable. Process libraries serially and keep FASTQ identity
  checks on disk rather than retaining whole libraries in Python collections.

## 1.68.1

- Show singleton categories in RNA ALT-support landscapes. Aggregate equal
  support depths and correct inclusive threshold counts between observed depths;
  explicitly label distributions without positive support.

## 1.68.0

- Reuse content-addressed original RNA library indexes across dense SV views.
  The shared acquisition layer preserves complete mates and alternative
  placements without retaining a second full BAM copy. Source bytes, eligibility,
  implementation identity and cached metadata are verified before reuse.
- Add `prepare_rna_library`, context-managed index readers and `library_index`
  for dense reconstruction. `sv-audit` shares indexes automatically and accepts
  `--library-cache-dir` for reuse across invocations.
- Antigen and viral reconstruction use the same acquisition layer. Their bounded
  discovery now declares stable read-group/query-name traversal instead of a
  temporary collation's physical order; complete support remains source scoped.

## 1.67.0

- Add one typed matched-normal API and `isovar normal-evidence` command with
  explicit source selection, specimen/library assignments, pinned VCF indexes,
  reference-confidence policies, per-allele evidence states and genotype-indexed
  background alleles. Preserve no-calls, unavailable territory and caller conflicts.
- Cohort tasks can consume the resulting receipt as `normal_evidence`; reports
  retain its source inventory and scope, and changed normal evidence invalidates
  resume identity. Reconcile the pinned Sid normal inventory into a new assessment.
- Pin explicit background regions alongside focal flanks, so distant spliced
  exons and ncORF blocks retain their supplied background. Scan each source once
  for background records and correctly convert ORFdata's inclusive coordinates.

## 1.66.0

- Keep assembly contributors, exact coding-window observations, single-read
  spans and merged paired-template spans separate in protein exports and reports.
  Report coverage on one identified nucleotide path; never sum alternative paths.
- Compare each translated window with both its annotation reference and a
  same-RNA focal-allele counterfactual. Export identical, divergent and unresolved
  states, actual residue differences and separate stop changes. Synonymous
  contexts no longer inflate changed-protein funnels or residue plots.
- Write full protein paths and witness sets beside `evidence-report` PDFs and
  TSVs (`--evidence-json`). Preserve marked intervals as a separate metric and
  leave historical comparisons without provenance unresolved.
- Correct the focused CDKN2A report and FASTA support labels using a reproducible
  original-RNA recount, with source hashes and separate contributor/span witnesses.

## 1.65.0

- Use Varcode's contig resolver throughout small-variant alignment collection,
  cell labels, germline phasing and allele interpretation. Preserve exact source
  names and reuse bounded header/assembly indexes. Require Varcode 10.22.1.
- Unresolved contigs now raise `UnresolvedContigError` in direct collection,
  rather than returning zero support or dropping germline background. Cohort
  and evidence reports retain explicit unmeasured outcomes and diagnostics.
  Allele interpretations remain unassessed without fabricated zero counts.

## 1.61.0

- Add `reconstruct_variant_orfs` for mutation-supporting RNA assessed against
  supplied, validated ORFdata frames, including noncoding parent transcripts.
  Preserve competing models and RNA placements, unresolved reasons, reference
  comparisons and focal-allele counterfactuals. Separate assembled support,
  per-base fragment coverage and single-read coding spans; never infer observed
  initiation or translation from a reference frame.
- Replay every ALT-supported catalogue ncORF overlap in COLO829/HCC1395 with
  source-pinned original RNA and separate default/single-read budgets. Add
  DYNLL2 G5E to the report landscape and alignments; distinguish synonymous
  contexts and weak HCC1395 candidates. Require ORFdata 0.39.1 or later.
- Check protein-coding biotype before CDS completeness when filtering ordinary
  effects, allowing noncoding-only GTFs without querying absent CDS tables.

## 1.60.0

- Add reusable all-path SV RNA assessment, Varcode hypothesis adaptation,
  competitive local-evidence reconciliation and a manifest-driven `sv-audit`
  API/CLI. Keep junction, branch, exon/CDS, frame and complete-sequence support
  separate; preserve unresolved alternatives and source/library provenance.
- Reuse supplied-fusion validation for justified partial or complete protein
  candidates. Exploratory ORFs do not become annotated proteins from sequence
  tiling alone.
- Correct distinct-fragment overlap-chain search and expose search-budget
  uncertainty. The historical list-returning helper remains available.
- Pin the complete COLO829 SV inventory and replace selected-path SV3 report
  calculations with consumers of shared library results. Unresolved event
  definitions and unavailable original PacBio tumor/normal reads remain
  explicitly unassessed. Add a three-sample report index and support thresholds.

## 1.59.26

- Preserve explicit NCBI translation-table IDs in reference coding contexts,
  context grouping, RNA translation and protein-hypothesis exports. Resolve
  codes through Varcode's shared source/reference metadata rules instead of
  assuming every mitochondrial contig uses vertebrate table 2 (orfdata#57).
- Add `translate_cdna(..., translation_table=...)`, including yeast table 3.
  Unsupported/context-dependent codes fail explicitly; the legacy
  `mitochondrial=True` option still denotes table 2. Native human OpenProt and
  yeast fixtures verify modified ORF products without inventing translation
  evidence from RNA support.

## 1.59.24

- Archive the osteosarc RNA performance experiments and raw ledgers under
  `docs/archive/experiments/`, with their findings and code consequences first.
  Move benchmark entry points out of the test data tree and remove static
  historical-record audit tests; live benchmark behavior tests remain.

## 1.59.23

- Add native and offline ORFdata Proteome adapters for small-variant protein
  hypotheses. Preserve all retained protein alternatives, translations,
  scoped RNA evidence and no-product/capped events without filling partial
  products. Require ORFdata 0.35.0 or newer for producer records and links;
  accept both the 0.35 ProteomeEntry API and the renamed 0.36 ProteinSequence API.

## 1.59.1

- Skip RNA translation contexts for splice-effect transcripts with no exonic
  reference bases at the variant locus. Keep the predicted splice outcome set.

## 1.59.0

- Require Python 3.11 or later. Test installation and the full suite on Python
  3.11, 3.12, 3.13 and 3.14 (#524).

## 1.58.1

- Preserve Varcode splice outcome sets in coding-transcript selection and
  sequence-availability filters (#522). Require Varcode 10.17.0 or newer.
- Compare RNA-derived proteins against every predicted candidate using its
  own mutation offsets. Matching any candidate reports compatibility; no match
  with unresolved alternatives reports unknown. The mismatch count is the
  minimum over known comparisons. Scalar trimmed protein/reference fields
  remain empty unless all candidates agree. The original outcome set and
  provenance stay available on `IsovarResult.predicted_effect`.

## 1.57.1

- Use ORFdata's immutable viral reference objects while preserving the existing
  sequence-qualified coding checks and JSON coverage report fields. Require
  ORFdata 0.34.0 or newer for the object API.

## 1.57.0

- Annotate reconstructed viral RNA with exact-sequence coding references owned
  by ORFdata, initially nine RefSeq HPV16 CDSs including two joined products.
  Translate observed bases, preserving sample variants, partial coding ends,
  alternative paths and reference ambiguity. Export `proteins.fa` alongside
  nucleotide FASTA and JSON without requiring a human GTF or extra CLI options.
- Record ORFdata version, catalogue/source checksums and unavailable coding
  coverage. Distinguish source frame anchors from exact protein matches and
  observed complete CDSs from complete transcripts or protein expression.
- Align evidence regression checks with ORFdata's species-neutral assay names;
  deprecated query aliases continue to preserve the original observations.

## 1.56.0

- Add `isovar viral` to recover observed viral RNA paths from GDC combined
  alignments without a nominated mutation or transcript GTF. Select GDC's
  checksum-pinned 200-contig viral panel by default, retain partial/spliced
  sequences and original fragment evidence, and export nucleotide FASTA/JSON.
  Discover each virus independently with one contig's observations in memory;
  support still scans the full declared input.
- Keep missing declared SA records and mapped mates ambiguous during shared
  antigen/viral attribution (#509), preserving their declarations and reasons.
- Restore 5-prime extension of competing antigen/viral paths by indexing
  both observation orientations without adding read support (#510).

## 1.55.0

- Add variant-free antigen isoform reconstruction, complete-input fragment
  attribution, partial/CDS sequence evidence and identical-protein groups.
  Optional Salmon quantification retains the full background transcriptome and
  reports within-gene fractions without resolving indistinguishable isoforms.
- Recommend GDC GRCh38.d1.vd1 for new human/viral alignments. The new isoform
  command checks its published sequence dictionary and uses PyEnsembl custom
  Genome annotations. Existing variant/BAM reference selection is unchanged.
  Identical annotation inputs share caches across samples; changed source
  contents select a fresh index.

## 1.52.0

- Execute equivalent SV assembly votes, placement searches, junction summaries
  and full-interval support comparisons once per group, retaining every original
  contributor, allele difference, query interval, quality and metadata label.
  Keep the existing discovery record limits and deterministic placement ties.
- Index original BAM offsets and shared signatures instead of copying and
  recompressing input or expanding SAM text. Reuse support observations, resolve
  original mate labels lazily, and count cell/UMI rows in one pass. These
  optimizations apply automatically without new knobs.
- Write compact SV CLI JSON with unchanged fields and values. Benchmark output
  reports serialization separately from reconstruction and can profile or limit
  temporary-storage use.
- Fix dense reconstruction of local SAM inputs, whose reset previously exposed
  header lines to the alignment iterator (#480).

## 1.51.0

- Preserve ORFdata reference contexts and sequence fingerprints in native ORF
  and RNA-product exports. Support explicit contexts for custom Genomes.
- Resolve versioned source transcript IDs before validating their full identity,
  and reject ambiguous supplied transcript IDs instead of overwriting them (#477).
- Require ORFdata 0.2 and Varcode 10.13 for shared taxonomy/reference validation.

## 1.50.0

- Use orfdata as the single owner of the upstream-ORF evidence catalogue,
  keeping existing Isovar imports and query/export commands compatible.
- Add `annotate_sv_orf_evidence` to connect reconstructed RNA candidates to
  Varcode's validated alternative frames and native peptide retention. JSON
  and TSV exports preserve this evidence and its catalogue provenance.
- Verify Sid TPST1–CRCP's 30/61/72-aa alternatives against original PacBio
  reads, preserving their 15/1/1 full-interval witnesses and missing qualities.
  None retains the catalogue's native MS peptide; mutant translation remains
  unassessed.

## 1.49.0

- Automatically bin dense SV discovery by complete sequence and alignment
  structure, ignoring names and quality strings when scheduling equivalent
  evidence. Keep original voters and allele proportions within the existing
  record budget; report represented and omitted groups (#464).
- Reuse bounded coordinate calculations across same-placement reads while
  preserving their individual bases, qualities and identities. Screen impossible
  complete-input junction witnesses before building detailed observations.
- Clarify full-input mode and temporary-storage options without adding another
  discovery parameter. Tight record caps may select different representatives;
  discovery remains bounded and complete-input support uses original reads.
- Use observed aligned block edges to screen breakpoint clips, retaining clips
  beside terminal CIGAR deletions/skips in discovery and complete support (#476).

## 1.48.0

- Add explicit independent filesystem clones for portable bundle creation and
  Sid audit import, retaining checksum/size verification and failing without
  full-copy fallback when native cloning is unavailable (#461).
- Expose logical payload estimates before allocating generic bundles through
  `AuditBundle.estimate_size` and `isovar audit-bundle create --estimate`.

## 1.47.1

- Publish 42 completed recovery views and retain two unresolved IGKC outcomes
  with unknown support, tracked in #470; independently check all 22 inputs and
  420 exported ORFs. Expand the report to 55 events without shrinking scope.
- Distinguish observed pilot views from the expected full-catalogue denominator
  in new recovery selections; preserve the original producing requests (#471).

- Reject mixed-checkout Sid recovery invocations before input preparation or
  acquisition; producing versions and original receipts remain explicit (#462).

- Require osteosarc 0.15.5 for snapshot modification-date checks during selected
  Sid read acquisition (iskandr/osteosarc#112).
- Add staged, targeted recovery for the original SV pilot's acquisition-failed
  source/geometry pairs, retaining the complete selected denominator, original
  failures, declared budgets and verified input provenance (#436).
- Preserve pending and completed coverage as immutable snapshots, including
  explicit timeout outcomes and separate acquired-record/support scope (#456).
- Generate the neoORF report's event count from its ledger, retaining unresolved
  nominations when the selected search expands (#457).
- Retain timed-out/unassessable SV outcomes in event sheets with their reasons
  and unknown reconstruction counts, distinct from completed negative screens (#458).
- Keep candidate counts unknown in recovery coverage when a reconstruction has
  not completed, rather than reporting zero (#459).

## 1.46.0

- Package a versioned, offline human uORF evidence dataset with exact reference
  protein sequences, spliced GRCh38 coding blocks, source-pinned ribosome/MS
  evidence, peptide intervals, spectrum reviews and explicit mapping ambiguity.
- Add the public `load_uorf_catalog` API and `isovar uorf-evidence` command with
  JSON/TSV/FASTA exports and strand-aware genomic-position annotation. Native
  peptide evidence remains separate from mutant translation and presentation.

## 1.45.2

- Add the installed `AuditBundle` API and `isovar audit-bundle` CLI for
  checksum-verified portable inputs, tar.gz backups and offline SV RNA replay.
  Import existing Sid regional subsets and frozen transcript models without
  changing receipt bytes or depending on their original absolute paths (#440).
- Compare complete replay results with frozen reconstructions and reject
  changed inputs, software identities or resume checkpoints explicitly.
- Normalize native results at the JSON checkpoint boundary (#452); verify
  repeated annotation/input pins once per unique file, retaining expected-pin
  verification during publication (#453).

## 1.45.1

- Extend the focused Sid regional inputs to remaining indel/splice nominations
  and FOXO3/ATP5MG joins; retain unassessable alleles explicitly (#446).
- Publish the selected SV/frameshift RNA candidate screen, pinned annotated
  proteome comparison and independent original-SAM coding-window checks. No
  translation or tumor-specificity inference is added.
- Declare Biopython in the data extra for independent audit checks (#448).
- Preserve the nucleotide witness that earned a Q20 full-window count when
  synonymous intervals share a fragment in the example counter (#449).
- Report every selected SV/indel/splice event from original DNA provenance
  through transcript anatomy and protein-window sequence/support, including
  unknown DNA origins, unresolved splice outcomes and zero-candidate entries.
- Make mocked audit acquisition tests independent of host free disk space;
  retain explicit rejection and boundary coverage for the production guard (#450).
- Install SAMtools in CI for the independent original-BAM/SAM audit checks (#451).

## 1.45.0

- Enable dense original-record support counting in the Sid SV audit. Discovery
  limits and upstream acquisition limits remain separate from candidate support.
- Add resumable regional acquisition for the union of Sid vaccine claims, RNA
  controls and selected fusion geometries, with source/input pins, explicit
  partition outcomes and independent original-read witness checks. The selected
  four-product scope does not complete the full SV catalogue (#433, #437).

## 1.44.2

- SV collection and record IDs distinguish complete original SAM payloads,
  preserving records with different mate fields, qualities or tags instead of
  silently collapsing them or aborting dense reconstruction. Exact repeat
  fetches still deduplicate; fragment identities and ambiguity handling are
  unchanged. Serialized record and observation IDs change once (#438).

## 1.44.1

- Dense SV discovery prioritizes splice-ambiguous event-compatible joins with
  other placed event joins, preserving these hypotheses when abundant context
  would otherwise exhaust the discovery budget (#441).

## 1.44.0

- Add opt-in `isovar sv-rna --dense-support` / `dense_support=True`: scan
  original alignments on disk, select event-first sequence/placement bundles
  under the discovery cap, then count direct junction and exact full-path/ORF
  witnesses across the complete eligible input. Original records, missing
  qualities, cell/UMI ambiguity and signal ancestry remain auditable. Discovery
  and ORF-start assessment limits remain explicit; complete candidate support
  does not imply exhaustive discovery. Defaults are unchanged (#437).

## 1.39.11

- Fragments with conflicting ref/alt and third-allele mate observations no
  longer contribute definite phase evidence. This extends 1.39.8's conflict
  filter to `other_reads` before building the four-cell statistical table;
  previously, discarding these observations could still produce false cis
  calls, including partner/group annotations and matched-germline phasing.

## 1.39.10

- Adaptive protein reconstruction now preserves separate candidates when
  identical local RNA sequences have incompatible alignments of the same
  read segment (#415). Previously, merging candidates across context lengths
  or transcript groups could raise `ValueError` on full-source Sid MT-ND5
  reads. The shared assembly compatibility rule keeps these alternatives
  separate without counting them as independent support.

## 1.39.9

- SV record and observation IDs now use contig names rather than their
  positions in the BAM header (#400). Reordering the header's contigs
  preserves reconstruction output, including representative witnesses.
  IDs change once relative to older Isovar releases.
- Remove the unused `psutil` dependency and the obsolete Sid expansion plan,
  completing the remaining cleanup from #244 and #245.

## 1.39.8

- Fragments whose unmerged mates support conflicting allele combinations
  no longer count in cis/trans decisions (#414). Previously the same
  fragment could occupy multiple table cells and yield a false cis call.
  This also applies to matched-germline phasing; the underlying reads and
  allele counts remain available for auditing.
- Partner lists and phase groups now require the same error-aware cis call
  as `IsovarReadPhasing.in_cis` (#412). Two shared alternate fragments alone
  no longer create a link when the full allele table is consistent with
  read errors or conflicting haplotypes. Protein groups also use the full
  allele table, then require shared support for the top proteins.
- `run_isovar` and `annotate_phased_variants` accept `phasing_error_rate` and
  `max_p_value_for_phasing`, with the adapter's defaults. Pass matching
  thresholds to `IsovarReadPhasing` when overriding them. Protein sequences
  are unchanged.

## 1.39.7

- `IsovarReadPhasing.in_cis` decides two variants in the run with a
  four-gamete test that allows for read errors (#393, #410).
  - Fragments covering both loci carry both alt alleles, either alt allele
    alone, or neither.
  - A combination counts when it's on at least
    `min_shared_fragments_for_phasing` fragments. It must also be on more than
    errors at either locus leak into it from its two neighbouring combinations
    together.
  - That is a one-sided binomial test at `phasing_error_rate` (default 1%) and
    `max_p_value_for_phasing` (default 0.05), both new `IsovarReadPhasing`
    parameters. Raise the error rate for error-prone reads such as ONT's.
  - Cis: both alt alleles count together and not each alone. Trans: each
    counts alone and not together. Otherwise `None`, including when all three
    count.
  - Previously, trans counted fragments with one alt allele and the other's
    reference allele in both directions. When one variant arose in a
    subclone of the other's cells, on the other's copy, the earlier clone's
    other cells gave such fragments in one direction. They could outnumber
    the both-alt fragments and flip a cis pair to `False` (#393).
  - A variant's alt allele on a small fraction of the other's alt fragments,
    as read errors put it there, is no longer cis (#410).
  - Answers that change:
    - `False` becomes `None` when only one alt allele is seen alone, or when
      one direction has fewer than `min_shared_fragments_for_phasing`
      fragments.
    - Nested cis pairs, such as (both alt, first alone, second alone,
      neither) = (2, 0, 3, 0), become `True` instead of `False`.
    - Ties such as (2, 0, 2, 0) become `True` instead of `None`.
    - Tables where all three alt combinations count, such as (5, 2, 2, 0),
      become `None` instead of `True`.
  - The matched-germline rule is unchanged.

## 1.39.6

- Isovar's Sid test reads ship with Isovar again, in `isovar/data/sid-reads`,
  so its tests never need network access.
  - The folder is an osteosarc fixture bundle of Isovar's 345 openvax-v1
    members. Its members, records and exported headers are the same as
    openvax-v1's.
  - It adds about 10 MB to the wheel.
  - `sid_data.bundle()` returns the folder, pinned by
    `PACKAGED_MANIFEST_SHA256`, and no longer takes a cache. `members()` takes
    no cache either.
  - `path` and `export` are unchanged.
- `python -m isovar.sid_data build` makes the bundle again with osteosarc.
  - By default, from openvax-v1's records.
  - With `--sid`, every record is acquired again from Sid's original BAMs.
  - With `--from`, from another bundle.
- `check` compares a new build with the packaged bundle. CI runs it against
  openvax-v1.
- osteosarc stays a required dependency.

## 1.39.5

- Requires osteosarc 0.14 (`>=0.14.0,<0.15`), in step with Varcode, Topiary
  and Vaxrank. 0.14 removes `osteosarc.legacy_fixtures`, which Isovar no longer
  uses, and the openvax-v1 test reads are the same.

## 1.39.4

- Isovar no longer uses `osteosarc.legacy_fixtures`, which osteosarc can now
  retire (iskandr/osteosarc#72).
  - The three-fusions fixture builder is retired (part of #399). Its reads are
    openvax-v1 members, checked by `tests/test_sid_data.py`.
  - The fixtures' selection rule (segments touching both ±2 kb windows,
    identical SAM lines once) now lives in `tests/test_sv_rna_three_fusions.py`,
    which re-applies it to every fixture.
  - `audit_three_fusions.py` uses Isovar's `segment_identity`.

## 1.39.3

- Requires osteosarc 0.13 (`>=0.13.0,<0.14`), in step with Varcode, Topiary
  and Vaxrank. 0.13 only removes osteosarc code Isovar doesn't use, and the
  openvax-v1 test reads are the same.

## 1.39.2

- `isovar.sid_data` uses osteosarc 0.12's `bundle_file` (#401).
  - Each read file is exported once into osteosarc's cache, read-only, and
    reused offline. Isovar's own export folder, lock and digest checks are
    gone.
  - `path` now returns `<member>.<format>`, such as
    `bulk_star_t0.sam.gz.sam.gz`, in the same format as before.
  - The cache grows to about 184 MB.
  - The bundle stays pinned by its manifest hash.
- `sid_data` no longer imports `osteosarc.legacy_fixtures`, which osteosarc
  plans to retire (iskandr/osteosarc#72). The five small helpers the audit
  builders use (`read_json`, `write_json`, `sam_digest`, `sam_regions` and
  `minimal_header`) now live in `sid_data`.
- The three-fusions builder uses Isovar's own `segment_identity`.
- `tests/test_sid_data.py` checks the reads embedded in JSON fixtures with
  osteosarc's `check_fixtures`.

## 1.39.1

- Requires osteosarc 0.12 (`>=0.12.0,<0.13`), in step with Varcode, Topiary
  and Vaxrank. Every osteosarc name Isovar uses is unchanged in 0.12, and the
  openvax-v1 test reads are the same.

## 1.39.0

Isovar's Sid test reads now come from osteosarc's shared **openvax-v1** bundle
(part of #395; step 3 of iskandr/osteosarc#56). Isovar no longer ships or
builds its own copy.

- **`isovar.sid_data` now reads openvax-v1:**
  - `path(name)` downloads the bundle once, digest-verified, and returns one of
    Isovar's read files in its original format and under its original name.
    - The download is 28 MB; the cache holds about 117 MB, counting the
      unpacked bundle and the exports.
    - The bundle is pinned by its manifest hash (`BUNDLE_MANIFEST_SHA256`).
    - The exports are versioned, read-only, digest-checked on first use, and
      written under a lock.
    - An unreachable bundle fails once per process with a hint about
      `OSTEOSARC_CACHE`.
  - `export(name, output)` writes any member, including reads embedded in JSON
    (`file#/pointer`).
  - `members()` lists Isovar's 345 members.
  - The CLI is `list`, `path` and `export`.
  - `open_dataset`, `extract_regions` and `fetch_metadata` stay for the
    regional audit builders.
- **Removed:**
  - the packaged `sid-reads.json.gz` and `sid-read-recipe.json.gz` (7.4 MB);
  - `verify`, `export_fixture`, `generate`, `pack` and the panel recipe;
  - the 124 read files checked in under `tests/data` (5.8 MB), and their 117
    indexes (10.6 MB in all);
  - the builders that wrote them: `tests/data/osteosarc/bundle.py`,
    `rebuild.py`, `figure_comparisons/rebuild.py`, `expansion/fixtures.py`,
    `fusions/build_long_read.py` and `extended_footprints --pin-pacbio`.
- **Removed `isovar.osteosarc_data`** and its `vaccine-rna-v1` manifest.
  openvax-v1 supersedes it, and its commit-pinned file URLs stay downloadable.
- **Same reads, new bytes.** Every member holds exactly Isovar's original
  records, but exports are coordinate-sorted and carry the source's full
  header. Tests that pinned file checksums or record order now compare records,
  and every scientific expectation is unchanged.
- **JSON fixtures keep their embedded reads for now.** `tests/test_sid_data.py`
  checks all 221 embedded and single-read selections against the bundle.
- **Tests need network the first time,** to download the bundle. CI caches it
  (`OSTEOSARC_CACHE`), keyed on `requirements.txt` and `isovar/sid_data.py`.
- The reads embedded in JSON fixtures are #399.

## 1.38.2

- Requires osteosarc 0.11 (`>=0.11.1,<0.12`), in step with Varcode, Topiary
  and Vaxrank. Every osteosarc name Isovar uses is unchanged in 0.11; the
  packaged Sid read recipe and bundle are unchanged and still record the
  osteosarc version that built them.

## 1.38.1

- Requires osteosarc 0.9, which renamed `Dataset.asset()` to `Dataset.file()`.
  Only the calls changed: the packaged Sid read recipe and bundle weren't
  regenerated, so they still record osteosarc 0.7.0, the version that built them.

## 1.38.0

- A matched germline variant can now be **trans** with a somatic variant, not
  only cis (#387). With `run_isovar(germline_variants=...)` or
  `--germline-vcf`, Isovar collects reads at each germline variant that the
  somatic variant's alt reads cover, outside skipped introns, into the new
  `IsovarResult.germline_read_evidence`.
  - The collected reads are those from fragments that also carry the somatic
    alt allele.
  - `IsovarReadPhasing.in_cis` counts those fragments: with the germline alt
    allele they are cis, with its reference allele trans. It applies the usual
    `min_shared_fragments_for_phasing` threshold and majority rule.
  - Fragments with the somatic reference allele are not counted, since the
    germline alt allele also comes from normal cells, other subclones and
    homozygous sites.
  - Without decisive reads, a germline edit in the top assembled protein is
    still cis. When the reads say trans but the protein has the edit, the
    answer is unknown.
  - Previously a germline variant outside the assembly was always unknown, so
    Varcode's `MolecularPhaseResolver` kept every phase hypothesis even when the
    RNA showed the reference allele there.
- Each covered germline locus is collected once, with the run's
  `ReadCollector`, and its full reads are released after use.
- `IsovarReadPhasing.in_cis` caches its answer per pair. Varcode asks once per
  transcript.
- A germline locus reached only by an unmerged mate is not examined yet (#392).

## 1.37.3

- Requires osteosarc 0.7 (`>=0.7.0,<0.8`, #386), so Isovar installs alongside
  current osteosarc, Varcode's test data and Vaxrank. The packaged Sid read
  recipe and bundle were regenerated with osteosarc 0.7.0: the recipe records
  0.7.0 and a new snapshot, and every selected record is byte-identical. The
  long-read and three-fusion fixtures rebuild byte-identically with 0.7.0, and
  the `vaccine-rna-v1` corpus imports, exports and verifies unchanged.

## 1.37.2

- `--genome GRCh38.93` (Ensembl's file-name spelling), `GRCh38_93` and
  `hg38.93` choose release 93 like `GRCh38:93`. With Varcode 10.5.0 they
  silently used the most recent release; Isovar now requires Varcode 10.5.2,
  which reads them.

## 1.37.1

- `--genome GRCh38:93` chooses Ensembl release 93 (#122). Isovar now requires
  Varcode 10.5.0, which reads the release instead of silently using the most
  recent one (openvax/varcode#512). A release that does not provide the
  assembly, such as `GRCh38:75`, is a usage error. `--genome GRCh38` still
  uses the most recent installed release.

## 1.37.0

Every output reports supporting RNA with one record, and "segments" is renamed
"reads" throughout.

- **The record.** It has `reads`, `fragments`, `umis`, `cells`,
  `umis_complete`, `cells_complete`, `unlabeled_reads`, `unknown_library_reads`
  and `label_statuses`. The UMI and cell fields are null unless cell/UMI labels
  were assessed. `umis_complete` and `cells_complete` are false when there are
  no reads, so they never mark unsupported evidence as exact. It is defined
  once, in `isovar.rna_evidence.rna_support`, and described in the README.
- **Where it replaces the earlier forms:**
  - SV junctions: `direct_support` replaces `direct_segments`,
    `direct_fragments` and `direct_cell_umi_support`.
  - SV paths: `sequence_evidence.voting_support` replaces the voting counts.
  - SV ORFs: `full_interval_support`, and splice-inclusion `support`, carry
    the record's fields.
  - Fusions: the junction has `direct_support`, and `evidence.support` covers
    all reads.
  - Protein hypothesis exports: `rna_support` and every `allele_support`
    entry are records.
  - Allele interpretation supports are records too.
- **Removed:** `observed_labels`, `complete_label_count`, `independent_molecules`,
  `cell_umi_support`, the export's `cell_umi_alleles`, and raw `segment_ids`
  in summaries.
- **Renamed:** lineage summaries use `reads`, `signal_groups`,
  `unresolved_reads` and `statuses`, and label summaries `label_statuses`
  (both were `status_counts`). Evidence sets hold `read_ids`. `*_segments`
  counts become `*_reads` (`missing_quality_reads`, `read_path_notes`, and so
  on).
- **Tables** share the record's columns (`reads`, `fragments`, `umis`, `cells`,
  `umis_complete`, `cells_complete`, `unlabeled_reads`,
  `unknown_library_reads`):
  - SV ORF TSV: bare names. `segments`, `observed_cell_umi_labels`,
    `complete_cell_umi_labels`, `independent_molecules` and
    `resolved_signal_groups` are gone (`signal_groups` replaces the last), and
    `missing_quality_segments` is `missing_quality_reads`.
  - Protein hypothesis TSV: `protein_*` and `translation_*`, so
    `protein_segments` and `translation_segments` become `protein_reads` and
    `translation_reads`.
  - `isovar allele-counts --cell-umi-labels`: `num_*_umis`, `num_*_cells`,
    `*_umis_complete`, `*_cells_complete`, `num_*_unlabeled_reads` and
    `num_*_unknown_library_reads`.
- **Evidence sets:** the protein hypothesis export stores them, as before, for
  the alternate allele, proteins and translations; the reference, other and
  total allele supports give counts only. An evidence set ID is null only when
  reads lack identities: an allele interpretation with no reads now has the
  empty set's ID.
- **Larger SV output with labels:** each path's `voting_support` resolves the
  labels of every voting read, so `cell_umi_evidence.reads` lists them too
  (134 rows instead of 9 in the synthetic scenario test).
- **Schema versions:** `sv_rna_candidates.v5`, `sv_rna_orfs.v4`,
  `sv_rna_prediction_comparison.v3`, `fusion_rna.v3`, `protein_hypotheses.v2`
  and `allele_interpretations.v2`.
- **`isovar allele-interpretations --cell-umi-labels`** counts UMIs and cells.
- The protein hypothesis export and allele interpretations warn, as
  `allele-counts` does, when reads have no eligible record for their labels.
- **Varcode:** requires `>=10,<11`. The suite passes on 10.3.0. Vaxrank
  must move to Varcode 10 and `fusion_rna.v3` to use this release
  (openvax/vaxrank#517).

## 1.36.0

- `IsovarReadPhasing.in_cis(v1, v2)` reports cis or trans from fragments that
  cover both loci, and `None` otherwise. Trans needs fragments carrying one alt
  allele with the other variant's reference allele. A matched germline variant
  is cis when its edit is in the variant's top assembled protein. Varcode's
  `MolecularPhaseResolver` calls this method instead of reading trans from the
  partner lists, which only compare variants in the run
  ([varcode#517](https://github.com/openvax/varcode/issues/517)).

## 1.35.0

- Small variants count the cells and cell/UMI labels behind their allele reads
  and protein hypotheses. This is the first stage of
  [#226](https://github.com/openvax/isovar/issues/226), and it is opt-in:
  sample-level reconstruction is unchanged.
  - Python: `cell_umi_allele_evidence` and `isovar.cell_evidence.CellUmiAlleles`.
  - `isovar allele-counts --cell-umi-labels --sample-id` adds these columns for
    each allele: `num_*_cells`, `num_*_cell_umi_labels`,
    `num_*_unlabeled_segments` and `num_*_unknown_library_segments`. It also
    adds `num_cells_with_ref_and_alt`.
  - `isovar protein-hypotheses --cell-umi-labels` (`cell_umi_alignment_file=`
    in Python) adds `cell_umi_alleles` to each event and `cell_umi_support` to
    each protein's `rna_support`.

  Labels use the SV policy `isovar.cell_umi_labels.v1`. Cells are counted
  from a trusted barcode, with or without a UMI. Reads whose record the
  collector would reject are unresolved (`metadata_unavailable`) and logged.
- The cell/UMI docs no longer call `observed_labels` a lower bound when
  libraries are unknown: without `LB`, one label in two read groups counts
  twice.

## 1.34.0

- `reconcile_allele_interpretations` and `isovar allele-interpretations` compare
  competing interpretations of one locus with the RNA reads, as
  `isovar.allele_interpretations.v1`. This is the first stage of
  [#306](https://github.com/openvax/isovar/issues/306). An interpretation can
  be an SNV, a multi-base change, several adjacent variants or a deletion.
  Each is `supported`, `contradicted_by_informative_evidence`,
  `insufficient_RNA` or `unassessed`. Interpretations with the same RNA
  sequence are reported as indistinguishable. Every observed allele is listed
  with its difference from the reference, and support uses hashed evidence
  sets. On osteosarc RNA, NTF3's reads carry Mutect2's AG>GT (the same as
  Strelka's two SNVs), not the catalogued A>G. GLIS3's reads carry the
  catalogued deletion together with a somatic A>T.

## 1.33.0

Assembled cDNA edits are attributed to supplied variants
([#297](https://github.com/openvax/isovar/issues/297)):

- `run_isovar(germline_variants=...)` and `--germline-vcf` take variants from a
  matched normal. An edit in an assembled cDNA that is one of them is now in
  `ProteinSequence.known_germline_transcript_edits`.
- An edit that is another input variant is co-somatic and is now in
  `known_somatic_transcript_edits`, where before it was unexplained. Only
  edits that match no supplied variant stay in `unexplained_transcript_edits`.
- Matching happens on the transcript. It accepts indels shifted within a repeat,
  and splits runs of adjacent changes into the supplied variants they contain.
  A variant may not be both somatic and germline; an edit that is equivalent
  to one of each stays unexplained.
- `ProteinSequence` gains `known_variants` and `with_known_variants`.
  `IsovarResult` gains the co-somatic and germline variant sets of the top
  protein, and `num_*` counts of them and of unexplained edits, which are new
  `isovar run` columns and filters.
- `PhaseGroup.germline_variants` lists the germline variants in the group's
  assemblies. Protein hypothesis exports label each edit `nominated_variant`,
  `co_somatic_variant`, `germline_variant` or `unexplained`, with its
  `source_event_id`.
- `IsovarMutantTranscript` evidence counts reads and fragments by read-group
  identity, like other counts, instead of by name.
- A `min_`/`max_` filter on a property that is None, such as a top-protein
  measure for a variant with no protein, now fails instead of raising
  `TypeError`.

## 1.32.0

- `export_protein_hypotheses` and `isovar protein-hypotheses` export every
  protein Isovar reconstructs for each variant, as `isovar.protein_hypotheses.v1`
  JSON and TSV ([#324](https://github.com/openvax/isovar/issues/324)). Each
  protein keeps all its translations, including synonymous cDNAs, and marks the
  shorter windows another protein contains. RNA support is given as counts and
  an evidence set of hashed read identities. The command keeps every protein by
  default.
- `union_rna_support` combines read sets from several hypotheses or exports,
  counting each read once, and refuses sets from different evidence scopes.
  `isovar sv-rna` ORF exports use the same read IDs, and their `rna_support`
  gains `evidence_scope`.
- `ProteinSequenceCreator.settings()` returns the creator's effective
  parameters. `run_isovar` records them on each result as
  `IsovarResult.protein_sequence_settings`.

## 1.31.2

- CI publishes coverage with the `coveralls` package it already installs from
  PyPI, instead of an action that downloads a separate reporter binary; that
  download intermittently failed checksum verification
  ([#358](https://github.com/openvax/isovar/issues/358)). A failed upload still
  fails the job.

## 1.31.1

- The README and guides are rewritten for readers. Each guide opens with what it
  is for and a quick start, and dense paragraphs became tables and lists.
  `docs/read-processing-audit.md` is now a reference on which reads are used, and
  the README groups the guides by task, and explains how to choose the reference
  annotation from Python ([#123](https://github.com/openvax/isovar/issues/123)).
  No behavior changes.
- The docs test also checks that `#section` links point to an existing heading.

## 1.31.0

Supplied fusions and reconstructed SV paths share one RNA path format
([#364](https://github.com/openvax/isovar/issues/364)). Neither output had
production consumers, so the old forms are not kept:

- `reconstruct_fusion` returns schema `isovar.fusion_rna.v2`. Its supplied
  transcript is `paths[0]`, with the same `sequence`, `junctions`, `frame_status`
  and `translations` fields as `reconstruct_sv_rna`. Renamed:
  - `schema_version` → `schema`;
  - `cdna_sequence` → `sequence`;
  - `junction_interval` → the junction's `query_interval`;
  - `junction_peptides` → `candidate_peptides`;
  - `donor_transcript_ids` → `transcript_ids`;
  - `directly_spanning_fragments` → `direct_fragments`;
  - status `unresolved_frame` → `unresolved`.

  Translations gain `translation_end` and `translation_observed`.
- `reconstruct_sv_rna` returns schema `isovar.sv_rna_candidates.v4`:
  - junction and inclusion-edge `query_interval`s are half-open intervals of
    the unplaced bases between partners, instead of the two flanking offsets;
  - translations gain a top-level `complete_5prime`;
  - `reference_comparisons[].start_kind` uses the `start_evidence` region
    names, so `annotated_start` becomes `annotated_CDS_start`;
  - `RnaObservation.reverse` becomes `reverse_complement`;
  - junction `direct_molecules` and ORF `molecule_labels` are removed. They
    repeated `complete_label_count`, a count of cell/UMI labels rather than
    molecules; read it from `direct_cell_umi_support` or `cell_umi_support`.
- ORF exports are `isovar.sv_rna_orfs.v3` with one `interval_convention`, and
  prediction comparisons are `isovar.sv_rna_prediction_comparison.v2`.
  `export_sv_rna_orfs` accepts only v4 reconstructions, and `write_sv_rna_orfs`
  only v3 exports. `normalize_sv_rna_orf_export` and its v1 flag migration are removed.
- `fusion_from_dict` and `sv_rna_input_from_dict` reject unknown top-level keys.

## 1.30.0

- `isovar sv-rna`'s splice-inclusion gate treats MAPQ 255 as a unique alignment,
  as STAR writes it, so STAR-aligned intronic starts can reach priority 3
  ([#361](https://github.com/openvax/isovar/issues/361)). `inclusion_mapq_255_is_unique`
  now defaults to True. `--inclusion-mapq-255-unavailable` restores the SAM
  specification's meaning and replaces `--inclusion-mapq-255-is-unique`.

## 1.29.2

- CI rejects a pull request whose version is not newer than its base branch's, or
  is already on PyPI or tagged ([#345](https://github.com/openvax/isovar/issues/345)).

## 1.29.1

- The complete osteosarc figure gallery's README names its own generator
  (`examples.osteosarc_context_figures`) and links its reports; the base-only
  command is labelled as such ([#301](https://github.com/openvax/isovar/issues/301)).

## 1.29.0

Consolidated SV helpers ([#364](https://github.com/openvax/isovar/issues/364));
reconstruction output is unchanged.

- `sv_rna_orfs.exploratory_orfs` takes the supplied `FusionReference` models
  instead of the private `sv_rna._Model` wrappers.
- `compare_sv_rna_predictions` is exported from `isovar`.
- `isovar.sv_rna_relations` defines the junction linkage statuses and the
  event-linked and event-crossing subsets once. They were previously spelled out
  separately in `sv_rna`, `sv_rna_orfs` and `sv_rna_comparison`.
- `chimeric_alignment.sa_entries` is the one `SA` tag parser. SV record retrieval
  and chimeric-path validation both use it. Path validation no longer
  suppresses `AttributeError`/`TypeError`, which hid programming errors.
- `segment_identity` moved to `read_identity`; `sv_rna` still imports it.
- `read_metadata.ProgramHistory` walks `@PG` chains and resolves record/read-group
  `PG` pointers for both the cell/UMI and ONT lineage evidence. Each keeps its own
  producer policy.
- Each SV record's read-end view is built once rather than twice, which halves
  adapter matching when a read-end profile is set.

## 1.28.1

- Package metadata declares the license as the SPDX expression `Apache-2.0`
  (PEP 639) instead of the deprecated classifier; building requires setuptools 77
  or later ([#205](https://github.com/openvax/isovar/issues/205)).

## 1.28.0

CSV output from the command-line tools
([#258](https://github.com/openvax/isovar/issues/258)):

- Every table starts with `variant`, `chr`, `pos`, `ref`, `alt`. `chr` keeps the
  input's contig name (`chr9`, not `9`), and `isovar run` gains the four columns
  after `variant`. Existing `isovar run` columns are unchanged.
- Collection fields were written as counts under their original names. They are
  now `num_translations` (protein sequences), `num_reads` and `num_fragments`
  (variant sequences), and `compatible_transcript_ids` lists IDs.
- `isovar translations` renames `variant_orf` to `in_frame_cdna_sequence` and
  `reference_context` to `reference_transcript_names`, matching their contents.
- `isovar protein-sequences` adds `num_supporting_reads`, `num_supporting_fragments`
  and `transcript_ids`.
- Floats are written with six significant digits.
- An empty result keeps its header row; `isovar_results_to_dataframe([])` returns
  the `IsovarResult.record_columns()` columns.

## 1.27.1

- Command-line input problems are one-line usage errors (exit 2) instead of
  tracebacks ([#256](https://github.com/openvax/isovar/issues/256)): missing
  variant/BAM/JSON files, missing `--genome`, SAM or unindexed alignment files,
  a missing output directory (checked before any work), unknown
  `--output-columns`, invalid `ReadCollector` settings and out-of-range numeric
  options (negative lengths or counts, fractions outside [0, 1], `--dpi` below 72).
  `isovar.cli.validation.CommandInputError` is a `ValueError`.
- `fusion_from_dict` and `sv_rna_input_from_dict` raise `ValueError` for a
  missing key or unexpected field instead of `KeyError`/`TypeError`, so
  `isovar fusion` and `isovar sv-rna` no longer report programming errors as
  usage errors.

## 1.27.0

- `isovar sv-rna` output schema `isovar.sv_rna_candidates.v3`
  ([#363](https://github.com/openvax/isovar/issues/363)). Changes since v2:
  - each path has `end_reasons` (`observations_end`, `repeated_genomic_position`
    or `path_limit` for each end), so a truncated path no longer looks complete;
  - `parameters.read_collection` records every read-collection setting,
    including duplicate/secondary/QUAL policy, trimming and read-end profile
    SHA-256s; `use_soft_clipped_bases`, `custom_read_filter` and
    `min_mapping_quality` moved there from the top level of `parameters`;
  - `parameters.inclusion` and the 1.26.0 inclusion `thresholds` changes;
  - fields added after v2 was introduced: `start_evidence`, `junction_crossings`,
    `reconstruction_scopes` and `junction_links`, and the 1.25.1
    `departs_elsewhere_only` frame status;
  - `direct_molecules` and ORF `molecule_labels` are null unless every label and
    library scope is resolved (since 1.21.9);
  - records without a read name are reported as `unnamed_records_skipped`.
- `export_sv_rna_orfs` accepts v2 and v3 results. Occurrences carry `end_reasons`,
  and a truncated path end adds the `path_end_truncated` warning.

## 1.26.0

- `isovar sv-rna` splice-linked inclusion gates are configurable and recorded:
  `--inclusion-min-splice-anchor-bases` (8), `--inclusion-min-base-quality` (20),
  `--inclusion-min-mapping-quality` (20) and `--inclusion-mapq-255-is-unique`,
  also `reconstruct_sv_rna(inclusion_*=...)`. The MAPQ gate previously ignored
  every setting and was hard-coded at 20. Defaults are unchanged: MAPQ 255 is
  unavailable, and excluding it adds `mapq_255_excluded_from_inclusion` to
  `limitations`. For STAR input, the new flag lets unique alignments reach
  priority 3 ([#361](https://github.com/openvax/isovar/issues/361)).
- `annotate_orf_inclusion`'s `min_anchor_bases` is renamed
  `min_splice_anchor_bases`, as is the matching `thresholds` key, so it is not
  confused with the 18-base frame anchor. Witness rows gain `mapping_quality_255`,
  and their `minimum_mapping_quality` is the lowest MAPQ other than 255.

## 1.25.1

- `isovar sv-rna` ORF starts: only intronic start assessments carry
  `splice_inclusion` and `splice_inference="observed_path_assessed"`. UTR, CDS,
  noncoding and antisense starts were reported as assessed-but-unresolved.
- `frame_status` is `departs_elsewhere_only`, not `no_gene_anchor`, when a path has
  an exact coding anchor but every reading leaves the model before a reported
  junction ([#362](https://github.com/openvax/isovar/issues/362)).

## 1.25.0

- Importing Isovar no longer configures logging. Previously every module ran
  `logging.config.fileConfig`, which disabled loggers the host application had
  already created and sent Isovar, Varcode and PyEnsembl INFO logs to stdout.
  Commands now log to stderr, accept `--log-level`, and report per-candidate
  detail only at DEBUG. The unused `isovar/logging.conf` is removed.
- `ProteinSequenceCreator` instances with different settings no longer compare
  equal. `sort_protein_sequences` defaults to the pipeline's `balanced`
  preference rather than `support`.
- `--min-protein-sequence-support-fraction` belongs to the protein-sequence
  commands; `isovar translations` never ranks proteins and ignored it.
- `isovar allele-reads` writes `isovar-allele-reads-result.csv` by default
  instead of `output.csv`. `--help` shows every command's default output file.
- `isovar fusion` writes its result before plotting, so a plotting error keeps it.
- `reverse_complement_dna` complements N and IUPAC ambiguity codes in either case
  instead of raising `KeyError`.
- `sv-rna` no longer raises `KeyError('ID')` for `@RG`/`@PG` header lines without an ID.
- Removed: `filter_variant_sequences`, `filter_variant_sequences_by_length` and
  `filter_variant_sequences_by_read_support` (use `trim_variant_sequences`); the
  phasing helpers `create_read_names_to_variants_dict`,
  `create_variant_to_alt_read_names_dict`,
  `create_variant_to_protein_sequence_read_names_dict`, `compute_phasing_counts`,
  `threshold_phased_variant_counts` and `create_phase_groups`; the CLI helpers
  `read_evidence_dataframe_from_args` and `variants_reads_dataframe_from_args`;
  `read_end_inference.reverse_complement` (use `dna.reverse_complement_dna`).
- `PROTEIN_SELECTION.md` moved to `docs/protein-selection.md`.

## 1.21

- 1.21.7: Small-variant collection rejects vendor-QC-failed records (SAM flag
  0x200), as SV collection already did. `ReadCollector(read_filter=...)` applies
  a caller-supplied record predicate in both pipelines.
- 1.21.0: `isovar sv-rna` output schema `isovar.sv_rna_candidates.v2`: v1's
  `spanning_*` fields became `direct_*`, and whole-path containment counts became
  voting counts. Reconstruction scales to deep long-read loci; on Sid ONT T1
  TPST1–CRCP (8k records) 1.20.0 took 40 s and 1.9 GB, 1.21 takes 5 s and 0.3 GB.

## 1.20.0

- `isovar sv-rna` / `reconstruct_sv_rna` reconstructs RNA paths around one
  nominated SV ([guide](docs/sv-rna.md)).

## 1.19.0

- Opt-in adapter/poly-A inference and trimming (`--infer-read-ends`,
  `--read-end-profile`, `--trim-adapters`, `--trim-poly-a`). Defaults unchanged
  ([guide](docs/read-end-inference.md)).

## 1.18

- 1.18.1: A read ending at an insertion supports the reference allele only when
  both flanking reference bases are aligned.
- 1.18.0: Reads without QUAL are kept, with unknown base quality, instead of being
  discarded. `--require-base-qualities` /
  `ReadCollector(use_reads_without_base_qualities=False)` restores the old policy.

## 1.17

Read support counts sequenced segments, not alternative SAM alignments.

- 1.17.3: Supplementary pieces of one segment phase when reciprocal `SA` tags
  declare the same chimeric path ([#286](https://github.com/openvax/isovar/issues/286)).
- 1.17.2: Phasing requires a compatible pair of placements for a shared fragment
  ([#284](https://github.com/openvax/isovar/issues/284)).
- 1.17.1: Phasing uses read-group-scoped fragment IDs
  ([#282](https://github.com/openvax/isovar/issues/282)).
- 1.17.0: Only complementary primary mates in one read group are collapsed;
  conflicting allele calls from one segment become `other` reads
  ([#264](https://github.com/openvax/isovar/issues/264)). This can change counts,
  filtering and reconstructed context for multimapped reads.

## 1.16.0

- BAM-derived RNA prefixes carry the coding frame through their observed alignment,
  so an upstream indel is no longer hidden by equal-length trimming
  ([#265](https://github.com/openvax/isovar/issues/265),
  [details](docs/aligned-reading-frame.md)).

## 1.15.0

- `isovar fusion` / `reconstruct_fusion` validates supplied fusion transcripts
  ([guide](docs/fusion.md)).
- 1.14.1: Symbolic SVs and breakends are rejected by the small-variant pipeline.

## 1.11.0

- `ReadCollector()` and CLI collectors merge overlapping mates by default, matching
  `run_isovar()`; `--no-merge-overlapping-fragments` keeps them separate.
- The CLI applies the complete default filter set used by `run_isovar()`.
- `--reference-context-size` is accepted only by `isovar reference-contexts`.

## 1.10.0

- Reads keep their aligned exon blocks and splice junctions; assembly and
  translation are restricted to compatible transcripts.

## 0.1.0

- Overlap assembly is on by default in the Python API and CLI. Pass
  `variant_sequence_assembly=False` or `--disable-variant-sequence-assembly` to disable it.

## 1.8.0

- Protein context targets 2*K-1 residues for peptide size K, and the `balanced`
  preference is the default ([#219](https://github.com/openvax/isovar/pull/219),
  [details](docs/protein-selection.md)).
