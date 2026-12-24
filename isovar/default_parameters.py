# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""
Gathered all the default function parameters in a single module, so that these
values can be easily shared between modules and also between commandline
arguments of different scripts.
"""

from collections import OrderedDict
from types import MappingProxyType
from typing import Final

# lowest mapping quality (MAPQ) value to allow for RNAseq reads
# Rationale for a default value of 1:
#   RNA aligners such as STAR typically reserve MAPQ=255 for unique alignments
#   and then have some heuristic for decreasing MAPQ as a function of the number
#   of locations to which a read can map.
#   Continuing to use STAR as an example, here's a guide to its MAPQ values:
#       255 = uniquely mapped reads
#       3 = read maps to 2 locations
#       2 = read maps to 3 locations
#       1 = reads maps to 4-9 locations
#       0 = reads maps to 10 or more locations
#   (from http://seqanswers.com/forums/archive/index.php/t-27470.html)
#   Since there's no bound on just how bad MAPQ=0 really can be, it seems
#   wise to exclude those reads but still allow 9 candidate locations
#   per read.
#
#   The exact numbers differ with other aligners but the basic principle is the
#   same: MAPQ=0 might have an extremely large number of mapping locations
#   (probably due to low complexity of the sequence) but anything with MAPQ=1
#   is probably useful.
MIN_READ_MAPPING_QUALITY = 1

# use a read even if it's been marked as a duplicate?
USE_DUPLICATE_READS = False

# use a read even at a location that isn't its primary alignment?
USE_SECONDARY_ALIGNMENTS = True

# Merge overlapping mates before assembly, retaining raw alignment counts.
MERGE_OVERLAPPING_FRAGMENTS = True

# htslib threads used to decompress BAM/CRAM input
NUM_RNA_DECOMPRESSION_THREADS = 1
DEFAULT_NUM_WORKERS = 1
DEFAULT_NC_ORF_CATALOG = "bundled"
DEFAULT_SV_SOURCE_PROFILE: Final = "standard"
# Evidence exports retain every hypothesis, unlike ordinary reconstruction.
ALL_PROTEIN_SEQUENCES = 0

# Context on each side of a variant for the reference-context inspection tool.
# Protein creation derives its context size from the requested cDNA length.
REFERENCE_CONTEXT_SIZE = 30

# number of nucleotides to extract from RNAseq reads around each variant
VARIANT_SEQUENCE_LENGTH = 90

# minimum number of reads supporting each nucleotide of a
# variant coding sequence
MIN_VARIANT_SEQUENCE_COVERAGE = 2

# minimum Phred base quality required to extend read flanks outward from the
# variant locus during cDNA assembly (mirrors N-base trimming so Q2-Q9 read-end
# sequencing decay does not fracture consensus support; 0 disables trimming)
MIN_FLANK_BASE_QUALITY = 10

# Supplied fusion transcripts are an additive, direct-junction evidence path.
FUSION_PEPTIDE_LENGTHS = (8, 9, 10, 11)
MIN_FUSION_FRAGMENTS = 2

# Competing interpretations of one locus: exonic bases added on each side of the
# compared window, and fragments needed to call an interpretation supported.
INTERPRETATION_FLANK = 10
MIN_INTERPRETATION_FRAGMENTS = 2

# number of nucleotides shared between reference and variant sequence
# before variant for reference contexts used to establish ORF
MIN_TRANSCRIPT_PREFIX_LENGTH = 10

# maximum number of mismatching nucleotides between reference and variant
# prefix sequences
MAX_REFERENCE_TRANSCRIPT_MISMATCHES = 2

# whether to include mismatches after a variant locus toward the
# MAX_REFERENCE_TRANSCRIPT_MISMATCHES count
COUNT_MISMATCHES_AFTER_VARIANT = False

# A centered single-residue mutation with 24 residues on either side covers
# every mutation-containing 25mer (2 * 25 - 1 = 49 residues).
PROTEIN_CONTEXT_PEPTIDE_LENGTH = 25


def protein_sequence_length_for_peptide_length(peptide_length):
    """Context covering every peptide window around a centered changed residue."""
    return 2 * peptide_length - 1


PROTEIN_SEQUENCE_LENGTH = protein_sequence_length_for_peptide_length(PROTEIN_CONTEXT_PEPTIDE_LENGTH)
PROTEIN_SEQUENCE_PREFERENCE = "balanced"
MIN_PROTEIN_SEQUENCE_SUPPORT_FRACTION = 0.85

# number of protein sequences we want to return per variant
MAX_PROTEIN_SEQUENCES_PER_VARIANT = 1

# run overlap assembly algorithm to construct variant
# sequences from multiple reads which only partially
# overlap (rather than fully spanning a coding sequence)
VARIANT_SEQUENCE_ASSEMBLY = True

# Only merge variant cDNA sequences which at least share
# this number of nucleotides. Should be sufficiently high
# to minimize false assembly of isoforms which don't
# actually exist.
MIN_VARIANT_SEQUENCE_ASSEMBLY_OVERLAP_SIZE = 30

# Public, read-only constructor keywords. None requests adaptive length.
# PROTEIN_SEQUENCE_LENGTH is the resolved length at the default peptide size.
PROTEIN_SEQUENCE_DEFAULTS = MappingProxyType(dict(
    protein_sequence_length=None,
    min_variant_sequence_coverage=MIN_VARIANT_SEQUENCE_COVERAGE,
    min_transcript_prefix_length=MIN_TRANSCRIPT_PREFIX_LENGTH,
    max_transcript_mismatches=MAX_REFERENCE_TRANSCRIPT_MISMATCHES,
    count_mismatches_after_variant=COUNT_MISMATCHES_AFTER_VARIANT,
    max_protein_sequences_per_variant=MAX_PROTEIN_SEQUENCES_PER_VARIANT,
    variant_sequence_assembly=VARIANT_SEQUENCE_ASSEMBLY,
    min_assembly_overlap_size=MIN_VARIANT_SEQUENCE_ASSEMBLY_OVERLAP_SIZE,
    protein_sequence_preference=PROTEIN_SEQUENCE_PREFERENCE,
    protein_context_peptide_length=PROTEIN_CONTEXT_PEPTIDE_LENGTH,
    min_protein_sequence_support_fraction=MIN_PROTEIN_SEQUENCE_SUPPORT_FRACTION,
    min_flank_base_quality=MIN_FLANK_BASE_QUALITY,
))

# include raw unscreened sequences from reads if they were clipped by the aligner
USE_SOFT_CLIPPED_BASES = False

# default soft-clip policy for ReadCollector:
# - "screened": strip technical clips (adapters/primers, poly-A/T, low-Q decay,
#   singletons) while rescuing biological clips (complex variants, annotated
#   splices, and anchor-locked multi-fragment consensus)
# - "drop": drop all unscreened clips (retaining annotated splice rescue when enabled)
# - "keep": retain all terminal soft-clipped bases (equivalent to use_soft_clipped_bases=True)
SOFT_CLIP_POLICIES = ("screened", "drop", "keep")
SOFT_CLIP_POLICY = "screened"

# when USE_SOFT_CLIPPED_BASES is False, rescue terminal soft-clipped bases
# whose alignment terminates at an annotated exon splice boundary and whose
# sequence matches the adjacent annotated exon across the splice junction
RESCUE_ANNOTATED_SPLICE_CLIPS = True

# Missing QUAL is unknown confidence, not evidence that the sequence is bad.
USE_READS_WITHOUT_BASE_QUALITIES = True

# End annotation and derived trimming are opt-in; raw alignments never change.
INFER_READ_ENDS = False
TRIM_ADAPTERS = False
TRIM_POLY_A = False

# Treat a GRCh37 BAM contig named chrM or M as the rCRS (matching MT) when its
# header length is 16,569 bp, as in GENCODE's GRCh37, rather than by name alone.
MATCH_MITOCHONDRION_BY_LENGTH = False
READ_END_PROFILE = None
READ_END_WINDOW = 200
MIN_ADAPTER_OVERLAP = 12
MAX_ADAPTER_ERROR_RATE = 0.15
MIN_POLY_A_LENGTH = 12
MAX_POLY_A_ERROR_RATE = 0.1

# minimum number of RNA reads supporting a variant allele
MIN_NUM_RNA_ALT_READS = 3

# minimum number of total RNA fragments supporting a variant allele,
# differs from MIN_NUM_RNA_ALT_READS for paired end sequencing but is the same
# for single-end sequencing
MIN_NUM_RNA_ALT_FRAGMENTS = 2

# minimum ratio of # alt reads / # total overlapping reads
MIN_FRACTION_RNA_ALT_READS = 0.005  # (at least e.g. 3 in 600)

# minimum ratio of # alt fragments / # total overlapping fragments
MIN_FRACTION_RNA_ALT_FRAGMENTS = 0.005  # (at least e.g. 3 in 600)

# maximum number of RNA reads supporting a reference allele
MAX_NUM_RNA_REF_READS = 10 ** 9

# maximum number of total RNA fragments supporting a reference allele
MAX_NUM_RNA_REF_FRAGMENTS = 10 ** 9

# maximum ratio of # ref reads / # total overlapping reads
MAX_FRACTION_RNA_REF_READS = 1.0

# maximum ratio of # ref fragments / # total overlapping fragments
MAX_FRACTION_RNA_REF_FRAGMENTS = 1.0

# maximum number of RNA reads supporting other (non-ref/non-alt) alleles
MAX_NUM_RNA_OTHER_READS = 10 ** 9

# maximum number of RNA fragments supporting other (non-ref/non-alt) alleles
MAX_NUM_RNA_OTHER_FRAGMENTS = 10 ** 9

# maximum ratio of # other (non-ref/non-alt) reads / # total overlapping reads
MAX_FRACTION_RNA_OTHER_READS = 0.5

# maximum ratio of # other fragments (non-ref/non-alt) / # total overlapping fragments
MAX_FRACTION_RNA_OTHER_FRAGMENTS = 0.5

# At loci where there is RNA support for both the alt allele and other
# non-reference alleles, we want the number of reads supporting the alt
# to be at least this many times greater than the total counts for the
# third and fourth alleles.
MIN_RATIO_RNA_ALT_TO_OTHER_FRAGMENTS = 3.0

# number of RNA fragments two variants must share, with compatible placements,
# before we say that they are phased
MIN_SHARED_FRAGMENTS_FOR_PHASING = 2

# chance that an RNA read shows the wrong allele (ref or alt) at a variant's
# locus, from sequencing error, RNA editing or mismapping; IsovarReadPhasing.in_cis
# counts a combination of two variants' alleles as present only when it's on
# more fragments than such errors explain
PHASING_ERROR_RATE = 0.01

# one-sided binomial p-value at or below which those fragments aren't errors:
# about the chance of a false cis or trans per pair when the error rate is right
MAX_P_VALUE_FOR_PHASING = 0.05


DEFAULT_FILTER_THRESHOLDS = OrderedDict([
    ("min_num_alt_reads", MIN_NUM_RNA_ALT_READS),
    ("min_num_alt_fragments", MIN_NUM_RNA_ALT_FRAGMENTS),
    ("min_fraction_alt_reads", MIN_FRACTION_RNA_ALT_READS),
    ("min_fraction_alt_fragments", MIN_FRACTION_RNA_ALT_FRAGMENTS),
    ("max_num_ref_reads", MAX_NUM_RNA_REF_READS),
    ("max_num_ref_fragments", MAX_NUM_RNA_REF_FRAGMENTS),
    ("max_fraction_ref_reads", MAX_FRACTION_RNA_REF_READS),
    ("max_fraction_ref_fragments", MAX_FRACTION_RNA_REF_FRAGMENTS),
    ("max_num_other_reads", MAX_NUM_RNA_OTHER_READS),
    ("max_num_other_fragments", MAX_NUM_RNA_OTHER_FRAGMENTS),
    ("max_fraction_other_reads", MAX_FRACTION_RNA_OTHER_READS),
    ("max_fraction_other_fragments", MAX_FRACTION_RNA_OTHER_FRAGMENTS),
    ("min_ratio_alt_to_other_fragments", MIN_RATIO_RNA_ALT_TO_OTHER_FRAGMENTS),
])

DEFAULT_FILTER_FLAGS = [
    "has_protein_changing_predicted_effect",
    "has_mutant_protein_sequence_from_rna",
    "protein_sequence_contains_mutation",
]

# Static mutation-evidence figures; shared by the plotting API and CLI.
PLOT_COMPARE_ASSEMBLY = False
PLOT_ALL_PROTEINS = False
PLOT_PROTEIN_ROWS_PER_PAGE = 10
PLOT_DPI = 600
PLOT_OVERVIEW_DPI = 300
PLOT_WIDTH = 16
PLOT_MAX_ROWS = 20
PLOT_VIEW = "all"
PLOT_VIEWS = ("all", "protein", "coverage", "reads", "assembly", "transcripts")
PLOT_OUTPUT_DIRECTORY = "isovar-figures"

# Exploratory RNA reconstruction around a nominated SV (``isovar sv-rna``).
# Exact collinear CDS match needed to transfer a reading frame:
SV_MIN_ANCHOR_BASES = 18
# Exact, coordinate-anchored overlap needed to extend a path:
SV_MIN_OVERLAP = 30
# Fragments for an unattributed junction to seed a path, or for an extension
# branch to prune a weaker disagreeing alternative (which is reported):
SV_MIN_ALTERNATIVE_FRAGMENTS = 2
SV_MIN_ALTERNATIVE_FRACTION = 0.1
# A base/small-indel alternative must also reach this fraction of the best
# branch, so systematic long-read errors do not fork paths (het alleles pass):
SV_MIN_LOCAL_VARIANT_FRACTION = 0.5
# Resource limits; reaching one is reported, never silent:
SV_MAX_RECORDS = 10000
# Integrated SV discovery shares these limits across all oriented views.
SV_MAX_SCANNED_RECORDS = 100000
# Allow two complete orientations of a typical DEL/DUP. Long reads are
# independently constrained by the number of bases materialized.
SV_MAX_READ_GROUPS = 2 * SV_MAX_RECORDS
SV_MAX_SEGMENT_PLACEMENTS = 64
SV_MAX_QUERY_BASES = 5000000
SV_TIMEOUT_SECONDS = 30
SV_MAX_QUERIES = 1000
SV_MAX_PATHS = 100
# Segments built to extend one path end; the furthest-reaching are used.
SV_MAX_EXTENSION_SEGMENTS = 200
SV_ASSEMBLE = True
# Bases searched to either side of each nominated breakpoint:
SV_BREAKPOINT_WINDOW = 1000
# Junction bases an aligner may place past a breakpoint (unverified homology):
SV_MAX_BREAKPOINT_SHIFT = 10
# Unannotated joins this close to an annotated junction are aligner wobble:
SV_ANNOTATED_JUNCTION_TOLERANCE = 5
# Exploratory ATG candidates are separate from annotated CDS translations.
SV_MIN_ORF_AMINO_ACIDS = 15
SV_MAX_ORF_CANDIDATES = 100
# Splice-linked inclusion of an intronic ORF start (priority 3): conservative
# evidence gates over the linked interval, not calibrated probabilities.
SV_INCLUSION_MIN_SPLICE_ANCHOR_BASES = 8
SV_INCLUSION_MIN_BASE_QUALITY = 20
SV_INCLUSION_MIN_MAPPING_QUALITY = 20
# STAR writes MAPQ 255 for unique alignments, which the SAM specification
# otherwise reserves for "unavailable". By default 255 passes the inclusion
# MAPQ gate as a unique alignment; set False for aligners which use 255 to
# mean unavailable.
SV_INCLUSION_MAPQ_255_IS_UNIQUE = True

# Common original-RNA path collector defaults (shared by ReadCollector.for_rna_paths
# and CLI path commands so parser construction stays import-light).
RNA_PATH_READ_COLLECTOR_DEFAULTS = dict(
    use_secondary_alignments=True,
    min_mapping_quality=0,
    use_soft_clipped_bases=False,
    use_reads_without_base_qualities=True,
)

# Shared CLI choice constants and defaults kept free of heavy library imports.
GDC_REFERENCE = "GRCh38.d1.vd1"
CTA_GENE_SET = "oncoref-cta"
CELL_RECONSTRUCTION_MODES = ("sample", "library", "cell", "group")
PATIENT_BACKGROUND_BASELINES = ("focal", "supplied_somatic_haplotype")
SV_SOURCE_PROFILE_NAMES = ("standard", "colo829_paulin_paz_v2", "hcc1395_svscope_2026")
RNA_ORIGIN_DEFAULTS = dict(
    min_base_quality=20,
    min_context_bases=30,
    max_edit_fraction=0.05,
    min_edit_margin=3,
)
