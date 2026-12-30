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
Count reads and fragments supporting the ref, alt and other alleles at each
variant locus.
"""

from .base_quality_args import add_base_quality_args, base_quality_policy_from_args
from .commands import run_dataframe_command
from .input_args import add_sample_id_arg, add_source_arg
from .output_args import add_output_args
from .rna_args import (
    allele_counts_dataframe_from_args,
    cram_reference_from_args,
    enable_multi_bam_args,
    make_rna_reads_arg_parser,
    read_collector_from_args,
    sample_manifest_from_args,
)
from .validation import (
    CommandInputError,
    check_outputs,
    genome_from_variants,
    protected_input_paths,
    variant_collection_from_args,
)


def make_parser(prog=None):
    p = add_output_args(
        make_rna_reads_arg_parser(prog=prog, description=__doc__, allow_multiple_bams=True),
        filename="isovar-allele-counts.csv",
        description="Output table of read and fragment counts",
    )
    enable_multi_bam_args(p)
    cells = p.add_argument_group("Cell/UMI labels (single-cell data)")
    cells.add_argument(
        "--cell-umi-labels", action="store_true",
        help="Add num_{ref,alt,other}_{umis,cells,unlabeled_reads,unknown_library_reads}, "
             "{ref,alt,other}_{umis,cells}_complete and num_cells_with_ref_and_alt columns from "
             "CB/UB tags; needs --sample-id")
    add_sample_id_arg(p, help="Sample ID for cell labels or pooled technical libraries", group=cells)
    add_source_arg(p, help="Identity of the read set (default: --bam)", group=cells)
    add_base_quality_args(p)
    return p


def _counts(args):
    if args.cell_umi_labels and not args.sample_id:
        raise CommandInputError("--cell-umi-labels needs --sample-id")
    if not args.cell_umi_labels and (args.source or (args.sample_id and not args.rna_combine_alignment_files)):
        raise CommandInputError("--sample-id and --source only apply with --cell-umi-labels "
                                "except for --sample-id with --rna-combine-alignment-files")
    policy = base_quality_policy_from_args(args)
    manifest = sample_manifest_from_args(args)
    if getattr(args, "output", None) is not None:
        check_outputs(
            args,
            "output",
            extra_inputs=protected_input_paths(args, manifest=manifest),
            allow_stdout=True,
        )
    if manifest is not None:
        if args.cell_umi_labels:
            raise CommandInputError(
                "--cell-umi-labels is not yet supported with --sample-manifest or multiple --bam inputs"
            )
        from ..sample_manifest import sample_allele_counts_to_dataframe

        variants = variant_collection_from_args(args)
        cram_ref = cram_reference_from_args(
            args,
            genome=genome_from_variants(variants),
            manifest=manifest,
        )
        try:
            return sample_allele_counts_to_dataframe(
                variants=variants,
                manifest=manifest,
                read_collector=read_collector_from_args(args),
                decompression_threads=args.num_rna_decompression_threads,
                reference_filename=cram_ref,
                base_quality_policy=policy,
            )
        except (OSError, ValueError) as error:
            raise CommandInputError(str(error)) from error
    return allele_counts_dataframe_from_args(args)


def run(args=None, *, prog=None):
    run_dataframe_command(make_parser(prog), _counts, args)
