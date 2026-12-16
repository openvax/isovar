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
Shared input-flag helpers defining Isovar's unified CLI input vocabulary (#656).

Canonical spellings:
- ``--bam``: indexed BAM/CRAM RNA alignments (defined in ``rna_args.py``)
- ``--input``: structured JSON / JSON.gz specification or upstream Isovar export
- ``--manifest``: multi-source or cohort manifest JSON
- ``--genome``: Varcode/PyEnsembl reference genome name or Ensembl release
- ``--genome-fasta``: local reference genome FASTA file
- ``--gtf``: local versioned transcript/CDS GTF annotation
- ``--sample-id``: sample identifier scoping read/event records
- ``--source``: read-set / library identifier
- ``--library-cache``: reusable original-RNA index directory
- ``--scratch-dir``: directory for temporary disk indexes
"""


def add_input_arg(
    parser,
    *,
    required=True,
    help="Input JSON (or .json.gz) file",
    action="store",
    type=str,
    metavar="FILE",
    dest="input",
    group=None,
):
    """Add canonical ``--input FILE`` option."""
    target = group if group is not None else parser
    return target.add_argument(
        "--input",
        dest=dest,
        required=required,
        action=action,
        type=type,
        metavar=metavar,
        help=help,
    )


def add_manifest_arg(
    parser,
    *,
    required=True,
    help="Input manifest JSON file",
    type=str,
    metavar="FILE",
    dest="manifest",
    group=None,
):
    """Add canonical ``--manifest FILE`` option."""
    target = group if group is not None else parser
    return target.add_argument(
        "--manifest",
        dest=dest,
        required=required,
        type=type,
        metavar=metavar,
        help=help,
    )


def add_sample_id_arg(
    parser,
    *,
    required=False,
    help="Sample the reads came from",
    dest="sample_id",
    group=None,
):
    """Add canonical ``--sample-id`` option."""
    target = group if group is not None else parser
    return target.add_argument(
        "--sample-id",
        dest=dest,
        required=required,
        help=help,
    )


def add_source_arg(
    parser,
    *,
    required=False,
    help="Identity of the original RNA read set (default: --bam)",
    dest="source",
    metavar="SOURCE",
    group=None,
):
    """Add canonical ``--source`` option."""
    target = group if group is not None else parser
    return target.add_argument(
        "--source",
        dest=dest,
        required=required,
        metavar=metavar,
        help=help,
    )


def add_genome_fasta_arg(
    parser,
    *,
    required=False,
    help="Reference genome FASTA file",
    metavar="FILE",
    dest="genome_fasta",
    group=None,
):
    """Add canonical ``--genome-fasta FILE`` option."""
    target = group if group is not None else parser
    return target.add_argument(
        "--genome-fasta",
        dest=dest,
        required=required,
        metavar=metavar,
        help=help,
    )


def add_gtf_arg(
    parser,
    *,
    required=False,
    help="Local, versioned transcript/CDS annotation GTF",
    metavar="FILE",
    dest="gtf",
    group=None,
):
    """Add canonical ``--gtf FILE`` option."""
    target = group if group is not None else parser
    return target.add_argument(
        "--gtf",
        dest=dest,
        required=required,
        metavar=metavar,
        help=help,
    )


def add_library_cache_arg(
    parser,
    *,
    help="Reusable original-RNA index directory",
    metavar="DIR",
    dest="library_cache",
    group=None,
):
    """Add canonical ``--library-cache DIR`` option."""
    target = group if group is not None else parser
    return target.add_argument(
        "--library-cache",
        dest=dest,
        metavar=metavar,
        help=help,
    )


def add_scratch_dir_arg(
    parser,
    *,
    help="Directory for temporary disk indexes",
    metavar="DIR",
    dest="scratch_dir",
    type=str,
    group=None,
):
    """Add canonical ``--scratch-dir DIR`` option."""
    target = group if group is not None else parser
    return target.add_argument(
        "--scratch-dir",
        dest=dest,
        type=type,
        metavar=metavar,
        help=help,
    )
