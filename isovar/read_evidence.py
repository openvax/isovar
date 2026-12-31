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
Collect AlleleReads overlapping each variant grouped by whether
they support the reference, somatic allele, or some other allele.
"""

from dataclasses import dataclass

from .allele_read_helpers import split_reads_into_ref_alt_other
from .variant_helpers import trim_variant
from .value_object import ValueObject


@dataclass(frozen=True, slots=True)
class LocusReadActivity:
    """Lightweight alignment-activity summary collected during local read extraction.

    Captures observed read length and unconsumed breakpoint signals from the
    single local BAM/CRAM fetch without performing any extra alignment seeks.
    """

    max_read_length: int = 0
    has_unconsumed_soft_clips: bool = False
    has_split_alignments: bool = False
    has_unmapped_mate_reads: bool = False
    has_event_splice_skip: bool = False

    @property
    def has_breakpoint_signal(self) -> bool:
        """Whether local inspection observed soft-clips, split/SA, OEA, or event-matching N-skips."""
        return (
            self.has_unconsumed_soft_clips
            or self.has_split_alignments
            or self.has_unmapped_mate_reads
            or self.has_event_splice_skip
        )

    def merged_with(self, other: "LocusReadActivity") -> "LocusReadActivity":
        """Combine activity summaries across multiple libraries at the same locus."""
        return LocusReadActivity(
            max_read_length=max(self.max_read_length, other.max_read_length),
            has_unconsumed_soft_clips=(
                self.has_unconsumed_soft_clips or other.has_unconsumed_soft_clips
            ),
            has_split_alignments=self.has_split_alignments or other.has_split_alignments,
            has_unmapped_mate_reads=self.has_unmapped_mate_reads or other.has_unmapped_mate_reads,
            has_event_splice_skip=self.has_event_splice_skip or other.has_event_splice_skip,
        )


class LocusActivityAccumulator:
    """Mutable per-locus builder converted to :class:`LocusReadActivity` after a fetch loop."""

    __slots__ = (
        "max_read_length",
        "has_unconsumed_soft_clips",
        "has_split_alignments",
        "has_unmapped_mate_reads",
        "has_event_splice_skip",
    )

    def __init__(self) -> None:
        self.max_read_length = 0
        self.has_unconsumed_soft_clips = False
        self.has_split_alignments = False
        self.has_unmapped_mate_reads = False
        self.has_event_splice_skip = False

    def freeze(self) -> LocusReadActivity:
        """Return an immutable :class:`LocusReadActivity` snapshot."""
        return LocusReadActivity(
            max_read_length=self.max_read_length,
            has_unconsumed_soft_clips=self.has_unconsumed_soft_clips,
            has_split_alignments=self.has_split_alignments,
            has_unmapped_mate_reads=self.has_unmapped_mate_reads,
            has_event_splice_skip=self.has_event_splice_skip,
        )


class ReadEvidence(ValueObject):
    """
    This class represents the reads at a variant locus partitioned
    by allele (ref/alt/other) relative to a variant.

    Collected segments with conflicting allele calls across placements are
    retained in ``other_reads``, not treated as definitive ref/alt evidence.
    """

    __slots__ = [
        "trimmed_base1_start",
        "trimmed_ref",
        "trimmed_alt",
        "ref_reads",
        "alt_reads",
        "other_reads"
    ]

    @classmethod
    def from_variant_and_allele_reads(
            cls,
            variant,
            allele_reads):
        """
        Create a GroupedAlleleReads object from a variant and the set of reads overlapping
        the location of that variant.

        Parameters
        ----------
        variant : varcode.Variant

        allele_reads : list of AlleleRead

        Returns GroupedAlleleReads

        """
        trimmed_base1_start, trimmed_ref, trimmed_alt = \
            trim_variant(variant)
        ref_reads, alt_reads, other_reads = split_reads_into_ref_alt_other(
            ref=trimmed_ref,
            alt=trimmed_alt,
            overlapping_reads=allele_reads)
        return cls(
            trimmed_base1_start=trimmed_base1_start,
            trimmed_ref=trimmed_ref,
            trimmed_alt=trimmed_alt,
            ref_reads=ref_reads,
            alt_reads=alt_reads,
            other_reads=other_reads)

    def __init__(
            self,
            trimmed_base1_start,
            trimmed_ref,
            trimmed_alt,
            ref_reads,
            alt_reads,
            other_reads):
        """
        Parameters
        ----------
        trimmed_base1_start : int
            Base-1 inclusive genomic position indicating start of variant,
            trimmed to avoid any shared prefix between the ref and alt sequences

        trimmed_ref : str
            Reference allele, trimmed to avoid any shared prefix with the alt
            sequence.

        trimmed_alt : str
            Alternate allele, trimmed to avoid any shared prefix with the ref
            sequence.

        ref_reads : list of AlleleRead
            Reads supporting the reference allele

        alt_reads : list of AlleleRead
            Reads supporting the alt allele

        other_reads : list of AlleleRead
            Reads supporting some allele other than ref or alt.
        """
        self.trimmed_base1_start = trimmed_base1_start
        self.trimmed_ref = trimmed_ref
        self.trimmed_alt = trimmed_alt
        self.ref_reads = ref_reads
        self.alt_reads = alt_reads
        self.other_reads = other_reads

    @property
    def ref_read_names(self):
        """
        Names of reads which match the ref allele

        Returns set of str
        """
        return {r.name for r in self.ref_reads}

    @property
    def alt_read_names(self):
        """
        Names of reads which match the alt allele

        Returns set of str
        """
        return {r.name for r in self.alt_reads}

    @property
    def other_read_names(self):
        """
        Names of reads which match non-ref/non-alt alleles

        Returns set of str
        """
        return {r.name for r in self.other_reads}
