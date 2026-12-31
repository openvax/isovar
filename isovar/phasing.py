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

"""In-cis read phasing and binomial error-rate testing across nearby variants."""

from collections import defaultdict
from collections.abc import Mapping
from itertools import combinations
from math import exp, lgamma, log, log1p

from .chimeric_alignment import compatible_phasing_alignments
from .default_parameters import (
    MAX_P_VALUE_FOR_PHASING,
    MIN_SHARED_FRAGMENTS_FOR_PHASING,
    PHASING_ERROR_RATE,
)
from .phase_group import PhaseGroup
from .read_identity import alignment_constraints, fragment_ids
from .transcript_edit_helpers import transcript_assembly_edit_sort_key
from .variant_helpers import same_biological_allele


def _binomial_tail(count, trials, rate):
    """P(X >= count) for X ~ Binomial(trials, rate), with 0 < rate < 1."""
    if count <= 0:
        return 1.0
    total, scale = 0.0, lgamma(trials + 1)
    for successes in range(count, trials + 1):
        term = exp(scale - lgamma(successes + 1) - lgamma(trials - successes + 1)
                   + successes * log(rate) + (trials - successes) * log1p(-rate))
        total += term
        # Past the mean the terms only shrink.
        if successes > trials * rate and term <= 1e-17 * total:
            break
    return min(total, 1.0)


def reads_for_allele(result, allele):
    """``result``'s ref/alt/other reads; names for legacy inputs.

    Parameters
    ----------
    result : object
        Read-evidence/result object with allele read attributes.
    allele : str
        ref, alt or other.

    Returns
    -------
    iterable
        Original allele observations; legacy name-only inputs retain their existing fallback.
    """
    reads = getattr(result, allele + "_reads", None)
    if reads is None:
        reads = getattr(result, allele + "_read_names", ())
    return reads


def validate_phasing_rates(phasing_error_rate, max_p_value_for_phasing):
    """Validate the global phasing error and significance probabilities.

    Parameters
    ----------
    phasing_error_rate, max_p_value_for_phasing : float
        Probabilities strictly between zero and one.

    Returns
    -------
    None
        Raises ValueError for a value outside the open unit interval.
    """
    for name, value in (("phasing_error_rate", phasing_error_rate),
                        ("max_p_value_for_phasing", max_p_value_for_phasing)):
        if not 0 < value < 1:
            raise ValueError("%s must be between 0 and 1, not %r" % (name, value))


def validate_locus_error_rates(error_rates):
    """Copy externally calibrated (ref-to-alt, alt-to-ref) probabilities.

    Parameters
    ----------
    error_rates : mapping or None
        Variants to (ref-to-alt, alt-to-ref) calibrated error probabilities.

    Returns
    -------
    dict
        Validated copy of the supplied rates; None becomes an empty mapping.
    """
    if error_rates is not None and not isinstance(error_rates, Mapping):
        raise ValueError("phasing_error_rates must be a mapping from variants to rate pairs")
    result = {}
    for variant, rates in (error_rates or {}).items():
        try:
            ref_to_alt, alt_to_ref = rates
            valid = all(0 <= value < 1 for value in (ref_to_alt, alt_to_ref))
        except (TypeError, ValueError):
            valid = False
        if not valid:
            raise ValueError("phasing_error_rates must contain two probabilities in [0, 1)")
        result[variant] = (float(ref_to_alt), float(alt_to_ref))
    return result


def locus_error_rates(variant, error_rates, floor):
    """Resolve two directional locus error rates with an explicit floor.

    Parameters
    ----------
    variant : varcode.Variant
        Literal allele and its declared reference identity.
    error_rates : mapping
        Validated variant-specific error pairs.
    floor : float
        Minimum probability used for either direction and for missing loci.

    Returns
    -------
    tuple[float, float]
        Ref-to-alt and alt-to-ref rates, each at least the floor.
    """
    return tuple(max(floor, rate) for rate in error_rates.get(variant, (floor, floor)))


def has_unmeasured_ref_reads(result) -> bool:
    """Return True when ``result`` is a non-literal junction SV whose ``ref_reads`` are unmeasured.

    Breakpoint-window SV reconstruction collects alt-supporting chimeric/split
    witnesses without collecting wild-type reference reads at the breakpoint.
    Treating an empty ``ref_reads`` tuple as measured zero would break the
    four-gamete nested-subclone guard and let sequencing errors false-phase as cis.
    """
    variant = getattr(result, "variant", None)
    if not getattr(variant, "is_structural", False):
        return False
    sv_res = getattr(result, "sv_rna_result", None)
    if isinstance(sv_res, Mapping) and sv_res.get("resolution_mode") == "literal_alt_assembly":
        return False
    return not bool(reads_for_allele(result, "ref"))


def assess_four_gamete(
        both, first, second, neither,
        min_shared_fragments_for_phasing=MIN_SHARED_FRAGMENTS_FOR_PHASING,
        phasing_error_rate=PHASING_ERROR_RATE,
        max_p_value_for_phasing=MAX_P_VALUE_FOR_PHASING,
        first_error_rates=None, second_error_rates=None,
        first_ref_unmeasured=False, second_ref_unmeasured=False):
    """Cis, trans or ``None`` for two variants in the run, from their fragment table.

    Parameters
    ----------
    both, first, second, neither : int
        Unambiguous original-fragment counts for ALT/ALT, ALT/REF, REF/ALT and REF/REF.
    min_shared_fragments_for_phasing : int
        Minimum fragments for an observed combination.
    phasing_error_rate : float
        Default directional observation error probability.
    max_p_value_for_phasing : float
        Maximum binomial-tail probability accepted as evidence.
    first_error_rates, second_error_rates : tuple[float, float], optional
        Directional locus-specific (ref-to-alt, alt-to-ref) rates.
    first_ref_unmeasured, second_ref_unmeasured : bool, optional
        When True, that variant's reference allele was not measured (e.g. a
        junction-reconstructed SV whose ``ref_reads`` is empty). When the other
        locus shows significant REF evidence on that variant's ALT fragments,
        nested-subclone cis cannot be inferred from an unmeasured zero cell.

    Returns
    -------
    bool or None
        True for supported cis, False for trans, None for unresolved evidence.
    """
    first_ra, first_ar = first_error_rates or (phasing_error_rate,) * 2
    second_ra, second_ar = second_error_rates or (phasing_error_rate,) * 2

    def present(count, neighbour, other_neighbour, rate):
        # Enough fragments, and more than errors at either locus leak in
        # from the two neighbouring combinations' fragments together.
        return (count >= min_shared_fragments_for_phasing and _binomial_tail(
            count, count + neighbour + other_neighbour, rate)
            <= max_p_value_for_phasing)
    # A binomial with the larger incoming error probability dominates either
    # neighbour's leakage. Preserve the previous conservative trial count.
    together = present(both, first, second, max(first_ra, second_ra))
    first_alone = present(first, neither, both, max(first_ra, second_ar))
    second_alone = present(second, neither, both, max(second_ra, first_ar))
    if together:
        if first_alone and second_alone:
            return None
        if first_ref_unmeasured and first_alone:
            return None
        if second_ref_unmeasured and second_alone:
            return None
        return True
    if first_alone and second_alone:
        return False
    return None


def variant_order_key(variant):
    """Return a deterministic ordering key for literal and structural variants.

    Parameters
    ----------
    variant : varcode.Variant or varcode.StructuralVariant
        Variant to order without changing coordinates or normalizing alleles.

    Returns
    -------
    tuple
        Contig, start, REF, ALT, structural flag, and description tie-breaker.
    """
    contig = getattr(variant, "contig", None)
    start = getattr(variant, "start", None)
    ref = getattr(variant, "ref", None)
    alt = getattr(variant, "alt", None)
    if (
        not getattr(variant, "is_structural", False)
        and contig is not None
        and start is not None
        and ref is not None
        and alt is not None
    ):
        return (str(contig), int(start), str(ref), str(alt), 0, "")
    return (
        "" if contig is None else str(contig),
        -1 if start is None else int(start),
        "" if ref is None else str(ref),
        "" if alt is None else str(alt),
        1 if getattr(variant, "is_structural", False) else 0,
        str(getattr(variant, "short_description", "") or ""),
    )


def create_variant_to_top_protein_sequence_dict(isovar_results):
    """
    Create dictionary from variant to its top translated protein sequence.

    Variants without an assembled protein sequence are mapped to None.
    """
    return {
        isovar_result.variant: (
            isovar_result.top_protein_sequence
            if isovar_result.has_mutant_protein_sequence_from_rna
            else None
        )
        for isovar_result in isovar_results
    }


def phasing_support(variant_to_reads):
    """Build pairwise edges from compatible observations, once per fragment.

    Parameters
    ----------
    variant_to_reads : mapping
        Variant/hypothesis keys to original read observations.

    Returns
    -------
    tuple[dict, dict]
        Symmetric pairwise sets of compatible original fragments and a separate
        fragment-to-display-name mapping; display names never replace scoped identity.

    Notes
    -----
    Alternative observations are hypotheses, not simultaneous constraints.
    A pair needs at least one jointly compatible choice. Reuse the assembly
    rule for linear placements and complementary mates. Different placements
    of one segment require reciprocal, compatible supplementary-path evidence.

    Metadata-free reads/IDs retain legacy name-only semantics. Public names
    are kept separately and never substituted for scoped evidence IDs.
    """
    observations = defaultdict(lambda: defaultdict(list))
    names_by_id = {}
    for variant, reads in variant_to_reads.items():
        for read in reads:
            sa = getattr(read, "source_alignments", ())
            if len(sa) == 1:
                seg_key, placement = sa[0]
                fragment = seg_key[:2]
                observations[fragment][variant].append((seg_key, placement, read))
                names_by_id[fragment] = getattr(read, "name", read)
            else:
                constraints = alignment_constraints((read,))
                for fragment in fragment_ids((read,)):
                    observations[fragment][variant].append((None, constraints, read))
                    names_by_id[fragment] = getattr(read, "name", read)
    support = defaultdict(dict)
    for fragment, by_variant in observations.items():
        if len(by_variant) < 2:
            continue
        seen_placement = {}
        has_conflict = False
        for obs_list in by_variant.values():
            for seg_key, placement_or_constraints, _ in obs_list:
                if seg_key is not None:
                    prev = seen_placement.get(seg_key)
                    if prev is None:
                        seen_placement[seg_key] = placement_or_constraints
                    elif prev != placement_or_constraints:
                        has_conflict = True
                        break
                else:
                    for segment, placement in placement_or_constraints.items():
                        prev = seen_placement.get(segment)
                        if prev is None:
                            seen_placement[segment] = placement
                        elif prev != placement:
                            has_conflict = True
                            break
                    if has_conflict:
                        break
            if has_conflict:
                break
        if not has_conflict:
            # Every segment of this fragment has one unique placement across all
            # observed variants, so every variant pair is jointly compatible (#89).
            for variant, other in combinations(by_variant.keys(), 2):
                shared = support[variant].setdefault(other, set())
                shared.add(fragment)
                support[other][variant] = shared
        else:
            placements = defaultdict(set)
            materialized = {}
            for variant, obs_list in by_variant.items():
                mat = []
                for seg_key, placement_or_constraints, read in obs_list:
                    constraints = (
                        {seg_key: placement_or_constraints}
                        if seg_key is not None
                        else placement_or_constraints
                    )
                    for segment, placement in constraints.items():
                        placements[segment].add(placement)
                    mat.append((constraints, read))
                materialized[variant] = mat
            for (variant, reads), (other, other_reads) in combinations(materialized.items(), 2):
                if any(compatible_phasing_alignments(constraints, read, other_read, placements)
                       for constraints, read in reads for _, other_read in other_reads):
                    shared = support[variant].setdefault(other, set())
                    shared.add(fragment)
                    support[other][variant] = shared
    return support, names_by_id


class FragmentAlleleIndex:
    """Lazy per-variant fragment-to-allele index for fast pairwise four-gamete tables (#922).

    Produces bit-for-bit identical counts to :func:`allele_fragment_table` while
    indexing each variant's ``alt``/``ref``/``other`` reads at most once and
    intersecting only shared fragments per variant pair.
    """

    def __init__(self, results_by_variant):
        self._results_by_variant = results_by_variant
        self._cache = {}

    @staticmethod
    def index_reads(reads):
        """Index one result or ReadEvidence object into ``fragment -> observations``."""
        by_fragment = defaultdict(list)
        for allele in ("alt", "ref", "other"):
            for read in reads_for_allele(reads, allele):
                sa = getattr(read, "source_alignments", ())
                if len(sa) == 1:
                    seg_key, placement = sa[0]
                    by_fragment[seg_key[:2]].append((allele, seg_key, placement, read))
                else:
                    constraints = alignment_constraints((read,))
                    for fragment in fragment_ids((read,)):
                        by_fragment[fragment].append((allele, None, constraints, read))
        return dict(by_fragment)

    def _index_variant(self, variant):
        indexed = self._cache.get(variant)
        if indexed is None:
            indexed = self.index_reads(self._results_by_variant[variant])
            self._cache[variant] = indexed
        return indexed

    @staticmethod
    def _count_shared_fragments(m1, m2):
        if not m1 or not m2:
            return (0, 0, 0, 0)
        both = first = second = neither = 0
        if len(m1) <= len(m2):
            shared_iter = ((frag, obs1, m2[frag]) for frag, obs1 in m1.items() if frag in m2)
        else:
            shared_iter = ((frag, m1[frag], obs2) for frag, obs2 in m2.items() if frag in m1)

        for _frag, obs1, obs2 in shared_iter:
            if len(obs1) == 1 and len(obs2) == 1:
                a1, seg1, pl1, _r1 = obs1[0]
                a2, seg2, pl2, _r2 = obs2[0]
                if seg1 is not None and seg2 is not None and (seg1 != seg2 or pl1 == pl2):
                    if a1 == "alt":
                        if a2 == "alt":
                            both += 1
                        elif a2 == "ref":
                            first += 1
                    elif a1 == "ref":
                        if a2 == "alt":
                            second += 1
                        elif a2 == "ref":
                            neither += 1
                    continue

            seen_placement = {}
            has_conflict = False
            for obs_list in (obs1, obs2):
                for _a, seg_key, pl_or_c, _r in obs_list:
                    if seg_key is not None:
                        prev = seen_placement.get(seg_key)
                        if prev is None:
                            seen_placement[seg_key] = pl_or_c
                        elif prev != pl_or_c:
                            has_conflict = True
                            break
                    else:
                        for segment, placement in pl_or_c.items():
                            prev = seen_placement.get(segment)
                            if prev is None:
                                seen_placement[segment] = placement
                            elif prev != placement:
                                has_conflict = True
                                break
                        if has_conflict:
                            break
                if has_conflict:
                    break

            if not has_conflict:
                alleles1 = {entry[0] for entry in obs1}
                alleles2 = {entry[0] for entry in obs2}
                if len(alleles1) == 1 and len(alleles2) == 1:
                    a1 = next(iter(alleles1))
                    a2 = next(iter(alleles2))
                    if a1 == "alt":
                        if a2 == "alt":
                            both += 1
                        elif a2 == "ref":
                            first += 1
                    elif a1 == "ref":
                        if a2 == "alt":
                            second += 1
                        elif a2 == "ref":
                            neither += 1
                continue

            placements = defaultdict(set)
            mat1 = []
            for a1, seg_key, pl_or_c, read in obs1:
                c = {seg_key: pl_or_c} if seg_key is not None else pl_or_c
                for segment, placement in c.items():
                    placements[segment].add(placement)
                mat1.append((a1, c, read))
            mat2 = []
            for a2, seg_key, pl_or_c, read in obs2:
                c = {seg_key: pl_or_c} if seg_key is not None else pl_or_c
                for segment, placement in c.items():
                    placements[segment].add(placement)
                mat2.append((a2, c, read))

            valid_pairs = set()
            for a1, c1, r1 in mat1:
                for a2, _c2, r2 in mat2:
                    if (a1, a2) in valid_pairs:
                        continue
                    if compatible_phasing_alignments(c1, r1, r2, placements):
                        valid_pairs.add((a1, a2))
                        if len(valid_pairs) > 1:
                            break
                if len(valid_pairs) > 1:
                    break
            if len(valid_pairs) == 1:
                a1, a2 = next(iter(valid_pairs))
                if a1 == "alt":
                    if a2 == "alt":
                        both += 1
                    elif a2 == "ref":
                        first += 1
                elif a1 == "ref":
                    if a2 == "alt":
                        second += 1
                    elif a2 == "ref":
                        neither += 1
        return (both, first, second, neither)

    def allele_fragment_table(self, v1, v2):
        """Return ``(both, first, second, neither)`` unambiguous fragment counts."""
        return self._count_shared_fragments(
            self._index_variant(v1),
            self._index_variant(v2),
        )

    def allele_fragment_table_with_reads(self, v1, reads2):
        """Compare indexed variant ``v1`` against external read evidence ``reads2``."""
        return self._count_shared_fragments(
            self._index_variant(v1),
            self.index_reads(reads2),
        )


def allele_fragment_table(v1, reads1, v2, reads2):
    """Unambiguous fragment counts: both alt, first only, second only, neither.

    Parameters
    ----------
    v1, v2 : hashable
        Distinct variant identities.
    reads1, reads2 : object
        Corresponding ref/alt/other read-evidence collections.

    Returns
    -------
    tuple[int, int, int, int]
        Unambiguous ALT/ALT, ALT/REF, REF/ALT and REF/REF fragment counts.
    """
    support, _ = phasing_support({
        (allele, variant): reads_for_allele(reads, allele)
        for variant, reads in ((v1, reads1), (v2, reads2)) for allele in ("alt", "ref", "other")
    })
    cells = {(a, b): support[(a, v1)].get((b, v2), set())
             for a in ("alt", "ref", "other") for b in ("alt", "ref", "other")}
    # Unmerged, disagreeing mates can support multiple combinations. A
    # physical fragment has only one combination; keep these observations
    # in the results but exclude them from phase counts. Include other-allele
    # observations before projecting onto the four ref/alt cells, even when
    # the caller only uses the somatic-alt row.
    seen, ambiguous = set(), set()
    for cell in cells.values():
        ambiguous.update(seen & cell)
        seen.update(cell)
    return tuple(len(cells[alleles] - ambiguous) for alleles in (
        ("alt", "alt"), ("alt", "ref"), ("ref", "alt"), ("ref", "ref")))


def _phase_annotations(
        variant_to_reads,
        min_shared_fragments_for_phasing,
        variant_to_top_protein_sequence_dict=None,
        in_cis=None):
    """Derive neighbors and groups from the same validated fragment edges.

    ``variant_to_reads`` maps each variant to its reads, or to plain read
    names for callers without alignment metadata. Returns the phased
    neighbors of every variant and the PhaseGroup of each grouped variant.
    When supplied, ``in_cis`` must confirm each edge against the complete
    reference/alternate allele evidence.
    """
    support, names_by_id = phasing_support(variant_to_reads)
    phased_neighbors = {
        variant: {other for other, ids in support[variant].items()
                  if len(ids) >= min_shared_fragments_for_phasing
                  and not same_biological_allele(variant, other)
                  and (in_cis is None or in_cis(variant, other))}
        for variant in variant_to_reads
    }

    visited = set()
    variant_to_phase_group = {}
    for variant in sorted(variant_to_reads, key=variant_order_key):
        if variant in visited:
            continue

        component = set()
        pending = [variant]
        while pending:
            current_variant = pending.pop()
            if current_variant in component:
                continue
            component.add(current_variant)
            visited.add(current_variant)
            pending.extend(phased_neighbors.get(current_variant, set()) - component)

        if len(component) <= 1:
            continue

        supporting_read_names = {
            names_by_id[fragment]
            for grouped_variant in component
            for other in phased_neighbors[grouped_variant]
            for fragment in support[grouped_variant][other]
        }

        cdna_sequences = set()
        mutant_protein_sequences = set()
        transcript_ids = set()
        transcript_names = set()
        known_somatic_transcript_edits = set()
        known_germline_transcript_edits = set()
        unexplained_transcript_edits = set()
        for grouped_variant in component:
            protein_sequence = (variant_to_top_protein_sequence_dict or {}).get(grouped_variant)
            if protein_sequence is None:
                continue
            if hasattr(protein_sequence, "_transcript_assembly_edits_by_category"):
                categorized_edits = protein_sequence._transcript_assembly_edits_by_category()
            else:
                categorized_edits = {
                    "known_somatic": getattr(protein_sequence, "known_somatic_transcript_edits", ()),
                    "known_germline": getattr(protein_sequence, "known_germline_transcript_edits", ()),
                    "unexplained": getattr(protein_sequence, "unexplained_transcript_edits", ()),
                }
            cdna_sequences.update(protein_sequence.cdna_sequences)
            mutant_protein_sequences.add(protein_sequence.amino_acids)
            transcript_ids.update(protein_sequence.transcript_ids)
            transcript_names.update(protein_sequence.transcript_names)
            known_somatic_transcript_edits.update(categorized_edits["known_somatic"])
            known_germline_transcript_edits.update(categorized_edits["known_germline"])
            unexplained_transcript_edits.update(categorized_edits["unexplained"])

        phase_group = PhaseGroup(
            somatic_variants=tuple(sorted(component, key=variant_order_key)),
            # Germline variants whose edits the group's assemblies contain.
            germline_variants=tuple(sorted(
                {edit.source_variant for edit in known_germline_transcript_edits
                 if edit.source_variant is not None},
                key=variant_order_key)),
            supporting_read_names=supporting_read_names,
            cdna_sequences=tuple(sorted(cdna_sequences)),
            mutant_protein_sequences=tuple(sorted(mutant_protein_sequences)),
            transcript_ids=tuple(sorted(transcript_ids)),
            transcript_names=tuple(sorted(transcript_names)),
            known_somatic_transcript_edits=tuple(sorted(
                known_somatic_transcript_edits,
                key=transcript_assembly_edit_sort_key,
            )),
            known_germline_transcript_edits=tuple(sorted(
                known_germline_transcript_edits,
                key=transcript_assembly_edit_sort_key,
            )),
            unexplained_transcript_edits=tuple(sorted(
                unexplained_transcript_edits,
                key=transcript_assembly_edit_sort_key,
            )),
        )
        for grouped_variant in component:
            variant_to_phase_group[grouped_variant] = phase_group
    return phased_neighbors, variant_to_phase_group


def _variant_reads(isovar_results, protein=False):
    """Retain placement evidence; accept names-only legacy result objects."""
    by_variant = {}
    for result in isovar_results:
        if protein:
            if result.has_mutant_protein_sequence_from_rna:
                sequence = result.top_protein_sequence
                reads = getattr(sequence, "supporting_reads", None)
                if reads is None:
                    reads = sequence.read_names_supporting_protein_sequence
            else:
                reads = ()
        else:
            reads = getattr(result, "alt_reads", None)
            if reads is None:
                reads = result.alt_read_names
        by_variant[result.variant] = reads
    return by_variant


def annotate_phased_variants(
        unphased_isovar_results,
        min_shared_fragments_for_phasing=MIN_SHARED_FRAGMENTS_FOR_PHASING,
        phasing_error_rate=PHASING_ERROR_RATE,
        max_p_value_for_phasing=MAX_P_VALUE_FOR_PHASING,
        phasing_error_rates=None):
    """
    Annotate IsovarResult objects with phasing information. Pairs must pass
    the same error-aware test as IsovarReadPhasing.in_cis, using all reference
    and alternate reads. Protein-sequence edges additionally require enough
    shared protein-supporting fragments with compatible placements, scoped
    by SAM read group. Public read-name sets remain display
    names, not evidence IDs. Legacy caller-created objects without alignment
    metadata retain name-only phasing;
    they are not equated with scoped collected fragments.

    Parameters
    ----------
    unphased_isovar_results : list of IsovarResult

    min_shared_fragments_for_phasing : int
        Minimum shared fragments for an edge.

    phasing_error_rate : float
        Probability of an incorrect allele at either locus.

    phasing_error_rates : dict or None
        Variant to externally calibrated (ref-to-alt, alt-to-ref) probabilities.
        Each direction uses at least the scalar floor. Settings are retained in
        each result for downstream adapters; this does not infer error rates
        from variant allele fractions or other-allele counts.

    max_p_value_for_phasing : float
        Maximum binomial p-value for an allele combination to exceed errors.

    Returns
    -------
    list of IsovarResult
    """

    validate_phasing_rates(phasing_error_rate, max_p_value_for_phasing)
    phasing_error_rates = validate_locus_error_rates(phasing_error_rates)
    unphased_isovar_results = tuple(unphased_isovar_results)
    # Assess every pair against the full allele evidence, including reference
    # reads. Selecting only protein-supporting reads would discard the error
    # background and could turn two sequencing errors into a cis edge.
    by_variant = {result.variant: result for result in unphased_isovar_results}
    fragment_index = FragmentAlleleIndex(by_variant)
    calls = {}

    def in_cis(v1, v2):
        if same_biological_allele(v1, v2):
            return False
        key = frozenset((v1, v2))
        if key not in calls:
            calls[key] = assess_four_gamete(
                *fragment_index.allele_fragment_table(v1, v2),
                min_shared_fragments_for_phasing=min_shared_fragments_for_phasing,
                phasing_error_rate=phasing_error_rate,
                max_p_value_for_phasing=max_p_value_for_phasing,
                first_error_rates=locus_error_rates(v1, phasing_error_rates, phasing_error_rate),
                second_error_rates=locus_error_rates(v2, phasing_error_rates, phasing_error_rate),
                first_ref_unmeasured=has_unmeasured_ref_reads(by_variant[v1]),
                second_ref_unmeasured=has_unmeasured_ref_reads(by_variant[v2]))
        return calls[key] is True

    settings = dict(
        min_shared_fragments_for_phasing=min_shared_fragments_for_phasing,
        phasing_error_rate=phasing_error_rate,
        max_p_value_for_phasing=max_p_value_for_phasing,
        phasing_error_rates=phasing_error_rates)
    updates = {result.variant: {"phasing_settings": settings} for result in unphased_isovar_results}
    for source in ("supporting_reads", "protein_sequence"):
        protein = source == "protein_sequence"
        neighbors, groups = _phase_annotations(
            _variant_reads(unphased_isovar_results, protein=protein),
            min_shared_fragments_for_phasing,
            create_variant_to_top_protein_sequence_dict(unphased_isovar_results) if protein else None,
            in_cis=in_cis)
        for variant, fields in updates.items():
            fields["phased_variants_in_" + source] = neighbors[variant]
            fields["phase_group_from_" + source] = groups.get(variant)
    return [result.clone_with_updates(**updates[result.variant])
            for result in unphased_isovar_results]
