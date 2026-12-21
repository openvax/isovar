"""AUG predictions for small variants, separate from translation evidence."""

from orfdata.reference import species_taxon
from varcode import annotate_orf_variants
from varcode.effects.codon_tables import is_mitochondrial_contig
from varcode.errors import ReferenceMismatchError

from .orf_start import initiation_prediction
from .translation_helpers import starts_at_annotated_start_codon


INITIATION_COLUMNS = (
    "initiation_efficiency", "reference_initiation_efficiency",
    "initiation_efficiency_delta", "initiation_model",
)

# Mammals with explicit species identities in ORFdata's taxonomy.
_MAMMALS = {9606, 10090, 9615, 9685, 9913, 10116, 9544, 9598}


def _applicable(variant, table):
    genome = getattr(variant, "genome", None)
    taxon = getattr(genome, "taxon_id", None) or species_taxon(getattr(genome, "species", None))
    return (table == 1 and taxon in _MAMMALS
            and not is_mitochondrial_contig(getattr(variant, "contig", None)))


def translation_initiation(translation):
    """Compare observed RNA to the same cDNA with only the focal allele restored.

    Parameters
    ----------
    translation : Translation
        Small-variant translation with a transcript-oriented, observed cDNA.

    Returns
    -------
    dict
        Observed and reference AUG predictions, model and signed difference
        in relative reporter units. An empty mapping means no eligible RNA
        context. A missing reference prediction leaves the delta undefined.
    """
    context = getattr(translation, "reference_context", None)
    orf = getattr(translation, "variant_orf", None)
    if orf is None or context is None or not getattr(context, "contains_start_codon", False):
        return {}
    start = orf.offset_to_first_complete_codon
    if (start < 6 or start + 5 > len(orf.cdna_sequence)
            or not starts_at_annotated_start_codon(translation)
            or not _applicable(context.variant, context.translation_table)):
        return {}
    begin, end = orf.variant_cdna_interval_start, orf.variant_cdna_interval_end
    if begin < start + 3:
        # Replacing the focal allele must leave the same start coordinate.
        return {}
    cdna = orf.cdna_sequence
    observed = initiation_prediction(cdna, start)
    if observed is None:
        return {}
    baseline = observed
    if begin < start + 5:
        restored = cdna[:begin] + context.sequence_at_variant_locus + cdna[end:]
        baseline = initiation_prediction(restored, start)
    return dict(initiation_efficiency=observed, reference_initiation_efficiency=baseline,
                initiation_efficiency_delta=observed["efficiency"] - baseline["efficiency"] if baseline else None,
                initiation_model=observed["model"])


def consensus_initiation(translations):
    """Keep a protein-level comparison only when every contributing cDNA agrees."""
    calls = ({key: t[key] for key in INITIATION_COLUMNS if key in t} for t in translations)
    first = next(calls, {})
    return first if first and all(call == first for call in calls) else {}


def protein_initiation(protein):
    """Summarize the AUG comparison across the cDNAs supporting a protein.

    Parameters
    ----------
    protein : ProteinSequence or None
        One reconstructed protein with its contributing translations.

    Returns
    -------
    dict
        The shared result of ``translation_initiation``, or an empty mapping
        if any translation is unscored or the context sequences disagree.
    """
    translations = getattr(protein, "translations", ()) or ()
    return consensus_initiation(translation_initiation(t) for t in translations)


def initiation_rank(record):
    """Sort complete, concordant AUG predictions first on evidence ties."""
    prediction = record.get("initiation_efficiency")
    return prediction["efficiency"] if prediction else -1


def initiation_columns(record):
    """Flatten paired RNA predictions or a single exploratory SV prediction."""
    observed = record.get("initiation_efficiency") or {}
    baseline = record.get("reference_initiation_efficiency") or {}
    return dict(initiation_efficiency=observed.get("efficiency"),
                reference_initiation_efficiency=baseline.get("efficiency"),
                initiation_efficiency_delta=record.get("initiation_efficiency_delta"),
                initiation_model=observed.get("model"))


def dna_initiation(variant, reference, locus):
    """Report an unambiguous Varcode prediction for a supplied ORF's start region.

    This reference-model comparison can describe a 5' UTR change or a lost
    start even when no protein candidate can be assigned to the variant.
    """
    if locus is None or not _applicable(variant, reference.translation_table or 1):
        return {}
    begin, end = locus
    if begin >= reference.start + 5 or end <= reference.start - 6:
        return {}
    try:
        outcomes = annotate_orf_variants([variant], reference).outcomes
    except ReferenceMismatchError:
        return {"dna_initiation": {"reason": "reference_allele_mismatch"}}
    if len(outcomes) != 1:
        return {}
    outcome, = outcomes
    baseline = outcome.baseline.initiation_efficiency
    mutant = outcome.mutant.initiation_efficiency if outcome.mutant else None
    if baseline is None and mutant is None:
        return {}
    return {"dna_initiation": dict(
        initiation_efficiency=mutant.efficiency if mutant else None,
        reference_initiation_efficiency=baseline.efficiency if baseline else None,
        initiation_efficiency_delta=outcome.initiation_efficiency_delta,
        initiation_model=(mutant or baseline).model)}
