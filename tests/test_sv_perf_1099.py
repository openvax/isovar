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

"""Regression tests for SV path-extension, junction, and reference-prep speedups (#1099)."""

from types import SimpleNamespace

import pytest
from varcode import ContigResolver, StructuralVariant

from isovar.fusion import FusionReference
from isovar.rna_observation import ObservationChoices, ObservationIndex, RnaObservation
from isovar.rna_path_assembly import (
    _carry_votes,
    _choose_voters,
    extend_path_both_directions,
)
from isovar.rna_path_geometry import PathPositions, next_position, reverse_position
from isovar.sv_source_preparation import _reference_model, prepare_sv_source_record
from isovar.transcript_path_frames import TranscriptPathModel
from isovar.variant_nomination import wrap_structural_variant


def _naive_junctions(model: TranscriptPathModel):
    pairs = set()
    for left, right in zip(model.positions, model.positions[1:]):
        if right != next_position(left):
            pairs.update({(left, right), (reverse_position(right), reverse_position(left))})
    return pairs


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize(
    "exons,seq_len",
    [
        (((100, 112),), 12),
        (((100, 106), (106, 112)), 12),
        (((100, 106), (200, 206), (300, 309)), 21),
        (((100, 106), (106, 112), (250, 256)), 18),
    ],
)
def test_transcript_path_model_junctions_matches_positions_without_materializing(strand, exons, seq_len):
    ref = FusionReference(
        transcript_id="TX1",
        reference_name="GRCh38",
        annotation="test",
        contig="chr1",
        strand=strand,
        exons=exons,
        sequence="A" * seq_len,
    )
    model = TranscriptPathModel(ref)
    fast = model.junctions()
    assert "positions" not in model.__dict__
    assert fast == _naive_junctions(model)


def _make_obs(key: str, identity: tuple, seq: str, positions: tuple) -> RnaObservation:
    return RnaObservation(
        key=key,
        identity=identity,
        records=(key,),
        sequence=seq,
        positions=PathPositions(positions),
        breaks=(),
        reverse_complement=key.endswith("-"),
        query_interval=(0, len(seq)),
        missing_qualities=False,
        secondary=False,
    )


def test_extend_unanimous_fast_path_handles_unplaced_forks_and_repeats():
    # Base path from chr1:100..115 extending across a unanimous span, then an
    # unplaced insertion base, then a branch fork.
    seed_pos = tuple(("chr1", 100 + i, "+") for i in range(12))
    seed_seq = "ACGTACGTACGT"

    # Two agreeing reads that extend 10 bp unanimously (chr1:112..121), then fork at 122
    pos_ext_a = tuple(("chr1", 100 + i, "+") for i in range(24))
    seq_ext_a = seed_seq + "TTGGCCAATT" + "AA"
    pos_ext_b = tuple(("chr1", 100 + i, "+") for i in range(24))
    seq_ext_b = seed_seq + "TTGGCCAATT" + "CC"
    # Shorter read that drops out mid-extension while still unanimously agreeing
    pos_short = tuple(("chr1", 100 + i, "+") for i in range(16))
    seq_short = seed_seq + "TTGG"
    # Read with an unplaced base at offset 12 (tests fallback from unanimous fast path)
    pos_unplaced = tuple(("chr1", 100 + i, "+") for i in range(12)) + (None,) + tuple(
        ("chr1", 113 + i, "+") for i in range(5)
    )
    seq_unplaced = seed_seq + "TGGCCA"

    obs = [
        _make_obs("r1+", ("rg", "r1", 0), seq_ext_a, pos_ext_a),
        _make_obs("r2+", ("rg", "r2", 0), seq_ext_a, pos_ext_a),
        _make_obs("r3+", ("rg", "r3", 0), seq_ext_b, pos_ext_b),
        _make_obs("r4+", ("rg", "r4", 0), seq_ext_b, pos_ext_b),
        _make_obs("r5+", ("rg", "r5", 0), seq_short, pos_short),
        _make_obs("r6+", ("rg", "r6", 0), seq_unplaced, pos_unplaced),
    ]
    # Add reciprocal '-' views so extend_path_both_directions can mirror cleanly
    from isovar.rna_path_geometry import reverse_path

    all_obs = list(obs)
    for o in obs:
        rseq, rpos = reverse_path(o.sequence, o.positions)
        all_obs.append(_make_obs(o.key[:-1] + "-", o.identity, rseq, rpos))

    index = ObservationIndex(all_obs)
    pruned, notes = [], set()
    paths = extend_path_both_directions(
        seed_seq,
        seed_pos,
        index,
        min_overlap=8,
        thresholds=(2, 0.25, 0.25),
        budget=10,
        pruned=pruned,
        notes=notes,
    )
    seqs = sorted(p[0] for p in paths)
    assert seqs == sorted([seq_ext_a, seq_ext_b])


def test_choose_voters_and_carry_votes_preserve_smallest_key_and_unassigned_identities():
    o1 = _make_obs("b_key+", ("rg", "q1", 0), "ACGT", PathPositions((("1", 1, "+"),) * 4))
    o2 = _make_obs("a_key+", ("rg", "q1", 0), "ACGT", PathPositions((("1", 1, "+"),) * 4))
    o3 = _make_obs("c_key+", ("rg", "q2", 0), "ACGT", PathPositions((("1", 1, "+"),) * 4))
    g1 = (o1, 0, ObservationChoices([("b_key+", o1)]))
    g2 = (o2, 0, ObservationChoices([("a_key+", o2), ("c_key+", o3)]))

    chosen = _choose_voters({}, [g1, g2], set())
    assert chosen == {("rg", "q1", 0): "a_key+", ("rg", "q2", 0): "c_key+"}

    # Previously locked placement in `used` overrides incoming smaller key
    locked = _choose_voters({("rg", "q1", 0): "b_key+"}, [g1, g2], set())
    assert locked == {("rg", "q1", 0): "b_key+", ("rg", "q2", 0): "c_key+"}

    # Rejected key is excluded before tie-breaking
    with_rej = _choose_voters({}, [g1, g2], {"a_key+"})
    assert with_rej == {("rg", "q1", 0): "b_key+", ("rg", "q2", 0): "c_key+"}

    # _carry_votes retains keys in used.values() AND members whose identity isn't in used yet
    o4 = _make_obs("d_key+", ("rg", "q3", 0), "ACGT", PathPositions((("1", 1, "+"),) * 4))
    g3 = (o2, 0, ObservationChoices([("a_key+", o2), ("b_key+", o1), ("d_key+", o4)]))
    carried = _carry_votes([g3], {("rg", "q1", 0): "a_key+"})
    assert len(carried) == 1
    assert set(carried[0][2].keys()) == {"a_key+", "d_key+"}


def test_prepare_sv_source_record_caches_reference_models_and_deduplicates_gene_queries():
    seq_calls = 0

    class CountingTranscript:
        id = "ENST_TEST_1"
        strand = "+"
        exon_intervals = ((1001, 1009),)
        contains_start_codon = True
        contains_stop_codon = True
        start_codon_complete = True
        stop_codon_complete = True
        first_start_codon_spliced_offset = 0
        last_stop_codon_spliced_offset = 8

        @property
        def sequence(self):
            nonlocal seq_calls
            seq_calls += 1
            return "ATGGCCTAA"

    tx = CountingTranscript()
    gene = SimpleNamespace(name="GENE1", start=1001, end=1009, transcripts=(tx,))
    locus_queries = []

    class DummyGenome:
        reference_name = "GRCh38"
        species = "homo_sapiens"

        def contigs(self):
            return ["chr1"]

        def genes_at_locus(self, contig, start, end):
            locus_queries.append((contig, start, end))
            if contig == "chr1" and start <= 1009 and end >= 1001:
                return [gene]
            return []

        def transcripts_at_locus(self, contig, start, end):
            return [tx] if contig == "chr1" and start <= 1009 and end >= 1001 else []

    genome = DummyGenome()
    resolver = ContigResolver(genome.contigs(), reference_name=genome.reference_name)
    sv1 = StructuralVariant("chr1", 1005, "DEL", end=1008, genome="GRCh38")
    sv2 = StructuralVariant("chr1", 1004, "DEL", end=1007, genome="GRCh38")

    p1 = prepare_sv_source_record(
        wrap_structural_variant(sv1, 1),
        genome,
        resolver,
        annotation="test",
        annotation_flank=100,
        include_hypotheses=False,
    )
    assert p1.gene_names == ("GENE1",)
    assert len(p1.references) == 1
    assert seq_calls == 1
    # Only one genes_at_locus query per breakend (no redundant +/-1 bp second query).
    assert len(locus_queries) == 2

    # Second overlapping SV reuses the cached FusionReference without re-reading transcript.sequence
    p2 = prepare_sv_source_record(
        wrap_structural_variant(sv2, 2),
        genome,
        resolver,
        annotation="test",
        annotation_flank=100,
        include_hypotheses=False,
    )
    assert p2.references == p1.references
    assert seq_calls == 1

    # Non-weak-referenceable stub genome (e.g. a dict) falls back cleanly without error
    m, lim = _reference_model(tx, "chr1", "GRCh38", "test", genome={})
    assert m == p1.references[0] and lim is None
