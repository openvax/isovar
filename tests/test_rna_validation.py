"""Unit tests for shared RNA interval, translation, and evidence validation."""

import pytest

from isovar.rna_evidence import evidence_set
from isovar.rna_validation import (
    extract_coding_sequence,
    index_unique_rows,
    junction_target_intervals,
    validate_evidence_scope,
    validate_interval,
    validate_json_rows,
    validate_rna_evidence_set,
    validate_rna_support_counts,
    validate_translation,
)


def test_validate_json_rows_and_index_unique_rows():
    rows = [{"id": "a", "v": 1}, {"id": "b", "v": 2}]
    assert validate_json_rows(rows, "items") is rows
    assert set(index_unique_rows(rows, "id")) == {"a", "b"}
    with pytest.raises(ValueError, match="array of JSON objects"):
        validate_json_rows({"id": "a"}, "items")
    with pytest.raises(ValueError, match="Missing or duplicate id"):
        index_unique_rows([{"id": "a"}, {"id": "a"}], "id")
    with pytest.raises(ValueError, match="Missing or duplicate id"):
        index_unique_rows([{"id": ""}], "id")


def test_validate_interval_and_extract_coding_sequence():
    assert validate_interval([2, 2], 10, allow_empty=True) == (2, 2)
    assert extract_coding_sequence("AAATGAAATAA", [2, 11]) == "ATGAAATAA"
    with pytest.raises(ValueError, match="Invalid interval"):
        validate_interval([2, 2], 10, allow_empty=False)
    with pytest.raises(ValueError, match="Invalid interval"):
        validate_interval([True, 5], 10)
    with pytest.raises(ValueError, match="Invalid RNA coding interval"):
        extract_coding_sequence("ATGAAA", [0, 7])


def test_validate_translation_modes():
    # Exact complete CDS with stop
    validate_translation("ATGAAATAA", "MK", True, start=True)
    # Alternative start codon translated as M when start=True
    validate_translation("CTGAAATAA", "MK", True, start=True)
    # Without start=True, CTG translates as L
    validate_translation("CTGAAATAA", "LK", True, start=False)
    # ATG requirement for exploratory SV ORFs
    with pytest.raises(ValueError, match="retain their ATG start"):
        validate_translation("CTGAAATAA", "MK", True, start=True, require_atg=True)
    # Partial CDS with 1-2 trailing observed bases (viral coding)
    validate_translation("ATGAAAA", "MK", False, start=True, allow_trailing_partial_codon=True)
    validate_translation("ATGAAAAA", "MK", False, start=True, allow_trailing_partial_codon=True)
    with pytest.raises(ValueError, match="length disagree"):
        validate_translation("ATGAAAA", "MK", False, start=True, allow_trailing_partial_codon=False)
    # Truncated protein window (length-capped translation)
    validate_translation("ATGAAACCCGGG", "MK", False, allow_truncated=True)
    with pytest.raises(ValueError, match="translation disagree"):
        validate_translation("ATGAAACCCGGG", "MK", True, allow_truncated=True)
    # Vertebrate mitochondrial genetic code (table 2: TGA -> W, AGA -> stop)
    validate_translation("ATGTGAAAAAGA", "MWK", True, table=2, start=True)


def test_validate_evidence_scope_and_support():
    assert validate_evidence_scope("s1", "lib1") == ("s1", "lib1")
    with pytest.raises(ValueError, match="nonempty strings"):
        validate_evidence_scope(" ", "lib1")

    ev = evidence_set(["s1", "lib1"], [("rg", "read1", 0)])
    validate_rna_evidence_set(ev["evidence_set_id"], ev, "s1", "lib1")
    with pytest.raises(ValueError, match="scope does not match"):
        validate_rna_evidence_set(ev["evidence_set_id"], ev, "other", "lib1")

    validate_rna_support_counts({"reads": 2, "fragments": 1, "scope": "s"}, expected_scope="s")
    with pytest.raises(ValueError, match="counts disagree"):
        validate_rna_support_counts({"reads": 1, "fragments": 2})
    with pytest.raises(ValueError, match="counts disagree"):
        validate_rna_support_counts({"reads": 1, "fragments": 0})


def test_junction_target_intervals():
    # Exact codon boundary at offset 6 -> (2, 2); split codon at offset 10 -> (3, 4)
    junctions = [
        {"query_interval": [6, 6], "termination_only": False},
        {"query_interval": [10, 11], "termination_only": False},
        {"query_interval": [15, 15], "termination_only": True},
    ]
    assert junction_target_intervals(junctions, coding_start=0, protein_length=6) == (
        (2, 2),
        (3, 4),
    )

    # #986: full amino-acid span for clean boundary, 1-bp, multi-base, and multi-codon insertions.
    assert junction_target_intervals([{"query_interval": [9, 9]}], 0, 10) == ((3, 3),)
    assert junction_target_intervals([{"query_interval": [9, 10]}], 0, 10) == ((3, 4),)
    assert junction_target_intervals([{"query_interval": [9, 13]}], 0, 10) == ((3, 5),)
    assert junction_target_intervals([{"query_interval": [9, 18]}], 0, 10) == ((3, 6),)
    # Adjacent/touching intervals from multiple junctions merge cleanly.
    assert junction_target_intervals(
        [{"query_interval": [9, 9]}, {"query_interval": [9, 10]}], 0, 10
    ) == ((3, 4),)
    assert junction_target_intervals(
        [{"query_interval": [6, 9]}, {"query_interval": [9, 15]}], 0, 10
    ) == ((2, 5),)
