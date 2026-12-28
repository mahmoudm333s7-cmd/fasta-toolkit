"""Tests for bacterial start codons and ambiguous-base GC estimates."""
import pytest
from fasta_toolkit.orfs import find_orfs
from fasta_toolkit.stats import gc_content

def test_bacterial_gtg_start_is_recognized_and_translated_as_methionine():
    assert find_orfs("GTGAAATAA", min_length=0, genetic_code=1) == []
    hits = find_orfs("GTGAAATAA", min_length=0, genetic_code=11)
    assert len(hits) == 1
    assert hits[0].protein == "MK"

def test_bacterial_ttg_start_is_recognized():
    hits = find_orfs("TTGAAATAA", min_length=0, genetic_code=11)
    assert len(hits) == 1
    assert hits[0].protein == "MK"

def test_unsupported_orf_genetic_code_fails_loudly():
    with pytest.raises(ValueError, match="unsupported genetic code"):
        find_orfs("ATGAAATAA", genetic_code=2)

def test_ambiguous_iupac_gc_expected_mode():
    assert gc_content("RYSWKMBDHVN", ambiguous="expected") == pytest.approx(0.5)

def test_ambiguous_iupac_gc_ignore_mode_preserves_legacy_behavior():
    assert gc_content("GCNN") == pytest.approx(1.0)
    assert gc_content("NNNN", ambiguous="ignore") == 0.0

def test_gc_rejects_unknown_ambiguity_policy():
    with pytest.raises(ValueError, match="ambiguous must"):
        gc_content("ACGT", ambiguous="guess")
