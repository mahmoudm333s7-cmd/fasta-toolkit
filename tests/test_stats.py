"""Tests for base counts, GC content and reverse complement."""

import pytest

from fasta_toolkit.stats import base_counts, count_n, gc_content, reverse_complement, wrap


def test_base_counts():
    assert base_counts("AACCGGTT") == {"A": 2, "C": 2, "G": 2, "T": 2}


def test_gc_content_all_gc():
    assert gc_content("GGCC") == 1.0


def test_gc_content_no_gc():
    assert gc_content("ATAT") == 0.0


def test_gc_content_ignores_n():
    # G and C: 2 bases out of 4 A/C/G/T bases, the N is not counted.
    assert gc_content("GCATN") == 0.5


def test_gc_content_of_only_n_is_zero():
    assert gc_content("NNNN") == 0.0


def test_gc_content_half():
    assert gc_content("ACGT") == pytest.approx(0.5)


def test_reverse_complement_simple():
    assert reverse_complement("ATGC") == "GCAT"


def test_reverse_complement_lower_case_and_n():
    assert reverse_complement("acgtn") == "NACGT"


def test_reverse_complement_of_empty_sequence():
    assert reverse_complement("") == ""


def test_reverse_complement_twice_gives_back_the_original():
    sequence = "ACGTRYSWKMBDHVN"
    assert reverse_complement(reverse_complement(sequence)) == sequence


def test_count_n():
    assert count_n("ACGTNNN") == 3


def test_wrap_breaks_into_lines():
    assert wrap("A" * 150, 70) == "A" * 70 + "\n" + "A" * 70 + "\n" + "A" * 10
