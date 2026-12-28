"""Tests for translation and ORF finding."""

from pathlib import Path

from fasta_toolkit.fasta_io import read_fasta
from fasta_toolkit.orfs import (CODON_TABLE, STOP_CODONS, find_orfs,
                                keep_longest_orfs, translate)
from fasta_toolkit.stats import reverse_complement

SAMPLE = Path(__file__).resolve().parent.parent / "sample_data" / "phix174.fasta"


def test_codon_table_has_64_codons():
    assert len(CODON_TABLE) == 64


def test_codon_table_spot_checks():
    assert CODON_TABLE["ATG"] == "M"
    assert CODON_TABLE["TGG"] == "W"
    assert CODON_TABLE["GCT"] == "A"
    assert CODON_TABLE["CGT"] == "R"


def test_there_are_three_stop_codons():
    assert set(STOP_CODONS) == {"TAA", "TAG", "TGA"}


def test_translate_with_stop():
    assert translate("ATGAAATAA") == "MK*"


def test_translate_ignores_incomplete_codon():
    assert translate("ATGA") == "M"


def test_translate_unknown_codon_becomes_x():
    assert translate("ATGNNN") == "MX"


def test_forward_orf_coordinates():
    # CCC ATG AAA TAA -> ATG at position 4, stop codon ends at position 12,
    # six nucleotides from the start codon to the base before the stop.
    orfs = find_orfs("CCCATGAAATAA", min_length=6, both_strands=False)
    assert len(orfs) == 1
    orf = orfs[0]
    assert (orf.strand, orf.frame, orf.start, orf.end) == ("+", 1, 4, 12)
    assert (orf.length_nt, orf.length_aa, orf.protein) == (6, 2, "MK")


def test_min_length_filters_short_orfs():
    assert find_orfs("CCCATGAAATAA", min_length=7, both_strands=False) == []


def test_reverse_strand_orf_coordinates():
    # Forward: GGG TTA GGG CAT CCC, so the reverse strand reads
    # GGG ATG CCC TAA CCC and carries an ATG..TAA ORF.
    found = find_orfs("GGGTTAGGGCATCCC", min_length=6)
    assert len(found) == 1
    orf = found[0]
    assert orf.strand == "-"
    # The ORF covers forward positions 4 to 12, counting the stop codon.
    assert (orf.start, orf.end) == (4, 12)
    assert (orf.length_nt, orf.protein) == (6, "MP")


def test_nested_orfs_are_reported():
    # Two start codons share the same stop codon: ATG ATG AAA TAA
    orfs = find_orfs("ATGATGAAATAA", min_length=6, both_strands=False)
    assert sorted(orf.length_nt for orf in orfs) == [6, 9]


def test_keep_longest_orfs_removes_nested_copies():
    orfs = find_orfs("ATGATGAAATAA", min_length=6, both_strands=False)
    kept = keep_longest_orfs(orfs)
    assert len(kept) == 1
    assert kept[0].length_nt == 9


def test_no_start_codon_gives_no_orfs():
    assert find_orfs("CCCCCCCCCCCC", min_length=3) == []


def test_orf_running_off_the_end_is_not_reported():
    # A start codon with no stop codon after it is not a complete ORF.
    assert find_orfs("CCCATGAAACCC", min_length=3) == []


def test_phix174_orf_count_is_stable():
    """Regression test on real data: phiX174, both strands, ORFs >= 100 nt.

    The numbers were measured once and then pinned here, so a change in the
    ORF finder that alters the result shows up as a test failure.
    """
    sequence = read_fasta(SAMPLE)[0].sequence
    assert len(sequence) == 5386
    orfs = find_orfs(sequence, min_length=100)
    assert len(orfs) == 85
    assert len(keep_longest_orfs(orfs)) == 32



def test_nested_minus_strand_orfs_collapse_by_shared_stop():
    sequence = reverse_complement("ATGATGAAATAA")
    orfs = find_orfs(sequence, min_length=6)
    minus_orfs = [orf for orf in orfs if orf.strand == "-"]
    assert sorted(orf.length_nt for orf in minus_orfs) == [6, 9]

    kept = [orf for orf in keep_longest_orfs(orfs) if orf.strand == "-"]
    assert len(kept) == 1
    assert kept[0].length_nt == 9
