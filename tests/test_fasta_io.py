"""Tests for reading FASTA files."""

import pytest

from fasta_toolkit.fasta_io import FastaError, parse_fasta, read_fasta


def test_parses_two_records_and_joins_multiline_sequence():
    text = ">seq1 first sequence\nACGT\nACGT\n>seq2\nTTTT\n"
    records = parse_fasta(text)
    assert [record.name for record in records] == ["seq1", "seq2"]
    assert records[0].description == "first sequence"
    assert records[0].sequence == "ACGTACGT"
    assert records[1].description == ""
    assert records[1].sequence == "TTTT"


def test_lower_case_becomes_upper_case_and_blank_lines_are_ignored():
    records = parse_fasta(">a\n\nacgt\n\n  ACGT  \n")
    assert records[0].sequence == "ACGTACGT"


def test_crlf_line_endings_are_handled():
    records = parse_fasta(">a\r\nACGT\r\n>b\r\nTTTT\r\n")
    assert len(records) == 2
    assert records[1].sequence == "TTTT"


def test_header_without_description_keeps_empty_string():
    records = parse_fasta(">onlyname\nACGT\n")
    assert records[0].name == "onlyname"
    assert records[0].description == ""


def test_sequence_before_first_header_is_an_error():
    with pytest.raises(FastaError, match="before the first"):
        parse_fasta("ACGT\n>a\nACGT\n")


def test_empty_file_is_an_error():
    with pytest.raises(FastaError, match="no sequences"):
        parse_fasta("")


def test_empty_sequence_is_an_error():
    with pytest.raises(FastaError, match="no bases"):
        parse_fasta(">a\n>b\nACGT\n")


def test_letters_that_are_not_dna_are_rejected():
    with pytest.raises(FastaError, match="not DNA"):
        parse_fasta(">a\nACGTZ\n")


def test_iupac_codes_and_gaps_are_accepted():
    records = parse_fasta(">a\nACGTRYSWKMBDHVN-\n")
    assert records[0].sequence == "ACGTRYSWKMBDHVN-"


def test_read_fasta_from_disk(tmp_path):
    path = tmp_path / "example.fasta"
    path.write_text(">x\nACGT\n")
    records = read_fasta(path)
    assert records[0].name == "x"


def test_read_fasta_reports_missing_file(tmp_path):
    with pytest.raises(FastaError, match="cannot read"):
        read_fasta(tmp_path / "missing.fasta")
