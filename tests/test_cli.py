"""Tests for the command line interface."""

import csv
from pathlib import Path

from fasta_toolkit.cli import main

SAMPLE = str(Path(__file__).resolve().parent.parent / "sample_data" / "phix174.fasta")


def test_cli_prints_summary_and_orf_table(capsys):
    exit_code = main([SAMPLE, "--min-orf", "200"])
    output = capsys.readouterr().out
    assert exit_code == 0
    assert "Sequence summary" in output
    assert "GC content : 44.8%" in output
    assert "strand" in output


def test_cli_reports_unreadable_file(capsys):
    exit_code = main(["/no/such/file.fasta"])
    assert exit_code == 2
    assert "cannot read" in capsys.readouterr().err


def test_cli_rejects_negative_min_orf(capsys):
    exit_code = main([SAMPLE, "--min-orf", "-5"])
    assert exit_code == 2
    assert "negative" in capsys.readouterr().err


def test_cli_writes_csv(tmp_path, capsys):
    out_file = tmp_path / "orfs.csv"
    exit_code = main([SAMPLE, "--min-orf", "500", "--csv", str(out_file)])
    assert exit_code == 0
    with open(out_file, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    assert rows
    assert rows[0]["sequence"] == "NC_001422.1"
    assert int(rows[0]["length_nt"]) >= 500


def test_cli_prints_full_reverse_complement_when_asked(capsys):
    exit_code = main([SAMPLE, "--revcomp", "--min-orf", "4000"])
    output = capsys.readouterr().out
    assert exit_code == 0
    assert "Full reverse complement:" in output
