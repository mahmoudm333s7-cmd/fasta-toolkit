"""Reading FASTA files.

A FASTA file is plain text. Each sequence starts with a header line that
begins with ">" and the sequence itself follows on one or more lines.

    >phiX174 Escherichia phage phiX174, complete genome
    GAGTTTTATCGCTTCCATGACGCAGAAGTTAACACTTTCGGATATTTCTGATGAGTCGAAAA
    ...
"""

from dataclasses import dataclass


# Letters we accept in a DNA sequence: the four bases, U (RNA), and the IUPAC
# codes that stand for "more than one base" (R = A or G, Y = C or T, ...).
# A gap character "-" is allowed too, because aligned FASTA files contain it.
VALID_LETTERS = set("ACGTUNRYSWKMBDHV-")


class FastaError(ValueError):
    """Raised when a file cannot be read as FASTA."""


@dataclass
class FastaRecord:
    """One sequence from a FASTA file."""

    name: str
    description: str
    sequence: str

    def __len__(self):
        return len(self.sequence)


def parse_fasta(text, source="<text>"):
    """Turn the text of a FASTA file into a list of FastaRecord objects.

    Blank lines are ignored, lower case letters are upper cased, and every
    problem is reported with the file name and line number so the user can
    find it.
    """
    records = []
    name = None
    description = ""
    chunks = []

    for line_number, raw_line in enumerate(text.splitlines(), start=1):
        line = raw_line.strip()
        if not line:
            continue

        if line.startswith(">"):
            if name is not None:
                records.append(_make_record(name, description, chunks, source, line_number))
            header = line[1:].strip()
            if not header:
                raise FastaError(f"{source}: line {line_number}: header line is empty")
            parts = header.split(None, 1)
            name = parts[0]
            description = parts[1] if len(parts) > 1 else ""
            chunks = []
        else:
            if name is None:
                raise FastaError(
                    f"{source}: line {line_number}: sequence found before the first '>' header"
                )
            chunks.append(line)

    if name is not None:
        records.append(_make_record(name, description, chunks, source, len(text.splitlines())))

    if not records:
        raise FastaError(f"{source}: no sequences found (is the file empty?)")
    return records


def _make_record(name, description, chunks, source, line_number):
    """Build one record and check that its sequence looks like DNA."""
    sequence = "".join(chunks).upper()
    if not sequence:
        raise FastaError(f"{source}: line {line_number}: sequence '{name}' has no bases")
    bad_letters = sorted(set(sequence) - VALID_LETTERS)
    if bad_letters:
        raise FastaError(
            f"{source}: line {line_number}: sequence '{name}' contains "
            f"characters that are not DNA: {' '.join(bad_letters)}"
        )
    return FastaRecord(name=name, description=description, sequence=sequence)


def read_fasta(path):
    """Read a FASTA file from disk and return a list of FastaRecord objects."""
    try:
        with open(path, "r", encoding="utf-8") as handle:
            text = handle.read()
    except OSError as error:
        raise FastaError(f"cannot read {path}: {error.strerror}") from error
    return parse_fasta(text, source=str(path))
