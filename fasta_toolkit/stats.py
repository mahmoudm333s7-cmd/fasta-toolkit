"""Simple statistics on a DNA sequence: base counts, GC content, reverse complement."""


# How each IUPAC letter pairs with the base on the other strand.
COMPLEMENT = {
    "A": "T", "C": "G", "G": "C", "T": "A", "U": "A",
    "R": "Y", "Y": "R", "S": "S", "W": "W", "K": "M", "M": "K",
    "B": "V", "V": "B", "D": "H", "H": "D", "N": "N",
    "-": "-",
}


def base_counts(sequence):
    """Count how often each letter appears, e.g. {'A': 2, 'C': 2, ...}."""
    counts = {}
    for letter in sequence:
        counts[letter] = counts.get(letter, 0) + 1
    return counts


def gc_content(sequence, ambiguous="ignore"):
    """Return GC fraction; optionally weight ambiguous IUPAC symbols by expectation.

    ambiguous="ignore" preserves the A/C/G/T-only denominator.
    ambiguous="expected" assigns each IUPAC symbol its expected GC fraction
    (R=0.5, S=1, W=0, N=0.5). Gaps are excluded in both modes.
    """
    if ambiguous not in {"ignore", "expected"}:
        raise ValueError("ambiguous must be 'ignore' or 'expected'")
    expected_gc = {
        "A": 0.0, "C": 1.0, "G": 1.0, "T": 0.0,
        "R": 0.5, "Y": 0.5, "S": 1.0, "W": 0.0,
        "K": 0.5, "M": 0.5, "B": 2 / 3, "D": 1 / 3,
        "H": 1 / 3, "V": 2 / 3, "N": 0.5,
    }
    letters = [letter for letter in sequence.upper() if letter in expected_gc]
    if ambiguous == "ignore":
        letters = [letter for letter in letters if letter in "ACGT"]
    if not letters:
        return 0.0
    return sum(expected_gc[letter] for letter in letters) / len(letters)


def count_n(sequence):
    """Return how many positions are N (unknown base)."""
    return sequence.count("N")


def reverse_complement(sequence):
    """Return the sequence of the opposite strand, written 5' to 3'.

    Example: "ATGC" -> "GCAT". Lower case input is upper cased first.
    """
    letters = [COMPLEMENT[letter] for letter in reversed(sequence.upper())]
    return "".join(letters)


def wrap(sequence, width=70):
    """Split a long sequence into lines of `width` characters."""
    return "\n".join(sequence[start:start + width] for start in range(0, len(sequence), width))
