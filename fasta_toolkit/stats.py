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


def gc_content(sequence):
    """Return the fraction of bases that are G or C, between 0.0 and 1.0.

    Only A, C, G and T are counted, so ambiguous letters such as N do not
    change the answer. A sequence with no A/C/G/T at all returns 0.0.
    """
    counts = base_counts(sequence)
    gc = counts.get("G", 0) + counts.get("C", 0)
    acgt = gc + counts.get("A", 0) + counts.get("T", 0)
    if acgt == 0:
        return 0.0
    return gc / acgt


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
