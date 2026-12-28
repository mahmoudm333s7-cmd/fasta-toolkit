"""Translation and open reading frame (ORF) finding.

An ORF here means: a start codon (ATG), a run of complete codons, and a stop
codon (TAA, TAG or TGA) in the same reading frame. ORFs are searched in all
three reading frames on the forward strand and all three on the reverse
strand, because either strand of DNA can be the coding strand.
"""

from dataclasses import dataclass

from .stats import reverse_complement


# The standard genetic code (NCBI table 1). The amino acids are listed in the
# order T, C, A, G for the first base, then the second, then the third, which
# is the order the genetic code is normally printed in.
BASES = "TCAG"
AMINO_ACIDS = (
    "FFLLSSSSYY**CC*W"   # first base T
    "LLLLPPPPHHQQRRRR"   # first base C
    "IIIMTTTTNNKKSSRR"   # first base A
    "VVVVAAAADDEEGGGG"   # first base G
)


def _build_codon_table():
    """Build {'ATG': 'M', 'TAA': '*', ...} from the strings above."""
    table = {}
    index = 0
    for first in BASES:
        for second in BASES:
            for third in BASES:
                table[first + second + third] = AMINO_ACIDS[index]
                index += 1
    return table


CODON_TABLE = _build_codon_table()
STOP_CODONS = frozenset(codon for codon, amino_acid in CODON_TABLE.items() if amino_acid == "*")
START_CODONS = {
    1: frozenset({"ATG"}),
    11: frozenset({"TTG", "CTG", "ATT", "ATC", "ATA", "ATG", "GTG"}),
}


@dataclass
class Orf:
    """One open reading frame.

    `start` and `end` are 1-based positions on the forward strand and always
    have start <= end; `strand` says which strand the ORF is read from.
    `length_nt` counts the bases from the start codon up to, but not
    including, the stop codon.
    """

    strand: str
    frame: int
    start: int
    end: int
    length_nt: int
    length_aa: int
    protein: str


def translate(sequence, frame=0):
    """Translate DNA into protein, one letter per amino acid.

    A stop codon becomes "*". An incomplete codon at the end is ignored, and a
    codon containing an ambiguous letter becomes "X".
    """
    protein = []
    for position in range(frame, len(sequence) - 2, 3):
        codon = sequence[position:position + 3]
        if codon in CODON_TABLE:
            protein.append(CODON_TABLE[codon])
        else:
            protein.append("X")
    return "".join(protein)


def find_orfs(sequence, min_length=100, both_strands=True, genetic_code=1):
    """Find every complete ORF at least `min_length` nucleotides long.

    `min_length` is measured from the start codon to the base before the stop
    codon. ORFs that start inside a longer ORF are reported too, which is why
    a sequence can contain more ORFs than genes.
    """
    if genetic_code not in START_CODONS:
        raise ValueError("unsupported genetic code; choose 1 (standard) or 11 (bacterial)")
    if min_length < 0:
        raise ValueError("min_length cannot be negative")
    sequence = sequence.upper()
    orfs = []
    strands = [("+", sequence)]
    if both_strands:
        strands.append(("-", reverse_complement(sequence)))

    for strand, strand_sequence in strands:
        orfs.extend(_find_orfs_on_strand(strand_sequence, strand, len(sequence), min_length,
                                         START_CODONS[genetic_code]))
    return orfs


def keep_longest_orfs(orfs):
    """Drop nested ORFs, keeping only the longest one for each stop codon.

    Every start codon inside a longer ORF produces its own nested ORF. In
    forward coordinates the shared stop boundary is `end` on the plus strand
    and `start` on the minus strand, so the grouping key is strand-aware.
    """
    longest = {}
    for orf in orfs:
        # On the minus strand the shared stop-codon boundary is `start`
        # in forward coordinates; `end` is the start-codon boundary.
        stop_boundary = orf.end if orf.strand == "+" else orf.start
        key = (orf.strand, stop_boundary)
        if key not in longest or orf.length_nt > longest[key].length_nt:
            longest[key] = orf
    return list(longest.values())


def _find_orfs_on_strand(strand_sequence, strand, forward_length, min_length, start_codons):
    """Scan all three frames of one strand and return the ORFs found."""
    orfs = []
    for frame in range(3):
        position = frame
        while position + 3 <= len(strand_sequence):
            if strand_sequence[position:position + 3] not in start_codons:
                position += 3
                continue

            stop = _find_stop_codon(strand_sequence, position)
            if stop is None:
                # No stop codon in this frame: nothing complete can follow.
                break

            length_nt = stop - position
            if length_nt >= min_length:
                start, end = _to_forward_coordinates(position, stop, strand, forward_length)
                orfs.append(
                    Orf(
                        strand=strand,
                        frame=frame + 1,
                        start=start,
                        end=end,
                        length_nt=length_nt,
                        length_aa=length_nt // 3,
                        protein="M" + translate(strand_sequence[position:stop])[1:],
                    )
                )
            # Keep scanning one codon further so ORFs nested inside this one
            # are found as well.
            position += 3
    return orfs


def _find_stop_codon(sequence, start):
    """Return the position of the first in-frame stop codon at or after `start`."""
    position = start
    while position + 3 <= len(sequence):
        if sequence[position:position + 3] in STOP_CODONS:
            return position
        position += 3
    return None


def _to_forward_coordinates(start, stop, strand, forward_length):
    """Convert a position on a (possibly reverse complemented) strand to 1-based
    coordinates on the forward strand, counting the stop codon."""
    if strand == "+":
        return start + 1, stop + 3
    return forward_length - stop - 2, forward_length - start
