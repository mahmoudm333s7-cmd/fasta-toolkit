"""Small, dependency-free tools for looking at FASTA files.

The package is deliberately split into small modules so each part can be read
and tested on its own:

    fasta_io  - reading FASTA files
    stats     - base counts, GC content, reverse complement
    orfs      - translation and open reading frame (ORF) finding
    cli       - the command line interface
"""

__version__ = "1.0.0"
