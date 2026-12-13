#!/usr/bin/env python3
"""Command line entry point for the FASTA toolkit.

Usage:
    python fasta_tool.py sample_data/phix174.fasta --min-orf 100
"""

import sys

from fasta_toolkit.cli import main

if __name__ == "__main__":
    sys.exit(main())
