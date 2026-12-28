"""The command line interface: read a FASTA file, print a report."""

import argparse
import csv
import sys

from .fasta_io import FastaError, read_fasta
from .orfs import find_orfs, keep_longest_orfs
from .stats import count_n, gc_content, reverse_complement, wrap


def build_parser():
    parser = argparse.ArgumentParser(
        prog="fasta_tool.py",
        description="Summarise FASTA sequences and list their open reading frames.",
    )
    parser.add_argument("fasta", help="FASTA file to read")
    parser.add_argument(
        "--min-orf",
        type=int,
        default=100,
        metavar="N",
        help="shortest ORF to report, in nucleotides from the start codon to the "
             "base before the stop codon (default: 100, about 33 amino acids)",
    )
    parser.add_argument("--genetic-code", type=int, choices=(1, 11), default=1,
                        help="start codon rules: 1=standard ATG, 11=bacterial alternatives")
    parser.add_argument("--gc-ambiguous", choices=("ignore", "expected"), default="ignore",
                        help="how ambiguous IUPAC bases contribute to GC (default: ignore)")
    parser.add_argument(
        "--forward-only",
        action="store_true",
        help="only search the forward strand (default: search both strands)",
    )
    parser.add_argument(
        "--revcomp",
        action="store_true",
        help="print the full reverse complement of every sequence",
    )
    parser.add_argument(
        "--sort",
        choices=["position", "length"],
        default="position",
        help="order of the ORF table (default: position)",
    )
    parser.add_argument(
        "--all-orfs",
        action="store_true",
        help="also list ORFs nested inside a longer ORF that ends at the same "
             "stop codon (default: keep only the longest one)",
    )
    parser.add_argument("--csv", metavar="PATH", help="also write the ORF table to a CSV file")
    return parser


def main(argv=None):
    """Run the tool. Returns 0 on success, 2 if the input file cannot be read."""
    args = build_parser().parse_args(argv)
    if args.min_orf < 0:
        print("error: --min-orf cannot be negative", file=sys.stderr)
        return 2

    try:
        records = read_fasta(args.fasta)
    except FastaError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2

    results = []
    for record in records:
        orfs = find_orfs(record.sequence, min_length=args.min_orf,
                         both_strands=not args.forward_only, genetic_code=args.genetic_code)
        if not args.all_orfs:
            orfs = keep_longest_orfs(orfs)
        results.append((record, orfs))

    print(f"File: {args.fasta}")
    print(f"{len(records)} sequence(s) read, ORFs at least {args.min_orf} nt")
    print()
    print_summary(results, args)
    print()
    for record, orfs in results:
        print_sequence_report(record, orfs, args)
        print()

    if args.csv:
        write_csv(args.csv, results)
        print(f"ORF table written to {args.csv}")
    return 0


def print_summary(results, args):
    """Print one line per sequence: length, GC content, Ns, number of ORFs."""
    print("Sequence summary")
    print("-" * 62)
    print(f"{'name':<20} {'length':>8} {'GC%':>6} {'Ns':>4} {'ORFs':>6}")
    for record, orfs in results:
        print(
            f"{record.name[:20]:<20} {len(record):>8} "
            f"{gc_content(record.sequence, ambiguous=args.gc_ambiguous) * 100:>6.1f} {count_n(record.sequence):>4} "
            f"{len(orfs):>6}"
        )


def print_sequence_report(record, orfs, args):
    """Print the detail block for one sequence."""
    sequence = record.sequence
    gc = gc_content(sequence, ambiguous=args.gc_ambiguous)
    title = record.name
    if record.description:
        title += f" - {record.description}"
    print(f"{title} ({len(sequence)} bp)")
    print(f"  GC content : {gc * 100:.1f}% ({sequence.count('G') + sequence.count('C')} "
          f"of {sequence.count('A') + sequence.count('C') + sequence.count('G') + sequence.count('T')} "
          "A/C/G/T bases)")
    print(f"  N bases    : {count_n(sequence)}")
    print(f"  revcomp    : {reverse_complement(sequence)[:60]}... "
          f"(first 60 of {len(sequence)} nt)")

    if args.revcomp:
        print()
        print("  Full reverse complement:")
        for line in wrap(reverse_complement(sequence), 60).splitlines():
            print(f"    {line}")

    if not orfs:
        print(f"  ORFs       : none of at least {args.min_orf} nt")
        return

    ordered = sorted(orfs, key=lambda orf: (orf.start, orf.end)) \
        if args.sort == "position" else sorted(orfs, key=lambda orf: -orf.length_nt)
    print(f"  ORFs       : {len(orfs)} of at least {args.min_orf} nt")
    print()
    print(f"    {'strand':<6} {'frame':>5} {'start':>7} {'end':>7} {'nt':>6} {'aa':>4}  protein")
    for orf in ordered:
        preview = orf.protein[:32] + ("..." if len(orf.protein) > 32 else "")
        print(f"    {orf.strand:<6} {orf.frame:>5} {orf.start:>7} {orf.end:>7} "
              f"{orf.length_nt:>6} {orf.length_aa:>4}  {preview}")


def write_csv(path, results):
    """Write every ORF from every sequence to one CSV file."""
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["sequence", "strand", "frame", "start", "end",
                         "length_nt", "length_aa", "protein"])
        for record, orfs in results:
            for orf in sorted(orfs, key=lambda o: (o.start, o.end)):
                writer.writerow([record.name, orf.strand, orf.frame, orf.start, orf.end,
                                 orf.length_nt, orf.length_aa, orf.protein])
