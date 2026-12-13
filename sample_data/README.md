# Sample data

`phix174.fasta` is the complete genome of bacteriophage phiX174, 5386 bp,
downloaded from NCBI Nucleotide on 2026-12-13:

    efetch -db nuccore -id NC_001422.1 -rettype fasta

Record: NC_001422.1, "Escherichia phage phiX174, complete genome"
https://www.ncbi.nlm.nih.gov/nuccore/NC_001422.1

phiX174 is a small single-stranded DNA virus with overlapping genes, so it is a
good test case for an ORF finder: it produces ORFs on both strands, and some of
them overlap.
