# FASTA toolkit

A small command line tool that reads a FASTA file and tells you what is in it:
how long each sequence is, its GC content, its reverse complement, and every
open reading frame (ORF) above a length you choose, on both strands.

Python standard library only. No installation step.

## Run it

```bash
python fasta_tool.py sample_data/phix174.fasta --min-orf 100
```

The file in `sample_data/` is the complete genome of bacteriophage phiX174
(NCBI record NC_001422.1, 5386 bp). See `sample_data/README.md` for where it
came from.

Useful options:

| Option | What it does |
| --- | --- |
| `--min-orf N` | Shortest ORF to report, in nucleotides (default 100, about 33 amino acids) |
| `--genetic-code 11` | Use bacterial alternative start codons (TTG, CTG, ATT, ATC, ATA, GTG) as well as ATG |
| `--gc-ambiguous expected` | Include IUPAC ambiguity symbols in GC% using expected base composition; default is to ignore them |
| `--forward-only` | Search only the forward strand |
| `--all-orfs` | Also list ORFs nested inside a longer ORF that ends at the same stop codon |
| `--revcomp` | Print the full reverse complement of each sequence |
| `--sort length` | Order the ORF table longest first instead of by position |
| `--csv orfs.csv` | Also write the ORF table to a CSV file |

## What the output means

```
Sequence summary
--------------------------------------------------------------
name                   length    GC%   Ns   ORFs
NC_001422.1              5386   44.8    0     32
```

* `length` is the number of bases in the record.
* `GC%` counts G and C and divides by the A/C/G/T bases only, so N does not
  drag the number down.
* `Ns` is the number of unknown bases.
* `ORFs` is how many open reading frames passed the length cut-off.

```
    strand frame   start     end     nt   aa  protein
    +          2      17     136    117   39  MTQKLTLSDISDESKNYLDKAGITTACLRIKS...
    -          1     278     391    111   37  MISYLLVVEQHRTQIVIHALLKCQQENLYHEQ...
```

* `strand` is `+` for the forward strand and `-` for the reverse strand.
* `frame` is the reading frame (1, 2 or 3) the ORF is read in.
* `start` and `end` are 1-based positions on the forward strand and include
  the stop codon. For a `-` ORF, `start` is still the smaller number, so read
  it right to left.
* `nt` counts from the A of the start codon to the base before the stop codon.
* `aa` is that length divided by three, the number of amino acids.
* `protein` is the translated sequence, shortened to 32 amino acids.

## How ORFs are defined here

By default an ORF is a start codon `ATG`, a run of complete codons, and a stop codon
(`TAA`, `TAG` or `TGA`) in the same reading frame. All three reading frames of
both strands are searched. ORFs that run off the end of the sequence without a
stop codon are not reported, because they are not complete.

Because every `ATG` inside a longer ORF starts its own ORF, the raw count
inflates quickly. By default the tool keeps only the longest ORF for each stop
codon; `--all-orfs` shows the nested ones too.

Use `--genetic-code 11` to recognize bacterial alternative starts (including
GTG and TTG); alternative initiation codons are translated as methionine at
the beginning of the predicted protein. This is still a simple ORF finder,
not a validated gene caller: real gene finding also uses ribosome-binding
signals, codon bias, conservation and organism-specific context.

For GC content, `--gc-ambiguous expected` weights IUPAC symbols by their
possible bases (for example R=A/G contributes 0.5 GC and S=G/C contributes
1.0). The default `ignore` mode keeps the historical A/C/G/T-only denominator.

## Tests

```bash
python -m pytest tests -q
```

42 tests, no extra packages needed.

## Layout

```
fasta_tool.py              command line entry point
fasta_toolkit/fasta_io.py  reading and checking FASTA files
fasta_toolkit/stats.py     base counts, GC content, reverse complement
fasta_toolkit/orfs.py      genetic code, translation, ORF finding
fasta_toolkit/cli.py       argument parsing and the printed report
tests/                     unit tests
sample_data/               phiX174 genome
```
