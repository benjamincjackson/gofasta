# gofasta

gofasta is a set of command-line tools for consensus genomes of closely related pathogens, aligned to one reference
sequence. It converts pairwise alignments in SAM format (from [minimap2](https://github.com/lh3/minimap2), say) to
fasta, reports the nucleotide, insertion, deletion and amino acid changes of each genome relative to the reference,
and finds each genome's nearest neighbours by genetic distance. It is designed for datasets of millions of genomes.

If you use gofasta in your work, please cite [https://doi.org/10.1093/bioinformatics/btac424](https://doi.org/10.1093/bioinformatics/btac424).

## Installation

From Bioconda:

```
conda install bioconda::gofasta
```

With [Go](https://go.dev/) installed, `go install github.com/benjamincjackson/gofasta@latest` builds the latest
release (into `~/go/bin/`, unless you have set `GOBIN`). Branches, commits or tags other than `latest` can be built
in the same way.

Or build this repository:

```
git clone https://github.com/benjamincjackson/gofasta.git
cd gofasta
go build -o gofasta
```

## Quick start

```
# align genomes to the reference, and convert the alignment to fasta
minimap2 -a -x asm20 --score-N=0 reference.fasta genomes.fasta | gofasta sam toMultiAlign > aligned.fasta

# each genome's nucleotide, indel and amino acid changes
gofasta variants -q aligned.fasta -r reference.fasta -a reference.gb -o variants.tsv

# the same straight from minimap2, keeping insertions
minimap2 -a -x asm20 --score-N=0 reference.fasta genomes.fasta | gofasta sam variants -r reference.fasta -a reference.gff

# the 10 closest genomes in aligned.fasta to each genome in queries.fasta (aligned in the same way)
gofasta closest -q queries.fasta -t aligned.fasta -n 10

# the closest genomes in each direction relative to a root (only appropriate for very closely related sequences)
gofasta updown list -r reference.fasta -q aligned.fasta -o aligned.tsv
gofasta updown topranking -q queries.fasta -t aligned.tsv -r reference.fasta --size-total 20
```

`reference.fasta` is the reference genome, and `reference.gb` and `reference.gff` are its annotation in GenBank and
GFF3 format (either will do), such as NCBI's for your pathogen's RefSeq genome. [`resources/`](resources/) has
SARS-CoV-2 annotations as examples: NCBI's GenBank and GFF3 files of the RefSeq genome,
[NC_045512.2](https://www.ncbi.nlm.nih.gov/nuccore/NC_045512.2), which include its mature peptides (nsp1 to nsp16),
and the GenBank file of [MN908947.3](https://www.ncbi.nlm.nih.gov/nuccore/MN908947.3), the same sequence without
them. It also has two hand-written GFF3 files of SARS-CoV-2 that report ORF1ab as ORF1a and ORF1b, or as nsp1 to
nsp16, under short names (see [Your own annotation](docs/variants.md#your-own-annotation)). Every command and
subcommand describes itself with `-h`: `gofasta -h`, `gofasta sam variants -h`, and so on.

## Commands

| Command | What it does | Documentation |
|---|---|---|
| `sam toMultiAlign` | SAM to a single fasta alignment, every sequence the reference's length | [docs/sam.md](docs/sam.md) |
| `sam toPairAlign` | SAM to pairwise fasta alignments with the reference, insertions kept | [docs/sam.md](docs/sam.md) |
| `variants` | the mutations in a fasta alignment, relative to a reference, with or without an annotation | [docs/variants.md](docs/variants.md) |
| `sam variants` | the same, from a SAM file | [docs/variants.md](docs/variants.md) |
| `closest` | nearest neighbours by raw, SNP or TN93 distance | [docs/closest.md](docs/closest.md) |
| `updown list`, `updown topranking` | nearest neighbours by SNP distance, binned by direction relative to a root | [docs/updown.md](docs/updown.md) |
| `licences` | the licences of gofasta and of the software it includes | |

[docs/conventions.md](docs/conventions.md) describes what all the commands share: files and stdin/stdout, gzipped
input, tables, coordinates, threads, and what happens to records that can't be processed.

## Version 2

### Changes from v1.2.3

Version 2 changes some flags and output formats, so command lines and scripts written for v1.2.3 may need
updating:

- Flags are the same across commands: `-r` is always a fasta file, of the reference (`--reference`) or, for
  `updown`, of the root (`--root`; `variants`' reference record in the alignment is `--reference-id`),
  `-q, --query` is the input alignment (`variants --msa` is now `--query`), `-t, --target` is `closest`'s and
  `updown topranking`'s targets, and `-T, --threads` sets the threads, which default to all CPUs. `updown`'s
  `--reference` is now `--root`, `sam toMultiAlign` no longer takes `--reference`, and `--append-snps` is now
  `--append-nuc`.
- Output tables are tab-separated, unless `--outfile` ends in `.csv` or `--csv` is given.
- `closest`'s `SNPs` column writes each site as `C80T` (the target's base, the position, the query's base), as
  `updown list` and `variants` do, instead of `80TC`.
- `gofasta snps` is gone: `variants` without an annotation does the same, faster, and also reports indels.
- `variants` and `sam variants` report the amino acid changes from in-frame insertions and deletions, read more
  of GenBank and GFF3 annotations (joins, partial and circular CDSs, translation tables), name CDSs in the same
  way for both (so NCBI's GFF3 gives gene names rather than protein accessions), and can report only some kinds of
  mutation (`--type`). `sam variants` works without an annotation.
- Where the annotation cuts a CDS's product into smaller proteins (mature peptides, signal peptides), amino acid
  changes are reported under them, numbered from their own start: under HIV-1's reverse transcriptase rather than
  gag-pol, or SARS-CoV-2's RNA-dependent RNA polymerase rather than ORF1ab. `--protein-level cds` reports them
  under the CDS, as v1.2.3 did, and `--protein-names id` names proteins by their protein IDs.
- The `sam` commands combine a query's primary and supplementary records by a fixed priority, with a warning
  where they disagree.
- Every message on stderr starts with the command's name and `error:`, `warning:` or `info:`.

### Speed

Every command is faster. The time in seconds to run each command with v1.2.3 and with v2, and how many times
faster v2 is, on the same machine (a 2-core, 4-thread Intel Core i5-7360U laptop with 16 GB of memory), using all
four threads; the faster of two or three runs:

| Command | SARS-CoV-2, 9,996 | mpox, 2,000 | HIV-1, 5,000 | Influenza HA, 40,822 |
|---|---|---|---|---|
| `variants`, no annotation | 1.0 → 0.47 (**2.2×**) | 1.0 → 0.49 (**2.1×**) | 0.42 → 0.36 (**1.2×**) | 0.44 → 0.36 (**1.2×**) |
| `variants`, GenBank annotation | 22.0 → 2.0 (**11×**) | 22.8 → 1.8 (**13×**) | 9.2 → 1.4 (**6.6×**) | 6.7 → 0.62 (**11×**) |
| `sam toMultiAlign` | 2.6 → 0.94 (**2.8×**) | 27.4 → 1.4 (**20×**) | 1.2 → 0.20 (**5.8×**) | 0.67 → 0.35 (**1.9×**) |
| `sam toPairAlign` | 30.3 → 1.7 (**18×**) | 72.4 → 1.8 (**41×**) | 5.1 → 0.29 (**18×**) | 6.5 → 0.48 (**14×**) |
| `sam variants`, GenBank annotation | 54.4 → 3.1 (**18×**) | fails → 3.0 | fails → 2.2 | 13.8 → 0.90 (**15×**) |
| `closest -n 10`, 50 queries | 11.2 → 5.4 (**2.1×**) | 14.4 → 5.7 (**2.5×**) | 2.6 → 0.74 (**3.5×**) | 3.3 → 1.2 (**2.8×**) |
| `updown list` | 1.3 → 0.47 (**2.6×**) | 1.4 → 0.42 (**3.3×**) | 0.92 → 0.84 (**1.1×**) | 0.67 → 0.54 (**1.2×**) |
| `updown topranking --size-total 10`, 50 queries | 2.9 → 0.55 (**5.3×**) | 7.4 → 0.66 (**11×**) | 21.6 → 1.9 (**11×**) | 3.8 → 0.84 (**4.5×**) |

The data: SARS-CoV-2 against MN908947.3, mpox ([Nextstrain](https://nextstrain.org/)) against NC_063383.1,
HIV-1 (NCBI) against NC_001802.1, and influenza A(H1N1)pdm09 HA (Nextstrain) against NC_026433.1, all aligned with
`minimap2 -a -x asm20`. v1.2.3's `sam variants` fails on the mpox and HIV-1 data. Peak memory is similar for both
versions, tens of megabytes. Output differs only where v2 changed by design (see above).

## Acknowledgements and third-party licences

gofasta incorporates [cobra](https://github.com/spf13/cobra) and [pflag](https://github.com/spf13/pflag), each
distributed under its own licence. Their licence notices are reproduced in `NOTICE`; `gofasta licences` prints a
summary and `gofasta licences -l` prints them in full. Some of its tests rely on
[bíogo hts](https://github.com/biogo/hts).

gofasta uses a slightly modified version of the bit-level coding scheme for nucleotides by Emmanuel Paradis,
which is used in [ape](https://doi.org/10.1093/bioinformatics/btg412). For a description of it, see
[here](https://emmanuelparadis.github.io/misc/BitLevelCodingScheme.html).

The commands that read SAM files were written for pairwise alignments of assembled genomes to a reference by
[minimap2](https://github.com/lh3/minimap2).
