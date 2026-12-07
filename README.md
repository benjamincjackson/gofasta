# gofasta

gofasta is a set of command-line tools for handling consensus genomes of pathogens. It helps make (multiple) pairwise
alignments in fasta format, reports the nucleotide, insertion, deletion and amino acid changes of genomes relative to a
reference, and finds nearest neighbours by genetic distance for use in outbreak investigations and other cases. It is
designed for datasets of millions of genomes.

If you use gofasta in your work, please cite [https://doi.org/10.1093/bioinformatics/btac424](https://doi.org/10.1093/bioinformatics/btac424).

## Installation

From Bioconda:

```
conda install bioconda::gofasta
```

With [Go](https://go.dev/) installed, `go install github.com/benjamincjackson/gofasta/v2@latest` builds the latest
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
# align genomes to the reference, and convert the alignment from sam to fasta
minimap2 -a -x asm20 --score-N=0 reference.fasta genomes.fasta | gofasta sam toMultiAlign > aligned.fasta

# each genome's nucleotide, indel and amino acid changes
gofasta variants -q aligned.fasta -r reference.fasta -a reference.gb -o variants.tsv

# the same straight from minimap2, keeping insertions
minimap2 -a -x asm20 --score-N=0 reference.fasta genomes.fasta | gofasta sam variants -r reference.fasta -a reference.gff

# the 10 closest genomes in aligned.fasta to each genome in queries.fasta (which has been aligned in the same way)
gofasta closest -q queries.fasta -t aligned.fasta -n 10

# the closest genomes in pseudo-phylogenetic space (only appropriate for very closely related sequences)
gofasta updown list -r reference.fasta -q aligned.fasta -o aligned.tsv
gofasta updown topranking -q queries.fasta -t aligned.tsv -r reference.fasta --size-total 20
```

`reference.fasta` is the reference genome, and `reference.gb` and `reference.gff` are its annotation in GenBank and
GFF3 format (either will do), such as NCBI's for your pathogen's RefSeq genome. [`resources/`](resources/) has
SARS-CoV-2 annotations as examples: NCBI's GenBank and GFF3 files of the RefSeq genome,
[NC_045512.2](https://www.ncbi.nlm.nih.gov/nuccore/NC_045512.2), which include its mature peptides (nsp1 to nsp16),
and the GenBank file of [MN908947.3](https://www.ncbi.nlm.nih.gov/nuccore/MN908947.3), the same sequence without
them. It also has two hand-written GFF3 files of SARS-CoV-2 that report ORF1ab as ORF1a and ORF1b, or as nsp1 to
nsp16, under short names (see [Your own annotation](docs/variants.md#your-own-annotation)).

Every command and subcommand describes itself with `-h`: `gofasta -h`, `gofasta sam -h`, `gofasta sam variants -h`, and
so on.

## Commands

| Command | What it does | Documentation |
|---|---|---|
| `sam toMultiAlign` | SAM to a single fasta alignment with multiple records, every sequence the reference's length | [docs/sam.md](docs/sam.md) |
| `sam toPairAlign` | SAM to individual pairwise fasta alignments with the reference, insertions kept by default | [docs/sam.md](docs/sam.md) |
| `variants` | the mutations in a fasta-format alignment, relative to a reference, with or without an annotation | [docs/variants.md](docs/variants.md) |
| `sam variants` | the same, from a SAM file | [docs/variants.md](docs/variants.md) |
| `closest` | nearest neighbours by raw, SNP or TN93 distance | [docs/closest.md](docs/closest.md) |
| `updown list`, `updown topranking` | nearest neighbours by SNP distance, binned by direction relative to a root sequence | [docs/updown.md](docs/updown.md) |
| `licences` | the licences of gofasta and of the software it includes | |

[docs/conventions.md](docs/conventions.md) describes what all the commands share: files and stdin/stdout, gzipped
input, tables, coordinates, threads, and what happens to records that can't be processed.

## Version 2

### Changes from v1.2.3

Version 2 changes some flags and output formats, so command lines and scripts written for v1.2.3 may need
updating:

- Flags are reconciled across commands:
  * `updown`'s `--reference` is now `--root`
  * `-r` is always a fasta file, of the reference (`--reference`) or, for `updown`, of the root (`--root`)
  * `sam toMultiAlign` no longer takes (or needs) `--reference`
  * the reference record's ID in `variants --query` is given by `--reference-id`, not `--reference` or `-r`
  * the input fasta-format alignment for every command is given by `-q, --query` (so, e.g. `variants --msa` is now
    `variants --query`)
  * every `--target` now has the shorthand `-t` (so, e.g. `closest --target` can now be given as `closest -t`)
  * `-T, --threads` sets the threads for every command, and defaults to all CPUs up to 8 for `sam toMultiAlign` and
    `sam toPairAlign` and up to 16 for the other commands ([docs/conventions.md](docs/conventions.md#threads))
  * `variants --append-snps` is now `variants --append-nuc`
- Output tables are tab-separated, unless `--outfile` ends in `.csv` or `--csv` is given.
- `closest`'s `SNPs` column writes each site as `C80T` (the target's base, the position, the query's base), and
  separates them with `|`, as `updown list` and `variants` do, instead of `80TC;100GA`.
- `gofasta snps` is gone: `variants` without an annotation does the same job, faster, and also reports indels.
- `variants` and `sam variants` report the amino acid changes from in-frame insertions and deletions, read more of
  GenBank and GFF3 annotations (joins, partial and circular CDSs, translation tables), name CDSs in the same way for
  both (so NCBI's GFF3 gives gene names rather than protein accessions), and can restrict reporting to only some kinds
  of mutation (`--type`). `sam variants` works without an annotation if you want it to, as `variants` does.
- Where the annotation cuts a CDS's product into smaller proteins (mature peptides, signal peptides), amino acid changes
  are reported under them, numbered from their own start: under HIV-1's reverse transcriptase rather than gag-pol, or
  SARS-CoV-2's RNA-dependent RNA polymerase rather than ORF1ab, for example. `--protein-level cds` reports them under
  the CDS, as v1.2.3 did with GenBank files, and `--protein-names id` names proteins by their protein IDs.
- The `sam` commands combine a query's primary and supplementary records by a fixed priority, with a warning
  where they disagree.
- A record that can't be processed (an invalid character, a different width from the rest of the alignment, a SAM record
  that doesn't follow the specification, etc.) is skipped with a warning instead of stopping the command, which then
  exits 0 as long as at least one record was processed. You can use `--strict` to exit with an error at the first one,
  as v1.2.3 did (see [docs/conventions.md](docs/conventions.md#records-that-cant-be-processed)).
- Every message on stderr starts with the command's name and `error:`, `warning:` or `info:`.

### Speed

Every command is faster, most several times over, with a few exceptions on small inputs with already-fast routines.

(v1.2.3 → v2 speedup, given as the range across two machines: an Apple M4 Pro (12 cores, macOS) and a Linux server (two
64-core AMD EPYC 9534 processors); in brackets, v2's time on the server, in seconds; 4 threads; the faster of two or
three runs; number of genomes given in the header)

| Command | SARS-CoV-2, 9,996 | mpox, 2,000 | HIV-1, 5,000 | Influenza HA, 40,822 |
|---|---|---|---|---|
| `variants`, no annotation | **2.5–3.0×** (0.53 s) | **3.6–4.1×** (0.45 s) | **0.8–1.3×** (0.29 s) | **0.5–0.9×** (0.61 s) |
| `variants`, GenBank annotation | **14–17×** (1.2 s) | **17–22×** (0.77 s) | **8.0–9.6×** (0.85 s) | **8.2–12×** (0.64 s) |
| `sam toMultiAlign` | **4.7–9.4×** (0.29 s) | **38–54×** (0.37 s) | **7.1–8.5×** (0.07 s) | **2.9–4.0×** (0.15 s) |
| `sam toPairAlign` | **18–51×** (0.67 s) | **49–94×** (0.75 s) | **20–23×** (0.10 s) | **15–20×** (0.19 s) |
| `sam variants`, GenBank annotation | **25–26×** (1.0 s) | v1.2.3 fails (1.1 s) | v1.2.3 fails (0.92 s) | **19×** (0.39 s) |
| `closest -n 10`, 50 queries | **2.7–3.3×** (1.7 s) | **2.9–3.5×** (2.0 s) | **3.6–5.0×** (0.34 s) | **3.1–3.2×** (0.76 s) |
| `updown list` | **2.0–2.8×** (0.52 s) | **3.9–4.6×** (0.37 s) | **0.8–0.9×** (0.51 s) | **0.6–1.1×** (0.65 s) |
| `updown topranking --size-total 10`, 50 queries | **2.9–4.2×** (0.55 s) | **6.7–13×** (0.49 s) | **9.8–12×** (0.97 s) | **3.2–3.7×** (0.75 s) |

The data: SARS-CoV-2 against MN908947.3, mpox against NC_063383.1, HIV-1 against NC_001802.1, and influenza A(H1N1)pdm09
HA against NC_026433.1, all aligned with `minimap2 -a -x asm20`. Peak memory is tens of megabytes for both versions (on
the M4 Pro, at most about 100 MB for v2 and 220 MB for v1.2.3). Output differs only where v2 changed by design (see above).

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
