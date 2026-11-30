# SAM to a single alignment

## `gofasta sam toMultiAlign`

`sam toMultiAlign` (alias `toma`) writes one alignment in fasta format, every sequence the length of the
reference. Insertions relative to the reference are left out, so that every row has the same width.

[minimap2](https://github.com/lh3/minimap2) makes fast and reliable pairwise alignments between consensus
genomes and a reference. Pairwise alignments are far less demanding than a multiple sequence alignment and, when
the sequences are closely related, a good approximation to one.

The `sam` commands read minimap2's SAM output (or any SAM file of alignments to one reference) and write fasta,
e.g. an alignment for building a phylogenetic tree or for the other gofasta commands.
`gofasta sam variants`, which finds mutations in the same input, is described with [`variants`](variants.md).

See also [the conventions shared by every command](conventions.md).

```
gofasta sam toMultiAlign -s aln.sam -o aligned.fasta
```

```
>s1
GACAGAAGCTATGGTCTCAGAAATCCGATCGGTGTGTATTGCGACTTGTTACATTCGTTAATGAATGCTTTAGTTACGACGAAGTATGATCTCCAGTGAACTCGGCATACAGTGCGCCAA
>s2
GACAGAAGCTATGATCTCAGAAATCCGATC---GTGTATTGCGACTTGTTACATTCGTTAATGAATGCTTTAGTTACGACGAAGCATGATCTCCAGTGAACTCGGCATACAGTGCGCCAA
>s3
GACAGAAGCTATGATCTCAGAAATCCGATCGGTGTGTATTGCGACTTGTTACATTCGTTGATGAATGCTTTAGTTACGACGAAGCATGATCTCCAGTGAGCTCGGCATACAGTGCGCCAA
>s4
----GAAGCTATGATCTCAGAAATCCGATCGGTGTGTATTGCGACTTGTTACATTCGTTAATGAATGCTTTAGTTACGACGAAGCATGATCTCCGGTGAACTCGGCATACAGTG------
>s7
-----------------------------CGGTGTGTATCGCGACTTGTTACATTCGTTAATGAATGCTTTAGTTACGACGAAGCATGA-------------------------------
>s8
GACAGAAGCTATGATCTCAGAAATCCGATCGGTGTGTATTGCGACTTGTTACATTCGTTAATGAATGCTTTAGTTACGACGAAGCATGATCTCCAGTGAACTCGGCATACAGTGCGCCAA
```

`s2` has a deletion, and `s4` and `s7` don't reach the ends of the reference, which are written as `-`. Unmapped
and secondary records are skipped, with a message on stderr (see [below](#several-records-for-one-query)).

`--start` and `--end` (1-based, inclusive, in reference coordinates) trim the alignment to a region. With `--pad`,
the trimmed regions are replaced with `N` instead, so that every row is still the reference's length (the first
two records):

```
gofasta sam toMultiAlign -s aln.sam --start 20 --end 100 --pad -o aligned.fasta
```

```
>s1
NNNNNNNNNNNNNNNNNNNGAAATCCGATCGGTGTGTATTGCGACTTGTTACATTCGTTAATGAATGCTTTAGTTACGACGAAGTATGATCTCCAGTGAANNNNNNNNNNNNNNNNNNNN
>s2
NNNNNNNNNNNNNNNNNNNGAAATCCGATC---GTGTATTGCGACTTGTTACATTCGTTAATGAATGCTTTAGTTACGACGAAGCATGATCTCCAGTGAANNNNNNNNNNNNNNNNNNNN
```

Without `--start` or `--end`, `--pad` writes `N` instead of `-` where a query's alignment does not reach the ends
of the reference.

### With minimap2

minimap2 writes to stdout, and gofasta reads the SAM file from stdin if `-s` is not given, so the SAM file need
not be written to disk at all:

```
minimap2 -a -x asm20 --score-N=0 reference.fasta genomes.fasta | gofasta sam toma > aligned.fasta
```

Both programs can use several threads; minimap2, which does more of the work, benefits more:

```
minimap2 -t 8 -a -x asm20 --score-N=0 reference.fasta genomes.fasta | gofasta sam toma -T 2 > aligned.fasta
```

A shell function saves typing the pipeline each time:

```
align() {
  minimap2 -a -x asm20 --score-N=0 /path/to/reference.fasta "$1" | gofasta sam toma
}
```

after which `align genomes.fasta > aligned.fasta` aligns a file.

# SAM to pairwise alignments

## `gofasta sam toPairAlign`

`sam toPairAlign` (alias `topa`) writes each query as a pairwise alignment with the reference, keeping the
insertions, so an alignment can be longer than the reference. `--reference` must be the fasta file that was used
to make the alignment (the first two alignments):

```
gofasta sam toPairAlign -s aln.sam -r ref.fasta -o stdout
```

```
>ref
GACAGAAGCTATGATCTCAGAAATCCGATCGGTGTGTATTGCGACTTGTTACATTCGTTAATGAATGCTTTAGTTACGACGAAGCATGATCTCCAGTGAACTCGGCATACAGTGCGCCAA
>s1
GACAGAAGCTATGGTCTCAGAAATCCGATCGGTGTGTATTGCGACTTGTTACATTCGTTAATGAATGCTTTAGTTACGACGAAGTATGATCTCCAGTGAACTCGGCATACAGTGCGCCAA
>ref
GACAGAAGCTATGATCTCAGAAATCCGATCGGTGTGTATTGCGACTTGTTACATTCGTTAATGAATGCTTTAG--TTACGACGAAGCATGATCTCCAGTGAACTCGGCATACAGTGCGCCAA
>s2
GACAGAAGCTATGATCTCAGAAATCCGATC---GTGTATTGCGACTTGTTACATTCGTTAATGAATGCTTTAGACTTACGACGAAGCATGATCTCCAGTGAACTCGGCATACAGTGCGCCAA
```

The reference is written first in each alignment, unless `--omit-reference`. `s2`'s insertion of `AC` is a gap
in its copy of the reference; `--skip-insertions` leaves the insertions out.

Without `-o stdout`, `-o outputdir` writes one file per query to `outputdir` (created if it doesn't exist), named
after the query, with any `/` replaced by `_`, plus `.fasta`.

`--start` and `--end` work as for `toMultiAlign`, in reference coordinates, whatever insertions or deletions a
query has elsewhere (the second alignment):

```
gofasta sam toPairAlign -s aln.sam -r ref.fasta --start 20 --end 100 -o stdout
```

```
>ref
GAAATCCGATCGGTGTGTATTGCGACTTGTTACATTCGTTAATGAATGCTTTAG--TTACGACGAAGCATGATCTCCAGTGAA
>s2
GAAATCCGATC---GTGTATTGCGACTTGTTACATTCGTTAATGAATGCTTTAGACTTACGACGAAGCATGATCTCCAGTGAA
```

There is no `--pad`, as the pairwise alignments are not expected to be the reference's length. Reference
positions that a query's alignment does not cover, at its ends or between its records, are written as `N`.

# A reference with gaps

The reference can have gaps (`-`), as a row of a multiple alignment does. An aligner keeps each gap as a
position, so the SAM file's positions count them (here five gaps after base 15: `LN:125` for 120 bases).

`sam toPairAlign` and `sam variants`, which read the reference, work in ungapped reference coordinates: their
`--start` and `--end`, and the positions `sam variants` reports, count the reference's bases and not its gaps:

```
gofasta sam toPairAlign -s aln_gapped.sam -r ref_gapped.fasta --start 10 --end 60 -o stdout
```

```
>ref
TATGAT-----CTCAGAAATCCGATCGGTGTGTATTGCGACTTGTTACATTCGTTA
>g1
TATGAT-----CTCAGAAATCCGATCGGTGTGTATTGCGACTTGTCACATTCGTTA
```

They say so on stderr:

```
gofasta sam toPairAlign: warning: --reference has 5 gap characters ('-'): --start and --end are in ungapped reference coordinates, which don't count them (the SAM file's do)
```

`sam toMultiAlign` reads no reference, so its `--start` and `--end` are SAM positions, which count the gaps.

# Several records for one query

minimap2 can split a query into several alignments: a primary record and supplementary records, which share the
query's name. gofasta combines them into one sequence.

Where two of them overlap on the reference, the primary record is used for the overlap (and, between two
supplementary records, the one that comes first in the file), so that, for example, an insertion that both
contain is only counted once. A warning says where they disagree:

```
gofasta sam toMultiAlign: warning: 1 position disagrees in query d00. Using the higher-priority record's alignment there (position: kept/discarded): 45: C/T
```

Most such overlaps come from repeats at a genome's ends (the inverted terminal repeats of mpox, the LTRs of
HIV-1): the aligner can place the query's copy of the repeat at one end on the reference's copy at the other end,
and the primary record is the one in genome order. As a consequence, the reference's other copy can be left
uncovered, and so missing from the output, although the query has that sequence.

Secondary records, unmapped records and records aligned to a sequence other than the SAM header's first `@SQ` are
skipped, each with a message on stderr:

```
gofasta sam toMultiAlign: info: skipping unmapped read: s5
gofasta sam toMultiAlign: info: ignoring secondary mapping: s6
```

A `=` in a record's sequence (the reference base) is replaced with the reference's base by `toPairAlign` and
`sam variants`; `toMultiAlign`, which has no reference, writes `N`.
