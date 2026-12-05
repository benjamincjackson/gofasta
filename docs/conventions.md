# Conventions shared by every command

The examples in these documents run on the small test inputs in
[`internal/cmd/testdata/e2e/inputs`](../internal/cmd/testdata/e2e/inputs), and their output is what gofasta
writes for them. Tables are shown formatted; gofasta writes them tab-separated (see [Tables](#tables)).

## Files, stdin and stdout

Every file is named by its path. `stdin` or `-` reads an input from stdin, and `stdout` or `-` writes an output to
stdout.

A command's main input (`--samfile` for the `sam` commands, `--query` for `variants` and `updown list`) is read
from stdin if it is not given, and outputs go to stdout unless `--outfile` says otherwise. `sam toPairAlign` is
the exception: its `-o, --outpath` is required, a directory to write a file per query to, or `stdout`.

Only one input can be read from stdin at a time, and an output file can't also be one of the inputs.

`--annotation` can't be stdin, because its format comes from the file name's suffix: use `--genbank -` or
`--gff -` instead.

Any input, stdin included, can be gzipped: gofasta recognises gzip by its content, so the file can be called
anything, and decompresses it as it reads it. Output is not compressed.

## Tables

Every command that writes a table (`variants`, `sam variants`, `closest`, `updown list` and
`updown topranking`) writes it tab-separated, unless `--outfile` ends in `.csv` (comma-separated) or you give
`--csv`. An `--outfile` ending in `.tsv` is always tab-separated (`--csv` with one is an error).

A field that contains the delimiter, a double quote or a newline (a sequence name with a comma in it, say), or
that begins with white space, is put in double quotes, as is standard for CSV.

Lists inside a field are separated with `|` when they are of sites (mutations, SNPs, ambiguity tracts) and with `;`
when they are of sequence names (the neighbours in `closest` and `updown topranking`). The changes listed in an `aa:`
entry's parentheses, which are inside a `|` list, are separated with `;` too. Mutations use `:`, so a sequence name
that contains one of these characters can't be read back unambiguously from such a list.

## Sequences

Sequences are made of IUPAC nucleotide codes (`ACGT`, the ambiguity codes `RYSWKMBDHVN`), `-` for a gap and
`?`, in upper or lower case.

Wherever two bases are compared, an ambiguity code stands for the set of bases it can be: `R` (A or G) and `A`
may be the same, while `R` and `C` are certainly different.

Commands that take an alignment need every record to be the same width.

## Coordinates

Positions are 1-based. Mutations and `--start`/`--end` are in *reference coordinates*: the position along the
reference sequence, whatever insertions or deletions the query has.

## Threads

`-T`/`--threads` sets how many threads (and CPUs) a command uses; without it, all CPUs are used, up to 8 for
`sam toMultiAlign` and `sam toPairAlign` and up to 16 for the other commands, which gain little from more threads
on most inputs while using more memory. Without `-T`, the `GOMAXPROCS` environment variable, if set, also limits
the number of CPUs counted as "all". `-T 0` means all CPUs, whatever `GOMAXPROCS` says. The output is the same
whatever the number of threads, in the order of the input.

More threads use more memory. Records are read one at a time, processed by the threads, and written in input order,
and up to two records per thread can be between reading and writing at once: read ahead, being processed, or
finished and waiting for earlier ones to be written. For the `sam` commands a record is a query, with all its SAM
records, and with more than one thread the queries are handed to the threads in batches of up to 32, or about 1 MB
of SAM text, so that up to two batches per thread are between reading and writing (for long genomes, a megabase or
more, a batch is one query). Peak memory therefore grows with the number of threads and with the length of the
genome, and even one thread can hold two records at a time. For short genomes the difference is small (tens of
megabytes for SARS-CoV-2 or mpox), but for long ones it can matter:

| Data | Command | 1 thread | 4 threads |
|---|---|---|---|
| 10,000 SARS-CoV-2 genomes (30 kb) | `sam variants` | 13 MB | 49 MB |
| 150 *M. tuberculosis* genomes (4.4 Mb) | `sam toMultiAlign` | 125 MB | 276 MB |
| 5 human chromosome 22s (51 Mb) | `sam toMultiAlign` | 933 MB | 1,386 MB |

If memory is short, use fewer threads.

## Records that can't be processed

A problem with an input as a whole (a file that can't be read as FASTA or SAM, a bad reference, annotation or
SAM header) or with a flag stops the command with an error.

A single record that can't be processed (an invalid character, a different width from the rest of the
alignment, a SAM record that doesn't follow the specification, a line of `updown list` CSV output with a bad
field or the wrong number of fields) is skipped with a warning that names it and gives
its place in the input, and a summary at the end:

```
gofasta variants -q msa_badnuc.fasta --reference-id ref -a ref.gb
```

```
gofasta variants: warning: skipping badnuc (record 4): invalid nucleotide in fasta record ("J")
gofasta variants: warning: skipped 1 of 10 records
```

A skipped record has no row in the output and is left out of `--aggregate`'s frequencies. For the `sam`
commands, a query is skipped as a whole (all its SAM records), and the counts are of queries.

With `--strict`, the first record that can't be processed stops the command instead:

```
gofasta variants -q msa_badnuc.fasta --reference-id ref -a ref.gb --strict
```

```
gofasta variants: error: badnuc (record 4): invalid nucleotide in fasta record ("J")
```

## Messages and exit codes

Every line gofasta writes to stderr starts with the command and a level: `error:`, `warning:` or `info:`, for
example `gofasta variants: info: using the sequence in --annotation as the reference`. Results only go to the output.

The exit code is 0 if the command finished and at least one record was processed (an input with no records, such
as a SAM file with a header and nothing else, is not an error, but an empty file is), and 1 if it stopped with an
error, or if every record had to be skipped.

An error in how the command was called (an unknown flag, a missing required flag, a bad flag value) is followed by
the command's usage.
