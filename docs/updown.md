# Neighbours by directional SNP distance

## `gofasta updown topranking`

`gofasta updown topranking` finds, for each query, its closest targets by SNP distance, sorted into four bins by
how they are likely to be related to the query on a phylogenetic tree: on a polytomy with it, a likely parent, a
likely child or a likely sibling.

It was designed for very closely related SARS-CoV-2 genomes, e.g. for finding the likely ancestors and descendants
of a case in an outbreak investigation. `gofasta updown list` writes a compact form of an alignment that
`topranking` can read instead of the alignment itself.

See also [the conventions shared by every command](conventions.md), and [`closest`](closest.md) for neighbours
by traditional distance measures.

### How it works

Each sequence is compressed to its `ACGT` differences (SNPs) from a common sequence, the `--root`, which is
treated as the root of an imaginary tree. For a query and a target, a SNP is then unique to the query, unique to
the target, or shared. Shared SNPs are taken as shared ancestry, and SNPs that only one of them has give a
direction relative to the root:

| SNPs unique to the query | SNPs unique to the target | Bin for the target |
|---|---|---|
| none | none | `same`: on a polytomy with the query |
| some | none | `up`: a likely parent of the query |
| none | some | `down`: a likely child of the query |
| some | some | `side`: a likely sibling of the query |

The SNP distance is the number of positions at which their SNPs differ, leaving out sites that are ambiguous in
either sequence.

A pair is not compared if more than `--threshold-pair` (default 0.1) of its consequential sites are ambiguous in
either sequence, and a target with more than `--threshold-target` (default 10000) ambiguities is not considered
at all. See
[the Civet paper](https://journals.plos.org/globalpublichealth/article?id=10.1371/journal.pgph.0000704)
(Figure 2 and Figure S1) for a full explanation of the scheme.

This is only appropriate for sequences so closely related that a shared SNP is almost always shared ancestry,
such as genomes from one outbreak or epidemic: with more divergent sequences, the same change can arise
independently and the bins become unreliable.

This can be faster than [traditional distance measures](closest.md), as only the SNPs are compared, not every
site.

### Output

```
gofasta updown topranking -q query.fasta -t target.fasta -r ref.fasta --size-total 4 -o catchment.tsv
```

| query | closestsame | closestup | closestdown | closestside |
|---|---|---|---|---|
| q1 | q6 | q8;q4 |  | q7 |
| q2 |  | q8;q4 |  | q6;q7 |
| q5 |  | q8;q4;q3 |  |  |

One row per query, with a `;`-separated list of targets in each bin, closest first.

`--table` writes a long-form table instead, one row per query and target, with the direction and the distance:

```
gofasta updown topranking -q query.fasta -t target.fasta -r ref.fasta --size-total 4 --table -o catchment.tsv
```

| query | direction | distance | target |
|---|---|---|---|
| q1 | same | 0 | q6 |
| q1 | up | 2 | q8 |
| q1 | up | 2 | q4 |
| q1 | side | 3 | q7 |
| q2 | up | 2 | q8 |
| q2 | up | 2 | q4 |
| q2 | side | 4 | q6 |
| q2 | side | 5 | q7 |
| q5 | up | 1 | q8 |
| q5 | up | 1 | q4 |
| q5 | up | 1 | q3 |

### The inputs

`--query` and `--target` can each be an alignment in fasta format or the output of `updown list` (tab- or
comma-separated), or one of each. Which one is worked out from the content, so they can be called anything, and
either (but not both) can be stdin.

If either is an alignment, `--root` is required, and if only one is, `--root` must be the sequence that
`updown list` used for the other. Reading the output of `updown list` is faster, to the extent that it is quicker
to read than the alignment, which has every site.

`--ignore` names a file of IDs of targets to leave out.

### How many neighbours: `--size-*`

`--size-total N` asks for the closest N targets, split evenly between the four bins. If a bin has too few, the
others get more, until N is reached if possible.

`--size-same`, `--size-up`, `--size-down` and `--size-side` give each bin its own number instead. The total is
their sum, and a shortfall in one bin is again made up by the others:

```
gofasta updown topranking -q query.fasta -t target.fasta -r ref.fasta --size-same 1 --size-up 1 --size-down 1 --size-side 1
```

| query | closestsame | closestup | closestdown | closestside |
|---|---|---|---|---|
| q1 | q6 | q8;q4 |  | q7 |
| q2 |  | q8;q4 |  | q6;q7 |
| q5 |  | q8;q4;q3 |  |  |

unless `--no-fill`:

```
gofasta updown topranking -q query.fasta -t target.fasta -r ref.fasta --size-same 1 --size-up 1 --size-down 1 --size-side 1 --no-fill
```

| query | closestsame | closestup | closestdown | closestside |
|---|---|---|---|---|
| q1 | q6 | q8 |  | q7 |
| q2 |  | q8 |  | q6 |
| q5 |  | q8 |  |  |

`--size-total` overrides the per-bin flags, with a warning.

### How far: `--dist-*`

`--dist-up`, `--dist-down` and `--dist-side` set the largest SNP distance in each bin, and `--dist-all` sets all
three (overriding the others, with a warning). Without any `--size-*` flag, every target within the distance is
returned:

```
gofasta updown topranking -q query.fasta -t target.fasta -r ref.fasta --dist-all 2
```

| query | closestsame | closestup | closestdown | closestside |
|---|---|---|---|---|
| q1 | q6 | q8;q4;q3 |  |  |
| q2 |  | q8;q4;q3 |  |  |
| q5 |  | q8;q4;q3 |  |  |

With only some of `--dist-up`, `--dist-down` and `--dist-side`, only those bins are returned, and the `same` bin,
whose targets are always 0 SNPs away. The two kinds of flag can be combined, for the closest N targets within a
distance.

`--dist-push N` pushes the boundaries outwards where needed, so that each bin covers at least the closest N SNP
distances at which it has neighbours, and returns every neighbour within the boundary in that bin:

```
gofasta updown topranking -q query.fasta -t target.fasta -r ref.fasta --dist-push 1
```

| query | closestsame | closestup | closestdown | closestside |
|---|---|---|---|---|
| q1 | q6 | q8;q4;q3 |  | q7 |
| q2 |  | q8;q4;q3 |  | q6 |
| q5 |  | q8;q4;q3 |  |  |

Only the bins with a `--dist-*` value are pushed (up, down and side with `--dist-all`); without any `--dist-*`
flags, as here, all three are pushed from 0, so each has the neighbours at its closest N distances.
`--dist-push` can't be combined with the `--size-*` flags.

# A compact form of an alignment

## `gofasta updown list`

```
gofasta updown list -r ref.fasta -q aligned.fasta -o mutationlist.tsv
```

| query | SNPs | ambiguities | SNPcount | ambcount |
|---|---|---|---|---|
| q1 | G5A\|A14G |  | 2 | 0 |
| q2 | C80T\|A100G |  | 2 | 0 |
| q3 |  | 21-23 | 0 | 3 |
| q4 |  | 30-31 | 0 | 2 |
| q5 | T50C | 1-15\|111-120 | 1 | 25 |
| q6 | G5A\|A14G |  | 2 | 0 |
| q7 | A14G\|T40C\|C115T |  | 3 | 0 |
| q8 |  |  | 0 | 0 |

One row per sequence in `--query`:

- `SNPs`: a `|`-separated list of its SNPs relative to `--root`, each as the root's base, the position and the
  query's base;
- `ambiguities`: a `|`-separated list of the 1-based, inclusive ranges of its tracts of ambiguities (anything
  that isn't `ACGT`);
- `SNPcount` and `ambcount`: the number of SNPs and of ambiguous sites.

`--root` and `--query` must be the same width: either `--query` was aligned to `--root`, or both were aligned to
a third sequence, such as a reference. Non-`ACGT` bases in `--root` are not recommended (a warning says if there
are any).
