# Nearest neighbours by genetic distance

## `gofasta closest`

`gofasta closest` finds, for each sequence in `--query`, the closest sequences in `--target` by genetic
distance.

It is designed for a small number of queries whose nearest neighbours need to be found among a large number of
targets, e.g. for use in outbreak investigations. The queries are read into memory and the targets are streamed
from disk once, so the target file can be arbitrarily large.

`--query` and `--target` must be alignments of the same width.

See also [the conventions shared by every command](conventions.md), and [`updown`](updown.md) for neighbours
taking the direction of the differences into account.

## Distance measures

`-m`/`--measure` chooses the distance:

- `raw` (the default): the number of sites at which the two sequences are certainly different, per site that can
  be compared: `l_d / (l_d + l_s)`, where `l_d` is the number of sites that are certainly different and `l_s` the
  number that are certainly the same. Missing data (`N`, gaps) is left out of both, so it adds noise at low
  coverage rather than bias. A pair with no comparable sites has no distance and is never chosen.
- `snp`: the number of sites at which the two sequences are certainly different, `l_d`. Missing data can only
  hide differences, so a target with a lot of it can come out closer than it is.
- `tn93`: [Tamura and Nei's (1993) evolutionary distance](https://academic.oup.com/mbe/article/10/3/512/1016366),
  equation (7), from the sites where both bases are known for sure (`ACGT`), with the base frequencies of the two
  sequences.

For `raw` and `snp`, an ambiguity code is the set of bases it can be (see
[Sequences](conventions.md#sequences)).

Ties are broken by completeness, a score that is higher the more of a sequence's bases are known, and then by the
order of the targets.

## Usage

The single closest target to each query:

```
gofasta closest -q query.fasta -t target.fasta -o closest.tsv
```

| query | closest | distance | SNPs |
|---|---|---|---|
| q1 | q6 | 0.000000000 |  |
| q2 | q8 | 0.016666667 | C80T\|A100G |
| q5 | q6 | 0.010526316 | T50C |

`SNPs` lists the sites at which the query and its closest target certainly differ, separated by `|`, each as the
target's base, the position (1-based, along the alignment) and the query's base: `C80T` is a `C` in the target and
a `T` in the query at position 80, written as `updown list` and `variants` write changes from the root or
reference.

The closest `n` targets:

```
gofasta closest -n 2 -q query.fasta -t target.fasta -o closest.n2.tsv
```

| query | closest |
|---|---|
| q1 | q6;q8 |
| q2 | q8;q3 |
| q5 | q6;q8 |

All the targets within a distance `d`:

```
gofasta closest -d 0.02 -q query.fasta -t target.fasta -o closest.d0.02.tsv
```

| query | closest |
|---|---|
| q1 | q6;q8;q3 |
| q2 | q8;q3 |
| q5 | q6;q8;q3 |

`closest` is a `;`-separated list of the targets, closest first. `-n` and `-d` can be combined, for the closest
`n` targets within distance `d`; `-d inf` is no limit.

With `-n` or `-d`, `--table` writes a long-form table instead, one row per query and target, with the distance
between them:

```
gofasta closest -n 2 --table -q query.fasta -t target.fasta -o closest.n2.table.tsv
```

| query | target | distance |
|---|---|---|
| q1 | q6 | 0.000000000 |
| q1 | q8 | 0.016666667 |
| q2 | q8 | 0.016666667 |
| q2 | q3 | 0.017094017 |
| q5 | q6 | 0.010526316 |
| q5 | q8 | 0.010526316 |

## Speed

Each thread takes the next target and works out its distance to every query, so more threads help even with a
single query.
