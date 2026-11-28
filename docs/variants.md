# Mutations in an alignment

## `gofasta variants`

`gofasta variants` lists the mutations in each sequence of a multiple sequence alignment in fasta format, relative
to a reference. `gofasta sam variants` does the same for pairwise alignments in SAM format (such as minimap2's),
and keeps insertions, which a multiple sequence alignment made by `sam toMultiAlign` does not have.

They are designed for describing large numbers of genomes by their mutations, e.g. for tracking the
lineage-defining or drug-resistance mutations in a surveillance dataset.

Without an annotation, they report nucleotide changes, deletions and insertions. Given an annotation of the
reference (GenBank or GFF3), they also report amino acid changes.

See also [the conventions shared by every command](conventions.md).

```
gofasta variants -q aligned.fasta -r ref.fasta -a ref.gb -o variants.tsv
```

| query | mutations |
|---|---|
| q1 | nuc:G5A\|aa:geneA:I2V |
| q2 | aa:geneB:R10H\|nuc:A100G |
| q3 | aa:geneA:E4V\|del:21:3\|aa:geneA:I5- |
| q4 | nuc:C30R |
| q5 | aa:geneA:Y14H |
| q6 | nuc:G5A\|aa:geneA:I2V |
| q7 | aa:geneA:I2V\|nuc:T40C\|nuc:C115T |
| q8 |  |

One row per query: its name, then its mutations, separated by `|` (see [The notation](#the-notation)).

The reference is one of:

- a fasta file of its own, the same width as the `--query` alignment (aligned to the same thing): `--reference`;
- a record of the `--query` alignment, by its ID: `--reference-id`. If the alignment is read from stdin, the
  reference must be its first record. The reference's own row is then left out of the output;
- without either, the sequence in the annotation file, in which case the alignment must be in the annotation's
  coordinates.

Without an annotation, `--reference` or `--reference-id` is required:

```
gofasta variants -q msa.fasta --reference-id ref -o variants.tsv
```

| query | mutations |
|---|---|
| q1 | nuc:G5A\|nuc:A14G |
| q2 | nuc:C80T\|nuc:A100G |
| q3 | del:21:3 |
| q4 | nuc:C30R |
| q5 | nuc:T50C |
| q6 | nuc:G5A\|nuc:A14G |
| q7 | nuc:A14G\|nuc:T40C\|nuc:C115T |
| q8 |  |

The reference must be in the same coordinates as the annotation: as long as the annotation's sequence.

# Mutations in a SAM file

## `gofasta sam variants`

```
gofasta sam variants -s aln.sam -r ref.fasta -a ref.gb -o variants.tsv
```

| query | mutations |
|---|---|
| s1 | aa:geneA:I2V\|aa:geneB:M8I |
| s2 | del:31:3\|aa:geneA:V8-\|ins:73:2 |
| s3 | nuc:A60G\|nuc:A100G |
| s4 | aa:geneB:L5P |
| s7 | nuc:T40C |
| s8 | aa:geneA:T12N\|aa:geneA:12A\|ins:44:3 |

`--reference` is the fasta file that was used to make the SAM alignment. It can be left out if the annotation
contains the reference's sequence, but is required without an annotation. Straight from minimap2:

```
minimap2 -a -x asm20 --score-N=0 reference.fasta genomes.fasta | gofasta sam variants -r reference.fasta -a reference.gb
```

With the same alignment and annotation, `variants` and `sam variants` give the same output. A query's primary and
supplementary records are combined as for the other `sam` commands (see [Several records for one
query](sam.md#several-records-for-one-query)).

# The notation

Each mutation is one of:

| Entry | Meaning |
|---|---|
| `nuc:C3037T` | the base at position 3037 is C in the reference and T in the query |
| `del:11288:9` | a 9-base deletion whose first missing base is at position 11288 |
| `ins:2028:3` | a 3-base insertion immediately after position 2028 |
| `aa:S:D614G` | residue 614 of the CDS S is D in the reference and G in the query |
| `aa:S:H69-` | residue 69 of S is H in the reference and is deleted in the query |
| `aa:S:214EPE` | the residues EPE are inserted immediately after residue 214 of S |

Positions are 1-based, in reference coordinates, and residues are numbered within their CDS. `aa` entries need an
annotation. With one, `nuc` is a change that is not part of an amino acid change: in intergenic sequence, or
synonymous in a CDS (see [Annotations](#annotations)).

Only changes that are certain are reported: an ambiguity code in the query is the set of bases it can be, so
`nuc:A101S` (S is C or G) is possible, but `nuc:A101W` (W is A or T) is not.

Gaps at the start and end of the alignment (the parts of the reference the query does not cover) are not deletions.
A query that has bases before the reference's first base or after its last (an insertion there, as a circular
genome that starts at a different point can) does cover the ends, so a deletion next to those bases is reported.

## Indel positions are as aligned

A deletion or insertion is reported where the alignment puts it: `del:` and `ins:` positions are not moved
(left-aligned, as in VCF, or normalised in any other way). In a run of repeated bases, where an indel could be
placed in several equivalent ways, the position is the one the aligner chose, so the same indel aligned differently
in two queries is reported at different positions.

Amino acid changes from in-frame indels are different: they are placed as far towards the C-terminus as possible
(see [In-frame insertions and deletions](#in-frame-insertions-and-deletions)).

# Choosing what is reported

The examples in this section use `msa.fasta`, the alignment of the first example with the reference as its first
record (`--reference-id ref`).

## `--start` and `--end`

`--start` and `--end` (1-based, in reference coordinates, inclusive; either works alone) report only the mutations
with a reference base in that range: for an amino acid change, a base of its codon; for a deletion, a deleted base;
for an insertion, the base it follows.

```
gofasta variants -q msa.fasta --reference-id ref -a ref.gb --start 10 --end 90
```

| query | mutations |
|---|---|
| q1 | aa:geneA:I2V |
| q2 | aa:geneB:R10H |
| q3 | aa:geneA:E4V\|del:21:3\|aa:geneA:I5- |
| q4 | nuc:C30R |
| q5 | aa:geneA:Y14H |
| q6 | aa:geneA:I2V |
| q7 | aa:geneA:I2V\|nuc:T40C |
| q8 |  |

## `--type`

`--type` reports only some kinds of entry: any of `aa`, `nuc`, `ins` and `del`, comma-separated (`--type aa,del`)
or with the flag repeated.

```
gofasta variants -q msa.fasta --reference-id ref -a ref.gb --type nuc,del
```

| query | mutations |
|---|---|
| q1 | nuc:G5A |
| q2 | nuc:A100G |
| q3 | del:21:3 |
| q4 | nuc:C30R |
| q5 |  |
| q6 | nuc:G5A |
| q7 | nuc:T40C\|nuc:C115T |
| q8 |  |

It selects whole entries, not the changes behind them. Every query that is not skipped still gets a row, empty if
none of its entries is selected. `aa` needs an annotation, and `ins` can only report insertions where the reference
has gap columns in the alignment, so not in the output of `sam toMultiAlign` (a warning says so).

With an annotation, a SNP can be an `aa` entry, a `nuc` entry or both, so `--type nuc` is neither "every SNP" nor
"every change that leaves the protein unchanged" (above, `q5`'s only SNP, T50C, is part of `aa:geneA:Y14H`):

- a SNP that changes an amino acid is part of that `aa` entry; one in the codons of an in-frame indel is part of
  the indel's `aa` entry, so `--type nuc,del` leaves it out altogether;
- a SNP that is synonymous in one CDS and changes an amino acid in another (overlapping genes, or a base that a
  join reads twice) is both an `aa` and a `nuc` entry;
- a change to an ambiguity code that excludes the reference base (C to R, say) in a CDS makes a codon that can't
  be translated, so it gives no amino acid change and is a `nuc` entry (`q4`'s `nuc:C30R`);
- a change in bases that only an unnamed GFF CDS covers is in no entry at all (see [GFF3](#gff3)).

To have every SNP as an entry of its own, run without an annotation.

## `--append-nuc`

`--append-nuc` writes, in parentheses after each amino acid change, the nucleotide changes behind it:

```
gofasta variants -q msa.fasta --reference-id ref -a ref.gb --append-nuc
```

| query | mutations |
|---|---|
| q1 | nuc:G5A\|aa:geneA:I2V(nuc:A14G) |
| q2 | aa:geneB:R10H(nuc:C80T)\|nuc:A100G |
| q3 | aa:geneA:E4V(del:21:3)\|del:21:3\|aa:geneA:I5-(del:21:3) |
| q4 | nuc:C30R |
| q5 | aa:geneA:Y14H(nuc:T50C) |
| q6 | nuc:G5A\|aa:geneA:I2V(nuc:A14G) |
| q7 | aa:geneA:I2V(nuc:A14G)\|nuc:T40C\|nuc:C115T |
| q8 |  |

## `--group-aa`

`--group-aa` writes the amino acid changes from one indel as one entry (see [In-frame insertions and
deletions](#in-frame-insertions-and-deletions)); here with `--append-nuc` too:

```
gofasta variants -q msa.fasta --reference-id ref -a ref.gb --group-aa --append-nuc
```

| query | mutations |
|---|---|
| q1 | nuc:G5A\|aa:geneA:I2V(nuc:A14G) |
| q2 | aa:geneB:R10H(nuc:C80T)\|nuc:A100G |
| q3 | aa:geneA:EI4V-(del:21:3)\|del:21:3 |
| q4 | nuc:C30R |
| q5 | aa:geneA:Y14H(nuc:T50C) |
| q6 | nuc:G5A\|aa:geneA:I2V(nuc:A14G) |
| q7 | aa:geneA:I2V(nuc:A14G)\|nuc:T40C\|nuc:C115T |
| q8 |  |

## `--aggregate`

`--aggregate` writes, instead of a row per query, each mutation and the proportion of the queries that have it:

```
gofasta variants -q msa.fasta --reference-id ref -a ref.gb --aggregate
```

| mutation | frequency |
|---|---|
| nuc:G5A | 0.250000000 |
| aa:geneA:I2V | 0.375000000 |
| aa:geneA:E4V | 0.125000000 |
| del:21:3 | 0.125000000 |
| aa:geneA:I5- | 0.125000000 |
| nuc:C30R | 0.125000000 |
| nuc:T40C | 0.125000000 |
| aa:geneA:Y14H | 0.125000000 |
| aa:geneB:R10H | 0.125000000 |
| nuc:A100G | 0.125000000 |
| nuc:C115T | 0.125000000 |

`--threshold` leaves out those below a frequency:

```
gofasta variants -q msa.fasta --reference-id ref -a ref.gb --aggregate --threshold 0.2 --append-nuc
```

| mutation | frequency |
|---|---|
| nuc:G5A | 0.250000000 |
| aa:geneA:I2V(nuc:A14G) | 0.375000000 |

## Finding the queries with a mutation

The table is easy to search with standard tools, e.g. the queries with `aa:geneA:I2V`:

```
gofasta variants -q msa.fasta --reference-id ref -a ref.gb | grep "aa:geneA:I2V" | cut -f1
```

```
q1
q6
q7
```

# Annotations

The annotation is given with `--annotation`, which takes its format from the file name's suffix (`.gb`, `.gbk` or
`.gbff` for [GenBank](https://www.ncbi.nlm.nih.gov/Sitemap/samplerecord.html), `.gff` or `.gff3` for
[GFF3](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md), optionally followed by `.gz`),
or with `--genbank` or `--gff`, which state the format whatever the file is called (and can read it from stdin).
Examples of both for SARS-CoV-2 are in `resources/`.

The genome is split into coding sequences (CDSs) and everything else. A change in a CDS is reported as an `aa`
entry for the CDS if it changes an amino acid, and as `nuc` if it doesn't. Where CDSs overlap, a change is reported
as an `aa` entry for each CDS in which it changes the amino acid, and also as `nuc` if it is synonymous in any of
them: a change that alters an amino acid in gene A but not in an overlapping gene B is reported both as `aa:A:...`
and as `nuc:...`.

## GenBank

Every `CDS` feature is a CDS. Each is reported under its `/gene`, or, if it has none, its `/locus_tag`, or else its
`/protein_id` (a CDS with none of these is an error). A CDS marked as a pseudogene (`/pseudo` or `/pseudogene`) is
not protein-coding, so changes in it are reported as `nuc` (unless another CDS covers them).

## GFF3

Feature lines whose type (column 3) is `CDS` or `mature_protein_region_of_CDS` are CDSs; lines that share an `ID`
are one CDS.

A `CDS` line is reported under its `gene=`, or, if it has none, its `locus_tag=`, or else its `Name=` (in NCBI's
GFF3, the protein accession), as for GenBank, so NCBI's GenBank and GFF3 files for a genome give the same output. A
`mature_protein_region_of_CDS` line is reported under its `Name=` only (NCBI's have none).

A CDS without any of these still counts as protein-coding, but its changes are not reported, neither as `aa` nor
as `nuc`. So a `CDS` line can define a region as protein-coding (orf1ab in SARS-CoV-2, say) while the amino acid
changes are reported in its products, the `mature_protein_region_of_CDS` lines with `Name=` attributes ([see the
example](../resources/sarscov2-reduced.gff)); a change in a base that only the unnamed line covers (the stop codon
of a polyprotein whose named products do not include it, for example) is then not reported at all.

A `CDS` line marked as a pseudogene (`pseudo=true`, as in NCBI's files) is not protein-coding, as in GenBank.

## CDSs that share a name

Several CDSs can have the same name: the products of one gene that start at different codons (the large, middle
and small envelope proteins of hepatitis B virus are all `S`), or copies of a gene in the two copies of a repeat
(herpes simplex virus 1, mpox).

CDSs that share a name but start at different positions number their residues from different codons, so they are
reported under their protein accessions instead (the GenBank `/protein_id`; in GFF3, `protein_id=`, or else
`Name=`), and a line on stderr says so:

```
gofasta variants: info: CDSs named "S" start at different positions, so their changes are reported under their protein IDs: YP_009173869.1, YP_009173870.1, YP_009173871.1
```

If they don't all have different accessions, they keep the name, with a warning.

CDSs that share a name and start at the same codon number their residues alike (ORF1a and ORF1ab of SARS-CoV-2,
both `ORF1ab` in some GenBank files), so they keep the name, and a change that both give is reported once.

# How coding sequences are read

**Reading frame.** The reading frame of a CDS is given by the phase (column 8) of its 5'-most line in a GFF3 file
(the line with the highest coordinates for a CDS on the minus strand, whatever the order of its lines), or by its
`/codon_start` in a GenBank file: translation starts that many bases (phase), or one fewer (`/codon_start`), from
its 5' end. A CDS that starts with a partial codon in this way may also end with one, which is ignored. Changes in
the bases of these partial codons are reported as `nuc`.

**Partial CDSs.** A CDS can be marked as partial, its start or end not included in the annotation: with `<` or `>`
in a GenBank location, or `start_range` or `end_range` in a GFF3 file (as NCBI writes them). One that is partial at
its 3' end may end with an incomplete codon, which is ignored. One that is partial at its 5' end has no start
codon, so its first codon is treated like any other, and its residues are numbered from its first complete codon
(the first residue of its `/translation`), not from the start of the full protein, which the annotation does not
give.

A CDS that starts with a complete codon but is not a whole number of codons long (such as an RNA-edited CDS written
as a plain range, without the inserted bases) is skipped, with a warning, and changes in it are reported as if it
were not annotated (also with `--strict`, which applies to the records of the input, not to the annotation).

**CDSs in several parts.** A CDS may be in several parts (`join(...)` in a GenBank file, several `CDS` lines with
the same `ID` in a GFF3 file). On a circular genome, a CDS can cross the origin: in a GenBank file as a join such
as `join(2309..3182,1..1625)`, and in a GFF3 file (whose sequence is marked circular, by a feature such as NCBI's
`region` line with `Is_circular=true`) as a line whose end is past the end of the sequence (`2309..4807` on a
genome of 3182 bases, as GFF3 writes it), read on from the first base.

Its codons are read along the parts in order, so a codon can be split across a splice junction (as in HIV-1 tat and
rev, or influenza M2 and NEP), and a base can be read twice (a -1 ribosomal frameshift, as in SARS-CoV-2 ORF1ab or
HIV-1 gag-pol) or skipped (a +1 frameshift, as in influenza PA-X). A change in a skipped base or an intron is
reported as `nuc`, and an insertion between two parts of a CDS is not part of it (it is reported only as `ins`),
nor is a deletion that runs from one of its parts into an intron or a skipped base.

**Translation.** With a GenBank annotation, each CDS is translated with its genetic code, `/transl_table` (the
standard code if it has none; in table 4, used by *Mycoplasma*, for example, TGA is W rather than a stop), and the
query's amino acids are compared with the CDS's `/translation`, even where that differs from a translation of the
reference sequence.

For example, the HIV-1 HXB2 reference (NC_001802.1) has a stop codon at residue 124 of nef, where its
`/translation` has W, so a query with HXB2's codon there is reported as `aa:nef:W124*` and one with a W codon is
not.

The exception is the first codon of a CDS that, in the reference, starts with an alternative start codon read as M
in `/translation` (such as GTG or TTG in a bacterial genome, `/transl_table=11`): there, a query codon that is a
start codon of the CDS's genetic code is read as M too, so a kept GTG start is not a change, and one that is not a
start codon is reported (`M1V`, say). A CDS that starts with ATG is translated as usual, so a lost ATG start is
reported (`M1L` for TTG).

A GFF3 annotation has no translation and no genetic code, so the reference sequence itself is translated, with the
standard code; the two can differ at such codons, and wherever a CDS's genetic code is not the standard one.

**Unknown residues.** A reference residue that is unknown (X in `/translation`, or a reference codon with an
ambiguity code or `N`, which GFF3 translates as X) gives no amino acid change, whatever the query has there, and
neither does an unknown query residue. A certainly different base there is reported as `nuc`, and a deleted unknown
residue is still reported.

# In-frame insertions and deletions

In-frame insertions and deletions in a CDS are also described at the amino acid level, residue by residue, in the
coordinates of the reference protein: a deleted residue is written with `-`, inserted residues after the number of
the residue they follow, and a residue changed next to an indel as a substitution. For example, the 6-base deletion
at 22029 in the S gene of the SARS-CoV-2 Delta variant is `aa:S:E156G|del:22029:6|aa:S:F157-|aa:S:R158-`.

The amino acid changes are worked out from the codons that the indel touches, as aligned, so they follow the
alignment; an indel in a run of repeated residues is placed as far towards the C-terminus as possible.

A change in the bases of those codons is part of the amino acid change rather than a separate `nuc` entry, and
`--append-nuc` lists the nucleotide indel (and any such changes) in the parentheses. Nothing after a stop codon is
reported (an insertion that brings in a stop gives, for example, `aa:N:Y87*`).

Indels that shift the reading frame are taken together with the indels after them, as long as each starts within 3
codons of the last, until the frame is restored: the codons from the first to the last are then described together,
in the same way (for example, a 1-base deletion and a 2-base deletion in the codons `CAG CCT` of residues 271 and
272 leave `AGC`: `Q271S` and `P272-`). Whether an indel shifts the reading frame of a CDS depends on its bases in
that CDS: a deletion of 12 bases of which 2 are in an exon shifts the frame.

An indel is reported only as `ins` or `del` if it shifts the reading frame and the frame is not restored within
that distance, comes after one that does, runs past the end of the CDS or from one of its parts into an intron
(removing the splice site) or into a base that a frameshift skips, touches the CDS's start or stop codon, or
touches missing data (`N`, or the uncovered ends of an alignment). Changes of single bases are still reported codon
by codon, also after a frameshifting indel.

With `--group-aa`, the amino acid changes from one indel (or from indels taken together) are written as one entry:
the reference residues from the first changed one to the last, the number of the first, and the query's residues
over them, with `-` for each deleted residue and any inserted residues at the end. A residue that is unchanged
between two changed ones is included, and repeated. For example, Delta's deletion is `aa:S:EFR156G--|del:22029:6`,
and the 6-base deletion at 21765 in Alpha is `aa:S:HV69--|del:21765:6` instead of `aa:S:H69-|aa:S:V70-`. A single
changed residue, and an insertion with no changed residue next to it, are written as without the flag.

With `--aggregate`, each grouped entry is counted as one mutation.
