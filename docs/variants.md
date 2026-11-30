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
- a record of the `--query` alignment, by its ID: `--reference-id`. Its own row is left out of the output. If the
  alignment is read from stdin or a pipe (such as `-q <(zcat aln.fasta.gz)`), the reference must be its first
  record;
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

The reference must be in the same coordinates as the annotation: as long as the annotation's sequence. An
annotation without a sequence (a GenBank file with no `ORIGIN`, a GFF3 file with no `##FASTA`) can be used with a
reference given by `--reference` or `--reference-id`; its CDSs must then lie within the reference.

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
| `aa:S:D614G` | residue 614 of the protein S is D in the reference and G in the query |
| `aa:S:H69-` | residue 69 of S is H in the reference and is deleted in the query |
| `aa:S:214EPE` | the residues EPE are inserted immediately after residue 214 of S |

Positions are 1-based, in reference coordinates, and residues are numbered within their protein: the CDS, or the mature
or signal peptide that the codon is in (see [Proteins](#proteins)). `aa` entries need an annotation. With an annotation,
changes in a CDS are worked out codon by codon: if the query's codon codes for a different amino acid, every changed
base in it is part of the `aa` entry; if it codes for the same one, each changed base is a `nuc` entry, as is every
change outside the CDSs ([`--type`](#--type) lists the exceptions). Without an annotation, every nucleotide change is a
`nuc` entry.

Only changes that are certain are reported: an ambiguity code in the query is the set of bases it can be, so
`nuc:A101S` (S is C or G) is possible, but `nuc:A101W` (W is A or T) is not.

Gaps at the start and end of the alignment (the parts of the reference the query does not cover) are not deletions.
A query that has bases before the reference's first base or after its last (an insertion there, as a circular
genome that starts at a different point can) does cover the ends, so a deletion next to those bases is reported.

## Indel positions are as aligned

A deletion or insertion is reported where the alignment puts it: `del:` and `ins:` positions are not moved
(left-aligned, as in VCF, or normalised in any other way). In a run of repeated bases, where an indel could be
placed in several equivalent ways, the position is the one the aligner chose, so the same indel aligned differently
in two queries is reported at different positions. Inserted bases end a deletion, so deleted bases either side of
an insertion are two deletions.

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

With an annotation, `--type nuc` gives the SNPs outside the CDSs and the SNPs in a CDS whose codon still codes for
the same amino acid (see [The notation](#the-notation)). That is not every SNP: one in a codon that codes for a
different amino acid is part of the `aa` entry instead (above, `q5`'s only SNP, T50C, is part of `aa:geneA:Y14H`,
so its row is empty). Nor is it exactly the changes that leave the proteins unchanged. In detail:

- a SNP in a codon that codes for a different amino acid is part of that `aa` entry, even one that would be
  synonymous on its own; one in the codons of an in-frame indel is part of the indel's `aa` entry, so
  `--type nuc,del` leaves it out altogether;
- a SNP that is synonymous in one CDS and changes an amino acid in another (overlapping genes, or a base that a
  join reads twice) is both an `aa` and a `nuc` entry;
- a change to an ambiguity code that excludes the reference base (C to R, say) in a CDS makes a codon that can't
  be translated, so it gives no amino acid change and is a `nuc` entry (`q4`'s `nuc:C30R`);
- a change to an amino acid in a codon that only an unnamed GFF CDS covers is in no entry at all (see
  [GFF3](#gff3)).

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
`resources/` has NCBI's annotation of the SARS-CoV-2 RefSeq genome, NC_045512.2, in both formats (the GFF3 file
has no sequence, so give the reference with `--reference`), and the GenBank file of MN908947.3, the same sequence
without its mature peptides.

The genome is split into coding sequences (CDSs) and everything else. A change in a CDS is reported as an `aa`
entry for the CDS (or for the protein in it that the codon is in, see [Proteins](#proteins)) if it changes an amino
acid, and as `nuc` if it doesn't. Where CDSs overlap, a change is reported as an `aa` entry for each CDS in which it
changes the amino acid, and also as `nuc` if it is synonymous in any of them: a change that alters an amino acid
in gene A but not in an overlapping gene B is reported both as `aa:A:...` and as `nuc:...`.

## GenBank

Every `CDS` feature is a CDS. Each is reported under its `/gene`, or, if it has none, its `/locus_tag`, or else its
`/protein_id` (a CDS with none of these is an error). Its peptides are described under [Proteins](#proteins). A CDS
marked as a pseudogene (`/pseudo` or `/pseudogene`) is not protein-coding, so changes in it are reported as `nuc`
(unless another CDS covers them).

## GFF3

Feature lines whose type (column 3) is `CDS` are CDSs; lines that share an `ID` are one CDS.

A `CDS` line is reported under its `gene=`, or, if it has none, its `locus_tag=`, or else its `Name=` (in NCBI's
GFF3, the protein accession), as for GenBank, so NCBI's GenBank and GFF3 files for a genome give the same output.
A line with none of these is reported under its `protein_id=` (as in Ensembl's GFF3, whose `CDS` lines have only
`ID`, `Parent` and `protein_id`).

A CDS without any of these still counts as protein-coding, but its amino acid changes are not reported; a change
in it that leaves the amino acid unchanged is reported as `nuc`, as in any CDS. So a `CDS` line can define a
region as protein-coding while the amino acid changes are reported in its products, its
`mature_protein_region_of_CDS` lines (see [Proteins](#proteins)); a change in a base that only the unnamed line
covers (the stop codon of a polyprotein whose products do not include it, for example) is then reported only if
it leaves the amino acid unchanged.

A `CDS` line marked as a pseudogene (`pseudo=true`, as in NCBI's files) is not protein-coding, as in GenBank.

The `CDS` and protein lines must all be on one sequence (column 1), and on the one in the `##sequence-region` line
if the file has one: gofasta annotates one reference, so a file that describes several sequences is an error.

# Proteins

A CDS's product can be cut into smaller proteins: the mature peptides of a polyprotein (the nsps of SARS-CoV-2,
the protease, reverse transcriptase and integrase of HIV-1), a signal peptide, or a precursor that is cut again.
Annotations describe them as features of their own:

| GenBank | GFF3 |
|---|---|
| `mat_peptide` | `mature_protein_region_of_CDS` |
| `sig_peptide` | `signal_peptide_region_of_CDS` |
| `proprotein` | `propeptide_region_of_CDS` |

A peptide belongs to every CDS it lies in, in frame (its bases a run of the CDS's, starting at the first base of a
codon), so GFF3's `Parent=` is not needed: HIV-1's Gag peptides belong to both gag and gag-pol.

## The level: `--protein-level`

By default (`--protein-level lowest`), each amino acid change is reported under the smallest protein that contains
its codon, numbered from that protein's first residue, and under the CDS where no peptide covers the codon (often
only its stop codon). Signal peptides and precursors count as proteins: a change in HIV-1 env's signal peptide is
reported under the signal peptide, and one in gp120 under gp120. (Influenza HA's signal peptide, in NCBI's
annotation, has no product or protein ID, so it is reported under the CDS's name, HA, numbered as in the CDS, which
it starts at; HA1 and HA2 under their own names.) A precursor is only used for codons that none of the proteins it
is cut into covers. Where two proteins overlap without one containing the other (alternative products of a cleavage
or a frameshift), a change in a codon that both contain is reported under both.

The examples in this section use `ref_peptides.gb`, the annotation of the first example with geneA cut into two
peptides, pepA1 (codons 1-7) and pepA2 (codons 8-16):

```
gofasta variants -q msa.fasta --reference-id ref -a ref_peptides.gb
```

| query | mutations |
|---|---|
| q1 | nuc:G5A\|aa:pepA1:I2V |
| q2 | aa:geneB:R10H\|nuc:A100G |
| q3 | aa:pepA1:E4V\|del:21:3\|aa:pepA1:I5- |
| q4 | nuc:C30R |
| q5 | aa:pepA2:Y7H |
| q6 | nuc:G5A\|aa:pepA1:I2V |
| q7 | aa:pepA1:I2V\|nuc:T40C\|nuc:C115T |
| q8 |  |

`q5`'s change is at codon 14 of geneA, which is residue 7 of pepA2. `--protein-level cds` reports every change
under its CDS, numbered from the CDS's first codon:

```
gofasta variants -q msa.fasta --reference-id ref -a ref_peptides.gb --protein-level cds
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

A GFF3 `CDS` with no name (see [GFF3](#gff3)) isn't reported at either level, but at the lowest its changes are
reported under its named peptides, if it has any. So with a file that names only the peptides of a polyprotein,
`--protein-level cds` reports none of its amino acid changes, and says so with a warning.

The changes from one in-frame indel are worked out in the CDS and then reported under the proteins they fall in, so
an indel at a cleavage site (between two peptides) gives changes in both. With `--group-aa`, an indel's changes are
one entry under each protein they fall in, with that protein's residues: a deletion of the last two residues of one
peptide and the first two of the next gives, for example, `aa:pepA:FS3--|del:7:12|aa:pepB1:RG1--`. A part with a
single changed residue is written as without the flag.

## Names: `--protein-names`

By default (`--protein-names annotation`), proteins are named as the annotation names them: a CDS by its gene (see
[GenBank](#genbank) and [GFF3](#gff3)), and a peptide by its product (`/product`, GFF3 `product=`), which can
contain spaces (`aa:RNA-dependent RNA polymerase:P323L`, `aa:reverse transcriptase p51 subunit:K103N`), else its
protein ID, else (GFF3 only) its `Name=`, else its CDS's name. With `--protein-names id`, every protein is named by
its protein ID (`/protein_id`, GFF3 `protein_id=`), else its product:

```
gofasta variants -q msa.fasta --reference-id ref -a ref_peptides.gb --protein-names id
```

| query | mutations |
|---|---|
| q1 | nuc:G5A\|aa:REF_P1.1:I2V |
| q2 | aa:geneB:R10H\|nuc:A100G |
| q3 | aa:REF_P1.1:E4V\|del:21:3\|aa:REF_P1.1:I5- |
| q4 | nuc:C30R |
| q5 | aa:REF_P2.1:Y7H |
| q6 | nuc:G5A\|aa:REF_P1.1:I2V |
| q7 | aa:REF_P1.1:I2V\|nuc:T40C\|nuc:C115T |
| q8 |  |

Peptides at the same positions are one: NCBI's SARS-CoV-2 annotation (NC_045512.2) lists nsp1 to nsp10 under
both polyproteins, with different protein IDs, and their changes are reported once, under the first.

A peptide that does not lie in frame within a CDS is skipped, with a warning (NCBI's annotations have none; one
made by hand needs a `CDS` line around its peptides).

## Proteins that share a name

Several proteins can have the same name: the products of one gene that start at different codons (the large,
middle and small envelope proteins of hepatitis B virus are all `S`), or copies of a gene in the two copies of a
repeat (herpes simplex virus 1, mpox).

Proteins that share a name but start at different positions number their residues from different codons, so
they are reported under their protein accessions instead (the GenBank `/protein_id`; in GFF3, `protein_id=`, or
else `Name=`), and a line on stderr says so:

```
gofasta variants: info: proteins named "S" start at different positions, so their changes are reported under their protein IDs: YP_009173869.1, YP_009173870.1, YP_009173871.1
```

If they don't all have different accessions, they keep the name, with a warning.

Proteins that share a name and start at the same codon number their residues alike (ORF1a and ORF1ab of
SARS-CoV-2, both `ORF1ab` in some GenBank files), so they keep the name, and a change that both give is reported
once.

# Your own annotation

To report changes under proteins of your choosing, with names of your choosing, write a GFF3 file in which each
protein is a `CDS` line, named by its `Name=`:

- a protein in several parts (across a frameshift, or spliced) is several `CDS` lines with the same `ID`;
- leave out what you don't want reported: only `CDS` lines are proteins of their own, and a peptide line is only
  used inside one (see [Proteins](#proteins));
- to have bases count as protein-coding without reporting their amino acid changes, give them a `CDS` line with
  no name (no `Name=`, `gene=` or `locus_tag=`): a change in a base that only such a line covers is reported only
  if it leaves the amino acid unchanged, as `nuc:`, as in any CDS. This keeps a polyprotein's bases coding while
  only its mature proteins are reported;
- add the reference sequence in a `##FASTA` section so that `--reference` is not needed.

Such a file is read like any other annotation: changes are reported at the lowest level it describes, which, if it
has only `CDS` lines, is those lines. Each protein is numbered from its own first codon, so a protein can start
anywhere, not only where the annotation you started from has a CDS. `resources/` has two examples for SARS-CoV-2,
written from NCBI's NC_045512.2:

- `NC_045512.2_ORF1a_ORF1b.gff3` has ORF1ab as ORF1a and ORF1b, ORF1b numbered from the ribosomal slip site, as in
  Nextclade's SARS-CoV-2 dataset: nsp12's P323L is `aa:ORF1b:P314L` (and `aa:ORF1ab:P4715L` with NCBI's annotation
  at `--protein-level cds`);
- `NC_045512.2_nsps.gff3` has ORF1ab as its mature proteins, each a `CDS` line named nsp1 to nsp16, with nsp12 in
  two lines across the slip site: P323L is `aa:nsp12:P323L`. It has the same proteins that NCBI's annotation is
  reported under by default, under short names instead of NCBI's products (`RNA-dependent RNA polymerase`).

Bases that no `CDS` line covers, named or not, are not coding, so changes there are reported as `nuc:`.
`NC_045512.2_nsps.gff3` gives the two polyproteins, pp1ab and pp1a, `CDS` lines with no name, so that their stop
codons, which no nsp covers, are coding: a change from TAA to TGA there is `nuc:A21554G`, as with NCBI's
annotation, and one to an amino acid is not reported.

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
genome of 3182 bases, as GFF3 writes it), read on from the first base, or as lines that run to the end of the
sequence and on from its start (`2309..3182` and `1..1625`, in either order).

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

A GFF3 annotation has no translation, so the reference sequence itself is translated, with the CDS's genetic code
from `transl_table=` (as NCBI's GFF3 gives it on each `CDS` line; the standard code if it has none). So the two
formats can differ where a GenBank `/translation` differs from the reference, as at HXB2's nef codon 124, and at
alternative start codons, which are read as M only from GenBank.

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
and the 6-base deletion at 21765 in Alpha is `del:21765:6|aa:S:HV69--` instead of `aa:S:H69-|aa:S:V70-`. A single
changed residue, and an insertion with no changed residue next to it, are written as without the flag.

With `--aggregate`, each grouped entry is counted as one mutation.
