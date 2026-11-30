#!/usr/bin/env python3
"""Write small synthetic fixtures for gofasta's end-to-end command tests into the directory given.

query.csv and target.csv are not written here: they are the output of `gofasta updown list -r ref.fasta`
for query.fasta and target.fasta,
target_bad.csv is target.csv with two malformed lines added by hand, and target_badfields.csv is target.csv
with lines of too few and too many fields added by hand (the last one cut off).

Reference: 120 bp; geneA on the forward strand (11..61), geneB on the reverse strand (complement(70..108)).
"""
import gzip
import os
import random
import sys

from Bio.Seq import Seq

random.seed(20261112)
out = sys.argv[1]
os.makedirs(out, exist_ok=True)

STOPS = {"TAA", "TAG", "TGA"}
CODONS = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in STOPS]


def rand_nt(n):
    return "".join(random.choice("ACGT") for _ in range(n))


def orf(ncodons):
    return "ATG" + "".join(random.choice(CODONS) for _ in range(ncodons - 2)) + "TAA"


# layout (1-based): 1..10 intergenic, 11..61 geneA (17 codons), 62..69 intergenic,
# 70..108 geneB reverse (13 codons), 109..120 intergenic
geneA = orf(17)
geneB_rc = str(Seq(orf(13)).reverse_complement())
ref = rand_nt(10) + geneA + rand_nt(8) + geneB_rc + rand_nt(12)
assert len(ref) == 120
protA = str(Seq(geneA).translate())
protB = str(Seq(geneB_rc).reverse_complement().translate())
assert protA.endswith("*") and protB.endswith("*") and "*" not in protA[:-1] + protB[:-1]


def write(name, text):
    with open(os.path.join(out, name), "w") as fh:
        fh.write(text)


def fasta(records, wrap=None):
    lines = []
    for name, seq in records:
        lines.append(">" + name)
        if wrap:
            lines.extend(seq[i:i + wrap] for i in range(0, len(seq), wrap))
        else:
            lines.append(seq)
    return "\n".join(lines) + "\n"


def sub(seq, pos, base):
    """1-based substitution"""
    return seq[:pos - 1] + base + seq[pos:]


def other(base):
    return {"A": "G", "G": "A", "C": "T", "T": "C"}[base]


write("ref.fasta", fasta([("ref", ref)]))
write("ref_short.fasta", fasta([("ref_short", ref[:100])]))  # every alignment record is longer than this

# annotation
def genbank(extra=(), seq=None):
    lines = ["LOCUS       ref                      120 bp    RNA     linear   VRL 12-NOV-2026",
             "FEATURES             Location/Qualifiers",
             "     CDS             11..61",
             '                     /gene="geneA"',
             "                     /codon_start=1",
             '                     /translation="%s"' % protA[:-1],
             "     CDS             complement(70..108)",
             '                     /gene="geneB"',
             "                     /codon_start=1",
             '                     /translation="%s"' % protB[:-1]] + list(extra) + ["ORIGIN"]
    low = (seq or ref).lower()
    for i in range(0, len(low), 60):
        chunk = low[i:i + 60]
        lines.append("%9d %s" % (i + 1, " ".join(chunk[j:j + 10] for j in range(0, len(chunk), 10))))
    lines.append("//")
    return "\n".join(lines) + "\n"


write("ref.gb", genbank())
# ref.gb without its sequence (no ORIGIN section), for use with a reference given separately
gb_text = genbank()
write("ref_noorigin.gb", gb_text[:gb_text.index("ORIGIN")] + "//\n")
write("ref_tworecords.gb", genbank() + genbank())
write("ref_locustag.gb", genbank().replace('/gene="geneB"', '/locus_tag="REF_002"'))  # reported under its /locus_tag
# both CDSs named geneA, starting at different positions: reported under their /protein_id
write("ref_samename.gb", genbank().replace('/gene="geneA"', '/gene="geneA"\n                     /protein_id="REF_A.1"')
      .replace('/gene="geneB"', '/gene="geneA"\n                     /protein_id="REF_B.1"'))
write("ref.gff", "\n".join([
    "##gff-version 3",
    "##sequence-region ref 1 120",
    "ref\tsynthetic\tgene\t11\t61\t.\t+\t.\tID=gene-A;Name=geneA",
    "ref\tsynthetic\tCDS\t11\t61\t.\t+\t0\tID=cds-A;Parent=gene-A;Name=geneA",
    "ref\tsynthetic\tCDS\t70\t108\t.\t-\t0\tID=cds-B;Name=geneB",
]) + "\n")

# geneA cut into two peptides, codons 1-7 and 8-16 (its stop codon in neither): changes are reported under them
write("ref_peptides.gb", genbank([
    "     mat_peptide     11..31",
    '                     /gene="geneA"',
    '                     /product="pepA1"',
    '                     /protein_id="REF_P1.1"',
    "     mat_peptide     32..58",
    '                     /gene="geneA"',
    '                     /product="pepA2"',
    '                     /protein_id="REF_P2.1"',
]).replace('/gene="geneA"\n                     /codon_start', '/gene="geneA"\n                     /protein_id="REF_A.1"\n                     /codon_start', 1))
write("ref_peptides.gff", "\n".join([
    "##gff-version 3",
    "##sequence-region ref 1 120",
    "ref\tsynthetic\tCDS\t11\t61\t.\t+\t0\tID=cds-A;gene=geneA;Name=REF_A.1;protein_id=REF_A.1",
    "ref\tsynthetic\tmature_protein_region_of_CDS\t11\t31\t.\t+\t.\tID=p1;Parent=cds-A;product=pepA1;protein_id=REF_P1.1",
    "ref\tsynthetic\tmature_protein_region_of_CDS\t32\t58\t.\t+\t.\tID=p2;Parent=cds-A;product=pepA2;protein_id=REF_P2.1",
    "ref\tsynthetic\tCDS\t70\t108\t.\t-\t0\tID=cds-B;Name=geneB",
]) + "\n")

# a third CDS that is not a whole number of codons (50 bases, like an RNA-edited CDS written as a plain
# range), overlapping geneA: it is skipped with a note, and the output is as without it
write("ref_editing.gb", genbank([
    "     CDS             11..60",
    '                     /gene="geneC"',
    '                     /exception="RNA editing"',
    "                     /codon_start=1",
    '                     /translation="%s"' % protA[:17],
]))
write("ref_editing.gff", "\n".join([
    "##gff-version 3",
    "##sequence-region ref 1 120",
    "ref\tsynthetic\tCDS\t11\t61\t.\t+\t0\tID=cds-A;Name=geneA",
    "ref\tsynthetic\tCDS\t11\t60\t.\t+\t0\tID=cds-C;Name=geneC",
    "ref\tsynthetic\tCDS\t70\t108\t.\t-\t0\tID=cds-B;Name=geneB",
]) + "\n")

# queries in reference coordinates (aligned, no insertions)
q = {}
q["q1"] = sub(sub(ref, 5, other(ref[4])), 14, other(ref[13]))            # intergenic SNP + SNP in geneA codon 2
q["q2"] = sub(sub(ref, 80, other(ref[79])), 100, other(ref[99]))         # two SNPs in geneB
q["q3"] = ref[:20] + "---" + ref[23:]                                     # in-frame deletion in geneA
q["q4"] = sub(sub(ref, 30, "R"), 31, "N")                                # ambiguity codes
q["q5"] = "N" * 15 + sub(ref, 50, other(ref[49]))[15:110] + "-" * 10      # missing ends
q["q6"] = q["q1"]                                                         # identical to q1
q["q7"] = sub(sub(sub(ref, 14, other(ref[13])), 40, other(ref[39])), 115, other(ref[114]))
q["q8"] = ref
msa = [("ref", ref)] + [(k, q[k]) for k in sorted(q)]
write("msa.fasta", fasta(msa))
write("aligned.fasta", fasta(msa[1:]))  # msa.fasta without the reference, for a separate --reference/--root
write("query.fasta", fasta([(k, q[k]) for k in ("q1", "q2", "q5")]))
write("target.fasta", fasta([(k, q[k]) for k in ("q3", "q4", "q6", "q7", "q8")], wrap=50))
write("target.FNA", fasta([(k, q[k]) for k in ("q3", "q4", "q6", "q7", "q8")], wrap=50))

# an msa where the reference has a gap column (an insertion in some queries)
ins_ref = ref[:44] + "---" + ref[44:]
ins_q1 = ref[:44] + "AAA" + ref[44:]
ins_q2 = sub(ref, 90, other(ref[89]))[:44] + "---" + sub(ref, 90, other(ref[89]))[44:]
write("msa_ins.fasta", fasta([("ref", ins_ref), ("i1", ins_q1), ("i2", ins_q2)]))

# the genome rotated by 30 bases, as a circular one whose geneA crosses the origin: geneA is 101..151 in the
# gff (its end past the sequence's, as GFF3 writes it) and join(101..120,1..31) in the genbank file, geneB
# complement(40..78); the two give the same output
rot = 30
circ = genbank(seq=ref[rot:] + ref[:rot]).replace("11..61", "join(101..120,1..31)").replace(
    "complement(70..108)", "complement(40..78)").replace("linear  ", "circular")
write("ref_circular.gb", circ)
write("ref_circular.gff", "\n".join([
    "##gff-version 3",
    "##sequence-region ref 1 120",
    "ref\tsynthetic\tregion\t1\t120\t.\t+\t.\tID=ref:1..120;Is_circular=true",
    "ref\tsynthetic\tCDS\t101\t151\t.\t+\t0\tID=cds-A;Name=geneA",
    "ref\tsynthetic\tCDS\t40\t78\t.\t-\t0\tID=cds-B;Name=geneB",
]) + "\n")
write("msa_circular.fasta", fasta([(k, v[rot:] + v[:rot]) for k, v in msa]))

# malformed inputs
write("msa_badrow.fasta", fasta(msa[:3] + [("short", ref[:100])] + msa[3:]))
write("msa_badnuc.fasta", fasta(msa[:3] + [("badnuc", ref[:50] + "J" + ref[51:])] + msa[3:]))
# a record with an empty name (a bare ">"), q1's sequence
write("msa_emptyname.fasta", fasta(msa[:2] + [("", msa[1][1])] + msa[2:]))
write("empty.fasta", "")
write("ignore.txt", "q6\n")
write("ignore_crlf.txt", "q6\r\n  \r\n")


# SAM
def cigar_seq(start, ops, subs=()):
    """Build SEQ for a record that starts at 1-based reference position `start` with CIGAR ops
    [(len, op)], applying 1-based reference-coordinate substitutions `subs` {pos: base}."""
    seq = []
    rpos = start
    subs = dict(subs)
    ins = iter("ACGTTGCA" * 4)
    for n, op in ops:
        if op in "M=X":
            for _ in range(n):
                seq.append(subs.get(rpos, ref[rpos - 1]))
                rpos += 1
        elif op == "I":
            seq.extend(next(ins) for _ in range(n))
        elif op == "S":
            seq.extend(rand_nt(n))
        elif op in "DN":
            rpos += n
    return "".join(seq)


def rec(qname, flag, pos, ops, subs=(), rname="ref"):
    cig = "".join("%d%s" % (n, op) for n, op in ops)
    seq = cigar_seq(pos, ops, subs)
    return "\t".join([qname, str(flag), rname, str(pos), "60", cig, "*", "0", "0", seq, "*"])


header = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:ref\tLN:120\n"
records = [
    rec("s1", 0, 1, [(120, "M")], {14: other(ref[13]), 85: other(ref[84])}),
    rec("s2", 0, 1, [(30, "M"), (3, "D"), (40, "M"), (2, "I"), (47, "M")]),
    rec("s3", 0, 1, [(70, "M"), (50, "S")], {60: other(ref[59])}),
    rec("s3", 2048, 61, [(60, "S"), (60, "M")], {100: other(ref[99])}),
    rec("s4", 16, 5, [(5, "H"), (110, "M")], {95: other(ref[94])}),
    "s5\t4\t*\t0\t0\t*\t*\t0\t0\t" + ref[:50] + "\t*",
    rec("s6", 256, 1, [(120, "M")], {50: other(ref[49])}),
    rec("s7", 0, 30, [(60, "M")], {40: other(ref[39])}),
    rec("s8", 0, 1, [(44, "M"), (3, "I"), (76, "M")]),
]
write("aln.sam", header + "\n".join(records) + "\n")
bad = records[:4] + ["s9\t0\tref\t1\t60\t50M\t*\t0\t0\t" + ref[:40] + "\t*"] + records[4:]
write("aln_badrecord.sam", header + "\n".join(bad) + "\n")
# query names that give the same toPairAlign file name: a/b and a_b (/ becomes _), a/b again later, and two
# long names (cut to the same 249 characters)
long = "x" * 250
clash = [rec(q, 0, 1, [(120, "M")], {14 + i: other(ref[13 + i])}) for i, q in enumerate(["a/b", "a_b", "c", "a/b", long + "1", long + "2"])]
write("aln_clash.sam", header + "\n".join(clash) + "\n")
# 40 queries whose primary and supplementary records overlap (41..80) and disagree at one position there, so that
# each gives an "overlapping records disagree" message: they must come out in input order, with any number of
# threads
disagree = []
for i in range(40):
    q = "d%02d" % i
    disagree.append(rec(q, 0, 1, [(80, "M"), (40, "S")]))
    disagree.append(rec(q, 2048, 41, [(40, "H"), (80, "M")], {45 + i % 30: other(ref[44 + i % 30])}))
write("aln_disagree.sam", header + "\n".join(disagree) + "\n")
two_sq = header.replace("@SQ\tSN:ref\tLN:120\n", "@SQ\tSN:ref\tLN:120\n@SQ\tSN:other\tLN:120\n")
write("aln_twosq.sam", two_sq + "\n".join(records[:2] + [rec("s10", 0, 1, [(120, "M")], rname="other")] + records[2:]) + "\n")
write("aln_headeronly.sam", header)
# s3's supplementary record runs past the end of the reference, so the whole of s3 is unusable
past_end = "s3\t2048\tref\t100\t60\t30M\t*\t0\t0\t" + ref[90:120] + "\t*"
write("aln_badquery.sam", header + "\n".join(records[:3] + [past_end] + records[4:]) + "\n")
# a blank line between records, and no newline at the end of the last record
write("aln_untidy.sam", header + "\n".join(records[:2]) + "\n\n" + "\n".join(records[2:]))
write("empty.sam", "")
# "=" in SEQ (the reference base): over e1's first 30 bases and just after e2's deletion; in e3's insertion,
# where there is no reference base, so e3 is unusable
def equals(r, start, end):
    f = r.split("\t")
    f[9] = f[9][:start] + "=" * (end - start) + f[9][end:]
    return "\t".join(f)


eq = [
    equals(rec("e1", 0, 1, [(120, "M")], {50: other(ref[49])}), 0, 30),
    equals(rec("e2", 0, 1, [(30, "M"), (3, "D"), (87, "M")], {20: other(ref[19])}), 30, 40),
    equals(rec("e3", 0, 1, [(44, "M"), (3, "I"), (76, "M")]), 44, 46),
]
write("aln_equals.sam", header + "\n".join(eq) + "\n")
# characters the SAM specification does not allow in SEQ ("-" and "_", as aligners copy them from a FASTA
# alignment), read as N
odd = [records[0], rec("o1", 0, 1, [(120, "M")]), rec("o2", 0, 1, [(120, "M")])]
odd[1] = odd[1][: odd[1].index("\t" + ref[:5])] + "\t" + ref[:10] + "-" * 5 + ref[15:59] + "_" + ref[60:] + "\t*"
write("aln_otherseq.sam", header + "\n".join(odd) + "\n")

# a reference with gaps: five "-" after base 15, as in a row of a multiple alignment. An aligner keeps each
# gap as a position (LN 125), so the record's CIGAR deletes them; its one SNP is at ungapped position 50
ref_gapped = ref[:15] + "-" * 5 + ref[15:]
write("ref_gapped.fasta", fasta([("ref", ref_gapped)]))
gapped_seq = ref[:49] + other(ref[49]) + ref[50:]
write("aln_gapped.sam", "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:ref\tLN:125\n" +
      "\t".join(["g1", "0", "ref", "1", "60", "15M5D105M", "*", "0", "0", gapped_seq, "*"]) + "\n")


# the annotations under names that don't say their format, for --genbank and --gff
for src, dst in (("ref.gb", "annotation_gb.txt"), ("ref.gff", "annotation_gff.txt")):
    with open(os.path.join(out, src)) as fh:
        write(dst, fh.read())

# topranking inputs under names that don't say their type (it comes from the content)
for src, dst in (("query.fasta", "query_fasta.txt"), ("target.csv", "target_csv.txt")):
    with open(os.path.join(out, src)) as fh:
        write(dst, fh.read())

# tab-separated copies of the updown list output, as updown list --tsv writes it (no field has a comma)
for src, dst in (("query.csv", "query.tsv"), ("target.csv", "target.tsv")):
    with open(os.path.join(out, src)) as fh:
        write(dst, fh.read().replace(",", "\t"))

# gzipped copies, for the cases that read gzipped input (mtime=0 so they are the same on every run)
for name in ("msa.fasta", "ref.gb", "aln.sam", "query.fasta", "target.fasta", "query.csv", "target.csv"):
    with open(os.path.join(out, name), "rb") as fh:
        data = fh.read()
    with open(os.path.join(out, name + ".gz"), "wb") as fh:
        fh.write(gzip.compress(data, mtime=0))
print("wrote fixtures to", out)
