package variants

import (
	"bytes"
	"fmt"
	"reflect"
	"slices"
	"strings"
	"testing"

	"github.com/benjamincjackson/gofasta/v2/internal/encoding"
	"github.com/benjamincjackson/gofasta/v2/internal/genbank"
	"github.com/benjamincjackson/gofasta/v2/internal/gff"
)

// Spliced CDSs, joins that skip or reuse a base (ribosomal frameshifts, as in influenza PA-X, HIV-1 vpr
// and gag-pol) and a /translation that differs from the genome (HIV-1 HXB2 nef), read from small GenBank
// records. The expected calls are worked out by hand from the rules in docs/variants.md.

// splicedRef has a spliced CDS g, join(1..8,20..29), coding ATG AAA GC|T TTT GGG TAA (M K A F G *): codon
// 3 is split across the junction (positions 7, 8 and 20). Positions 9-19 are the intron, 30-40 non-coding.
const splicedRef = "ATGAAAGC" + "ACACACACACA" + "TTTTGGGTAA" + "GGGGGGGGGGG"

// cdsSpec is one CDS of a test GenBank record
type cdsSpec struct {
	location, gene, translation string
}

// genbankText is a minimal GenBank record of seq with the CDSs given
func genbankText(seq string, cds ...cdsSpec) string {
	var b strings.Builder
	fmt.Fprintf(&b, "LOCUS       TEST %d bp    RNA     linear   VRL 01-JAN-2000\n", len(seq))
	b.WriteString("FEATURES             Location/Qualifiers\n")
	for _, c := range cds {
		fmt.Fprintf(&b, "     CDS             %s\n", c.location)
		fmt.Fprintf(&b, "                     /gene=\"%s\"\n", c.gene)
		b.WriteString("                     /codon_start=1\n")
		fmt.Fprintf(&b, "                     /translation=\"%s\"\n", c.translation)
	}
	b.WriteString("ORIGIN\n")
	for i := 0; i < len(seq); i += 60 {
		fmt.Fprintf(&b, "%9d %s\n", i+1, strings.ToLower(seq[i:min(i+60, len(seq))]))
	}
	b.WriteString("//\n")
	return b.String()
}

// callRegions runs GetVariantsPair on one pairwise alignment (rows with '-' for gaps) with the regions
// given, and returns the formatted variants
func callRegions(t *testing.T, cds []Region, intergenic []int, refRow, queRow string, appendNuc bool) string {
	t.Helper()
	EA := encoding.MakeEncodingArray()
	ref, que := []byte(refRow), []byte(queRow)
	for i := range ref {
		ref[i], que[i] = EA[ref[i]], EA[que[i]]
	}
	off := GetMSAOffsets(ref)
	AS, err := GetVariantsPair(nil, ref, que, ungappedBases(ref), "q", 0, cds, intergenic, off)
	if err != nil {
		t.Fatal(err)
	}
	out := make([]string, 0, len(AS.Vs))
	for _, v := range AS.Vs {
		s, err := FormatVariant(v, appendNuc)
		if err != nil {
			t.Fatal(err)
		}
		out = append(out, s)
	}
	return strings.Join(out, "|")
}

// genbankRegions reads a GenBank record and returns its CDS and intergenic regions
func genbankRegions(t *testing.T, text string, refLen int) ([]Region, []int) {
	t.Helper()
	gb, err := genbank.ReadGenBank(strings.NewReader(text))
	if err != nil {
		t.Fatal(err)
	}
	cds, intergenic, err := RegionsFromGenbank(gb, refLen, ProteinOptions{})
	if err != nil {
		t.Fatal(err)
	}
	return cds, intergenic
}

// gffRegions reads a GFF3 annotation of seq and returns its CDS and intergenic regions
func gffRegions(t *testing.T, rows string, seq string) ([]Region, []int) {
	t.Helper()
	text := "##gff-version 3\n##sequence-region ref 1 " + fmt.Sprint(len(seq)) + "\n" + rows + "##FASTA\n>ref\n" + seq + "\n"
	g, err := gff.ReadGFF(strings.NewReader(text))
	if err != nil {
		t.Fatal(err)
	}
	cds, intergenic, err := RegionsFromGFF(g, seq, ProteinOptions{})
	if err != nil {
		t.Fatal(err)
	}
	return cds, intergenic
}

type joinCase struct {
	name     string
	ref, que string // aligned rows ('-' for gaps)
	want     string // with --append-nuc
}

func runJoinCases(t *testing.T, cds []Region, intergenic []int, cases []joinCase) {
	t.Helper()
	for _, c := range cases {
		if got := callRegions(t, cds, intergenic, c.ref, c.que, true); got != c.want {
			t.Errorf("%s:\n got  %s\n want %s", c.name, got, c.want)
		}
	}
}

// splicedCases are the calls for queries of splicedRef with the spliced CDS g (plus strand)
func splicedCases() []joinCase {
	r := splicedRef
	insRef, insQue := ins(r, 20, "AAA")            // between positions 20 and 21, both in g
	insRef2, insQue2 := ins(r, 23, "AAA")          // between codons 4 and 5
	insRefIntron, insQueIntron := ins(r, 8, "AAA") // after the last base of exon 1: in the intron
	return []joinCase{
		{"identical", r, r, ""},
		{"SNP in exon 1, codon split across the junction", r, snp(r, 8, "A"), "aa:g:A3D(nuc:C8A)"},
		{"SNP in exon 2, same codon, synonymous", r, snp(r, 20, "A"), "nuc:T20A"},
		{"SNPs either side of the junction in one codon", r, snp(snp(r, 8, "A"), 20, "G"), "aa:g:A3E(nuc:C8A;nuc:T20G)"},
		{"SNP in the intron", r, snp(r, 12, "G"), "nuc:C12G"},
		{"SNP after the CDS", r, snp(r, 35, "A"), "nuc:G35A"},
		{"in-frame deletion in exon 2", r, del(r, 21, 23), "aa:g:F4-(del:21:3)|del:21:3"},
		{"deletion of intron bases only", r, del(r, 12, 14), "del:12:3"},
		{"deletion from exon 1 into the intron, two coding bases (a frameshift)", r, del(r, 7, 12), "del:7:6"},
		// a deletion that removes a splice site gets no amino acid call, even if its coding bases are a
		// whole number of codons
		{"deletion from exon 1 into the intron, three coding bases", r, del(r, 6, 11), "del:6:6"},
		{"deletion from the intron into exon 2, three coding bases", r, del(r, 17, 22), "del:17:6"},
		// one that ends at the end of exon 1, leaving the splice site, does: ATG AA(T) TTT ... is M N F ...
		{"deletion ending at the end of exon 1", r, del(r, 6, 8), "aa:g:K2N(del:6:3)|del:6:3|aa:g:A3-(del:6:3)"},
		// the split codon deleted on both sides of the junction: two deletions, noted as two
		{"deletion of the split codon on both sides", r, del(del(r, 7, 8), 20, 20), "aa:g:A3-(del:7:2;del:20:1)|del:7:2|del:20:1"},
		{"insertion inside the split codon's exon-2 side", insRef, insQue, "aa:g:3K(ins:20:3)|ins:20:3"},
		{"insertion between two codons of exon 2", insRef2, insQue2, "aa:g:4K(ins:23:3)|ins:23:3"},
		{"insertion at the junction (in the intron)", insRefIntron, insQueIntron, "ins:8:3"},
	}
}

func TestSplicedCDSPlusStrand(t *testing.T) {
	text := genbankText(splicedRef, cdsSpec{"join(1..8,20..29)", "g", "MKAFG"})
	cds, intergenic := genbankRegions(t, text, len(splicedRef))
	runJoinCases(t, cds, intergenic, splicedCases())
}

// The same CDS in a GFF3 annotation (two CDS rows with one ID) gives the same calls
func TestSplicedCDSPlusStrandGFF(t *testing.T) {
	rows := "ref\tt\tCDS\t1\t8\t.\t+\t0\tID=cds-g;Name=g\n" +
		"ref\tt\tCDS\t20\t29\t.\t+\t1\tID=cds-g;Name=g\n"
	cds, intergenic := gffRegions(t, rows, splicedRef)
	runJoinCases(t, cds, intergenic, splicedCases())
}

// mirror turns a plus-strand case on splicedRef into the same case on its reverse complement, where g
// is complement(join(12..21,33..40)): position p becomes 41-p, bases are complemented, and the residues
// are the same
func mirror(c joinCase) joinCase {
	const n = len(splicedRef) + 1
	comp := map[byte]byte{'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
	var out []string
	for _, e := range strings.Split(c.want, "|") {
		if e == "" {
			continue
		}
		out = append(out, mirrorEntry(e, n, comp))
	}
	return joinCase{c.name, revComp(c.ref), revComp(c.que), strings.Join(out, "|")}
}

// mirrorEntry rewrites one formatted variant (and its notes) for the reverse complement
func mirrorEntry(e string, n int, comp map[byte]byte) string {
	head, notes, hasNotes := strings.Cut(strings.TrimSuffix(e, ")"), "(")
	f := func(s string) string {
		switch {
		case strings.HasPrefix(s, "nuc:"):
			var a, b byte
			var p int
			fmt.Sscanf(s, "nuc:%c%d%c", &a, &p, &b)
			return fmt.Sprintf("nuc:%c%d%c", comp[a], n-p, comp[b])
		case strings.HasPrefix(s, "del:"):
			var p, l int
			fmt.Sscanf(s, "del:%d:%d", &p, &l)
			return fmt.Sprintf("del:%d:%d", n-(p+l-1), l)
		case strings.HasPrefix(s, "ins:"):
			var p, l int
			fmt.Sscanf(s, "ins:%d:%d", &p, &l)
			return fmt.Sprintf("ins:%d:%d", n-p-1, l)
		}
		return s
	}
	if !hasNotes {
		return f(head)
	}
	// the indels come first in the notes, in order of reference position, which mirroring reverses; the SNPs
	// after them are in CDS order, the same on both strands
	ns := strings.Split(notes, ";")
	indels := 0
	for indels < len(ns) && !strings.HasPrefix(ns[indels], "nuc:") {
		indels++
	}
	slices.Reverse(ns[:indels])
	for i := range ns {
		ns[i] = f(ns[i])
	}
	return f(head) + "(" + strings.Join(ns, ";") + ")"
}

func TestSplicedCDSMinusStrand(t *testing.T) {
	ref := revComp(splicedRef)
	text := genbankText(ref, cdsSpec{"complement(join(12..21,33..40))", "g", "MKAFG"})
	cds, intergenic := genbankRegions(t, text, len(ref))
	var cases []joinCase
	for _, c := range splicedCases() {
		cases = append(cases, mirror(c))
	}
	// the mirrored calls come out in the order of their new positions
	for i := range cases {
		got := callRegions(t, cds, intergenic, cases[i].ref, cases[i].que, true)
		if !sameEntries(got, cases[i].want) {
			t.Errorf("%s (minus strand):\n got  %s\n want %s", cases[i].name, got, cases[i].want)
		}
	}
}

// The same minus-strand CDS in a GFF3 annotation gives the same calls whichever order its rows are in: 5'
// first (descending coordinates, as NCBI writes them) or ascending
func TestSplicedCDSMinusStrandGFF(t *testing.T) {
	ref := revComp(splicedRef)
	fivePrime := "ref\tt\tCDS\t33\t40\t.\t-\t0\tID=cds-g;Name=g\n"
	threePrime := "ref\tt\tCDS\t12\t21\t.\t-\t1\tID=cds-g;Name=g\n"
	for name, rows := range map[string]string{"5' row first": fivePrime + threePrime, "3' row first": threePrime + fivePrime} {
		cds, intergenic := gffRegions(t, rows, ref)
		for _, c := range splicedCases() {
			c = mirror(c)
			got := callRegions(t, cds, intergenic, c.ref, c.que, true)
			if !sameEntries(got, c.want) {
				t.Errorf("%s, %s (minus strand):\n got  %s\n want %s", name, c.name, got, c.want)
			}
		}
	}
}

// sameEntries reports whether two |-separated lists hold the same entries, in any order
func sameEntries(a, b string) bool {
	x, y := strings.Split(a, "|"), strings.Split(b, "|")
	if len(x) != len(y) {
		return false
	}
	seen := map[string]int{}
	for _, s := range x {
		seen[s]++
	}
	for _, s := range y {
		seen[s]--
	}
	for _, n := range seen {
		if n != 0 {
			return false
		}
	}
	return true
}

// A join that skips a base (a +1 ribosomal frameshift, as in influenza PA-X): base 10 is not in the CDS,
// so a change there is a nuc: entry, and the codons after it are read in the shifted frame.
func TestJoinSkippingABase(t *testing.T) {
	// join(1..9,11..19): ATG AAA CCC | (C) | GGG TTT TAA -> M K P G F *
	ref := "ATGAAACCC" + "C" + "GGGTTTTAA" + "AAAAA"
	text := genbankText(ref, cdsSpec{"join(1..9,11..19)", "g", "MKPGF"})
	cds, intergenic := genbankRegions(t, text, len(ref))
	runJoinCases(t, cds, intergenic, []joinCase{
		{"identical", ref, ref, ""},
		{"SNP at the skipped base", ref, snp(ref, 10, "A"), "nuc:C10A"},
		{"SNP before the skip", ref, snp(ref, 7, "G"), "aa:g:P3A(nuc:C7G)"},
		{"SNP after the skip", ref, snp(ref, 11, "C"), "aa:g:G4R(nuc:G11C)"},
	})
}

// A join that reuses a base (a -1 ribosomal frameshift, as in SARS-CoV-2 ORF1ab and HIV-1 gag-pol): base 9
// is the last base of codon 3 and the first of codon 4, so a change there can change both.
func TestJoinReusingABase(t *testing.T) {
	// join(1..9,9..14): ATG AAA CCG | GTT TAA -> M K P V *   (base 9 is the G of CCG and of GTT)
	ref := "ATGAAACCG" + "TTTAA" + "CCCCC"
	text := genbankText(ref, cdsSpec{"join(1..9,9..14)", "g", "MKPV"})
	cds, intergenic := genbankRegions(t, text, len(ref))
	runJoinCases(t, cds, intergenic, []joinCase{
		{"identical", ref, ref, ""},
		// CCG -> CCA is synonymous (P), GTT -> ATT is V4I
		{"SNP at the reused base", ref, snp(ref, 9, "A"), "aa:g:V4I(nuc:G9A)|nuc:G9A"},
		// CCG -> CCC is synonymous, GTT -> CTT is V4L
		{"another SNP at the reused base", ref, snp(ref, 9, "C"), "aa:g:V4L(nuc:G9C)|nuc:G9C"},
		{"SNP after the reused base", ref, snp(ref, 10, "C"), "aa:g:V4A(nuc:T10C)"},
		// 7..11 is six bases of the CDS (base 9 twice): P and V deleted, noted as the one deletion reported
		{"in-frame deletion across the reused base", ref, del(ref, 7, 11), "aa:g:P3-(del:7:5)|del:7:5|aa:g:V4-(del:7:5)"},
	})
}

// Amino acids are compared with the annotation's /translation, also where it differs from the genome (as
// HIV-1 HXB2's nef, whose genome has a stop codon at residue 124 where /translation has W): a query with
// the reference's codon is reported as changed, and one with the codon /translation implies is not. The
// GFF path translates the genome itself, so it differs from GenBank at such a codon.
func TestTranslationDiffersFromGenome(t *testing.T) {
	// 1..12: ATG TAG AAA TAA, with /translation "MWK" (the genome's codon 2 is a stop)
	ref := "ATGTAGAAATAA" + "CCCCC"
	text := genbankText(ref, cdsSpec{"1..12", "g", "MWK"})
	cds, intergenic := genbankRegions(t, text, len(ref))
	runJoinCases(t, cds, intergenic, []joinCase{
		{"identical to the reference genome", ref, ref, "aa:g:W2*()"}, // (no SNPs to append)
		{"the codon /translation implies", ref, snp(ref, 5, "G"), "nuc:A5G"},
		{"another stop codon", ref, snp(ref, 6, "A"), "aa:g:W2*(nuc:G6A)"},
	})

	gcds, gintergenic := gffRegions(t, "ref\tt\tCDS\t1\t12\t.\t+\t0\tID=cds-g;Name=g\n", ref)
	runJoinCases(t, gcds, gintergenic, []joinCase{
		{"GFF: identical to the reference genome", ref, ref, ""},
		{"GFF: the codon /translation implies", ref, snp(ref, 5, "G"), "aa:g:*2W(nuc:A5G)"},
	})
}

// the rows used above must be the same width (a check on the helpers)
func TestJoinCaseRowsAreAligned(t *testing.T) {
	for _, c := range splicedCases() {
		if len(c.ref) != len(c.que) || !bytes.Equal([]byte(strings.ReplaceAll(c.ref, "-", "")), []byte(splicedRef)) {
			t.Errorf("%s: rows are not an alignment of splicedRef", c.name)
		}
	}
}

// A reference residue that is unknown (X in /translation, because the reference codon has an ambiguity code,
// as in some RefSeq influenza segments) gives no amino acid change, whatever the query has there; a change
// at a certainly different base is still a nuc: entry, and a deleted unknown residue is still reported. The
// GFF path translates such a codon as X too, so it gives the same calls.
func TestUnknownReferenceResidue(t *testing.T) {
	// 1..15: ATG GCT RAT AAA TAA (M A X K *): codon 3 is AAT (N) or GAT (D)
	ref := "ATGGCTRATAAATAA" + "CCCCC"
	insRef, insQue := ins(snp(ref, 7, "A"), 9, "GGG")
	cases := []joinCase{
		{"identical", ref, ref, ""},
		{"a residue the reference codon allows", ref, snp(ref, 7, "A"), ""},
		{"a residue it does not allow", ref, snp(ref, 7, "C"), "nuc:R7C"},
		{"an insertion next to the unknown residue", insRef, insQue, "aa:g:3G(ins:9:3)|ins:9:3"},
		{"the unknown residue deleted", ref, del(ref, 7, 9), "aa:g:X3-(del:7:3)|del:7:3"},
	}
	cds, intergenic := genbankRegions(t, genbankText(ref, cdsSpec{"1..15", "g", "MAXK"}), len(ref))
	runJoinCases(t, cds, intergenic, cases)

	gcds, gintergenic := gffRegions(t, "ref\tt\tCDS\t1\t15\t.\t+\t0\tID=cds-g;Name=g\n", ref)
	for i := range cases {
		cases[i].name = "GFF: " + cases[i].name
	}
	runJoinCases(t, gcds, gintergenic, cases)
}

// A CDS whose reference starts with an alternative start codon read as M (GTG in a bacterial genome,
// /transl_table=11) reports no change for a query with any start codon of its genetic code there, and M1V
// etc. for one without; a CDS that starts with ATG still reports a lost start (M1L for TTG), even though TTG
// is also a start codon in the standard code.
func TestAlternativeStartCodons(t *testing.T) {
	const ref = "CCGTGAAATAACCATGAAATAACC" // CDS a 3..11 (GTG AAA TAA), CDS b 14..22 (ATG AAA TAA)
	text := strings.Replace(genbankText(ref, cdsSpec{"3..11", "a", "MK"}, cdsSpec{"14..22", "b", "MK"}),
		"/codon_start=1\n", "/codon_start=1\n                     /transl_table=11\n", 2)
	cds, intergenic := genbankRegions(t, text, len(ref))
	for _, tc := range []struct{ name, que, want string }{
		{"reference GTG start kept", ref, ""},
		{"GTG to ATG", "CCATGAAATAACCATGAAATAACC", "nuc:G3A"},
		{"GTG to TTG (a start in table 11)", "CCTTGAAATAACCATGAAATAACC", "nuc:G3T"},
		{"GTG to GTC (not a start)", "CCGTCAAATAACCATGAAATAACC", "aa:a:M1V(nuc:G5C)"},
		{"ATG to TTG", "CCGTGAAATAACCTTGAAATAACC", "aa:b:M1L(nuc:A14T)"},
	} {
		if got := callRegions(t, cds, intergenic, ref, tc.que, true); got != tc.want {
			t.Errorf("%s: got %q, want %q", tc.name, got, tc.want)
		}
	}
}

// On a circular sequence (Is_circular=true) a GFF CDS that crosses the origin is one row that ends past the
// sequence's end, or rows that run to the end and on from the start, in either order in the file; either
// gives the same CDS as the GenBank join across the origin, on either strand. Past the end of a sequence
// that is not circular, or more than once round a circular one, is an error.
func TestGFFCDSAcrossTheOrigin(t *testing.T) {
	const seq = "ATGAAACCCGGGTTTAAATAGCCATG" // 26 bases
	circular := "ref\tt\tregion\t1\t26\t.\t+\t.\tID=ref:1..26;Is_circular=true\n"
	for _, tc := range []struct{ row, location string }{
		{"ref\tt\tCDS\t24\t32\t.\t+\t0\tID=c;Name=g\n", "join(24..26,1..6)"},
		{"ref\tt\tCDS\t22\t30\t.\t-\t0\tID=c;Name=g\n", "complement(join(22..26,1..4))"},
		// two rows, which sorted by start would read 1..6 first
		{"ref\tt\tCDS\t24\t26\t.\t+\t0\tID=c;Name=g\nref\tt\tCDS\t1\t6\t.\t+\t0\tID=c;Name=g\n", "join(24..26,1..6)"},
		{"ref\tt\tCDS\t1\t6\t.\t+\t0\tID=c;Name=g\nref\tt\tCDS\t24\t26\t.\t+\t0\tID=c;Name=g\n", "join(24..26,1..6)"},
		{"ref\tt\tCDS\t1\t4\t.\t-\t0\tID=c;Name=g\nref\tt\tCDS\t22\t26\t.\t-\t0\tID=c;Name=g\n", "complement(join(22..26,1..4))"},
		// with an intron before the origin, and one after it
		{"ref\tt\tCDS\t17\t19\t.\t+\t0\tID=c;Name=g\nref\tt\tCDS\t24\t26\t.\t+\t0\tID=c;Name=g\nref\tt\tCDS\t1\t3\t.\t+\t0\tID=c;Name=g\n", "join(17..19,24..26,1..3)"},
		{"ref\tt\tCDS\t24\t26\t.\t+\t0\tID=c;Name=g\nref\tt\tCDS\t1\t3\t.\t+\t0\tID=c;Name=g\nref\tt\tCDS\t10\t12\t.\t+\t0\tID=c;Name=g\n", "join(24..26,1..3,10..12)"},
		// the phase is the 5' row's: 22..26 is not a whole number of codons, so 1..4 has phase 1
		{"ref\tt\tCDS\t1\t4\t.\t+\t1\tID=c;Name=g\nref\tt\tCDS\t22\t26\t.\t+\t0\tID=c;Name=g\n", "join(22..26,1..4)"},
		{"ref\tt\tCDS\t23\t26\t.\t-\t1\tID=c;Name=g\nref\tt\tCDS\t1\t5\t.\t-\t0\tID=c;Name=g\n", "complement(join(23..26,1..5))"},
		// rows from the start that don't reach the end don't cross the origin
		{"ref\tt\tCDS\t1\t3\t.\t+\t0\tID=c;Name=g\nref\tt\tCDS\t10\t15\t.\t+\t0\tID=c;Name=g\n", "join(1..3,10..15)"},
	} {
		got, _ := gffRegions(t, circular+tc.row, seq)
		want, _ := genbankRegions(t, genbankText(seq, cdsSpec{tc.location, "g", "XXX"}), len(seq))
		if len(got) != 1 || !reflect.DeepEqual(got[0].Positions, want[0].Positions) || got[0].Strand != want[0].Strand ||
			got[0].Start != want[0].Start || got[0].Stop != want[0].Stop {
			t.Errorf("%s: got %+v, want the positions of %s, %+v", tc.row, got, tc.location, want)
		}
	}
	for name, rows := range map[string]string{
		"not circular":        "ref\tt\tCDS\t24\t32\t.\t+\t0\tID=c;Name=g\n",
		"twice round":         circular + "ref\tt\tCDS\t24\t53\t.\t+\t0\tID=c;Name=g\n",
		"starts past the end": circular + "ref\tt\tCDS\t27\t32\t.\t+\t0\tID=c;Name=g\n",
	} {
		text := "##gff-version 3\n##sequence-region ref 1 26\n" + rows
		g, err := gff.ReadGFF(strings.NewReader(text))
		if err != nil {
			t.Fatal(err)
		}
		if _, _, err := RegionsFromGFF(g, seq, ProteinOptions{}); err == nil {
			t.Errorf("%s: want an error, got none", name)
		}
	}
}

// A CDS is translated with its genetic code, GenBank's /transl_table or GFF3's transl_table: in table 4
// (Mycoplasma) TGA is W, so the reference's own TGA is no change and TAA is W2*; an unknown table falls back
// to the standard code. GenBank compares with its /translation (W at 2), GFF3 with the reference translated
// (a stop at 2 in the standard code, so no change there).
func TestTranslationTable(t *testing.T) {
	const ref = "CCATGTGAAAATAACC" // CDS 3..14: ATG TGA AAA TAA, /translation MWK
	for _, tc := range []struct {
		table, que, want, wantGFF string
	}{
		{"4", ref, "", ""},
		{"4", "CCATGTGGAAATAACC", "nuc:A8G", "nuc:A8G"},
		{"4", "CCATGTAAAAATAACC", "aa:a:W2*(nuc:G7A)", "aa:a:W2*(nuc:G7A)"},
		{"1", ref, "aa:a:W2*()", ""},
		{"1", "CCATGTGGAAATAACC", "nuc:A8G", "aa:a:*2W(nuc:A8G)"},
		{"99", ref, "aa:a:W2*()", ""},
		{"", "CCATGTGGAAATAACC", "", "aa:a:*2W(nuc:A8G)"}, // no table: the standard code (GFF3 only)
	} {
		if tc.table != "" {
			text := strings.Replace(genbankText(ref, cdsSpec{"3..14", "a", "MWK"}),
				"/codon_start=1\n", "/codon_start=1\n                     /transl_table="+tc.table+"\n", 1)
			cds, intergenic := genbankRegions(t, text, len(ref))
			if got := callRegions(t, cds, intergenic, ref, tc.que, true); got != tc.want {
				t.Errorf("GenBank, table %s, %s: got %q, want %q", tc.table, tc.que, got, tc.want)
			}
		}
		attrs := "ID=c;Name=a"
		if tc.table != "" {
			attrs += ";transl_table=" + tc.table
		}
		cds, intergenic := gffRegions(t, "ref\tt\tCDS\t3\t14\t.\t+\t0\t"+attrs+"\n", ref)
		if got := callRegions(t, cds, intergenic, ref, tc.que, true); got != tc.wantGFF {
			t.Errorf("GFF3, table %q, %s: got %q, want %q", tc.table, tc.que, got, tc.wantGFF)
		}
	}
}

// A CDS marked partial at its 3' end (GenBank ">" on the plus strand or "<" on the minus strand, GFF
// end_range or start_range) is annotated over its complete codons, its incomplete last codon left out, the
// same from either format; one not marked partial that is not a whole number of codons is still skipped.
func TestPartialCDS3Prime(t *testing.T) {
	const seq = "ATGAAACCCGTTAGGC" // 16 bases
	for _, tc := range []struct{ location, rows string }{
		{"1..>10", "ref\tt\tCDS\t1\t10\t.\t+\t0\tID=c;Name=g;partial=true;end_range=10,.\n"},
		{"complement(<3..12)", "ref\tt\tCDS\t3\t12\t.\t-\t0\tID=c;Name=g;partial=true;start_range=.,3\n"},
	} {
		gb, _ := genbankRegions(t, genbankText(seq, cdsSpec{tc.location, "g", "XXX"}), len(seq))
		gf, _ := gffRegions(t, tc.rows, seq)
		if len(gb) != 1 || len(gf) != 1 || len(gb[0].Positions) != 9 || !reflect.DeepEqual(gb[0].Positions, gf[0].Positions) || gb[0].Partial5 || gf[0].Partial5 {
			t.Errorf("%s: GenBank %+v, GFF %+v, want the same 9 positions, not 5'-partial", tc.location, gb, gf)
		}
	}
	if cds, _ := genbankRegions(t, genbankText(seq, cdsSpec{"1..10", "g", "XXX"}), len(seq)); len(cds) != 0 {
		t.Errorf("1..10, not marked partial: want it skipped, got %+v", cds)
	}
}

// A CDS marked partial at its 5' end has no start codon: its first codon is translated as usual (no
// alternative start rule, even with /translation M and a GTG there), and an in-frame deletion of it is
// described (in a complete CDS, one touching the start codon is left alone).
func TestPartialCDS5Prime(t *testing.T) {
	const ref = "CCGTGAAACCCGGGTAACC" // CDS 3..17: GTG AAA CCC GGG TAA
	for _, location := range []string{"<3..17", "3..17"} {
		text := strings.Replace(genbankText(ref, cdsSpec{location, "g", "MKPG"}), "/codon_start=1\n", "/codon_start=1\n                     /transl_table=11\n", 1)
		cds, intergenic := genbankRegions(t, text, len(ref))
		partial := strings.HasPrefix(location, "<")
		if len(cds) != 1 || cds[0].Partial5 != partial {
			t.Fatalf("%s: got %+v", location, cds)
		}
		// the reference's own GTG: no change from M either way (the reference residue is M in /translation and
		// a partial CDS reads GTG as V, a change from M; a complete one reads it as a start codon, M)
		got := callRegions(t, cds, intergenic, ref, ref, true)
		want := map[bool]string{true: "aa:g:M1V()", false: ""}[partial]
		if got != want {
			t.Errorf("%s, reference itself: got %q, want %q", location, got, want)
		}
		// an in-frame deletion of the first codon (GTG)
		got = callRegions(t, cds, intergenic, ref, "CC---AAACCCGGGTAACC", true)
		want = map[bool]string{true: "del:3:3|aa:g:M1-(del:3:3)", false: "del:3:3"}[partial]
		if !sameEntries(got, want) {
			t.Errorf("%s, deletion of the first codon: got %q, want %q", location, got, want)
		}
	}
}
