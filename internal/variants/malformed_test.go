package variants

import (
	"fmt"
	"slices"
	"strings"
	"testing"

	"github.com/benjamincjackson/gofasta/v2/internal/genbank"
	"github.com/benjamincjackson/gofasta/v2/internal/gff"
)

// Malformed annotations give an error, never a panic.
func TestMalformedGenbankCDSGivesError(t *testing.T) {
	cds := func(loc, quals string) string {
		return "LOCUS X\nFEATURES             Location/Qualifiers\n     CDS             " + loc + "\n" + quals + "ORIGIN\n        1 atgaaataa\n//\n"
	}
	good := "                     /gene=\"a\"\n                     /codon_start=1\n                     /translation=\"MK\"\n"
	for name, in := range map[string]string{
		"past the reference":    cds("1..30", good),
		"codon_start too big":   cds("1..9", strings.Replace(good, "codon_start=1", "codon_start=100", 1)),
		"codon_start zero":      cds("1..9", strings.Replace(good, "codon_start=1", "codon_start=0", 1)),
		"codon_start not int":   cds("1..9", strings.Replace(good, "codon_start=1", "codon_start=x", 1)),
		"no translation":        cds("1..9", "                     /gene=\"a\"\n                     /codon_start=1\n"),
		"translation too short": cds("1..9", strings.Replace(good, "MK", "", 1)),
	} {
		gb, err := genbank.ReadGenBank(strings.NewReader(in))
		if err != nil {
			t.Fatalf("%s: %v", name, err)
		}
		if _, _, err := RegionsFromGenbank(gb, 9, ProteinOptions{}); err == nil {
			t.Errorf("%s: expected an error", name)
		}
	}
	gb, _ := genbank.ReadGenBank(strings.NewReader(cds("1..9", good)))
	if _, _, err := RegionsFromGenbank(gb, 9, ProteinOptions{}); err != nil {
		t.Errorf("well-formed CDS: %v", err)
	}
	if _, _, err := RegionsFromGenbank(gb, -1, ProteinOptions{}); err == nil {
		t.Errorf("negative reference length: expected an error")
	}
}

func TestMalformedGFFCDSGivesError(t *testing.T) {
	for name, line := range map[string]string{
		"past the reference": "s\t.\tCDS\t1\t99\t.\t+\t0\tName=a",
		"end before start":   "s\t.\tCDS\t5\t1\t.\t+\t0\tName=a",
		"start zero":         "s\t.\tCDS\t0\t9\t.\t+\t0\tName=a",
		"reverse, past":      "s\t.\tCDS\t3\t30\t.\t-\t0\tName=a",
		"unknown strand":     "s\t.\tCDS\t1\t9\t.\t?\t0\tName=a",
		"unstranded":         "s\t.\tCDS\t1\t9\t.\t.\t0\tName=a",
		"? then +":           "s\t.\tCDS\t1\t3\t.\t?\t0\tID=c;Name=a\ns\t.\tCDS\t4\t9\t.\t+\t0\tID=c;Name=a",
		"+ then ?":           "s\t.\tCDS\t1\t3\t.\t+\t0\tID=c;Name=a\ns\t.\tCDS\t4\t9\t.\t?\t0\tID=c;Name=a",
	} {
		g, err := gff.ReadGFF(strings.NewReader("##gff-version 3\n" + line + "\n"))
		if err != nil {
			t.Fatalf("%s: %v", name, err)
		}
		if _, _, err := RegionsFromGFF(g, "ATGAAATAA", ProteinOptions{}); err == nil {
			t.Errorf("%s: expected an error", name)
		}
	}
}

// The rows gofasta reads must be on one sequence, and on the ##sequence-region's if there is one: they are all
// placed on the one reference. Rows of other types may be on other sequences.
func TestGFFRowsOnOneSequence(t *testing.T) {
	const cds = "s\t.\tCDS\t1\t9\t.\t+\t0\tName=a\n"
	for _, tc := range []struct {
		name, text, err string
	}{
		{"one sequence", "##sequence-region s 1 9\n" + cds + "s\t.\tCDS\t1\t9\t.\t+\t0\tName=b\n", ""},
		{"no sequence-region", cds, ""},
		{"other types elsewhere", "##sequence-region s 1 9\n" + cds + "t\t.\tgene\t1\t9\t.\t+\t.\tName=g\n", ""},
		{"two sequences", cds + "t\t.\tCDS\t1\t9\t.\t+\t0\tName=b\n",
			`the gff's CDS and peptide rows are on more than one sequence ("s" and "t"): gofasta annotates one reference`},
		{"a peptide on another", cds + "t\t.\tmature_protein_region_of_CDS\t1\t6\t.\t+\t.\tName=p\n",
			`the gff's CDS and peptide rows are on more than one sequence ("s" and "t"): gofasta annotates one reference`},
		{"not the sequence-region's", "##sequence-region t 1 9\n" + cds,
			`the gff's CDS and peptide rows are on sequence "s", but its ##sequence-region is "t"`},
	} {
		g, err := gff.ReadGFF(strings.NewReader("##gff-version 3\n" + tc.text))
		if err != nil {
			t.Fatalf("%s: %v", tc.name, err)
		}
		_, _, err = RegionsFromGFF(g, "ATGAAATAA", ProteinOptions{})
		if got := fmt.Sprint(err); tc.err == "" && err != nil || tc.err != "" && got != tc.err {
			t.Errorf("%s: got error %v, want %q", tc.name, err, tc.err)
		}
	}
}

// A CDS row is reported under its gene, or else its locus_tag, or else its Name, or else its protein_id, as a
// GenBank CDS is. A CDS with none of them is not reported.
func TestGFFCDSNaming(t *testing.T) {
	for _, tc := range []struct{ typ, attrs, want string }{
		{"CDS", "ID=cds-YP_1.1;Name=YP_1.1;gene=OPG001;locus_tag=MPXV-1", "OPG001"},
		{"CDS", "ID=cds-YP_1.1;Name=YP_1.1;locus_tag=MPXV-1", "MPXV-1"},
		{"CDS", "Name=S", "S"},
		{"CDS", "ID=x;gene=N", "N"},
		{"CDS", "ID=x;gene=;Name=S", "S"},
		{"CDS", "ID=x", ""},
		{"CDS", "ID=CDS:ENSP01;Parent=transcript:ENST01;protein_id=ENSP01", "ENSP01"}, // Ensembl's GFF3
		{"CDS", "ID=x;Name=S;protein_id=P1", "S"},
		{"CDS", "ID=x;protein_id=", ""},
	} {
		attrs, want := tc.attrs, tc.want
		g, err := gff.ReadGFF(strings.NewReader("##gff-version 3\ns\t.\t" + tc.typ + "\t1\t9\t.\t+\t0\t" + attrs + "\n"))
		if err != nil {
			t.Fatal(err)
		}
		cds, _, err := RegionsFromGFF(g, "atgaaataa", ProteinOptions{})
		if err != nil {
			t.Fatalf("%s: %v", attrs, err)
		}
		got := ""
		if len(cds) == 1 {
			got = cds[0].Name
		}
		if len(cds) > 1 || got != want {
			t.Errorf("%s: got %d regions named %q, want %q", attrs, len(cds), got, want)
		}
	}
}

// An annotation error names the CDS: its format, its name (GenBank /gene, GFF Name or ID) and its location.
func TestCDSErrorsNameTheCDS(t *testing.T) {
	gbCDS := func(loc, quals string) string {
		return "LOCUS X\nFEATURES             Location/Qualifiers\n     CDS             " + loc + "\n" + quals + "ORIGIN\n        1 atgaaataa\n//\n"
	}
	for _, tc := range []struct{ in, want string }{
		{gbCDS("1..9", "                     /codon_start=1\n                     /translation=\"MK\"\n"),
			`genbank CDS at 1..9: no /gene, /locus_tag or /protein_id qualifier`},
		{gbCDS("1..9", "                     /locus_tag=\"T1\"\n                     /translation=\"MK\"\n"),
			`genbank CDS "T1" at 1..9: no /codon_start qualifier`},
		{gbCDS("complement(1..9)", "                     /gene=\"a\"\n                     /codon_start=1\n"),
			`genbank CDS "a" at complement(1..9): no /translation qualifier`},
		{gbCDS("1..9", "                     /gene=\"a\"\n                     /codon_start=x\n                     /translation=\"MK\"\n"),
			`genbank CDS "a" at 1..9: invalid /codon_start "x"`},
		{gbCDS("1..30", "                     /gene=\"a\"\n                     /codon_start=1\n                     /translation=\"MKMKMKMKMK\"\n"),
			`genbank CDS "a" at 1..30: not within the reference sequence (length 9)`},
	} {
		gb, err := genbank.ReadGenBank(strings.NewReader(tc.in))
		if err != nil {
			t.Fatal(err)
		}
		if _, _, err := RegionsFromGenbank(gb, 9, ProteinOptions{}); err == nil || err.Error() != tc.want {
			t.Errorf("got error %v, want %s", err, tc.want)
		}
	}
	for _, tc := range []struct{ rows, want string }{
		{"s\t.\tCDS\t1\t99\t.\t+\t0\tID=c;Name=a", `gff CDS "a" at 1..99: not within the reference sequence (length 9)`},
		{"s\t.\tCDS\t1\t9\t.\t.\t0\tID=c", `gff CDS "c" at 1..9: its strand must be + or -, got "."`},
		{"s\t.\tCDS\t4\t9\t.\t+\t0\tID=c;Name=a\ns\t.\tCDS\t1\t3\t.\t-\t0\tID=c;Name=a", `gff CDS "a" at 4..9,1..3: its rows are on different strands`},
	} {
		g, err := gff.ReadGFF(strings.NewReader("##gff-version 3\n" + tc.rows + "\n"))
		if err != nil {
			t.Fatal(err)
		}
		if _, _, err := RegionsFromGFF(g, "ATGAAATAA", ProteinOptions{}); err == nil || err.Error() != tc.want {
			t.Errorf("got error %v, want %s", err, tc.want)
		}
	}
}

// A GenBank CDS that is not a whole number of codons (an RNA-edited CDS written as a plain range) is skipped:
// the other CDSs are kept, and its positions that no other CDS covers are not coding.
func TestGenbankCDSNotWholeCodonsIsSkipped(t *testing.T) {
	in := "LOCUS X\nFEATURES             Location/Qualifiers\n" +
		"     CDS             1..9\n                     /gene=\"a\"\n                     /codon_start=1\n                     /translation=\"MK\"\n" +
		"     CDS             4..17\n                     /gene=\"b\"\n                     /exception=\"RNA editing\"\n                     /codon_start=1\n                     /translation=\"KMK\"\n" +
		"ORIGIN\n        1 atgaaataaa tgaaataa\n//\n"
	gb, err := genbank.ReadGenBank(strings.NewReader(in))
	if err != nil {
		t.Fatal(err)
	}
	cds, inter, err := RegionsFromGenbank(gb, 18, ProteinOptions{})
	if err != nil {
		t.Fatal(err)
	}
	if len(cds) != 1 || cds[0].Name != "a" {
		t.Fatalf("got %d CDS (%v), want only a", len(cds), cds)
	}
	want := []int{10, 11, 12, 13, 14, 15, 16, 17, 18}
	if !slices.Equal(inter, want) {
		t.Errorf("got non-coding positions %v, want %v", inter, want)
	}
}

// A GenBank CDS is reported under its /gene, or else its /locus_tag, or else its /protein_id; an empty value
// counts as none.
func TestGenbankCDSNaming(t *testing.T) {
	for quals, want := range map[string]string{
		"/gene=\"g\"\n/locus_tag=\"T1\"\n/protein_id=\"P1.1\"": "g",
		"/locus_tag=\"T1\"\n/protein_id=\"P1.1\"":              "T1",
		"/protein_id=\"P1.1\"":                                 "P1.1",
		"/gene=\"\"\n/locus_tag=\"T1\"":                        "T1",
		"/gene\n/protein_id=\"P1.1\"":                          "P1.1",
	} {
		lines := "                     " + strings.ReplaceAll(quals, "\n", "\n                     ") + "\n"
		in := "LOCUS X\nFEATURES             Location/Qualifiers\n     CDS             1..9\n" + lines +
			"                     /codon_start=1\n                     /translation=\"MK\"\nORIGIN\n        1 atgaaataa\n//\n"
		gb, err := genbank.ReadGenBank(strings.NewReader(in))
		if err != nil {
			t.Fatal(err)
		}
		cds, _, err := RegionsFromGenbank(gb, 9, ProteinOptions{})
		if err != nil {
			t.Fatalf("%q: %v", quals, err)
		}
		if len(cds) != 1 || cds[0].Name != want {
			t.Errorf("%q: got %v, want the name %s", quals, cds, want)
		}
	}
}

// A GenBank CDS marked as a pseudogene (/pseudo or /pseudogene) is skipped, without /translation and even with
// a location gofasta cannot read (partial ends); its positions that no other CDS covers are not coding. A CDS
// without /translation that is not a pseudogene is still an error.
func TestGenbankPseudogeneCDSIsSkipped(t *testing.T) {
	for _, pseudo := range []string{"/pseudo", "/pseudogene=\"unprocessed\""} {
		in := "LOCUS X\nFEATURES             Location/Qualifiers\n" +
			"     CDS             1..9\n                     /gene=\"a\"\n                     /codon_start=1\n                     /translation=\"MK\"\n" +
			"     CDS             <10..>17\n                     /locus_tag=\"b\"\n                     " + pseudo + "\n                     /codon_start=1\n" +
			"ORIGIN\n        1 atgaaataaa tgaaataa\n//\n"
		gb, err := genbank.ReadGenBank(strings.NewReader(in))
		if err != nil {
			t.Fatal(err)
		}
		cds, inter, err := RegionsFromGenbank(gb, 18, ProteinOptions{})
		if err != nil {
			t.Fatalf("%s: %v", pseudo, err)
		}
		if len(cds) != 1 || cds[0].Name != "a" || !slices.Equal(inter, []int{10, 11, 12, 13, 14, 15, 16, 17, 18}) {
			t.Errorf("%s: got %v and non-coding positions %v, want only a and 10..18", pseudo, cds, inter)
		}
		notPseudo, _ := genbank.ReadGenBank(strings.NewReader(strings.Replace(in, pseudo+"\n", "", 1)))
		if _, _, err := RegionsFromGenbank(notPseudo, 18, ProteinOptions{}); err == nil {
			t.Errorf("%s removed: want an error, got none", pseudo)
		}
	}
}

// A GFF CDS marked as a pseudogene (pseudo=true) is not protein-coding, so its positions are not coding; an
// unnamed CDS that is not a pseudogene is not reported but its positions stay coding.
func TestGFFPseudogeneCDSIsNotCoding(t *testing.T) {
	for _, tc := range []struct {
		attrs   string
		nonCode int // non-coding positions of the 18
	}{
		{"ID=c2;Name=b;pseudo=true", 9},
		{"ID=c2;pseudo=true", 9},
		{"ID=c2", 0},
		{"ID=c2;Name=b", 0},
	} {
		g, err := gff.ReadGFF(strings.NewReader("##gff-version 3\n" +
			"s\t.\tCDS\t1\t9\t.\t+\t0\tID=c1;Name=a\n" +
			"s\t.\tCDS\t10\t18\t.\t+\t0\t" + tc.attrs + "\n"))
		if err != nil {
			t.Fatal(err)
		}
		_, inter, err := RegionsFromGFF(g, "ATGAAATAAATGAAATAA", ProteinOptions{})
		if err != nil {
			t.Fatal(err)
		}
		if len(inter) != tc.nonCode {
			t.Errorf("%s: got %d non-coding positions %v, want %d", tc.attrs, len(inter), inter, tc.nonCode)
		}
	}
}
