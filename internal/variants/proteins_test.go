package variants

import (
	"bytes"
	"strings"
	"testing"

	"github.com/benjamincjackson/gofasta/v2/internal/genbank"
	"github.com/benjamincjackson/gofasta/v2/internal/gff"
	"github.com/benjamincjackson/gofasta/v2/internal/gfio"
)

// peptidesRef has a CDS g at 1..36 (ATG CCA TTT AGC CGC GGC AAT ACA TCG GAG ACG TAA: M P F S R G N T S E T *)
// and four bases after it. Its peptides: pepA, codons 1-4; pepB, codons 5-11, which contains pepB1, codons 5-7,
// and pepX, codons 7-9, which overlaps pepB1 at codon 7. The stop codon is in no peptide.
const peptidesRef = "ATGCCATTTAGCCGCGGCAATACATCGGAGACGTAAGGCC"

// peptidesQuery changes codon 2 (P to T), 6 (G to S), 7 (N to H) and 10 (E to K)
const peptidesQuery = "ATGACATTTAGCCGCAGCCATACATCGAAGACGTAAGGCC"

const peptidesGenBank = `LOCUS       X                         40 bp    RNA     linear   VRL 28-NOV-2026
FEATURES             Location/Qualifiers
     CDS             1..36
                     /gene="g"
                     /codon_start=1
                     /protein_id="P_G.1"
                     /translation="MPFSRGNTSET"
     mat_peptide     1..12
                     /gene="g"
                     /product="pepA"
                     /protein_id="P_A.1"
     mat_peptide     13..33
                     /gene="g"
                     /product="pepB"
                     /protein_id="P_B.1"
     mat_peptide     13..21
                     /gene="g"
                     /product="pepB1"
                     /protein_id="P_B1.1"
     mat_peptide     19..27
                     /gene="g"
                     /product="pepX"
                     /protein_id="P_X.1"
ORIGIN
        1 atgccattta gccgcggcaa tacatcggag acgtaaggcc
//
`

const peptidesGFF = "##gff-version 3\n" +
	"s\t.\tCDS\t1\t36\t.\t+\t0\tID=cds-P_G.1;gene=g;Name=P_G.1;protein_id=P_G.1\n" +
	"s\t.\tmature_protein_region_of_CDS\t1\t12\t.\t+\t.\tID=a;Parent=cds-P_G.1;product=pepA;protein_id=P_A.1\n" +
	"s\t.\tmature_protein_region_of_CDS\t13\t33\t.\t+\t.\tID=b;Parent=cds-P_G.1;product=pepB;protein_id=P_B.1\n" +
	"s\t.\tmature_protein_region_of_CDS\t13\t21\t.\t+\t.\tID=b1;Parent=cds-P_G.1;product=pepB1;protein_id=P_B1.1\n" +
	"s\t.\tmature_protein_region_of_CDS\t19\t27\t.\t+\t.\tID=x;Parent=cds-P_G.1;product=pepX;protein_id=P_X.1\n" +
	"##FASTA\n>s\n" + peptidesRef + "\n"

// peptidesRegions reads the peptide annotation in format "gb" or "gff" with the options
func peptidesRegions(t *testing.T, format string, opts ProteinOptions) []Region {
	t.Helper()
	switch format {
	case "gb":
		gb, err := genbank.ReadGenBank(strings.NewReader(peptidesGenBank))
		if err != nil {
			t.Fatal(err)
		}
		cds, _, err := RegionsFromGenbank(gb, len(peptidesRef), opts)
		if err != nil {
			t.Fatal(err)
		}
		return cds
	}
	g, err := gff.ReadGFF(strings.NewReader(peptidesGFF))
	if err != nil {
		t.Fatal(err)
	}
	cds, _, err := RegionsFromGFF(g, peptidesRef, opts)
	if err != nil {
		t.Fatal(err)
	}
	return cds
}

// Each change is reported under the smallest peptides that contain its codon in frame, numbered from the
// peptide's start, under both of two that overlap, and under the CDS where no peptide covers it; with
// --protein-level cds, under the CDS; with --protein-names id, under protein IDs. GenBank and GFF3 agree.
func TestProteinLevels(t *testing.T) {
	for _, tc := range []struct {
		name string
		opts ProteinOptions
		want string
	}{
		{"lowest", ProteinOptions{}, "aa:pepA:P2T|aa:pepB1:G2S|aa:pepB1:N3H|aa:pepX:N1H|aa:pepB:E6K"},
		{"cds", ProteinOptions{Level: LevelCDS}, "aa:g:P2T|aa:g:G6S|aa:g:N7H|aa:g:E10K"},
		{"lowest, ids", ProteinOptions{Names: NamesID}, "aa:P_A.1:P2T|aa:P_B1.1:G2S|aa:P_B1.1:N3H|aa:P_X.1:N1H|aa:P_B.1:E6K"},
		{"cds, ids", ProteinOptions{Level: LevelCDS, Names: NamesID}, "aa:P_G.1:P2T|aa:P_G.1:G6S|aa:P_G.1:N7H|aa:P_G.1:E10K"},
	} {
		for _, format := range []string{"gb", "gff"} {
			regions := peptidesRegions(t, format, tc.opts)
			if got := writeLine(t, annotateRegions(t, peptidesRef, peptidesQuery, regions), false); got != tc.want {
				t.Errorf("%s, %s: got %q, want %q", tc.name, format, got, tc.want)
			}
		}
	}
}

// A change in a codon that no peptide covers (the stop codon) is reported under the CDS, numbered as in it
func TestProteinLevelUncovered(t *testing.T) {
	q := peptidesRef[:33] + "TAC" + peptidesRef[36:] // stop to Y
	for _, format := range []string{"gb", "gff"} {
		got := writeLine(t, annotateRegions(t, peptidesRef, q, peptidesRegions(t, format, ProteinOptions{})), false)
		if want := "aa:g:*12Y"; got != want {
			t.Errorf("%s: got %q, want %q", format, got, want)
		}
	}
}

// With --group-aa, the changes from an indel within one protein are one entry under it, and those from an
// indel across a cleavage site one entry under each protein, with its own residues (an unchanged residue
// between two changed ones included); a part with one residue, or an insertion, is written as without the flag
func TestProteinLevelGroups(t *testing.T) {
	gap := func(from, n int) string { return peptidesRef[:from] + strings.Repeat("-", n) + peptidesRef[from+n:] }
	insRef := peptidesRef[:12] + "---" + peptidesRef[12:]
	for _, tc := range []struct {
		name, ref, query, want string
	}{
		{"within a protein", peptidesRef, gap(27, 6), "aa:pepB:ET6--|del:28:6"},
		{"one residue each side", peptidesRef, gap(9, 6), "aa:pepA:S4-|del:10:6|aa:pepB1:R1-"},
		{"two residues each side", peptidesRef, gap(6, 12), "aa:pepA:FS3--|del:7:12|aa:pepB1:RG1--"},
		{"a substitution and a deletion across", peptidesRef, gap(7, 6), "aa:pepA:FS3C-|del:8:6|aa:pepB1:R1-"},
		{"insertion at the cleavage site", insRef, peptidesRef[:12] + "GCT" + peptidesRef[12:], "aa:pepA:4A|ins:12:3"},
		{"a substitution beside a deletion in the next protein", peptidesRef, peptidesRef[:9] + "TTC" + strings.Repeat("-", 6) + peptidesRef[18:], "aa:pepA:S4F|aa:pepB1:RG1--|del:13:6"},
	} {
		for _, format := range []string{"gb", "gff"} {
			got := writeLine(t, annotateRegions(t, tc.ref, tc.query, peptidesRegions(t, format, ProteinOptions{})), true)
			if got != tc.want {
				t.Errorf("%s, %s: got %q, want %q", tc.name, format, got, tc.want)
			}
		}
	}
}

// Peptides at the same positions (NCBI's SARS-CoV-2 annotation lists nsp1 to nsp10 under both polyproteins,
// with different protein IDs) are one: the first in the file
func TestProteinLevelRepeatedPeptides(t *testing.T) {
	gbText := strings.Replace(peptidesGenBank, "ORIGIN", `     mat_peptide     1..12
                     /gene="g"
                     /product="pepA"
                     /protein_id="P_A2.1"
ORIGIN`, 1)
	gb, err := genbank.ReadGenBank(strings.NewReader(gbText))
	if err != nil {
		t.Fatal(err)
	}
	for _, names := range []ProteinNames{NamesAnnotation, NamesID} {
		cds, _, err := RegionsFromGenbank(gb, len(peptidesRef), ProteinOptions{Names: names})
		if err != nil {
			t.Fatal(err)
		}
		got := writeLine(t, annotateRegions(t, peptidesRef, peptidesQuery, cds), false)
		if first := strings.Split(got, "|")[0]; first != "aa:pepA:P2T" && first != "aa:P_A.1:P2T" {
			t.Errorf("names %d: got %q, want one entry for pepA, under its first protein ID", names, got)
		}
		if strings.Contains(got, "P_A2.1") || strings.Count(got, "P2T") != 1 {
			t.Errorf("names %d: got %q", names, got)
		}
	}
}

// A peptide that lies in no CDS in frame is skipped with a warning, in GenBank and GFF3 alike (with
// --protein-level cds, peptides are not used, so there is no warning)
func TestPeptideInNoCDS(t *testing.T) {
	gbText := strings.Replace(peptidesGenBank, "ORIGIN", `     mat_peptide     14..25
                     /product="off"
ORIGIN`, 1)
	gb, err := genbank.ReadGenBank(strings.NewReader(gbText))
	if err != nil {
		t.Fatal(err)
	}
	var stderr bytes.Buffer
	old := gfio.Stderr
	gfio.Stderr = &stderr
	cds, _, err := RegionsFromGenbank(gb, len(peptidesRef), ProteinOptions{})
	gfio.Stderr = old
	if err != nil {
		t.Fatal(err)
	}
	if want := "warning: skipping genbank mat_peptide at 14..25: it does not lie in frame within a CDS\n"; stderr.String() != want {
		t.Errorf("got stderr %q, want %q", stderr.String(), want)
	}
	if len(cds) != 1 {
		t.Errorf("got %d CDSs, want 1", len(cds))
	}
	stderr.Reset()
	gfio.Stderr = &stderr
	g, err := gff.ReadGFF(strings.NewReader(strings.Replace(peptidesGFF, "##FASTA", "s\t.\tmature_protein_region_of_CDS\t14\t25\t.\t+\t.\tID=off;product=off\n##FASTA", 1)))
	if err != nil {
		gfio.Stderr = old
		t.Fatal(err)
	}
	cds, _, err = RegionsFromGFF(g, peptidesRef, ProteinOptions{})
	if err == nil {
		_, _, err = RegionsFromGFF(g, peptidesRef, ProteinOptions{Level: LevelCDS})
	}
	gfio.Stderr = old
	if err != nil {
		t.Fatal(err)
	}
	if want := "warning: skipping gff mature_protein_region_of_CDS \"off\" at 14..25: it does not lie in frame within a CDS\n"; stderr.String() != want {
		t.Errorf("got stderr %q, want %q", stderr.String(), want)
	}
	if len(cds) != 1 {
		t.Errorf("got %d CDSs, want 1", len(cds))
	}
}

// At --protein-level cds, a CDS without a name that has a named peptide in it is warned about, once: its amino
// acid changes are not reported at that level, though they are at the lowest, under its peptides. A named
// CDS, an unnamed one without named peptides, and the lowest level give no warning.
func TestUnnamedCDSWithPeptidesWarnsAtCDSLevel(t *testing.T) {
	unnamed := strings.Replace(peptidesGFF, "ID=cds-P_G.1;gene=g;Name=P_G.1;protein_id=P_G.1", "ID=pp", 1)
	unnamedPeptides := strings.NewReplacer(";product=pepA;protein_id=P_A.1", "", ";product=pepB;protein_id=P_B.1", "",
		";product=pepB1;protein_id=P_B1.1", "", ";product=pepX;protein_id=P_X.1", "").Replace(unnamed)
	const want = "warning: gff CDS \"pp\" at 1..36 has no name (gene, locus_tag, Name or protein_id), so its amino acid changes are not reported at --protein-level cds; at --protein-level lowest they are, under its peptides\n"
	for _, tc := range []struct {
		name, gff string
		level     ProteinLevel
		want      string
	}{
		{"unnamed CDS, cds level", unnamed, LevelCDS, want},
		{"unnamed CDS, lowest level", unnamed, LevelLowest, ""},
		{"named CDS, cds level", peptidesGFF, LevelCDS, ""},
		{"unnamed CDS and peptides, cds level", unnamedPeptides, LevelCDS, ""},
	} {
		g, err := gff.ReadGFF(strings.NewReader(tc.gff))
		if err != nil {
			t.Fatal(err)
		}
		var stderr bytes.Buffer
		old := gfio.Stderr
		gfio.Stderr = &stderr
		_, _, err = RegionsFromGFF(g, peptidesRef, ProteinOptions{Level: tc.level})
		gfio.Stderr = old
		if err != nil {
			t.Fatalf("%s: %v", tc.name, err)
		}
		if stderr.String() != tc.want {
			t.Errorf("%s: got stderr %q, want %q", tc.name, stderr.String(), tc.want)
		}
	}
}

// A peptide is named by its product, else its protein ID, else (GFF3) its Name, else its CDS's name; with
// --protein-names id, by its protein ID, else its product, else (GFF3) its Name
func TestPeptideNames(t *testing.T) {
	for _, tc := range []struct {
		gb, gff string // pepA's qualifiers and attributes
		names   ProteinNames
		want    string // the name codon 2's change is reported under
		gffWant string // if the GFF3 name differs (Name)
	}{
		{`/product="pepA"` + "\n" + `                     /protein_id="P_A.1"`, "product=pepA;protein_id=P_A.1;Name=nsp", NamesAnnotation, "pepA", ""},
		{`/protein_id="P_A.1"`, "protein_id=P_A.1;Name=nsp", NamesAnnotation, "P_A.1", ""},
		{`/note="x"`, "Name=nsp", NamesAnnotation, "g", "nsp"},
		{`/note="x"`, "note=x", NamesAnnotation, "g", ""},
		{`/product="pepA"` + "\n" + `                     /protein_id="P_A.1"`, "product=pepA;protein_id=P_A.1;Name=nsp", NamesID, "P_A.1", ""},
		{`/product="pepA"`, "product=pepA;Name=nsp", NamesID, "pepA", ""},
	} {
		gbText := strings.Replace(peptidesGenBank, `/product="pepA"`+"\n"+`                     /protein_id="P_A.1"`, tc.gb, 1)
		gb, err := genbank.ReadGenBank(strings.NewReader(gbText))
		if err != nil {
			t.Fatal(err)
		}
		cds, _, err := RegionsFromGenbank(gb, len(peptidesRef), ProteinOptions{Names: tc.names})
		if err != nil {
			t.Fatal(err)
		}
		want := "aa:" + tc.want + ":P2T"
		if tc.names == NamesID && tc.want == "g" {
			want = "aa:P_G.1:P2T"
		}
		if got := strings.Split(writeLine(t, annotateRegions(t, peptidesRef, peptidesQuery, cds), false), "|")[0]; got != want {
			t.Errorf("genbank %q: got %q, want %q", tc.gb, got, want)
		}
		gffText := strings.Replace(peptidesGFF, "product=pepA;protein_id=P_A.1", tc.gff, 1)
		g, err := gff.ReadGFF(strings.NewReader(gffText))
		if err != nil {
			t.Fatal(err)
		}
		cds, _, err = RegionsFromGFF(g, peptidesRef, ProteinOptions{Names: tc.names})
		if err != nil {
			t.Fatal(err)
		}
		if tc.gffWant != "" {
			want = "aa:" + tc.gffWant + ":P2T"
		}
		if got := strings.Split(writeLine(t, annotateRegions(t, peptidesRef, peptidesQuery, cds), false), "|")[0]; got != want {
			t.Errorf("gff %q: got %q, want %q", tc.gff, got, want)
		}
	}
}

// The values of --protein-level and --protein-names, in any case; others are errors
func TestParseProteinOptions(t *testing.T) {
	for _, tc := range []struct {
		level, names string
		want         ProteinOptions
		err          bool
	}{
		{"lowest", "annotation", ProteinOptions{}, false},
		{"CDS", "ID", ProteinOptions{Level: LevelCDS, Names: NamesID}, false},
		{"highest", "annotation", ProteinOptions{}, true},
		{"lowest", "product", ProteinOptions{}, true},
	} {
		got, err := ParseProteinOptions(tc.level, tc.names)
		if (err != nil) != tc.err || (!tc.err && got != tc.want) {
			t.Errorf("%q, %q: got %+v, %v", tc.level, tc.names, got, err)
		}
	}
}
