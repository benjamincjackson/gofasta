package genbank

import (
	"bytes"
	"os"
	"reflect"
	"strings"
	"testing"
)

func TestHasAttribute(t *testing.T) {
	f := GenbankFeature{
		Feature:  "CDS",
		Location: Location{Representation: "1..6"},
		Info: map[string][]string{
			"translation": {"MM"},
		},
	}

	if !f.HasAttribute("translation") {
		t.Errorf("Problem in TestHasAttribute()")
	}

	if f.HasAttribute("gene") {
		t.Errorf("Problem in TestHasAttribute()")
	}
}

func TestParseGenbankFEATURES(t *testing.T) {
	lines := []string{"      source          1..8959",
		"                     /organism=\"Homo sapiens\"",
		"                     /db_xref=\"taxon:9606\"",
		"                     /mol_type=\"genomic DNA\"",
		"      gene            212..8668",
		"                      /gene=\"NF1\"",
		"      CDS             212..8668",
		"                      /gene=\"NF1\"",
		"                      /note=\"putative\"",
		"                      /codon_start=1",
		"                      /product=\"GAP-related protein\"",
		"                      /protein_id=\"AAA59924.1\"",
		"                      /translation=\"MAAHRPVEWVQAVVSRFDEQLPIKTGQQNTHTKVSTE",
		"                      MAAHRPVEWVQAVVSRFDEQLPIKTGQQNTHTKVSTE\"",
	}

	feats, _ := parseGenbankFEATURES(lines)
	if !reflect.DeepEqual(feats, []GenbankFeature{
		GenbankFeature{
			Feature:  "source",
			Location: Location{Representation: "1..8959"},
			Info: map[string][]string{
				"organism": {"Homo sapiens"},
				"db_xref":  {"taxon:9606"},
				"mol_type": {"genomic DNA"},
			},
		},
		GenbankFeature{
			Feature:  "gene",
			Location: Location{Representation: "212..8668"},
			Info: map[string][]string{
				"gene": {"NF1"},
			},
		},
		GenbankFeature{
			Feature:  "CDS",
			Location: Location{Representation: "212..8668"},
			Info: map[string][]string{
				"gene":        {"NF1"},
				"note":        {"putative"},
				"codon_start": {"1"},
				"product":     {"GAP-related protein"},
				"protein_id":  {"AAA59924.1"},
				"translation": {"MAAHRPVEWVQAVVSRFDEQLPIKTGQQNTHTKVSTEMAAHRPVEWVQAVVSRFDEQLPIKTGQQNTHTKVSTE"},
			},
		},
	}) {
		t.Errorf("Problem in TestParseGenbankFEATURES()")
	}
}

func TestParseGenbankORIGIN(t *testing.T) {
	lines := []string{
		"        1 cgttatttaa ggtgttacat agttctatgg aaatagggtc tatacctttc gccttacaat",
		"       61 gtaatttctt",
	}

	origin := parseGenbankORIGIN(lines)

	if !reflect.DeepEqual(origin, []byte("cgttatttaaggtgttacatagttctatggaaatagggtctatacctttcgccttacaatgtaatttctt")) {
		t.Errorf("Problem in TestParseGenbankORIGIN()")
	}
}

func TestReadGenbank(t *testing.T) {
	data := []byte(`FEATURES             Location/Qualifiers
      source          1..8959
                     /organism="Homo sapiens"
                     /db_xref="taxon:9606"
                     /mol_type="genomic DNA"
      gene            212..8668
                      /gene="NF1"
      CDS             212..8668
                      /gene="NF1"
                      /note="putative"
                      /codon_start=1
                      /product="GAP-related protein"
                      /protein_id="AAA59924.1"
                      /translation="MAAHRPVEWVQAVVSRFDEQLPIKTGQQNTHTKVSTE
                      MAAHRPVEWVQAVVSRFDEQLPIKTGQQNTHTKVSTE"
ORIGIN                                
        1 cgttatttaa ggtgttacat agttctatgg aaatagggtc tatacctttc gccttacaat
       61 gtaatttctt
`)

	reader := bytes.NewReader(data)

	gb, err := ReadGenBank(reader)
	if err != nil {
		t.Error(err)
	}

	desiredResult := Genbank{}
	desiredResult.FEATURES = []GenbankFeature{
		GenbankFeature{
			Feature:  "source",
			Location: Location{Representation: "1..8959"},
			Info: map[string][]string{
				"organism": {"Homo sapiens"},
				"db_xref":  {"taxon:9606"},
				"mol_type": {"genomic DNA"},
			},
		},
		GenbankFeature{
			Feature:  "gene",
			Location: Location{Representation: "212..8668"},
			Info: map[string][]string{
				"gene": {"NF1"},
			},
		},
		GenbankFeature{
			Feature:  "CDS",
			Location: Location{Representation: "212..8668"},
			Info: map[string][]string{
				"gene":        {"NF1"},
				"note":        {"putative"},
				"codon_start": {"1"},
				"product":     {"GAP-related protein"},
				"protein_id":  {"AAA59924.1"},
				"translation": {"MAAHRPVEWVQAVVSRFDEQLPIKTGQQNTHTKVSTEMAAHRPVEWVQAVVSRFDEQLPIKTGQQNTHTKVSTE"},
			},
		},
	}
	desiredResult.ORIGIN = []byte("cgttatttaaggtgttacatagttctatggaaatagggtctatacctttcgccttacaatgtaatttctt")

	if !reflect.DeepEqual(gb, desiredResult) {
		t.Errorf("Problem in TestReadGenbank()")
	}
}

func TestReadGenbankAccessionAndVersion(t *testing.T) {
	for _, tc := range []struct{ header, accession, version string }{
		{"ACCESSION   MN908947\nVERSION     MN908947.3\n", "MN908947", "MN908947.3"},
		// secondary accessions after the primary one, an older VERSION line with a GI number, and an
		// ACCESSION that runs onto a second line
		{"ACCESSION   U00096 AE000111-AE000510\nVERSION     U00096.3  GI:545778205\n", "U00096", "U00096.3"},
		{"ACCESSION   NC_045512\n            NC_000001\nVERSION     NC_045512.2\n", "NC_045512", "NC_045512.2"},
		// no lines, or lines with no value
		{"", "", ""},
		{"ACCESSION\nVERSION\n", "", ""},
	} {
		in := "LOCUS       X 8 bp DNA linear VRL 01-JAN-2020\n" + tc.header +
			"FEATURES             Location/Qualifiers\n     source          1..8\nORIGIN\n        1 acgtacgt\n//\n"
		gb, err := ReadGenBank(strings.NewReader(in))
		if err != nil {
			t.Fatalf("%q: %v", tc.header, err)
		}
		if gb.ACCESSION != tc.accession || gb.VERSION != tc.version {
			t.Errorf("%q: got ACCESSION %q VERSION %q, want %q %q", tc.header, gb.ACCESSION, gb.VERSION, tc.accession, tc.version)
		}
		if string(gb.ORIGIN) != "acgtacgt" || len(gb.FEATURES) != 1 {
			t.Errorf("%q: the other fields changed: ORIGIN %q, %d features", tc.header, gb.ORIGIN, len(gb.FEATURES))
		}
	}

	f, err := os.Open("../../resources/MN908947.gb")
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	gb, err := ReadGenBank(f)
	if err != nil {
		t.Fatal(err)
	}
	if gb.ACCESSION != "MN908947" || gb.VERSION != "MN908947.3" {
		t.Errorf("MN908947.gb: got ACCESSION %q VERSION %q", gb.ACCESSION, gb.VERSION)
	}
}
