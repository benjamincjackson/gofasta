package variants

import (
	"os"
	"slices"
	"strings"
	"testing"

	"github.com/virus-evolution/gofasta/internal/fasta"
)

// The annotations in resources/ load without errors, and the hand-written SARS-CoV-2 ones define the proteins
// docs/variants.md (Your own annotation) says they do
func TestBundledAnnotations(t *testing.T) {
	load := func(name, format string, ref fasta.EncodedRecord) ([]Region, fasta.EncodedRecord) {
		t.Helper()
		f, err := os.Open("../../resources/" + name)
		if err != nil {
			t.Fatal(err)
		}
		defer f.Close()
		ref, cds, _, err := LoadAnnotation(f, format, ref, ProteinOptions{})
		if err != nil {
			t.Fatalf("%s: %v", name, err)
		}
		return cds, ref
	}
	_, ncbiRef := load("NC_045512.2.gb", "gb", fasta.EncodedRecord{})
	load("MN908947.gb", "gb", fasta.EncodedRecord{})
	load("NC_045512.2.gff3", "gff", ncbiRef) // NCBI's GFF3 has no sequence
	others := []string{"S", "ORF3a", "E", "M", "ORF6", "ORF7a", "ORF7b", "ORF8", "N", "ORF10"}
	// C14408T, nsp12's P323L, as each file reports it
	refRow := ncbiRef.Decode().Seq
	query := refRow[:14407] + "T" + refRow[14408:]
	for _, tc := range []struct {
		file   string
		want   []string
		change string
	}{
		{"NC_045512.2_ORF1a_ORF1b.gff3", append([]string{"ORF1a", "ORF1b"}, others...), "aa:ORF1b:P314L"},
		{"NC_045512.2_nsps.gff3", append(strings.Fields("nsp1 nsp2 nsp3 nsp4 nsp5 nsp6 nsp7 nsp8 nsp9 nsp10 nsp11 nsp12 nsp13 nsp14 nsp15 nsp16"), others...), "aa:nsp12:P323L"},
		{"NC_045512.2.gb", nil, "aa:RNA-dependent RNA polymerase:P323L"},
	} {
		format := "gff"
		if strings.HasSuffix(tc.file, ".gb") {
			format = "gb"
		}
		cds, _ := load(tc.file, format, fasta.EncodedRecord{})
		if got := writeLine(t, annotateRegions(t, refRow, query, cds), false); got != tc.change {
			t.Errorf("%s: C14408T is %q, want %q", tc.file, got, tc.change)
		}
		if tc.want == nil {
			continue
		}
		var got []string
		for _, r := range cds {
			got = append(got, r.Name)
		}
		if !slices.Equal(slices.Sorted(slices.Values(got)), slices.Sorted(slices.Values(tc.want))) {
			t.Errorf("%s: got proteins %q, want %q", tc.file, got, tc.want)
		}
	}
}
