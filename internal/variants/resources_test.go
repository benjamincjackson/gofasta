package variants

import (
	"os"
	"slices"
	"strings"
	"testing"

	"github.com/benjamincjackson/gofasta/v2/internal/encoding"
	"github.com/benjamincjackson/gofasta/v2/internal/fasta"
)

// The annotations in resources/ load without errors, and the hand-written SARS-CoV-2 ones define the proteins
// docs/variants.md (Your own annotation) says they do
func TestBundledAnnotations(t *testing.T) {
	type annotation struct {
		cds   []Region
		inter []int // the positions that are not coding, unnamed CDS lines left out of them
	}
	load := func(name, format string, ref fasta.EncodedRecord) (annotation, fasta.EncodedRecord) {
		t.Helper()
		f, err := os.Open("../../resources/" + name)
		if err != nil {
			t.Fatal(err)
		}
		defer f.Close()
		ref, cds, inter, err := LoadAnnotation(f, format, ref, ProteinOptions{})
		if err != nil {
			t.Fatalf("%s: %v", name, err)
		}
		return annotation{cds, inter}, ref
	}
	_, ncbiRef := load("NC_045512.2.gb", "gb", fasta.EncodedRecord{})
	load("MN908947.gb", "gb", fasta.EncodedRecord{})
	load("NC_045512.2.gff3", "gff", ncbiRef) // NCBI's GFF3 has no sequence
	refRow := ncbiRef.Decode().Seq
	annotate := func(a annotation, query string) string {
		t.Helper()
		EA := encoding.MakeEncodingArray()
		ref, que := []byte(refRow), []byte(query)
		for i := range ref {
			ref[i], que[i] = EA[ref[i]], EA[que[i]]
		}
		off := GetMSAOffsets(ref)
		AS, err := GetVariantsPair(nil, ref, que, ungappedBases(ref), "q", 0, a.cds, a.inter, off)
		if err != nil {
			t.Fatal(err)
		}
		return writeLine(t, AS, false)
	}
	others := []string{"S", "ORF3a", "E", "M", "ORF6", "ORF7a", "ORF7b", "ORF8", "N", "ORF10"}
	// T21553C, in pp1ab's stop codon, which no nsp covers: not reported with the hand-written nsps, whose
	// polyproteins are unnamed CDS lines (protein-coding, their amino acid changes not reported); under the CDS
	// with the others
	stop := refRow[:21552] + "C" + refRow[21553:]
	for _, tc := range []struct{ file, format, want string }{
		{"NC_045512.2_nsps.gff3", "gff", ""},
		{"NC_045512.2_ORF1a_ORF1b.gff3", "gff", "aa:ORF1b:*2696Q"},
		{"NC_045512.2.gb", "gb", "aa:ORF1ab:*7097Q"},
	} {
		a, _ := load(tc.file, tc.format, fasta.EncodedRecord{})
		if got := annotate(a, stop); got != tc.want {
			t.Errorf("%s: T21553C is %q, want %q", tc.file, got, tc.want)
		}
	}

	// A21554G, in the same stop codon but synonymous (TAA to TGA): nuc:, with every annotation, as a change
	// that leaves the amino acid unchanged is in any CDS, named or not
	synonymous := refRow[:21553] + "G" + refRow[21554:]
	for _, tc := range []struct{ file, format string }{
		{"NC_045512.2_nsps.gff3", "gff"}, {"NC_045512.2_ORF1a_ORF1b.gff3", "gff"}, {"NC_045512.2.gb", "gb"},
	} {
		a, _ := load(tc.file, tc.format, fasta.EncodedRecord{})
		if got, want := annotate(a, synonymous), "nuc:A21554G"; got != want {
			t.Errorf("%s: A21554G is %q, want %q", tc.file, got, want)
		}
	}

	// C14408T, nsp12's P323L, as each file reports it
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
		a, _ := load(tc.file, format, fasta.EncodedRecord{})
		if got := annotate(a, query); got != tc.change {
			t.Errorf("%s: C14408T is %q, want %q", tc.file, got, tc.change)
		}
		if tc.want == nil {
			continue
		}
		var got []string
		for _, r := range a.cds {
			if r.Name == "" {
				continue // an unnamed CDS line: coding, not reported
			}
			got = append(got, r.Name)
		}
		if !slices.Equal(slices.Sorted(slices.Values(got)), slices.Sorted(slices.Values(tc.want))) {
			t.Errorf("%s: got proteins %q, want %q", tc.file, got, tc.want)
		}
	}
}
