package variants

import (
	"bytes"
	"strings"
	"testing"

	"github.com/virus-evolution/gofasta/internal/encoding"
)

// annotateRegions runs GetVariantsPair on one pairwise alignment against the CDSs regions
func annotateRegions(t *testing.T, refRow, queRow string, regions []Region) AnnoStructs {
	t.Helper()
	EA := encoding.MakeEncodingArray()
	ref, que := []byte(refRow), []byte(queRow)
	for i := range ref {
		ref[i] = EA[ref[i]]
		que[i] = EA[que[i]]
	}
	off, _ := GetMSAOffsets(ref)
	AS, err := GetVariantsPair(nil, ref, que, ungappedBases(ref), "q", 0, regions, codes(regions, len(refRow)), off)
	if err != nil {
		t.Fatal(err)
	}
	return AS
}

// writeLine writes one query's variants with a LineWriter and returns the mutations column
func writeLine(t *testing.T, AS AnnoStructs, groupAA bool) string {
	t.Helper()
	var out bytes.Buffer
	lw, err := NewLineWriter(&out, ',', -1, -1, AllKinds, false, groupAA, "ref")
	if err != nil {
		t.Fatal(err)
	}
	if err := lw.Write(AS); err != nil {
		t.Fatal(err)
	}
	return strings.TrimPrefix(strings.Split(out.String(), "\n")[1], "q,")
}

// shortCDS is the first 18 bases of plusCDS, under the same name: two CDSs that share a name and a first
// codon, as ORF1a and ORF1ab in some SARS-CoV-2 GenBank files
func shortCDS() Region {
	r := plusCDS()
	r.Positions = r.Positions[:18]
	r.Stop = 18
	r.Translation = "MEFRHH*"
	return r
}

// A change that two CDSs with the same name and first codon both give is written once, also when it comes
// from an in-frame indel (whose entries are not next to each other in the CDSs' order), with or without
// --group-aa
func TestSameNameSameStartWrittenOnce(t *testing.T) {
	for _, tc := range []struct{ name, query string }{
		{"in-frame deletion", del(aaIndelRef, 5, 10)},
		{"SNP", snp(aaIndelRef, 4, "T")},
	} {
		for _, groupAA := range []bool{false, true} {
			want := writeLine(t, annotateRegions(t, aaIndelRef, tc.query, []Region{plusCDS()}), groupAA)
			got := writeLine(t, annotateRegions(t, aaIndelRef, tc.query, []Region{plusCDS(), shortCDS()}), groupAA)
			if got != want {
				t.Errorf("%s, --group-aa %v: got %q, want %q", tc.name, groupAA, got, want)
			}
		}
	}
}

// --aggregate counts a change that two CDSs with the same name and first codon give once per query
func TestSameNameSameStartAggregate(t *testing.T) {
	var out bytes.Buffer
	agg, err := NewAggregator(&out, ',', -1, -1, AllKinds, false, false, "ref")
	if err != nil {
		t.Fatal(err)
	}
	for i, q := range []string{del(aaIndelRef, 5, 10), aaIndelRef} {
		AS := annotateRegions(t, aaIndelRef, q, []Region{plusCDS(), shortCDS()})
		AS.Queryname, AS.Idx = "q"+string(rune('1'+i)), i
		if err := agg.Add(AS); err != nil {
			t.Fatal(err)
		}
	}
	if err := agg.Write(0); err != nil {
		t.Fatal(err)
	}
	for _, line := range strings.Split(strings.TrimSpace(out.String()), "\n")[1:] {
		if !strings.HasSuffix(line, ",0.500000000") {
			t.Errorf("every change is in one of the two queries: got %q", line)
		}
	}
}
