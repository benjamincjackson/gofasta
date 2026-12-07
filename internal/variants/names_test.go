package variants

import (
	"bytes"
	"slices"
	"strings"
	"testing"

	"github.com/benjamincjackson/gofasta/v2/internal/encoding"
	"github.com/benjamincjackson/gofasta/v2/internal/gfio"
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
	off := GetMSAOffsets(ref)
	refLen := len(refRow) - strings.Count(refRow, "-") // the reference's length, without its gap columns
	AS, err := GetVariantsPair(nil, ref, que, ungappedBases(ref), "q", 0, regions, codes(regions, refLen), off)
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

// Proteins that share a name but start at different positions are reported under their protein IDs, with a
// note on stderr; proteins that share a name and a first codon, or have no unique IDs, keep the name
func TestNameApart(t *testing.T) {
	cds := func(name, id string, first, strand int) Region {
		return Region{Name: name, ID: id, Strand: strand, Positions: []int{first, first + 1, first + 2}}
	}
	for _, tc := range []struct {
		name   string
		in     []Region
		want   []string
		stderr string
	}{
		{"different starts", []Region{cds("S", "YP_1.1", 10, 1), cds("S", "YP_2.1", 40, 1), cds("X", "YP_3.1", 70, 1)},
			[]string{"YP_1.1", "YP_2.1", "X"}, `info: proteins named "S" start at different positions, so their changes are reported under their protein IDs: YP_1.1, YP_2.1`},
		{"same start", []Region{cds("ORF1ab", "YP_1.1", 10, 1), cds("ORF1ab", "YP_2.1", 10, 1)},
			[]string{"ORF1ab", "ORF1ab"}, ""},
		{"same start, other strand", []Region{cds("g", "YP_1.1", 10, 1), cds("g", "YP_2.1", 10, -1)},
			[]string{"YP_1.1", "YP_2.1"}, "info: "},
		{"some share a start", []Region{cds("P", "YP_1.1", 10, 1), cds("P", "YP_2.1", 10, 1), cds("P", "YP_3.1", 31, 1)},
			[]string{"YP_1.1", "YP_2.1", "YP_3.1"}, "info: "},
		{"no ID", []Region{cds("S", "YP_1.1", 10, 1), cds("S", "", 40, 1)},
			[]string{"S", "S"}, `warning: proteins named "S" start at different positions, but have no unique protein IDs`},
		{"the same ID", []Region{cds("S", "YP_1.1", 10, 1), cds("S", "YP_1.1", 40, 1)},
			[]string{"S", "S"}, "warning: "},
	} {
		var stderr bytes.Buffer
		old := gfio.Stderr
		gfio.Stderr = &stderr
		items := make([]nameItem, len(tc.in))
		for i := range tc.in {
			items[i] = nameItem{&tc.in[i].Name, tc.in[i].ID, tc.in[i].Positions[0], tc.in[i].Strand}
		}
		nameApart(items)
		gfio.Stderr = old
		got := make([]string, len(tc.in))
		for i, r := range tc.in {
			got[i] = r.Name
		}
		if !slices.Equal(got, tc.want) {
			t.Errorf("%s: got names %q, want %q", tc.name, got, tc.want)
		}
		if (tc.stderr == "") != (stderr.Len() == 0) || !strings.Contains(stderr.String(), tc.stderr) {
			t.Errorf("%s: got stderr %q, want it to contain %q", tc.name, stderr.String(), tc.stderr)
		}
	}
}
