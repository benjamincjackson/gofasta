package variants

import (
	"fmt"
	"reflect"
	"strings"
	"testing"

	"github.com/benjamincjackson/gofasta/internal/fasta"
)

func TestGetIndelsPair(t *testing.T) {

	ref, err := fasta.Record{Seq: "ATG---ATGATGAT"}.Encode()
	if err != nil {
		t.Error(err)
	}
	refSeq := ref.Seq
	que, err := fasta.Record{Seq: "ATGATGAT--TG--"}.Encode()
	if err != nil {
		t.Error(err)
	}
	queSeq := que.Seq

	indels := getIndelsPair(nil, refSeq, queSeq, ungappedBases(refSeq))

	desiredResultV := []Variant{
		Variant{Position: 3, Kind: KindIns, Length: 3, QueAl: "ATG"},
		Variant{Position: 6, Kind: KindDel, Length: 2, RefAl: "GA"},
	}

	if !reflect.DeepEqual(desiredResultV, indels) {
		t.Errorf("Problem in TestGetIndelsPair()")
		fmt.Println(indels)
	}

	s := make([]string, 0)

	for _, v := range indels {
		temp, _ := FormatVariant(v, false)
		s = append(s, temp)
	}

	desiredResultS := []string{"ins:3:3", "del:6:2"}

	if !reflect.DeepEqual(desiredResultS, s) {
		t.Errorf("Problem in TestGetIndelsPair()")
		fmt.Println(s)
	}
}

func TestGetNucsPair(t *testing.T) {

	ref, err := fasta.Record{Seq: "ATGA-TGACC"}.Encode()
	if err != nil {
		t.Error(err)
	}
	refSeq := ref.Seq

	que, err := fasta.Record{Seq: "TTGA-TGSCS"}.Encode()
	if err != nil {
		t.Error(err)
	}
	queSeq := que.Seq

	offsetRefCoord, _ := GetMSAOffsets(refSeq)

	nucs := getNucsPair(nil, refSeq, queSeq, []int{1, 2, 3, 4, 5, 6, 7, 8, 9}, offsetRefCoord)

	desiredResultV := []Variant{
		Variant{RefAl: "A", QueAl: "T", Position: 1, Kind: KindNuc},
		Variant{RefAl: "A", QueAl: "S", Position: 7, Kind: KindNuc},
	}

	if !reflect.DeepEqual(desiredResultV, nucs) {
		t.Errorf("Problem in TestGetNucsPair()")
		fmt.Println(nucs)
	}

	s := make([]string, 0)

	for _, v := range nucs {
		temp, _ := FormatVariant(v, false)
		s = append(s, temp)
	}

	desiredResultS := []string{"nuc:A1T", "nuc:A7S"}

	if !reflect.DeepEqual(desiredResultS, s) {
		t.Errorf("Problem in TestGetNucsPair()")
		fmt.Println(s)
	}
}

func TestGetAAsPair(t *testing.T) {

	ref, err := fasta.Record{Seq: "ATG-TCTAGACCC"}.Encode()
	if err != nil {
		t.Error(err)
	}
	refSeq := ref.Seq

	que, err := fasta.Record{Seq: "ATGATGTAGAAAA"}.Encode()
	if err != nil {
		t.Error(err)
	}
	queSeq := que.Seq

	r := Region{Name: "nspX", Start: 1, Stop: 12, Translation: "MSRP", Strand: 1, Positions: []int{1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12}}

	offsetRefCoord, _ := GetMSAOffsets(refSeq)

	AAs := getAAsPair(nil, refSeq, queSeq, r, offsetRefCoord, nil, nil)

	desiredResultV := []Variant{
		Variant{RefAl: "S", QueAl: "C", Position: 4, Codon: [3]int{4, 5, 6}, Kind: KindAA, SNPs: "nuc:C5G", Residue: 2, Feature: "nspX"},
		Variant{RefAl: "P", QueAl: "K", Position: 10, Codon: [3]int{10, 11, 12}, Kind: KindAA, SNPs: "nuc:C10A;nuc:C11A;nuc:C12A", Residue: 4, Feature: "nspX"},
	}

	if !reflect.DeepEqual(desiredResultV, AAs) {
		t.Errorf("Problem in TestGetAAsPair()")
		fmt.Println(AAs)
	}

	s := make([]string, 0)

	for _, v := range AAs {
		temp, _ := FormatVariant(v, false)
		s = append(s, temp)
	}

	desiredResultS := []string{"aa:nspX:S2C", "aa:nspX:P4K"}

	if !reflect.DeepEqual(desiredResultS, s) {
		t.Errorf("Problem in TestGetAAsPair()")
		fmt.Println(s)
	}

	s = make([]string, 0)

	for _, v := range AAs {
		temp, _ := FormatVariant(v, true)
		s = append(s, temp)
	}

	desiredResultS = []string{"aa:nspX:S2C(nuc:C5G)", "aa:nspX:P4K(nuc:C10A;nuc:C11A;nuc:C12A)"}

	if !reflect.DeepEqual(desiredResultS, s) {
		t.Errorf("Problem in TestGetAAsPair()")
		fmt.Println(s)
	}
}

// A deletion of the reference's first or last bases is reported when the query has bases beyond it (an
// insertion before the reference's start or after its end), and not when it is the query's own leading or
// trailing gap; the path without an annotation gives the same indels.
func TestIndelsAtTheEnds(t *testing.T) {
	for _, tc := range []struct{ ref, que, want string }{
		{"--ACGTAC", "TT--GTAC", "ins:0:2|del:1:2"}, // bases before the reference's start, then a deletion
		{"ACGTAC--", "ACGT--TT", "del:5:2|ins:6:2"}, // a deletion, then bases after the reference's end
		{"--ACGTAC--", "TT--GT--GG", "ins:0:2|del:1:2|del:5:2|ins:6:2"},
		{"ACGTAC", "--GTAC", ""},     // the query's own leading gap
		{"ACGTAC", "ACGT--", ""},     // and trailing gap
		{"--ACGTAC", "----GTAC", ""}, // (other queries' insertion columns are not bases)
		{"ACGTAC--", "ACGT----", ""},
		// inserted bases end a deletion, so one next to them is reported even if the other side of the
		// insertion runs to the end
		{"GA-C", "G-T-", "del:2:1|ins:2:1"},
		{"C-AG", "-T-G", "ins:1:1|del:2:1"},
		{"GA-CG", "G-T-G", "del:2:1|ins:2:1|del:3:1"},
	} {
		ref, err := fasta.Record{Seq: tc.ref}.Encode()
		if err != nil {
			t.Fatal(err)
		}
		que, err := fasta.Record{Seq: tc.que}.Encode()
		if err != nil {
			t.Fatal(err)
		}
		var got, gotNoAnno []string
		for _, v := range getIndelsPair(nil, ref.Seq, que.Seq, ungappedBases(ref.Seq)) {
			s, _ := FormatVariant(v, false)
			got = append(got, s)
		}
		scanNoAnnotation(ref.Seq, que.Seq, ungappedBases(ref.Seq), true, func(v Variant) {
			if v.Kind != KindNuc {
				s, _ := FormatVariant(v, false)
				gotNoAnno = append(gotNoAnno, s)
			}
		})
		if g := strings.Join(got, "|"); g != tc.want {
			t.Errorf("%s / %s: got %q, want %q", tc.ref, tc.que, g, tc.want)
		}
		if g := strings.Join(gotNoAnno, "|"); g != tc.want {
			t.Errorf("%s / %s (no annotation): got %q, want %q", tc.ref, tc.que, g, tc.want)
		}
	}
}
