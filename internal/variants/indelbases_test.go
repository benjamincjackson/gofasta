package variants

import (
	"strconv"
	"strings"
	"testing"
)

// indelsWithBases writes the indels among vs as KIND:POS:LEN:BASES
func indelsWithBases(vs []Variant) string {
	var s []string
	for _, v := range vs {
		switch v.Kind {
		case KindDel:
			s = append(s, "del:"+strconv.Itoa(v.Position)+":"+strconv.Itoa(v.Length)+":"+v.RefAl)
		case KindIns:
			s = append(s, "ins:"+strconv.Itoa(v.Position)+":"+strconv.Itoa(v.Length)+":"+v.QueAl)
		}
	}
	return strings.Join(s, "|")
}

// A deletion's RefAl is the deleted reference bases and an insertion's QueAl the inserted query bases,
// exactly as aligned (ambiguity codes and N kept), from both the annotated and the unannotated scans.
func TestIndelBases(t *testing.T) {
	for _, tc := range []struct{ ref, que, want string }{
		{"ACGT--ACGT", "ACGTNRACGT", "ins:4:2:NR"},
		// a column with a gap in both rows inside a deletion, and inside an insertion
		{"ACG-TACGT", "AC---ACGT", "del:3:2:GT"},
		{"AC---G", "ACT-AG", "ins:2:2:TA"},
		{"acgtac", "ac--ac", "del:3:2:GT"},
		// a deletion just before an insertion at the end, and an insertion before the first reference base
		{"ACGTAC--", "ACGT--GG", "del:5:2:AC|ins:6:2:GG"},
		{"--ACGT", "TTACGT", "ins:0:2:TT"},
		{"ACGTACGTACGTACGTAC", "ACG-ACGTACGT---TAC", "del:4:1:T|del:13:3:ACG"},
	} {
		ref, que := encodeString(tc.ref), encodeString(tc.que)
		refBases := ungappedBases(ref)
		if got := indelsWithBases(getIndelsPair(nil, ref, que, refBases)); got != tc.want {
			t.Errorf("%s / %s: getIndelsPair gave %q, want %q", tc.ref, tc.que, got, tc.want)
		}
		if got := indelsWithBases(getVariantsNoAnnotation(nil, ref, que, refBases)); got != tc.want {
			t.Errorf("%s / %s: getVariantsNoAnnotation gave %q, want %q", tc.ref, tc.que, got, tc.want)
		}
		// the counting pass leaves an insertion's bases out
		scanNoAnnotation(ref, que, refBases, false, func(v Variant) {
			if v.Kind == KindIns && v.QueAl != "" {
				t.Errorf("%s / %s: counting pass built the insertion's bases %q", tc.ref, tc.que, v.QueAl)
			}
		})
	}
}

func TestUngappedBases(t *testing.T) {
	if got := ungappedBases(encodeString("ac-GT--Nr")); got != "ACGTNR" {
		t.Errorf("got %q, want ACGTNR", got)
	}
}
