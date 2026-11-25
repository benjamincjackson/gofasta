package gfio

import (
	"bytes"
	"encoding/csv"
	"math/rand"
	"testing"
)

// AppendRow writes every row exactly as Go's encoding/csv does, with a comma or a tab as the delimiter, and
// AppendField gives the same from a []byte as from a string
func TestAppendRowMatchesEncodingCSV(t *testing.T) {
	pieces := []string{"", "a", "q1", "aa:S:D614G", "nuc:C241T|del:11288:9", ",", "\t", "\"", "\"\"", "\r", "\n", "\r\n",
		" ", " lead", "\u00a0nbsp", "\u2003em", "\\.", "\\", ".", "é", "gene,A", "erm(37)", "x\ty", ";", "|"}
	rng := rand.New(rand.NewSource(1))
	for iter := 0; iter < 20000; iter++ {
		fields := make([]string, 1+rng.Intn(4))
		for i := range fields {
			for k := rng.Intn(3); k >= 0; k-- {
				fields[i] += pieces[rng.Intn(len(pieces))]
			}
		}
		for _, sep := range []byte{Comma, Tab} {
			var want bytes.Buffer
			w := csv.NewWriter(&want)
			w.Comma = rune(sep)
			if err := w.Write(fields); err != nil {
				t.Fatal(err)
			}
			w.Flush()
			if got := AppendRow(nil, sep, fields...); !bytes.Equal(got, want.Bytes()) {
				t.Fatalf("fields %q, delimiter %q:\n got  %q\n want %q", fields, sep, got, want.Bytes())
			}
			for _, f := range fields {
				if a, b := AppendField(nil, f, sep), AppendField(nil, []byte(f), sep); !bytes.Equal(a, b) {
					t.Fatalf("field %q: string gives %q, []byte %q", f, a, b)
				}
			}
		}
	}
}

// A field gofasta writes normally needs no quoting, so it is written unchanged, with no allocation
func TestAppendFieldUnchanged(t *testing.T) {
	buf := make([]byte, 0, 64)
	for _, f := range []string{"q1", "nuc:C241T|aa:S:D614G(nuc:A23403G)|del:11288:9", "0.123456789", "q2;q3"} {
		if got := string(AppendField(buf[:0], f, Comma)); got != f {
			t.Errorf("%q: got %q", f, got)
		}
	}
	if n := testing.AllocsPerRun(100, func() { buf = AppendField(buf[:0], "nuc:C241T|del:11288:9", Comma) }); n != 0 {
		t.Errorf("AppendField allocates %v times per call", n)
	}
}
