package gfio

import (
	"bytes"
	"io"
	"testing"
)

// linePrefixer starts every line with its prefix, however the writes divide the lines
func TestLinePrefixer(t *testing.T) {
	for _, writes := range [][]string{
		{"a\nb\n"},
		{"a", "\n", "b\n"},
		{"", "a\nb", "\n"},
		{"a\n", "", "b\n"},
	} {
		var out bytes.Buffer
		l := &linePrefixer{w: &out, prefix: []byte("gofasta x: "), atStart: true}
		for _, w := range writes {
			if n, err := io.WriteString(l, w); err != nil || n != len(w) {
				t.Fatalf("%q: wrote %d of %d (%v)", writes, n, len(w), err)
			}
		}
		if got, want := out.String(), "gofasta x: a\ngofasta x: b\n"; got != want {
			t.Errorf("writes %q: got %q, want %q", writes, got, want)
		}
	}
	var out bytes.Buffer
	l := &linePrefixer{w: &out, prefix: []byte("p: "), atStart: true}
	io.WriteString(l, "no newline")
	if got := out.String(); got != "p: no newline" {
		t.Errorf("a partial line: got %q", got)
	}
}
