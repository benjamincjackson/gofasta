package fasta

import (
	"bufio"
	"bytes"
	"fmt"
	"io"
	"os"
	"runtime/debug"
	"strings"
	"testing"
)

// FuzzReader: reading arbitrary bytes must neither panic nor loop forever, and must end.
func FuzzReader(f *testing.F) {
	for _, s := range []string{
		">a\nACGT\n>b\nAC-T\n", ">a\nAC\n>b", "", "\n", "AC\n>a\n",
		">a\r\nAC\r\n", ">a\n\nAC\n", ">a\nAC", ">a b c\nAC\nGT\n",
	} {
		f.Add([]byte(s))
	}
	f.Fuzz(func(t *testing.T, data []byte) {
		collect(data, func() {
			r := NewReader(bytes.NewReader(data))
			// each successful Read consumes at least one byte, so this bounds the loop
			for i := 0; i <= len(data)+1; i++ {
				_, err := r.Read()
				if err != nil {
					return
				}
			}
			t.Fatalf("Reader did not reach the end of %d bytes", len(data))
		})
	})
}

// referenceReader reads fasta records in the plainest way, a whole line at a time, to check Reader against
type referenceReader struct{ br *bufio.Reader }

func (r referenceReader) read() (Record, error) {
	line, err := r.br.ReadBytes('\n')
	if err != nil && !(err == io.EOF && len(line) > 0) {
		return Record{}, err
	}
	if line[0] != '>' {
		return Record{}, ErrBadlyFormedFasta
	}
	line = trimNewline(line)
	var FR Record
	if fields := bytes.Fields(line[1:]); len(fields) > 0 {
		FR.ID = string(fields[0])
	}
	FR.Description = string(line[1:])
	var seq []byte
	for {
		peek, err := r.br.Peek(1)
		if err == io.EOF || (err == nil && peek[0] == '>') {
			break
		}
		if err != nil {
			return Record{}, err
		}
		line, err := r.br.ReadBytes('\n')
		if err != nil && err != io.EOF {
			return Record{}, err
		}
		seq = append(seq, trimNewline(line)...)
	}
	FR.Seq = string(seq)
	return FR, nil
}

// FuzzReaderMatchesReference: Reader gives the same records and errors as referenceReader, whatever the size
// of its buffer (16 bytes, the smallest, splits most lines, and many "\r\n"s, across reads).
func FuzzReaderMatchesReference(f *testing.F) {
	for _, s := range []string{
		">a\nACGT\n>b\nAC-T\n", ">a\nAC\n>b", "", "\n", "AC\n>a\n", ">a\r\nAC\r\n", ">a\n\nAC\n", ">a\nAC",
		">a b c\nAC\nGT\n", "> \t x\u00a0y z\nACGTACGTACGTACGTACGTACGTACGT\r\nAC\n", ">\n", ">\r", "\r\n>a\n",
		">seq1 long description that is longer than sixteen bytes\n" + strings.Repeat("ACGT", 40) + "\r\n>s2\n",
	} {
		f.Add([]byte(s))
	}
	f.Fuzz(func(t *testing.T, data []byte) {
		for _, size := range []int{16, 17, 64, 4096} {
			want := referenceReader{bufio.NewReaderSize(bytes.NewReader(data), 4096)}
			got := newReaderSize(bytes.NewReader(data), size)
			for i := 0; i <= len(data)+1; i++ {
				w, werr := want.read()
				g, gerr := got.Read()
				if g != w || gerr != werr {
					t.Fatalf("buffer %d, record %d: got %+v, %v; want %+v, %v", size, i, g, gerr, w, werr)
				}
				if werr != nil {
					break
				}
			}
		}
	})
}

// FuzzGetAlignmentDims: getAlignmentDims on arbitrary bytes.
func FuzzGetAlignmentDims(f *testing.F) {
	for _, s := range []string{">a\nACGT\n>b\nAC-T\n", ">a\nAC\n>b\nACG\n", ">a\n", ""} {
		f.Add([]byte(s))
	}
	f.Fuzz(func(t *testing.T, data []byte) {
		collect(data, func() { _, _, _ = getAlignmentDims(bytes.NewReader(data)) })
	})
}

// collect runs fn on data. Normally a panic fails the fuzz test. With GOFASTA_FUZZ_COLLECT=DIR it is
// recovered and the first input seen for each distinct panic site is written to DIR instead, so one run
// can survey every distinct crash rather than stopping at the first.
func collect(data []byte, fn func()) {
	dir := os.Getenv("GOFASTA_FUZZ_COLLECT")
	if dir == "" {
		fn()
		return
	}
	defer func() {
		if r := recover(); r != nil {
			site := "?"
			for _, l := range strings.Split(string(debug.Stack()), "\n") {
				if i := strings.Index(l, "/gofasta/internal/"); i >= 0 && strings.HasPrefix(l, "\t") && !strings.Contains(l, "_test.go") {
					site = strings.Fields(l[i+len("/gofasta/"):])[0]
					break
				}
			}
			name := strings.NewReplacer("/", "_", ":", "_", ".", "_").Replace(fmt.Sprint(r, " ", site))
			if len(name) > 120 {
				name = name[:120]
			}
			_ = os.MkdirAll(dir, 0o755)
			_ = os.WriteFile(dir+"/"+name, data, 0o644)
		}
	}()
	fn()
}
