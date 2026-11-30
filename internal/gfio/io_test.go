package gfio

import (
	"bufio"
	"bytes"
	"compress/gzip"
	"errors"
	"io"
	"os"
	"path/filepath"
	"strconv"
	"strings"
	"testing"
)

func TestOpenIn(t *testing.T) {
	_, err := OpenIn("not/a/file.whatever", "-r / --reference")
	if err == nil || err.Error() != "open -r / --reference not/a/file.whatever: no such file or directory" {
		t.Error(err)
	}
	if f, err := OpenIn("stdin", "x"); err != nil || f.(readCloser).Closer != os.Stdin {
		t.Errorf("stdin: got %v, %v", f, err)
	}
}

// gzipped writes text as gzip, in members of at most n bytes (several members, as bgzip writes)
func gzipped(t *testing.T, text string, n int) []byte {
	t.Helper()
	var b bytes.Buffer
	for i := 0; i < len(text); i += n {
		zw := gzip.NewWriter(&b)
		zw.Write([]byte(text[i:min(i+n, len(text))]))
		if err := zw.Close(); err != nil {
			t.Fatal(err)
		}
	}
	return b.Bytes()
}

// A gzipped file is decompressed whatever it is called, can be read again from its start, and an
// uncompressed one is returned as its *os.File
func TestOpenInGzip(t *testing.T) {
	dir := t.TempDir()
	text := ">a\nACGT\n>b\nTTTT\n"
	for name, content := range map[string][]byte{
		"plain.fasta":   []byte(text),
		"one.fasta.gz":  gzipped(t, text, len(text)),
		"many.fasta.gz": gzipped(t, text, 5),
		"no_suffix.fa":  gzipped(t, text, len(text)),
		"short.fasta":   []byte(">"),
		"empty.fasta":   nil,
	} {
		path := filepath.Join(dir, name)
		if err := os.WriteFile(path, content, 0o644); err != nil {
			t.Fatal(err)
		}
		f, err := OpenIn(path, "--x")
		if err != nil {
			t.Fatalf("%s: %v", name, err)
		}
		want := text
		if !bytes.HasPrefix(content, []byte{0x1f, 0x8b}) {
			want = string(content)
			if _, ok := f.(*os.File); !ok {
				t.Errorf("%s: uncompressed, but not returned as an *os.File", name)
			}
		}
		for pass := 1; pass <= 2; pass++ {
			got, err := io.ReadAll(f)
			if err != nil || string(got) != want {
				t.Errorf("%s, read %d: got %q, %v, want %q", name, pass, got, err, want)
			}
			if _, err := f.(io.Seeker).Seek(0, io.SeekStart); err != nil {
				t.Errorf("%s: seeking to the start: %v", name, err)
			}
		}
		f.Close()
	}
}

// A path that is a pipe (a FIFO, /dev/stdin, a shell's <(...)) is read once, plain or gzipped, and is not
// offered as an io.Seeker
func TestOpenInPipe(t *testing.T) {
	text := ">a\nACGT\n>b\nTTTT\n"
	for name, content := range map[string][]byte{
		"plain":   []byte(text),
		"gzipped": gzipped(t, text, 5),
	} {
		r, w, err := os.Pipe()
		if err != nil {
			t.Fatal(err)
		}
		go func() {
			w.Write(content)
			w.Close()
		}()
		path := "/dev/fd/" + strconv.Itoa(int(r.Fd()))
		f, err := OpenIn(path, "--x")
		if err != nil {
			t.Fatalf("%s: %v", name, err)
		}
		if _, ok := f.(io.Seeker); ok {
			t.Errorf("%s: a pipe is returned as an io.Seeker", name)
		}
		got, err := io.ReadAll(f)
		if err != nil || string(got) != text {
			t.Errorf("%s: got %q, %v, want %q", name, got, err, text)
		}
		f.Close()
		r.Close()
	}
}

// A corrupt gzip header is an error naming the flag
func TestOpenInBadGzip(t *testing.T) {
	path := filepath.Join(t.TempDir(), "bad.gz")
	if err := os.WriteFile(path, []byte{0x1f, 0x8b, 0, 0}, 0o644); err != nil {
		t.Fatal(err)
	}
	if _, err := OpenIn(path, "-q / --query"); err == nil || !strings.Contains(err.Error(), "-q / --query") {
		t.Errorf("got %v, want an error naming -q / --query", err)
	}
}

func TestOpenOutStdout(t *testing.T) {
	if o, err := OpenOut("stdout"); err != nil || o.f != os.Stdout {
		t.Errorf("stdout: got %v, %v", o, err)
	}
}

func TestCloseOutWritesTheBuffer(t *testing.T) {
	path := filepath.Join(t.TempDir(), "out.txt")
	o, err := OpenOut(path)
	if err != nil {
		t.Fatal(err)
	}
	if _, err := o.WriteString("written\n"); err != nil {
		t.Fatal(err)
	}
	// even after an error, what was written reaches the file, and the error is kept
	first := errors.New("first")
	got := first
	CloseOut(o, &got)
	if got != first {
		t.Errorf("an existing error must not be overwritten: got %v", got)
	}
	if b, err := os.ReadFile(path); err != nil || string(b) != "written\n" {
		t.Errorf("file holds %q, %v; want the buffered text", b, err)
	}
}

func TestCloseOutReportsWriteError(t *testing.T) {
	f, err := os.CreateTemp(t.TempDir(), "x")
	if err != nil {
		t.Fatal(err)
	}
	f.Close() // already closed, so writing the buffer (and closing) fails
	o := &Out{Writer: bufio.NewWriter(f), f: f}
	o.WriteString("lost")
	var got error
	CloseOut(o, &got)
	if got == nil {
		t.Errorf("expected the error from writing the buffer")
	}

	// with nothing buffered, the close error is reported
	o = &Out{Writer: bufio.NewWriter(f), f: f}
	got = nil
	CloseOut(o, &got)
	if got == nil {
		t.Errorf("expected the close error")
	}
}
