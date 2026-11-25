package gfio

import (
	"io"
	"os"
	"sync"
)

// Stderr is where gofasta's packages write their warnings and notes: os.Stderr, with each line starting with
// the running command's name once SetStderrPrefix has been called (so that, when several commands write to one
// terminal, as in a pipeline, each line says which wrote it)
var Stderr io.Writer = os.Stderr

// SetStderrPrefix makes Stderr write to os.Stderr with prefix at the start of each line
func SetStderrPrefix(prefix string) {
	Stderr = &linePrefixer{w: os.Stderr, prefix: []byte(prefix), atStart: true}
}

// linePrefixer writes to w with prefix at the start of each line. Writes may come from several goroutines and
// end part of the way through a line; a line's prefix is written when its first byte is.
type linePrefixer struct {
	mu      sync.Mutex
	w       io.Writer
	prefix  []byte
	atStart bool
	buf     []byte
}

// Write writes p, adding the prefix at the start of each line; it reports len(p) written if every byte was
func (l *linePrefixer) Write(p []byte) (int, error) {
	l.mu.Lock()
	defer l.mu.Unlock()
	l.buf = l.buf[:0]
	for _, c := range p {
		if l.atStart {
			l.buf = append(l.buf, l.prefix...)
			l.atStart = false
		}
		l.buf = append(l.buf, c)
		if c == '\n' {
			l.atStart = true
		}
	}
	if _, err := l.w.Write(l.buf); err != nil {
		return 0, err
	}
	return len(p), nil
}
