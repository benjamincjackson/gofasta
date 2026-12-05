package pipeline

import "testing"

// Buffers is a free list of slices, reused from record to record so that each grows to the size the records
// need once rather than for every record. It holds them in a channel rather than a sync.Pool, which drops what
// it holds at every garbage collection. The zero Buffers keeps nothing: Get returns nil and Put drops what it
// is handed.
//
// A slice handed back with Put is filled again for a later record, so nothing may keep a reference into it
// (a subslice, a pointer to an element, or a string made without copying) once it has been handed back. In a
// test binary, Put fills each slice it is handed, to its capacity, with the poison value (the zero value unless
// set with WithPoison), so that a reference kept by mistake reads it and shows up as wrong output, rather than
// as output that is only wrong when the slice happens to be reused.
type Buffers[T any] struct {
	free   chan []T
	poison T // what Put fills slices with in a test binary
}

// clearOnPut is true in a test binary (see Buffers)
var clearOnPut = testing.Testing()

// NewBuffers returns a Buffers that holds up to n slices: as many as can be in use at once (the number of
// workers, for a slice used only within work; MaxInFlight, for one that goes on to the sink).
func NewBuffers[T any](n int) Buffers[T] { return Buffers[T]{free: make(chan []T, max(n, 1))} }

// WithPoison returns b with v as the value a test binary fills handed-back slices with, for slices whose zero
// value is a legitimate value (such as an offset), where zeros would hide a reference kept by mistake.
func (b Buffers[T]) WithPoison(v T) Buffers[T] {
	b.poison = v
	return b
}

// Get returns an empty slice to fill: one that has been handed back, if there is one, else nil.
func (b Buffers[T]) Get() []T {
	select {
	case s := <-b.free:
		return s[:0]
	default:
		return nil
	}
}

// Put hands back a slice for reuse, once nothing uses what it holds any more. A slice far bigger than what it
// held is dropped, so that one record that needed a very big slice does not leave it in use for the records
// after it (a slice grown by append is at most about twice the size of what it holds).
func (b Buffers[T]) Put(s []T) {
	if s == nil {
		return
	}
	if clearOnPut {
		for i := range s[:cap(s)] {
			s[:cap(s)][i] = b.poison
		}
	}
	if cap(s) > 8*len(s)+1024 {
		return
	}
	select {
	case b.free <- s:
	default:
	}
}

// HandBack wraps sink so that, once it has handled a value, the slices the value owns (owned, which may be nil
// or hold nil slices) are handed back to b: for slices filled in a worker and then written by the sink. The
// sink must keep no reference into them once it returns. A value the sink is never called with (a record
// that failed) keeps its slices, which are then simply left to the garbage collector.
func HandBack[R, T any](b Buffers[T], owned func(R) [][]T, sink func(R) error) func(R) error {
	return func(r R) error {
		err := sink(r)
		for _, s := range owned(r) {
			b.Put(s)
		}
		return err
	}
}
