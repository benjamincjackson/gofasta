package pipeline

import (
	"errors"
	"testing"
)

func TestBuffers(t *testing.T) {
	b := NewBuffers[int](2)
	if s := b.Get(); s != nil {
		t.Errorf("Get with nothing handed back = %v, want nil", s)
	}

	// a slice handed back comes back empty, with its array
	b.Put(make([]int, 5, 10))
	if got := b.Get(); len(got) != 0 || cap(got) != 10 {
		t.Errorf("Get = len %d cap %d, want len 0 cap 10", len(got), cap(got))
	}

	// a slice far bigger than what it held is dropped
	b.Put(make([]int, 1, 2000))
	if s := b.Get(); s != nil {
		t.Errorf("Get after handing back an oversized slice = cap %d, want nil", cap(s))
	}

	// nil is ignored, and a full Buffers drops what is handed back rather than block
	b.Put(nil)
	b.Put(make([]int, 1))
	b.Put(make([]int, 1))
	b.Put(make([]int, 1))
	if n := len(b.free); n != 2 {
		t.Errorf("holds %d slices, want 2", n)
	}

	// it holds at least one
	if n := cap(NewBuffers[int](0).free); n != 1 {
		t.Errorf("NewBuffers(0) holds up to %d, want 1", n)
	}
}

// In a test binary Put clears what it is handed, to its capacity, including a slice it does not keep
func TestBuffersPutClearsInTests(t *testing.T) {
	if !clearOnPut {
		t.Fatal("clearOnPut is false in a test binary")
	}
	b := NewBuffers[int](1)
	kept := []int{1, 2, 3, 4}
	b.Put(kept[:2])
	if kept[0] != 0 || kept[3] != 0 {
		t.Errorf("after Put the array holds %v, want it cleared", kept)
	}
	big := make([]int, 1, 2000)
	big[0], big = 7, big[:2000]
	big[1999] = 7
	b.Put(big[:1])
	if big[0] != 0 || big[1999] != 0 {
		t.Error("an oversized slice that is dropped was not cleared")
	}
}

// With a poison value, Put fills what it is handed with it instead of zeros (in a test binary), and the copy of a
// Buffers made by WithPoison shares the original's slices
func TestBuffersWithPoison(t *testing.T) {
	plain := NewBuffers[int](2)
	b := plain.WithPoison(-1)
	kept := []int{1, 2, 3}
	b.Put(kept[:1])
	if kept[0] != -1 || kept[2] != -1 {
		t.Errorf("after Put the array holds %v, want it filled with -1", kept)
	}
	if got := plain.Get(); cap(got) != 3 {
		t.Errorf("the slice handed back to the poisoned copy is not in the original (got cap %d)", cap(got))
	}
}

// HandBack hands a value's slices back once the sink has handled it, not before, whatever the sink returns; a
// reference the sink keeps by mistake reads zeros afterwards in a test binary (see Buffers)
func TestHandBack(t *testing.T) {
	type out struct {
		name string
		a, b []int
	}
	bufs := NewBuffers[int](4)
	var kept []int
	held := 0 // how many slices bufs holds before each call
	sinkErr := errors.New("sink failed")
	sink := HandBack(bufs, func(o out) [][]int { return [][]int{o.a, o.b} }, func(o out) error {
		if len(bufs.free) != held {
			t.Error("a slice was handed back before the sink handled the value")
		}
		kept = o.a // kept by mistake
		if o.name == "fails" {
			return sinkErr
		}
		return nil
	})
	if err := sink(out{name: "ok", a: []int{1, 2}, b: []int{3}}); err != nil {
		t.Fatal(err)
	}
	if len(bufs.free) != 2 {
		t.Errorf("%d slices handed back, want 2", len(bufs.free))
	}
	if kept[0] != 0 || kept[1] != 0 {
		t.Errorf("a reference kept by the sink reads %v after the hand-back, want zeros", kept)
	}
	held = len(bufs.free)
	if err := sink(out{name: "fails", a: []int{1}}); err != sinkErr {
		t.Errorf("got %v, want the sink's error", err)
	}
	if len(bufs.free) != 3 {
		t.Errorf("after a sink error, %d slices held, want 3 (handed back anyway; nil ignored)", len(bufs.free))
	}
}
