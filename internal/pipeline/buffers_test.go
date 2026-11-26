package pipeline

import "testing"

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
	if n := len(b); n != 2 {
		t.Errorf("holds %d slices, want 2", n)
	}

	// it holds at least one
	if n := cap(NewBuffers[int](0)); n != 1 {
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
