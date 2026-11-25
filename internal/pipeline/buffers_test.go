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
