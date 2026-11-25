package pipeline

// Buffers is a free list of slices, reused from record to record so that each grows to the size the records
// need once rather than for every record. It is a channel rather than a sync.Pool, which drops what it holds
// at every garbage collection.
type Buffers[T any] chan []T

// NewBuffers returns a Buffers that holds up to n slices: as many as can be in use at once (the number of
// workers, for a slice used only within work; MaxInFlight, for one that goes on to the sink).
func NewBuffers[T any](n int) Buffers[T] { return make(chan []T, max(n, 1)) }

// Get returns an empty slice to fill: one that has been handed back, if there is one, else nil.
func (b Buffers[T]) Get() []T {
	select {
	case s := <-b:
		return s[:0]
	default:
		return nil
	}
}

// Put hands back a slice for reuse, once nothing uses what it holds any more. A slice far bigger than what it
// held is dropped, so that one record that needed a very big slice does not leave it in use for the records
// after it (a slice grown by append is at most about twice the size of what it holds).
func (b Buffers[T]) Put(s []T) {
	if s == nil || cap(s) > 8*len(s)+1024 {
		return
	}
	select {
	case b <- s:
	default:
	}
}
