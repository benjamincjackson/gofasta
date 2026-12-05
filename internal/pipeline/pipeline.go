/*
Package pipeline processes a stream of records concurrently and hands the results on in input order.

Records are read one at a time, processed on several goroutines, and passed to a sink, which is called
from the goroutine that called Run, one record at a time, in the order the records were read. Every
record travels as a Result, which carries any error from reading or processing it, and every Result
reaches the sink (unless the pipeline is stopped), so the sink is the one place that decides what to do
with failed records: stop at the first (FirstError, or a strict Handler), or warn about them, skip them
and carry on (Handler).

Errors from reading (next) arrive as a *ReadError and end the input: a Handler always treats them as
fatal. Errors from processing a record (work) belong to that record; wrapping them with Named gives the
record's name to the warning. A panic in work also belongs to its record: it becomes that record's error,
as a *RecordPanicError. Errors from work on a record with a RecordName method are named with it (see Namer).

The number of records between reading and the sink is bounded, so a record that is slow to process does
not let the others pile up without limit.
*/
package pipeline

import (
	"context"
	"errors"
	"fmt"
	"io"
	"runtime/debug"
	"sync"
	"sync/atomic"
)

// Result is one record on its way through a pipeline.
type Result[T any] struct {
	Idx int   // 0-based position of the record in the input
	Val T     // the processed record (the zero value if Err is set)
	Err error // why the record could not be read or processed, if it could not
}

// ReadError is the error of a Result whose record could not be read. Reading stops after it.
type ReadError struct {
	Err error
}

// Error is the read error's message
func (e *ReadError) Error() string { return e.Err.Error() }

// Unwrap returns the read error
func (e *ReadError) Unwrap() error { return e.Err }

// RecordError is the error of one record that could not be processed, with the record's name.
type RecordError struct {
	Name string
	Err  error
}

// Error is the record's error's message, without the name (which the caller adds where it reports it)
func (e *RecordError) Error() string { return e.Err.Error() }

// Unwrap returns the record's error
func (e *RecordError) Unwrap() error { return e.Err }

// Named attaches a record's name to the error from processing it (nil stays nil).
func Named(name string, err error) error {
	if err == nil {
		return nil
	}
	return &RecordError{Name: name, Err: err}
}

// Namer is implemented by records that know their own name. An error from work on a record that is a Namer
// (including a panic) is named with it (see Named), unless it already has a name, so that the warning or
// error about it can say which record it was.
type Namer interface {
	RecordName() string
}

// RecordPanicError is the error of a record whose work panicked. It holds the panic value and the stack of
// the goroutine that panicked.
type RecordPanicError struct {
	Value any
	Stack []byte
}

// Error is "panic: " and the panic value
func (p *RecordPanicError) Error() string { return fmt.Sprintf("panic: %v", p.Value) }

// Unwrap returns the panic value if it was an error.
func (p *RecordPanicError) Unwrap() error {
	if err, ok := p.Value.(error); ok {
		return err
	}
	return nil
}

// PanicError is the value Run panics with when next panicked. It holds the original panic value
// and the stack of the goroutine that panicked.
type PanicError struct {
	Value any
	Stack []byte
}

// Error is the panic value followed by the stack of the goroutine that panicked
func (p *PanicError) Error() string {
	return fmt.Sprintf("%v\n\ngoroutine stack at the original panic:\n%s", p.Value, p.Stack)
}

// Unwrap returns the original panic value if it was an error.
func (p *PanicError) Unwrap() error {
	if err, ok := p.Value.(error); ok {
		return err
	}
	return nil
}

// inFlightPerThread bounds how many records may be between reading and the sink at once, per worker.
const inFlightPerThread = 2

// MaxInFlight is the most records that Run with threads workers has between reading and the sink at once.
func MaxInFlight(threads int) int { return max(threads, 1) * inFlightPerThread }

// Run calls next until it returns io.EOF, passes each record to work on threads goroutines (at least
// one), and passes the results to sink in input order, from the calling goroutine.
//
// An error from next becomes a Result with that error (as a *ReadError), at the position of the record
// that could not be read, and reading stops there. An error from work becomes the Err of that record's Result,
// and so does a panic in work, as a *RecordPanicError; either is named if the record is a Namer.
//
// Run stops early if sink returns an error, which Run then returns, or if ctx is cancelled before the end
// of the input has been read and every record has reached the sink, in which case it returns ctx.Err()
// (the sink is not called again once ctx is cancelled). Either way it waits for its workers to finish before returning; next may still
// be in the middle of one call, whose result is discarded. Functions that should notice cancellation
// themselves can close over ctx.
//
// If next panics, Run stops, waits for its workers, and panics in the calling goroutine with a
// *PanicError. (A panic in a call of next that is still running when Run returns for another reason is
// discarded.)
func Run[In, Out any](ctx context.Context, threads int, next func() (In, error), work func(In) (Out, error), sink func(Result[Out]) error) error {
	if threads < 1 {
		threads = 1
	}
	inner, cancel := context.WithCancel(ctx)
	defer cancel()

	// the first panic in next (or in the workers outside work); recordPanic must be deferred directly by the
	// goroutine that may panic
	var panicked atomic.Pointer[PanicError]
	recordPanic := func() {
		if v := recover(); v != nil {
			panicked.CompareAndSwap(nil, &PanicError{Value: v, Stack: debug.Stack()})
			cancel()
		}
	}

	type job struct {
		idx int
		in  In
		err error
	}
	jobs := make(chan job)
	results := make(chan Result[Out], threads)
	tokens := make(chan struct{}, MaxInFlight(threads))

	// The reader sets exhausted once it has handed on its last record (at io.EOF or a read error), and
	// sent counts the records it handed on, so that Run can tell whether everything reached the sink.
	var (
		exhausted atomic.Bool
		sent      atomic.Int64
	)

	// reader
	go func() {
		defer close(jobs)
		defer recordPanic()
		for i := 0; ; i++ {
			select {
			case tokens <- struct{}{}:
			case <-inner.Done():
				return
			}
			in, err := next()
			if err == io.EOF {
				exhausted.Store(true)
				return
			}
			if err != nil {
				err = &ReadError{Err: err}
			}
			select {
			case jobs <- job{idx: i, in: in, err: err}:
				sent.Add(1)
			case <-inner.Done():
				return
			}
			if err != nil {
				exhausted.Store(true)
				return
			}
		}
	}()

	// workers
	var wg sync.WaitGroup
	wg.Add(threads)
	for w := 0; w < threads; w++ {
		go func() {
			defer wg.Done()
			defer recordPanic()
			for {
				var j job
				var ok bool
				select {
				case j, ok = <-jobs:
					if !ok {
						return
					}
				case <-inner.Done():
					return
				}
				r := Result[Out]{Idx: j.idx, Err: j.err}
				if j.err == nil {
					r.Val, r.Err = callWork(work, j.in)
				}
				select {
				case results <- r:
				case <-inner.Done():
					return
				}
			}
		}()
	}
	go func() {
		wg.Wait()
		close(results)
	}()

	// in-order delivery
	pending := make(map[int]Result[Out])
	nextIdx := 0
	var sinkErr error
	for r := range results {
		if sinkErr != nil || inner.Err() != nil {
			continue
		}
		pending[r.Idx] = r
		for inner.Err() == nil {
			p, ok := pending[nextIdx]
			if !ok {
				break
			}
			delete(pending, nextIdx)
			nextIdx++
			if sinkErr = sink(p); sinkErr != nil {
				cancel()
				break
			}
			<-tokens // (only now, so that the record in the sink counts as in flight)
		}
	}

	if p := panicked.Load(); p != nil {
		panic(p)
	}
	if sinkErr != nil {
		return sinkErr
	}
	if !exhausted.Load() || int64(nextIdx) != sent.Load() {
		return ctx.Err()
	}
	return nil
}

// callWork calls work on in, turning a panic into the record's error (a *RecordPanicError). If the record
// is a Namer, an error that is not already named is named with the record's name.
func callWork[In, Out any](work func(In) (Out, error), in In) (out Out, err error) {
	defer func() {
		if v := recover(); v != nil {
			var zero Out
			out, err = zero, &RecordPanicError{Value: v, Stack: debug.Stack()}
		}
		if err == nil {
			return
		}
		var recErr *RecordError
		if errors.As(err, &recErr) {
			return
		}
		if n, ok := any(in).(Namer); ok {
			if name := n.RecordName(); name != "" {
				err = Named(name, err)
			}
		}
	}()
	return work(in)
}

// Batch says how RunBatched groups records into batches: a batch is closed once it holds Records records, or
// once the sizes of its records (Size, in any unit, such as bytes) add up to Bytes or more, so that a batch of
// long records holds fewer of them. A record is never split: one bigger than Bytes is a batch of its own. With
// Bytes 0 (and Size nil) only Records counts; Records is at least 1.
type Batch[In any] struct {
	Records int
	Bytes   int
	Size    func(In) int
}

// MaxInFlightBatched is the most records that RunBatched with threads workers, and batches of up to records
// records, has between reading and the sink at once: as many as Buffers used for them need to hold.
func MaxInFlightBatched(threads, records int) int {
	if threads <= 1 {
		return MaxInFlight(threads) // (one worker is handed one record at a time)
	}
	return MaxInFlight(threads) * max(records, 1)
}

// RunBatched is Run, with the records handed to the workers a batch at a time (see Batch), so that the cost of
// handing a record from one goroutine to another, and from one CPU to another, is paid once per batch: for work
// that takes little time per record, it can be most of the time. Everything else is as for Run: work is called
// on each record, sink gets each record's Result, in input order, with its own Idx, and a record's error or
// panic in work is its own. A read error comes at the position of the record that could not be read, after the
// records read before it in the same batch. Up to MaxInFlight(threads) batches are between reading and the sink
// at once. With one worker it is Run: there is no other CPU to hand the records to, and a batch would only make
// the worker wait for records it could be working on, which have gone cold in the CPU's caches by the time it
// gets to them.
func RunBatched[In, Out any](ctx context.Context, threads int, b Batch[In], next func() (In, error), work func(In) (Out, error), sink func(Result[Out]) error) error {
	if threads <= 1 {
		return Run(ctx, threads, next, work, sink)
	}
	batchWork := func(bt batch[In]) ([]Result[Out], error) {
		out := make([]Result[Out], len(bt.records))
		for i, in := range bt.records {
			out[i].Idx = bt.start + i
			out[i].Val, out[i].Err = callWork(work, in)
		}
		return out, nil
	}
	delivered := 0 // the records handed to sink
	batchSink := func(r Result[[]Result[Out]]) error {
		if r.Err != nil { // a read error, at the position of the record that could not be read
			return sink(Result[Out]{Idx: delivered, Err: r.Err})
		}
		for _, res := range r.Val {
			if err := ctx.Err(); err != nil { // (as Run, which calls sink no more once ctx is cancelled)
				return err
			}
			delivered++
			if err := sink(res); err != nil {
				return err
			}
		}
		return nil
	}
	return Run(ctx, threads, batches(next, b), batchWork, batchSink)
}

// batch is a run of consecutive records, the first at position start in the input
type batch[In any] struct {
	start   int
	records []In
}

// batches returns a next function for Run that gathers the records from next into batches (see Batch). An error
// from next after some records of a batch is returned by the call after the one that returns them.
func batches[In any](next func() (In, error), b Batch[In]) func() (batch[In], error) {
	read := 0      // the records read
	var held error // an error from next, to be returned once the records before it have been
	return func() (batch[In], error) {
		if held != nil {
			err := held
			held = nil
			return batch[In]{}, err
		}
		bt := batch[In]{start: read}
		size := 0
		for len(bt.records) < max(b.Records, 1) && (len(bt.records) == 0 || b.Bytes <= 0 || size < b.Bytes) {
			in, err := next()
			if err != nil {
				if len(bt.records) == 0 {
					return batch[In]{}, err
				}
				held = err
				break
			}
			bt.records = append(bt.records, in)
			read++
			if b.Size != nil {
				size += b.Size(in)
			}
		}
		return bt, nil
	}
}

// FirstError is a sink adapter: it returns a Result's error if it has one, and otherwise passes the
// value to f. It gives a pipeline the policy of stopping at the first record that failed.
func FirstError[T any](f func(T) error) func(Result[T]) error {
	return func(r Result[T]) error {
		if r.Err != nil {
			return r.Err
		}
		return f(r.Val)
	}
}

// Noun names the records of a pipeline in a Handler's warnings, e.g. Noun{"record", "records"}.
type Noun struct {
	One, Many string
}

// Handler is a sink that applies gofasta's policy for records that fail. If strict, the first failure
// stops the pipeline with that record's error, as "NAME (NOUN N): ERROR". Otherwise each failed record is reported on warn, as
//
//	warning: skipping NAME (NOUN N): ERROR
//
// and skipped, and the others are passed to f. After Run, Finish reports how many were skipped. Read
// errors (*ReadError) always stop the pipeline. A record whose work panicked (a *RecordPanicError) is
// handled in the same way, but the first one is also reported on warn as a bug, with its stack.
type Handler[T any] struct {
	strict    bool
	warn      io.Writer
	noun      Noun
	f         func(T) error
	total     int
	skipped   int
	panicSeen bool
}

// NewHandler returns a Handler that passes the records that did not fail to f.
func NewHandler[T any](strict bool, warn io.Writer, noun Noun, f func(T) error) *Handler[T] {
	return &Handler[T]{strict: strict, warn: warn, noun: noun, f: f}
}

// Sink is the sink to pass to Run.
func (h *Handler[T]) Sink(r Result[T]) error {
	if r.Err == nil {
		h.total++
		return h.f(r.Val)
	}
	var readErr *ReadError
	if errors.As(r.Err, &readErr) {
		return r.Err
	}
	if h.strict {
		if err := h.reportPanic(r); err != nil {
			return err
		}
		return fmt.Errorf("%s: %w", h.where(r), r.Err)
	}
	h.total++
	h.skipped++
	if _, err := fmt.Fprintf(h.warn, "warning: skipping %s: %v\n", h.where(r), r.Err); err != nil {
		return err
	}
	return h.reportPanic(r)
}

// reportPanic writes, for the first record whose work panicked, that this is a bug, and the stack of the
// goroutine that panicked. Later panics get only their warning, so that stderr is not flooded.
func (h *Handler[T]) reportPanic(r Result[T]) error {
	var pe *RecordPanicError
	if h.panicSeen || !errors.As(r.Err, &pe) {
		return nil
	}
	h.panicSeen = true
	_, err := fmt.Fprintf(h.warn, "this is a bug in gofasta: please report it at https://github.com/benjamincjackson/gofasta/issues, with this message and the stack below (only the first panic's is shown)\n%s", pe.Stack)
	return err
}

// where says which record a failed Result is, as "NAME (NOUN N)", or "(NOUN N)" if its error has no name
func (h *Handler[T]) where(r Result[T]) string {
	var recErr *RecordError
	if errors.As(r.Err, &recErr) && recErr.Name != "" {
		return fmt.Sprintf("%s (%s %d)", recErr.Name, h.noun.One, r.Idx+1)
	}
	return fmt.Sprintf("(%s %d)", h.noun.One, r.Idx+1)
}

// Total is the number of records that reached the sink (not counting a read error).
func (h *Handler[T]) Total() int { return h.total }

// Skipped is the number of records that failed and were skipped.
func (h *Handler[T]) Skipped() int { return h.skipped }

// Finish writes a summary if any records were skipped, and returns an error if there were records and
// every one of them failed.
func (h *Handler[T]) Finish() error {
	if h.skipped == 0 {
		return nil
	}
	if _, err := fmt.Fprintf(h.warn, "warning: skipped %d of %d %s\n", h.skipped, h.total, h.noun.Many); err != nil {
		return err
	}
	if h.skipped == h.total {
		return fmt.Errorf("none of the %d %s could be processed", h.total, h.noun.Many)
	}
	return nil
}
