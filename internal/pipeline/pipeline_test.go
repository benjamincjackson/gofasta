package pipeline

import (
	"bytes"
	"context"
	"errors"
	"fmt"
	"io"
	"math/rand"
	"reflect"
	"runtime"
	"strings"
	"sync/atomic"
	"testing"
	"time"
)

// counter returns a source of the integers 0..n-1.
func counter(n int) func() (int, error) {
	i := 0
	return func() (int, error) {
		if i == n {
			return 0, io.EOF
		}
		i++
		return i - 1, nil
	}
}

// jitter makes workers finish out of order.
func jitter(x int) (int, error) {
	time.Sleep(time.Duration(rand.Intn(200)) * time.Microsecond)
	return x * 10, nil
}

func TestRunDeliversInInputOrder(t *testing.T) {
	for _, threads := range []int{0, 1, 2, 7} {
		var got []int
		err := Run(context.Background(), threads, counter(500), jitter, func(r Result[int]) error {
			if r.Err != nil {
				t.Fatalf("unexpected error %v", r.Err)
			}
			if r.Val != r.Idx*10 {
				t.Fatalf("record %d has value %d", r.Idx, r.Val)
			}
			got = append(got, r.Idx)
			return nil
		})
		if err != nil {
			t.Fatal(err)
		}
		if len(got) != 500 {
			t.Fatalf("threads %d: got %d results", threads, len(got))
		}
		for i, idx := range got {
			if idx != i {
				t.Fatalf("threads %d: position %d has record %d", threads, i, idx)
			}
		}
	}
}

func TestRunEmptyInput(t *testing.T) {
	called := false
	err := Run(context.Background(), 4, counter(0), jitter, func(Result[int]) error { called = true; return nil })
	if err != nil || called {
		t.Errorf("got err %v, sink called %v", err, called)
	}
}

// Every record reaches the sink, failed ones included, in order.
func TestRunWorkErrorsReachTheSink(t *testing.T) {
	bad := errors.New("bad record")
	work := func(x int) (int, error) {
		if x%3 == 0 {
			return 0, bad
		}
		return jitter(x)
	}
	var seen, failed int
	err := Run(context.Background(), 4, counter(100), work, func(r Result[int]) error {
		if r.Idx != seen {
			t.Fatalf("got record %d, want %d", r.Idx, seen)
		}
		seen++
		if (r.Err != nil) != (r.Idx%3 == 0) {
			t.Fatalf("record %d: err %v", r.Idx, r.Err)
		}
		if r.Err != nil {
			failed++
		}
		return nil
	})
	if err != nil || seen != 100 || failed != 34 {
		t.Errorf("err %v, seen %d, failed %d", err, seen, failed)
	}
}

// A read error arrives after every record before it, and ends the input.
func TestRunReadErrorArrivesInOrder(t *testing.T) {
	broken := errors.New("unreadable")
	i := 0
	next := func() (int, error) {
		if i == 20 {
			return 0, broken
		}
		i++
		return i - 1, nil
	}
	var seen []Result[int]
	err := Run(context.Background(), 4, next, jitter, func(r Result[int]) error {
		seen = append(seen, r)
		return nil
	})
	if err != nil {
		t.Fatal(err)
	}
	var readErr *ReadError
	if len(seen) != 21 || !errors.Is(seen[20].Err, broken) || !errors.As(seen[20].Err, &readErr) || seen[20].Idx != 20 {
		t.Fatalf("got %d results, last %+v", len(seen), seen[len(seen)-1])
	}
	for _, r := range seen[:20] {
		if r.Err != nil {
			t.Fatalf("record %d: %v", r.Idx, r.Err)
		}
	}
}

// With FirstError, the error of the first failed record is returned, and later records do not reach f.
func TestFirstErrorStopsAtTheFirstFailure(t *testing.T) {
	work := func(x int) (int, error) {
		if x == 40 || x == 41 || x == 90 {
			return 0, fmt.Errorf("record %d", x)
		}
		return jitter(x)
	}
	var written []int
	err := Run(context.Background(), 8, counter(1000), work, FirstError(func(v int) error {
		written = append(written, v)
		return nil
	}))
	if err == nil || err.Error() != "record 40" {
		t.Fatalf("got %v, want the error of record 40", err)
	}
	if len(written) != 40 {
		t.Fatalf("wrote %d records, want 40", len(written))
	}
}

// After the sink fails, Run returns without leaking goroutines, even though the input is not exhausted.
func TestRunSinkErrorStopsEverything(t *testing.T) {
	before := runtime.NumGoroutine()
	var read atomic.Int64
	next := func() (int, error) {
		read.Add(1)
		return int(read.Load()), nil // endless input
	}
	stop := errors.New("disk full")
	err := Run(context.Background(), 4, next, jitter, func(r Result[int]) error {
		if r.Idx == 10 {
			return stop
		}
		return nil
	})
	if err != stop {
		t.Fatalf("got %v", err)
	}
	deadline := time.Now().Add(2 * time.Second)
	for runtime.NumGoroutine() > before && time.Now().Before(deadline) {
		time.Sleep(time.Millisecond)
	}
	if n := runtime.NumGoroutine(); n > before {
		t.Errorf("%d goroutines still running (had %d)", n, before)
	}
	if n := read.Load(); n > 10+4*inFlightPerThread+1 {
		t.Errorf("read %d records after the sink failed at record 10", n)
	}
}

// A record that takes a long time, in work or in the sink, does not let the others pile up: at most MaxInFlight
// records are read and not yet through the sink.
func TestRunBoundsRecordsInFlight(t *testing.T) {
	for _, inSink := range []bool{false, true} {
		const threads = 2
		var read atomic.Int64
		next := func() (int, error) {
			n := read.Add(1)
			if n > 10000 {
				return 0, io.EOF
			}
			return int(n - 1), nil
		}
		release := make(chan struct{})
		wait := func(x int) {
			if x == 0 {
				<-release
			}
		}
		work := func(x int) (int, error) {
			if !inSink {
				wait(x)
			}
			return x, nil
		}
		sink := func(r Result[int]) error {
			if inSink {
				wait(r.Idx)
			}
			return nil
		}
		done := make(chan error)
		go func() { done <- Run(context.Background(), threads, next, work, sink) }()
		time.Sleep(50 * time.Millisecond)
		if n := read.Load(); n > int64(MaxInFlight(threads)) {
			t.Errorf("blocked in the sink: %v: read %d records while the first was still being processed, want at most %d", inSink, n, MaxInFlight(threads))
		}
		close(release)
		if err := <-done; err != nil {
			t.Fatal(err)
		}
	}
}

// Cancelling the caller's context stops the pipeline: Run returns ctx.Err() without leaking goroutines.
func TestRunStopsWhenTheContextIsCancelled(t *testing.T) {
	before := runtime.NumGoroutine()
	ctx, cancel := context.WithCancel(context.Background())
	var read atomic.Int64
	next := func() (int, error) {
		return int(read.Add(1) - 1), nil // endless input
	}
	delivered := 0
	err := Run(ctx, 4, next, jitter, func(r Result[int]) error {
		delivered++
		if r.Idx == 50 {
			cancel()
		}
		return nil
	})
	if err != context.Canceled {
		t.Fatalf("got %v, want context.Canceled", err)
	}
	if delivered != 51 {
		t.Errorf("sink called %d times after cancelling at record 50", delivered)
	}
	waitForGoroutines(t, before)
}

// A context cancelled once the end of the input has been read and the last record has reached the sink does
// not make a finished run fail. (Cancelled when the last record reaches the sink, before the reader has seen
// io.EOF, the run is not finished: it might have had more records.)
func TestRunCompleteDespiteLateCancel(t *testing.T) {
	ctx, cancel := context.WithCancel(context.Background())
	eof := make(chan struct{}) // closed when next returns io.EOF
	i := 0
	next := func() (int, error) {
		if i == 10 {
			close(eof)
			return 0, io.EOF
		}
		i++
		return i - 1, nil
	}
	err := Run(ctx, 4, next, jitter, func(r Result[int]) error {
		if r.Idx == 9 {
			<-eof
			cancel()
		}
		return nil
	})
	if err != nil {
		t.Errorf("got %v", err)
	}
}

// A panic in work becomes that record's error, as a *RecordPanicError; the other records are processed
// and every record reaches the sink in order.
func TestRunPanicInWorkBecomesTheRecordsError(t *testing.T) {
	before := runtime.NumGoroutine()
	cause := errors.New("record 30 is cursed")
	work := func(x int) (int, error) {
		if x == 30 {
			panic(cause)
		}
		return jitter(x)
	}
	seen := 0
	err := Run(context.Background(), 4, counter(1000), work, func(r Result[int]) error {
		if r.Idx != seen {
			t.Fatalf("got record %d, want %d", r.Idx, seen)
		}
		seen++
		if r.Idx == 30 {
			var pe *RecordPanicError
			if !errors.As(r.Err, &pe) || !errors.Is(r.Err, cause) || len(pe.Stack) == 0 {
				t.Errorf("record 30: got %#v", r.Err)
			}
			if r.Err.Error() != "panic: record 30 is cursed" {
				t.Errorf("record 30: got message %q", r.Err.Error())
			}
			return nil
		}
		if r.Err != nil || r.Val != r.Idx*10 {
			t.Errorf("record %d: got %v, %v", r.Idx, r.Val, r.Err)
		}
		return nil
	})
	if err != nil || seen != 1000 {
		t.Errorf("got %v after %d records", err, seen)
	}
	waitForGoroutines(t, before)
}

// A Handler warns about and skips a record whose work panicked, like any other failed record, and a
// strict Handler stops with its error. The first panic (only) is also reported as a bug, with its stack.
func TestHandlerSkipsPanickedRecords(t *testing.T) {
	work := func(x int) (int, error) {
		if x == 2 || x == 4 {
			panic("boom")
		}
		return x, nil
	}
	const bug = "this is a bug in gofasta: please report it at https://github.com/benjamincjackson/gofasta/issues, with this message and the stack below (only the first panic's is shown)\n"
	for _, strict := range []bool{false, true} {
		var warn bytes.Buffer
		var got []int
		h := NewHandler(strict, &warn, Noun{One: "record", Many: "records"}, func(x int) error {
			got = append(got, x)
			return nil
		})
		err := Run(context.Background(), 2, counter(5), work, h.Sink)
		// the stack is that of the goroutine that panicked, so it names the work function
		stack, ok := strings.CutPrefix(warn.String(), "warning: skipping (record 3): panic: boom\n")
		if strict {
			stack, ok = warn.String(), true
		}
		stack, hasBug := strings.CutPrefix(stack, bug)
		if !ok || !hasBug || !strings.Contains(stack, "goroutine") || !strings.Contains(stack, "TestHandlerSkipsPanickedRecords") {
			t.Errorf("strict %v: got warnings %q, want the first panic reported as a bug, with its stack", strict, warn.String())
		}
		if strict {
			if err == nil || err.Error() != "(record 3): panic: boom" {
				t.Errorf("strict: got error %v", err)
			}
			continue
		}
		if err != nil {
			t.Fatal(err)
		}
		if err := h.Finish(); err != nil {
			t.Fatal(err)
		}
		if !reflect.DeepEqual(got, []int{0, 1, 3}) {
			t.Errorf("got records %v", got)
		}
		// the second panic gets only its warning
		if want := "warning: skipping (record 5): panic: boom\nwarning: skipped 2 of 5 records\n"; !strings.HasSuffix(warn.String(), want) || strings.Count(warn.String(), bug) != 1 {
			t.Errorf("got warnings %q, want them to end %q, with one bug report", warn.String(), want)
		}
	}
}

// namedInt is a record that knows its name
type namedInt int

func (n namedInt) RecordName() string { return fmt.Sprintf("rec%d", int(n)) }

// Errors from work on a record with a RecordName, including panics, are named with it unless they already
// have a name, so warnings and strict errors say which record failed.
func TestRecordErrorsAreNamed(t *testing.T) {
	newNext := func() func() (namedInt, error) {
		i := 0
		return func() (namedInt, error) {
			if i == 5 {
				return 0, io.EOF
			}
			i++
			return namedInt(i - 1), nil
		}
	}
	work := func(n namedInt) (int, error) {
		switch n {
		case 1:
			return 0, errors.New("bad")
		case 2:
			panic("boom")
		case 3:
			return 0, Named("custom", errors.New("named already"))
		}
		return int(n), nil
	}

	var warn bytes.Buffer
	h := NewHandler(false, &warn, Noun{One: "record", Many: "records"}, func(int) error { return nil })
	if err := Run(context.Background(), 2, newNext(), work, h.Sink); err != nil {
		t.Fatal(err)
	}
	if err := h.Finish(); err != nil {
		t.Fatal(err)
	}
	want := "warning: skipping rec1 (record 2): bad\n" +
		"warning: skipping rec2 (record 3): panic: boom\n" +
		"warning: skipping custom (record 4): named already\n" +
		"warning: skipped 3 of 5 records\n"
	// the lines of the panic's bug report (TestHandlerSkipsPanickedRecords) are left out
	var lines []string
	for _, l := range strings.SplitAfter(warn.String(), "\n") {
		if strings.HasPrefix(l, "warning: ") {
			lines = append(lines, l)
		}
	}
	if got := strings.Join(lines, ""); got != want {
		t.Errorf("got warnings %q, want %q", got, want)
	}

	h = NewHandler(true, io.Discard, Noun{One: "record", Many: "records"}, func(int) error { return nil })
	err := Run(context.Background(), 2, newNext(), work, h.Sink)
	if err == nil || err.Error() != "rec1 (record 2): bad" {
		t.Errorf("strict: got %v", err)
	}
}

// A panic in next is re-raised in the caller too, and an error value stays reachable with errors.As.
func TestRunReraisesPanicsInNext(t *testing.T) {
	cause := errors.New("reader fell over")
	i := 0
	next := func() (int, error) {
		if i == 5 {
			panic(cause)
		}
		i++
		return i - 1, nil
	}
	p := catchPanic(func() {
		_ = Run(context.Background(), 2, next, jitter, func(Result[int]) error { return nil })
	})
	pe, ok := p.(*PanicError)
	if !ok || !errors.Is(pe, cause) {
		t.Fatalf("recovered %#v", p)
	}
}

func catchPanic(f func()) (p any) {
	defer func() { p = recover() }()
	f()
	return nil
}

func waitForGoroutines(t *testing.T, want int) {
	t.Helper()
	deadline := time.Now().Add(2 * time.Second)
	for runtime.NumGoroutine() > want && time.Now().Before(deadline) {
		time.Sleep(time.Millisecond)
	}
	if n := runtime.NumGoroutine(); n > want {
		t.Errorf("%d goroutines still running (had %d)", n, want)
	}
}

// handlerRun runs 10 records through a Handler; records 3 and 7 fail in work (7 with a name), and if
// readFailAt >= 0 reading fails at that record.
func handlerRun(t *testing.T, strict bool, readFailAt int) (got []int, warnings string, runErr, finishErr error) {
	t.Helper()
	i := 0
	next := func() (int, error) {
		if i == 10 {
			return 0, io.EOF
		}
		if i == readFailAt {
			return 0, errors.New("unreadable")
		}
		i++
		return i - 1, nil
	}
	work := func(x int) (int, error) {
		switch x {
		case 3:
			return 0, errors.New("bad three")
		case 7:
			return 0, Named("seven", errors.New("bad seven"))
		}
		return x, nil
	}
	var warn strings.Builder
	h := NewHandler(strict, &warn, Noun{"record", "records"}, func(v int) error {
		got = append(got, v)
		return nil
	})
	runErr = Run(context.Background(), 3, next, work, h.Sink)
	if runErr == nil {
		finishErr = h.Finish()
	}
	return got, warn.String(), runErr, finishErr
}

func TestHandlerSkipsFailedRecords(t *testing.T) {
	got, warnings, runErr, finishErr := handlerRun(t, false, -1)
	if runErr != nil || finishErr != nil {
		t.Fatal(runErr, finishErr)
	}
	if fmt.Sprint(got) != "[0 1 2 4 5 6 8 9]" {
		t.Errorf("got %v", got)
	}
	want := "warning: skipping (record 4): bad three\n" +
		"warning: skipping seven (record 8): bad seven\n" +
		"warning: skipped 2 of 10 records\n"
	if warnings != want {
		t.Errorf("warnings:\n%s\nwant:\n%s", warnings, want)
	}
}

func TestHandlerStrictStopsAtTheFirstFailure(t *testing.T) {
	got, warnings, runErr, _ := handlerRun(t, true, -1)
	if runErr == nil || runErr.Error() != "(record 4): bad three" || fmt.Sprint(got) != "[0 1 2]" || warnings != "" {
		t.Errorf("got %v, err %v, warnings %q", got, runErr, warnings)
	}
}

// A read error stops the pipeline even when failed records are being skipped.
func TestHandlerReadErrorsAreFatal(t *testing.T) {
	got, _, runErr, _ := handlerRun(t, false, 5)
	if runErr == nil || runErr.Error() != "unreadable" || fmt.Sprint(got) != "[0 1 2 4]" {
		t.Errorf("got %v, err %v", got, runErr)
	}
}

func TestHandlerEveryRecordFailed(t *testing.T) {
	var warn strings.Builder
	h := NewHandler(false, &warn, Noun{"query", "queries"}, func(int) error { return nil })
	work := func(int) (int, error) { return 0, errors.New("bad") }
	if err := Run(context.Background(), 2, counter(3), work, h.Sink); err != nil {
		t.Fatal(err)
	}
	err := h.Finish()
	if err == nil || err.Error() != "none of the 3 queries could be processed" {
		t.Errorf("got %v", err)
	}
	if !strings.HasSuffix(warn.String(), "warning: skipped 3 of 3 queries\n") || h.Total() != 3 || h.Skipped() != 3 {
		t.Errorf("warnings %q, total %d, skipped %d", warn.String(), h.Total(), h.Skipped())
	}
	// no records at all is not a failure
	h = NewHandler(false, &warn, Noun{"query", "queries"}, func(int) error { return nil })
	if err := Run(context.Background(), 2, counter(0), work, h.Sink); err != nil || h.Finish() != nil {
		t.Errorf("empty input: %v", err)
	}
}

// batches gives every record once, in order, each batch starting where the last ended; a batch is closed exactly
// when it reaches Records records or its sizes reach Bytes (a record bigger than Bytes alone), and an error from
// next comes after the records read before it
func TestBatchesGroupRecords(t *testing.T) {
	size := func(x int) int { return x%7 + 1 }
	for _, n := range []int{0, 1, 2, 7, 50} {
		for _, records := range []int{0, 1, 3, 8} {
			for _, bytes := range []int{0, 1, 5, 12} {
				b := Batch[int]{Records: records, Bytes: bytes, Size: size}
				next := batches(counter(n), b)
				read := 0
				for {
					bt, err := next()
					if err == io.EOF {
						break
					}
					if err != nil {
						t.Fatal(err)
					}
					if bt.start != read || len(bt.records) == 0 {
						t.Fatalf("n %d %+v: batch at %d with %d records, want it at %d", n, b, bt.start, len(bt.records), read)
					}
					total := 0
					for i, x := range bt.records {
						if x != read+i {
							t.Fatalf("n %d %+v: record %d of the batch at %d is %d", n, b, i, bt.start, x)
						}
						if bytes > 0 && total >= bytes {
							t.Fatalf("n %d %+v: the batch at %d goes on after its sizes reached %d", n, b, bt.start, total)
						}
						total += size(x)
					}
					read += len(bt.records)
					full := len(bt.records) == max(records, 1) || (bytes > 0 && total >= bytes)
					if !full && read != n {
						t.Fatalf("n %d %+v: the batch at %d (%d records, sizes %d) closed early", n, b, bt.start, len(bt.records), total)
					}
				}
				if read != n {
					t.Fatalf("n %d %+v: %d records read", n, b, read)
				}
			}
		}
	}
	broken := errors.New("unreadable")
	i := 0
	next := batches(func() (int, error) {
		if i == 3 {
			return 0, broken
		}
		i++
		return i - 1, nil
	}, Batch[int]{Records: 5})
	if bt, err := next(); err != nil || len(bt.records) != 3 {
		t.Fatalf("got %v %v, want the 3 records before the error", bt, err)
	}
	if _, err := next(); err != broken {
		t.Fatalf("got %v, want the read error", err)
	}
}

// outcome is what the sink got for one record, for comparing Run and RunBatched
func outcome(r Result[int]) string {
	var p *RecordPanicError
	var re *ReadError
	switch {
	case errors.As(r.Err, &p):
		return fmt.Sprintf("%d panic %v", r.Idx, p.Value)
	case errors.As(r.Err, &re):
		return fmt.Sprintf("%d read error %v", r.Idx, re.Err)
	case r.Err != nil:
		return fmt.Sprintf("%d error %v", r.Idx, r.Err)
	}
	return fmt.Sprintf("%d %d", r.Idx, r.Val)
}

// RunBatched gives the sink what Run gives it, whatever the batches: the same records in the same order, each
// with its own position, value, error or panic, and a read error at the same position
func TestRunBatchedMatchesRun(t *testing.T) {
	rng := rand.New(rand.NewSource(20261204))
	for iter := 0; iter < 300; iter++ {
		n := rng.Intn(60)
		failAt := -1 // the position of a read error, if any
		if rng.Intn(3) == 0 {
			failAt = rng.Intn(n + 1)
		}
		source := func() func() (int, error) {
			i := 0
			return func() (int, error) {
				switch {
				case i == failAt:
					return 0, errors.New("unreadable")
				case i == n:
					return 0, io.EOF
				}
				i++
				return i - 1, nil
			}
		}
		work := func(x int) (int, error) {
			switch {
			case x%7 == 3:
				return 0, fmt.Errorf("bad %d", x)
			case x%11 == 5:
				panic(fmt.Sprintf("boom %d", x))
			}
			return jitter(x)
		}
		collect := func(got *[]string) func(Result[int]) error {
			return func(r Result[int]) error {
				*got = append(*got, outcome(r))
				return nil
			}
		}
		threads := 1 + rng.Intn(4)
		b := Batch[int]{Records: rng.Intn(7), Bytes: rng.Intn(12), Size: func(x int) int { return x % 4 }}
		var want, got []string
		if err := Run(context.Background(), threads, source(), work, collect(&want)); err != nil {
			t.Fatal(err)
		}
		if err := RunBatched(context.Background(), threads, b, source(), work, collect(&got)); err != nil {
			t.Fatal(err)
		}
		if !reflect.DeepEqual(got, want) {
			t.Fatalf("n %d, read error at %d, %d threads, %+v:\nRunBatched %v\nRun        %v", n, failAt, threads, b, got, want)
		}
	}
}

// A sink error stops RunBatched at once, even in the middle of a batch, and is returned
func TestRunBatchedSinkErrorStops(t *testing.T) {
	stop := errors.New("stop")
	var seen []int
	err := RunBatched(context.Background(), 3, Batch[int]{Records: 8}, counter(1000), jitter, func(r Result[int]) error {
		seen = append(seen, r.Idx)
		if r.Idx == 12 {
			return stop
		}
		return nil
	})
	if err != stop {
		t.Fatalf("got %v, want the sink's error", err)
	}
	if len(seen) != 13 || seen[12] != 12 {
		t.Fatalf("the sink saw %v, want records 0 to 12", seen)
	}
}

// RunBatched has at most MaxInFlightBatched records between reading and the sink (with one worker, MaxInFlight(1),
// as Run), whether a record takes long in work or in the sink
func TestRunBatchedBoundsRecordsInFlight(t *testing.T) {
	for _, threads := range []int{1, 2} {
		for _, inSink := range []bool{false, true} {
			runBatchedInFlight(t, threads, 4, inSink)
		}
	}
}

func runBatchedInFlight(t *testing.T, threads, records int, inSink bool) {
	t.Helper()
	limit := MaxInFlightBatched(threads, records)
	var read atomic.Int64
	next := func() (int, error) {
		n := read.Add(1)
		if n > 10000 {
			return 0, io.EOF
		}
		return int(n - 1), nil
	}
	release := make(chan struct{})
	wait := func(x int) {
		if x == 0 {
			<-release
		}
	}
	work := func(x int) (int, error) {
		if !inSink {
			wait(x)
		}
		return x, nil
	}
	sink := func(r Result[int]) error {
		if inSink {
			wait(r.Idx)
		}
		return nil
	}
	done := make(chan error)
	go func() {
		done <- RunBatched(context.Background(), threads, Batch[int]{Records: records}, next, work, sink)
	}()
	time.Sleep(50 * time.Millisecond)
	if n := read.Load(); n > int64(limit) {
		t.Errorf("%d threads, blocked in the sink: %v: read %d records while the first was still being processed, want at most %d", threads, inSink, n, limit)
	}
	close(release)
	if err := <-done; err != nil {
		t.Fatal(err)
	}
}

// Once ctx is cancelled, RunBatched calls sink no more, also for the rest of a batch, and returns ctx's error, as
// Run does
func TestRunBatchedStopsWhenCancelled(t *testing.T) {
	for _, threads := range []int{1, 2} {
		ctx, cancel := context.WithCancel(context.Background())
		i := 0
		next := func() (int, error) {
			if i == 100 {
				return 0, io.EOF
			}
			i++
			return i - 1, nil
		}
		var got []int
		sink := func(r Result[int]) error {
			got = append(got, r.Idx)
			if r.Idx == 2 {
				cancel()
			}
			return nil
		}
		err := RunBatched(ctx, threads, Batch[int]{Records: 8}, next, func(x int) (int, error) { return x, nil }, sink)
		if !errors.Is(err, context.Canceled) || len(got) != 3 {
			t.Errorf("%d threads: got %v and records %v, want context.Canceled after records 0-2", threads, err, got)
		}
		cancel()
	}
}

// A panic in next is re-raised by RunBatched, as by Run
func TestRunBatchedReraisesPanicsInNext(t *testing.T) {
	i := 0
	next := func() (int, error) {
		if i == 5 {
			panic("next broke")
		}
		i++
		return i - 1, nil
	}
	p := catchPanic(func() {
		_ = RunBatched(context.Background(), 2, Batch[int]{Records: 3}, next, jitter, func(Result[int]) error { return nil })
	})
	if pe, ok := p.(*PanicError); !ok || pe.Value != "next broke" {
		t.Fatalf("got panic %v, want a *PanicError with the panic's value", p)
	}
}
