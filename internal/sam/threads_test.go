package sam

import (
	"bytes"
	"fmt"
	"io"
	"math/rand/v2"
	"os"
	"strings"
	"testing"
	"testing/iotest"

	"github.com/benjamincjackson/gofasta/v2/internal/gfio"
	"github.com/benjamincjackson/gofasta/v2/internal/pipeline"
	"github.com/benjamincjackson/gofasta/v2/internal/variants"
)

// threadsTestSAM is a SAM file of n queries, mixing what the reader and the
// workers each deal with: good queries (with supplementary lines, "=" in SEQ, qualities, characters SEQ may not
// have), and lines that are skipped (unmapped, secondary, mapped to the second @SQ) or that can't be processed
// (a bad CIGAR, a bad FLAG, two primary lines, "=" in an insertion), found by the reader or by a worker.
func threadsTestSAM(n int) string {
	rng := rand.New(rand.NewPCG(1, 2))
	mutate := func(seq string) string {
		b := []byte(seq)
		b[rng.IntN(len(b))] = "ACGTN"[rng.IntN(5)]
		return string(b)
	}
	var sb strings.Builder
	sb.WriteString("@HD\tVN:1.6\n@SQ\tSN:r\tLN:45\n@SQ\tSN:s\tLN:90\n")
	for i := range n {
		q := fmt.Sprintf("query%d", i)
		line := func(rest string) { sb.WriteString(q + "\t" + rest + "\n") }
		switch rng.IntN(14) {
		case 0, 1, 2:
			line("0\tr\t1\t60\t45M\t*\t0\t0\t" + mutate(fuzzRef) + "\t*")
		case 3:
			line("0\tr\t4\t60\t3M2I5M3D10M\t*\t0\t0\t" + mutate("AAACCCGGGTTTAAACCCGG") + "\t*")
			line("2048\tr\t20\t60\t5S10M2H\t*\t0\t0\t" + mutate("GGGTTTAAACCCGGG") + "\t*")
		case 4:
			line("16\tr\t1\t60\t3=1X5M2N3D4I10S\t*\t0\t0\t" + mutate("ATGAAACCCGGGTTTAAACCCGG") + "\t*")
		case 5:
			line("0\tr\t1\t60\t10M\t*\t0\t0\tATG===CCCG\tIIIIIIIIII")
		case 6:
			line("0\tr\t1\t60\t10M\t*\t0\t0\tATGJJACCCG\t*")
		case 7:
			line("4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*")
		case 8:
			line("256\tr\t1\t60\t10M\t*\t0\t0\tATGAAACCCG\t*")
			line("0\tr\t1\t60\t10M\t*\t0\t0\tATGAAACCCG\t*")
		case 9:
			line("0\ts\t50\t60\t10M\t*\t0\t0\tATGAAACCCG\t*")
		case 10:
			line("0\tr\t1\t60\t10Z\t*\t0\t0\tATGAAACCCG\t*")
		case 11:
			line("notaflag\tr\t1\t60\t10M\t*\t0\t0\tATGAAACCCG\t*")
		case 12:
			line("0\tr\t1\t60\t10M\t*\t0\t0\tATGAAACCCG\t*")
			line("0\tr\t20\t60\t10M\t*\t0\t0\tGGGTTTAAAC\t*")
		case 13:
			line("0\tr\t1\t60\t3M2I5M\t*\t0\t0\tATG==AAACC\t*")
		}
	}
	return sb.String()
}

// The sam commands write the same output, warnings and notes, and return the same error, whatever the number of
// threads and the size of the batches the workers are handed, on enough queries that the batches and the reused
// buffers are each used many times over. The SAM file is also read one byte at a time, so that the reader's
// buffer is refilled, and what it held overwritten, for almost every line: a line used after the reader has
// moved on shows up as output that differs from that of the file read normally by one thread.
func TestSamCommandsSameWhateverTheThreads(t *testing.T) {
	sam := threadsTestSAM(5000)
	commands := map[string]func(in io.Reader, threads int, strict bool) error{
		"toMultiAlign": func(in io.Reader, threads int, strict bool) error {
			return ToMultiAlign(in, os.Stdout, 60, -1, -1, false, threads, strict)
		},
		"toPairAlign": func(in io.Reader, threads int, strict bool) error {
			return ToPairAlign(in, strings.NewReader(">r\n"+fuzzRef+"\n"), "stdout", 60, -1, -1, false, false, threads, strict)
		},
		"variants": func(in io.Reader, threads int, strict bool) error {
			return Variants(in, nil, false, strings.NewReader(fuzzGenbank), "gb", variants.ProteinOptions{}, os.Stdout, ',', -1, -1, variants.AllKinds, false, 0, false, false, threads, strict)
		},
	}
	defaultBatch := samBatch
	t.Cleanup(func() { samBatch = defaultBatch })
	for name, run := range commands {
		for _, strict := range []bool{false, true} {
			samBatch = defaultBatch
			want := captureRun(t, func() error { return run(strings.NewReader(sam), 1, strict) })
			if !strict && !strings.Contains(want, "\nwarning: ") {
				t.Fatalf("%s: no warnings:\n%.2000s", name, want)
			}
			for _, c := range []struct {
				threads int
				batch   pipeline.Batch[samRecords]
			}{
				{1, defaultBatch},
				{4, defaultBatch},
				{4, pipeline.Batch[samRecords]{Records: 3, Bytes: 200, Size: defaultBatch.Size}},
				{3, pipeline.Batch[samRecords]{Records: 1}},
			} {
				samBatch = c.batch
				got := captureRun(t, func() error { return run(iotest.OneByteReader(strings.NewReader(sam)), c.threads, strict) })
				if got != want {
					t.Errorf("%s (strict %v), %d threads, batches of %d records / %d bytes, read a byte at a time: differs from 1 thread (%d bytes against %d)",
						name, strict, c.threads, c.batch.Records, c.batch.Bytes, len(got), len(want))
				}
			}
		}
	}
}

// captureRun runs fn with os.Stdout and gfio.Stderr captured, and returns what each got and fn's error
func captureRun(t *testing.T, fn func() error) string {
	t.Helper()
	out, err := os.CreateTemp(t.TempDir(), "stdout")
	if err != nil {
		t.Fatal(err)
	}
	defer out.Close()
	var stderr bytes.Buffer
	oldOut, oldErr := os.Stdout, gfio.Stderr
	os.Stdout, gfio.Stderr = out, &stderr
	runErr := fn()
	os.Stdout, gfio.Stderr = oldOut, oldErr
	stdout, err := os.ReadFile(out.Name())
	if err != nil {
		t.Fatal(err)
	}
	return fmt.Sprintf("error: %v\nstdout:\n%s\nstderr:\n%s", runErr, stdout, stderr.String())
}
