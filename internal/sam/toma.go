package sam

import (
	"context"
	"errors"
	"fmt"
	"io"
	"sync/atomic"

	"github.com/benjamincjackson/gofasta/v2/internal/fasta"
	"github.com/benjamincjackson/gofasta/v2/internal/gfio"
	"github.com/benjamincjackson/gofasta/v2/internal/pipeline"
)

// ToMultiAlign converts a SAM file containing pairwise alignments between assembled genomes to a fasta-format alignment.
// Insertions relative to the reference are discarded, so all the sequences are the same (=reference) length
// A query whose records can't be used is reported on stderr and skipped, unless strict, when it stops the run.
// threads is the number of goroutines that process records (fewer than 1 means 1).
func ToMultiAlign(samIn io.Reader, out io.Writer, wrap int, trimstart int, trimend int, pad bool, threads int, strict bool) error {

	src, err := newSamSource(samIn)
	if err != nil {
		return err
	}
	refLen := src.header.Refs[0].Length

	trimstart, trimend, trim, err := checkArgs(refLen, trimstart, trimend)
	if err != nil {
		return err
	}

	var equals atomic.Int64 // queries whose SEQ had "=", written as N (there is no reference here)
	// each query's row, handed back once written
	rows := pipeline.NewBuffers[byte](pipeline.MaxInFlightBatched(threads, samBatch.Records))
	work := func(group samRecords) (alignedRow, error) {
		group, err := src.prepareQuery(group, nil, refLen)
		if err != nil {
			return alignedRow{}, err
		}
		if group.equals {
			equals.Add(1)
		}
		row, _, err := paintRecords(group.records, refLen, rows.Get())
		if err != nil {
			return alignedRow{}, pipeline.Named(group.records[0].Name, err)
		}
		return alignedRow{name: group.records[0].Name, seq: finishRow(row, trim, pad, trimstart, trimend), row: row}, nil
	}

	write := func(r alignedRow) error { return fasta.WriteBytes(out, r.name, r.seq, wrap) }
	h := pipeline.NewHandler(strict, gfio.Stderr, queryNoun, pipeline.HandBack(rows, alignedRow.owned, write))
	if err := pipeline.RunBatched(context.Background(), threads, samBatch, src.next, work, withNotes(src, h.Sink)); err != nil {
		return err
	}
	src.writeTail()
	if n := equals.Load(); n > 0 {
		fmt.Fprintf(gfio.Stderr, "warning: %d %s had '=' in SEQ (the reference base), written as N: sam toPairAlign and sam variants, which have the reference, keep these bases\n",
			n, map[bool]string{true: "query", false: "queries"}[n == 1])
	}
	return h.Finish()
}

// checkArgs sanity checks the trimming and padding arguments, given the length of the reference sequence
func checkArgs(refLen int, trimstart int, trimend int) (int, int, bool, error) {

	trim := false

	if trimstart == -1 {
		trimstart = 1
	} else {
		trim = true
	}

	if trimend == -1 {
		trimend = refLen
	} else {
		trim = true
	}

	if trimstart > refLen || trimstart < 1 {
		return 0, 0, false, errors.New("error parsing --start coordinate. --start must be > 0 && <= length(reference)")
	}
	if trimend > refLen || trimend < 1 {
		return 0, 0, false, errors.New("error parsing --end coordinate. --end must be > 0 &! > length(reference)")
	}
	if trimstart > trimend {
		return 0, 0, false, errors.New("error parsing trimming coordinates: --start must be <= --end")
	}

	return trimstart, trimend, trim, nil
}

// alignedRow is one query's row of the alignment: seq, what is written, is a view of row, the buffer it owns
// (from toMultiAlign's rows, handed back once seq has been written)
type alignedRow struct {
	name     string
	seq, row []byte
}

// owned is the buffer r owns, for pipeline.HandBack
func (r alignedRow) owned() [][]byte { return [][]byte{r.row} }

// finishRow turns a painted row (see paintRecords) into the query's aligned sequence, in place, and returns it:
// with pad, positions no record covers are N; otherwise internal ones are N and those at the ends '-'. With trim,
// the positions outside trimstart..trimend (1-based) are then N (pad) or cut off (a view of the row).
func finishRow(row []byte, trim bool, pad bool, trimstart int, trimend int) []byte {
	var seq []byte
	if pad {
		seq = swapInNs(row)
	} else {
		seq = swapInGapsNs(row)
	}
	if !trim {
		return seq
	}
	if pad {
		for i := range seq {
			if i < trimstart-1 || i >= trimend {
				seq[i] = 'N'
			}
		}
		return seq
	}
	return seq[trimstart-1 : trimend]
}
