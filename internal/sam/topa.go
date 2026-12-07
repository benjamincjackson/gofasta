package sam

import (
	"bufio"
	"context"
	"errors"
	"fmt"
	"io"
	"os"
	"path"
	"slices"
	"strconv"
	"strings"
	"unicode/utf8"

	"github.com/benjamincjackson/gofasta/v2/internal/fasta"
	"github.com/benjamincjackson/gofasta/v2/internal/gfio"
	"github.com/benjamincjackson/gofasta/v2/internal/pipeline"
)

// alignPair is a struct for storing an aligned reference & query sequence pair
type alignPair struct {
	ref       []byte
	query     []byte
	refname   string
	queryname string
	idx       int      // for retaining input order in the output
	owned     [][]byte // the buffers it owns (from rows), handed back once written: never the shared reference
}

// ownedBufs is the buffers p owns, for pipeline.HandBack
func (p alignPair) ownedBufs() [][]byte { return p.owned }

// ToPairAlign converts a SAM file containing pairwise alignments between assembled genomes into pairwise fasta-format alignments,
// optionally including the reference sequence and insertions relative to it, optionally trimmed to coordinates in (degapped-)reference space.
// The alignments are written to stdout if outpath is "stdout" or "-", otherwise to one file per query in the directory outpath.
// A query whose file name is the same as an earlier query's is skipped (see oneFilePerName); on a file system that ignores
// case, names that differ only in case are not caught, and the later query's file replaces the earlier one's.
// A query whose records can't be used is reported on stderr and skipped, unless strict, when it stops the run.
// threads is the number of goroutines that process records (fewer than 1 means 1).
func ToPairAlign(samIn, ref io.Reader, outpath string, wrap int, trimStart int, trimEnd int, omitRef bool, omitIns bool, threads int, strict bool) (err error) {

	refs, err := fasta.LoadEncodeAlignment(ref, false, false, false)
	if err != nil {
		return err
	}
	if len(refs) != 1 {
		return errors.New("--reference must have one record (it has " + strconv.Itoa(len(refs)) + ")")
	}
	refSeq := refs[0].Decode().Seq

	// --start and --end are in ungapped reference coordinates, so they are checked against the bases alone
	gaps := strings.Count(refSeq, "-")
	warnGappedReference(gaps, "--start and --end")
	trimStart, trimEnd, trim, err := checkArgs(len(refSeq)-gaps, trimStart, trimEnd)
	if err != nil {
		return err
	}

	src, err := newSamSource(samIn)
	if err != nil {
		return err
	}
	if err := src.checkRefLength(len(refSeq)); err != nil {
		return err
	}

	stdout := bufio.NewWriterSize(os.Stdout, 64<<10)
	defer func() {
		// written even after an error, so that what was written before it still reaches stdout
		if ferr := stdout.Flush(); err == nil {
			err = ferr
		}
	}()
	write := func(AP alignPair) error { return writePair(stdout, AP, wrap, omitRef) }
	if !gfio.IsStdout(outpath) {
		if err := os.MkdirAll(outpath, 0755); err != nil {
			return err
		}
		write = func(AP alignPair) error { return writePairToFile(outpath, AP, wrap, omitRef) }
	}

	refBytes := []byte(refSeq) // shared by the workers, which only read it
	// each query's rows (up to two in flight per query, besides one being painted), handed back once written
	rows := pipeline.NewBuffers[byte](2*pipeline.MaxInFlightBatched(threads, samBatch.Records) + threads)
	work := func(group samRecords) (alignPair, error) {
		group, err := src.prepareQuery(group, refBytes, len(refBytes))
		if err != nil {
			return alignPair{}, err
		}
		pair, err := blockToPairwiseAlignment(group, refBytes, omitIns, rows)
		if err != nil {
			return alignPair{}, pipeline.Named(group.records[0].Name, err)
		}
		if trim {
			pair = trimAlignment(pair, trimStart, trimEnd)
		}
		return pair, nil
	}

	h := pipeline.NewHandler(strict, gfio.Stderr, queryNoun, pipeline.HandBack(rows, alignPair.ownedBufs, write))
	sink := h.Sink
	if !gfio.IsStdout(outpath) {
		sink = oneFilePerName(sink)
	}
	if err := pipeline.RunBatched(context.Background(), threads, samBatch, src.next, work, withNotes(src, sink)); err != nil {
		return err
	}
	src.writeTail()
	return h.Finish()
}

// writePair writes a pairwise alignment, with the reference first unless omitRef
func writePair(w io.Writer, AP alignPair, wrapWidth int, omitRef bool) error {
	if !omitRef {
		if err := fasta.WriteBytes(w, AP.refname, AP.ref, wrapWidth); err != nil {
			return err
		}
	}
	return fasta.WriteBytes(w, AP.queryname, AP.query, wrapWidth)
}

// writePairToFile writes a pairwise alignment to its own file in directory p, named after the query
func writePairToFile(p string, AP alignPair, wrapWidth int, omitRef bool) (err error) {
	name, cut := pairFileName(AP.queryname)
	if cut {
		fmt.Fprintf(gfio.Stderr, "warning: filename too long, truncating \"%s\" to: \"%s\"\n", strings.ReplaceAll(AP.queryname, "/", "_"), strings.TrimSuffix(name, ".fasta"))
	}
	f, err := os.Create(path.Join(p, name))
	if err != nil {
		return err
	}
	defer func() {
		if cerr := f.Close(); err == nil {
			err = cerr
		}
	}()
	w := bufio.NewWriter(f)
	if err := writePair(w, AP, wrapWidth, omitRef); err != nil {
		return err
	}
	return w.Flush()
}

// pairFileName is the name of the file a query's alignment is written to: its name with '/' (not
// allowed in file names) replaced by '_', cut to 249 bytes (at a character boundary) so that, with
// ".fasta", it fits the usual 255-byte limit. It also reports whether the name was cut. (A QNAME is
// printable ASCII, so the character boundary matters only for names that do not come from a SAM file.)
func pairFileName(queryname string) (string, bool) {
	des := strings.ReplaceAll(queryname, "/", "_")
	if len(des) <= 249 {
		return des + ".fasta", false
	}
	n := 249
	for n > 0 && !utf8.RuneStart(des[n]) {
		n--
	}
	return des[:n] + ".fasta", true
}

// blockToPairwiseAlignment converts the SAM records for one query, whose overlaps resolveOverlaps has
// resolved, to a pairwise alignment between that query and the reference, with or without the query's
// insertions relative to the reference.
// The rows are built in buffers from rows (nil: new ones), which the pair owns (alignPair.owned) until they are
// handed back.
func blockToPairwiseAlignment(group samRecords, ref []byte, omitIns bool, rows pipeline.Buffers[byte]) (alignPair, error) {
	row, insertions, err := paintRecords(group.records, len(ref), rows.Get())
	if err != nil {
		return alignPair{}, err
	}
	var pair alignPair
	if omitIns {
		pair = alignPair{ref: ref, query: swapInNs(row), owned: [][]byte{row}}
	} else {
		pair = pairFromPainted(ref, row, insertions, rows.Get(), rows.Get())
		rows.Put(row) // (the pair's rows are copies)
	}
	pair.refname, pair.queryname, pair.idx = group.refName, group.records[0].Name, group.idx
	return pair, nil
}

// pairFromPainted is the pairwise alignment of ref with a query row built by paintRecords and its insertions:
// each insertion's columns before the reference base at its start ('-' in the reference), in order. Positions
// no record covers are N. Its two rows are built over the arrays of dstRef and dstQuery if they are big enough
// (buffers handed back after an earlier query), else in new ones, and are the buffers the pair owns: ref and
// row are only read.
func pairFromPainted(ref, row []byte, insertions []insertedBases, dstRef, dstQuery []byte) alignPair {
	total := 0
	for _, ins := range insertions {
		total += len(ins.bases)
	}
	R := slices.Grow(dstRef[:0], len(ref)+total)
	Q := slices.Grow(dstQuery[:0], len(ref)+total)
	p := 0
	for _, ins := range insertions {
		R = append(R, ref[p:ins.start]...)
		Q = append(Q, row[p:ins.start]...)
		p = ins.start
		R = appendGaps(R, len(ins.bases))
		Q = append(Q, ins.bases...)
	}
	R = append(R, ref[p:]...)
	Q = append(Q, row[p:]...)
	return alignPair{ref: R, query: swapInNs(Q), owned: [][]byte{R, Q}}
}

// appendGaps appends n '-' to b
func appendGaps(b []byte, n int) []byte {
	for ; n > 0; n-- {
		b = append(b, '-')
	}
	return b
}

// trimAlignment trims a pairwise alignment to coordinates in degapped reference space
func trimAlignment(pair alignPair, trimStart int, trimEnd int) alignPair {
	refToMSA := getRefOffset(pair.ref)

	adjTrimStart := trimStart + refToMSA[trimStart-1] - 1
	adjTrimEnd := trimEnd + refToMSA[trimEnd-1]

	pair.query = pair.query[adjTrimStart:adjTrimEnd]
	pair.ref = pair.ref[adjTrimStart:adjTrimEnd]
	return pair
}

// getRefOffset returns, for each reference position (0-based), the number of columns to add to convert it
// to a column of the aligned reference row refseq (the gaps before it)
func getRefOffset(refseq []byte) []int {
	refToMSA := make([]int, 0, len(refseq))
	gaps := 0
	for _, nuc := range refseq {
		if nuc == '-' {
			gaps++
		} else {
			refToMSA = append(refToMSA, gaps)
		}
	}
	return refToMSA
}

// oneFilePerName passes results to sink, but makes a query whose file name (see pairFileName) is that of
// an earlier query's a failed record, so it is skipped (or stops the run, if strict) rather than
// overwriting the earlier query's file. Results arrive in input order, so the first query keeps the name.
//
// Names are compared exactly, byte for byte. On a file system that ignores case (the default on macOS
// and Windows) or Unicode normalisation (macOS), two names that differ only in that way are different
// here but name the same file, so the later query's alignment overwrites the earlier one's. Detecting
// that would mean asking the file system (e.g. creating a probe file and looking for it under another
// case), which is not done.
func oneFilePerName(sink func(pipeline.Result[alignPair]) error) func(pipeline.Result[alignPair]) error {
	written := make(map[string]string) // file name -> the query written to it
	return func(r pipeline.Result[alignPair]) error {
		if r.Err == nil {
			name, _ := pairFileName(r.Val.queryname)
			if first, ok := written[name]; ok {
				r.Err = pipeline.Named(r.Val.queryname, fmt.Errorf("its output file %s is already used by %s", name, first))
			} else {
				written[name] = r.Val.queryname
			}
		}
		return sink(r)
	}
}
