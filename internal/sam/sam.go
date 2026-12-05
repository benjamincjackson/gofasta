/*
Package sam implements gofasta's sam commands on SAM files (read with package samfile): toMultiAlign and
toPairAlign, which write the alignments of queries to the reference as FASTA, and variants, which lists their
mutations.

It was written to process pairwise alignments between assembled SARS-CoV-2 genomes from minimap2.
*/
package sam

import (
	"bytes"
	"errors"
	"fmt"
	"io"
	"strconv"
	"sync"
	"sync/atomic"

	"github.com/benjamincjackson/gofasta/internal/gfio"
	"github.com/benjamincjackson/gofasta/internal/pipeline"
	"github.com/benjamincjackson/gofasta/internal/samfile"
)

// samRecords is a struct that carries a group of sam lines (belonging to the
// same sequence, probably) and a integer index which is used to keep track of
// the order of the input when we parallelise
type samRecords struct {
	name    string // the query's name (QNAME)
	records []samfile.Record
	refName string // the name of the reference (the first @SQ) they are mapped to
	// the query's primary lines (FLAG & 0x900 == 0, counting lines skipped as unmapped or mapped to another
	// reference): the SAM specification requires exactly one
	primaries int
	equals    bool // SEQ had "=" (the reference base), replaced by prepareQuery
	otherSeq  bool // SEQ had characters the specification does not allow, read as N
	idx       int
	err       error // why one of the query's lines could not be parsed, if one could not
	// the query's lines as read, in order: parsed into records (and err, otherSeq and primaries made final) by
	// prepareQuery, in a worker (see parseLines)
	lines []samLine
	size  int // the bytes of the query's lines, for the batches the workers are handed (see samBatch)
}

// samLine is one line of a query as the reader leaves it: its QNAME, and either the line itself (raw, a copy
// that the record parsed from it takes over), still to be parsed, with whether it was counted as a primary line;
// or, for a line the reader had to parse, its record or why it could not be parsed
type samLine struct {
	name    string
	raw     []byte
	counted bool
	rec     samfile.Record
	err     error
}

// samBatch is how many queries the sam commands hand a worker at a time: up to 32, or about 1 MiB of SAM text, so
// that long genomes (megabases) are handed over one at a time and the queries in flight hold a bounded amount of
// memory (see pipeline.RunBatched)
var samBatch = pipeline.Batch[samRecords]{Records: 32, Bytes: 1 << 20, Size: func(g samRecords) int { return g.size }}

// RecordName returns the query's name (see pipeline.Namer)
func (g samRecords) RecordName() string { return g.name }

// isLetter reports whether b is an ASCII letter (a base or an ambiguity code, as opposed to '-' or '*')
func isLetter(b byte) bool { return 'A' <= b && b <= 'Z' || 'a' <= b && b <= 'z' }

// swapInNs replaces unmapped positions with Ns
func swapInNs(seq []byte) []byte {
	for i, L := range seq {
		if L == '*' {
			seq[i] = 'N'
		}
	}
	return seq
}

// swapInGapsNs replaces internal unmapped positions ('*' between the first and last letters) with Ns and
// external unmapped positions (before the first letter or after the last) with '-'s. Only the ends are
// scanned position by position; the '*'s in between are found with bytes.IndexByte.
func swapInGapsNs(seq []byte) []byte {
	first := 0
	for first < len(seq) && !isLetter(seq[first]) {
		if seq[first] == '*' {
			seq[first] = '-'
		}
		first++
	}
	if first == len(seq) {
		return seq // no letters: every position was an end
	}
	last := len(seq) - 1
	for !isLetter(seq[last]) {
		if seq[last] == '*' {
			seq[last] = '-'
		}
		last--
	}
	for mid := seq[first:last]; ; {
		i := bytes.IndexByte(mid, '*')
		if i < 0 {
			break
		}
		mid[i] = 'N'
		mid = mid[i+1:]
	}
	return seq
}

// validateRecord checks that a mapped sam record is internally consistent and fits the reference, so that
// the code that builds alignments from CIGAR strings can index its sequence without going out of range.
func validateRecord(rec *samfile.Record, refLen int) error {

	bad := func(msg string) error {
		return errors.New("bad sam record: " + msg)
	}

	if rec.Ref < 0 {
		return bad("no reference sequence (RNAME is *) but not flagged as unmapped")
	}
	if rec.Pos < 0 {
		return bad("negative position")
	}

	refSpan, queryLen := samfile.CigarLengths(rec.Cigar)
	refEnd := rec.Pos + refSpan

	if queryLen != len(rec.Seq) {
		return bad("the CIGAR string describes " + strconv.Itoa(queryLen) + " query bases but SEQ has " + strconv.Itoa(len(rec.Seq)))
	}
	if refEnd > refLen {
		return bad("the alignment extends beyond the end of the reference (" + strconv.Itoa(refEnd) + " > " + strconv.Itoa(refLen) + ")")
	}

	return nil
}

// samSource reads a sam file one query at a time (see newSamSource). The messages about skipped lines are
// kept with the query they were read with, so that they can be written in input order with the
// pipeline's own warnings (see withNotes).
type samSource struct {
	header *samfile.Header
	next   func() (samRecords, error)

	mu    sync.Mutex
	notes map[int][]string // by the index of the query being read when the line was skipped
	tail  []string         // lines skipped after the last query

	// queries that prepareQuery accepted with a record whose SEQ had characters the specification does not
	// allow
	otherSeq atomic.Int64
}

// note keeps msg, a message about a line skipped while reading the query at index idx, for withNotes to write
// before that query's result
func (s *samSource) note(idx int, msg string) {
	s.mu.Lock()
	defer s.mu.Unlock()
	s.notes[idx] = append(s.notes[idx], msg)
}

// withNotes wraps a sink so that the messages about the lines skipped while reading each query are written
// to stderr before the query's result is handled.
func withNotes[T any](s *samSource, sink func(pipeline.Result[T]) error) func(pipeline.Result[T]) error {
	return func(r pipeline.Result[T]) error {
		s.mu.Lock()
		msgs := s.notes[r.Idx]
		delete(s.notes, r.Idx)
		s.mu.Unlock()
		for _, m := range msgs {
			io.WriteString(gfio.Stderr, m)
		}
		return sink(r)
	}
}

// writeTail writes the messages about the lines skipped after the last query
func (s *samSource) writeTail() {
	s.mu.Lock()
	defer s.mu.Unlock()
	for _, m := range s.tail {
		io.WriteString(gfio.Stderr, m)
	}
	s.tail = nil
	if n := s.otherSeq.Load(); n > 0 {
		fmt.Fprintf(gfio.Stderr, "warning: %d %s had characters in SEQ that the SAM specification does not allow (it allows letters, '=' and '.'), read as N\n",
			n, map[bool]string{true: "query", false: "queries"}[n == 1])
	}
}

// newSamSource reads the header of a sam file and returns a samSource whose next function returns the
// records for the next query each time it is called, and io.EOF after the last query. The records for a query are
// consecutive lines with the same QNAME; unmapped and secondary records, and records mapped to any
// reference other than the first @SQ, are skipped (with a message on stderr), and blank lines are
// ignored. A line that can't be parsed is recorded as the error of its query (whose other lines are still
// read, so that the next query starts in the right place). Most lines are not parsed here, only their first
// fields, which say which query a line belongs to and whether it is skipped; the workers parse the rest and check
// the records (see prepareQuery). An error from the returned function means the file could not be read.
func newSamSource(sam io.Reader) (*samSource, error) {
	r, err := samfile.NewReader(sam)
	if err != nil {
		return nil, err
	}
	h := r.Header
	if len(h.Refs) == 0 {
		return nil, errors.New("no reference sequence (@SQ line) in the sam header")
	}

	src := &samSource{header: h, notes: make(map[int][]string)}
	counter := 0     // the index of the query being read
	started := false // whether a line of that query has been read
	// a skipped line is listed with the query that comes after it in the file: the one being read if
	// none of its lines has been read yet, otherwise (as far as we know yet) the next one
	noteIdx := func() int {
		if started {
			return counter + 1
		}
		return counter
	}

	// the primary lines read for each QNAME since the current query started (a query's lines are
	// consecutive, so only this query's and the next one's are needed)
	primaries := map[string]int{}

	// readUsable returns the next line that is not skipped, or io.EOF. A line is kept as it is, for a worker to
	// parse, if its first fields say it is not skipped; one that is skipped, or whose first fields are not valid,
	// is parsed here, so that a line that can't be parsed is never skipped.
	readUsable := func() (samLine, error) {
		for {
			line, err := r.NextLine()
			if err != nil {
				return samLine{}, err
			}
			name, flags, ref, ok := h.HeadFields(line)
			if ok && flags&(samfile.FlagUnmapped|samfile.FlagSecondary) == 0 && ref <= 0 {
				primary := flags&(samfile.FlagSecondary|samfile.FlagSupplementary) == 0
				if primary {
					primaries[string(name)]++
				}
				return samLine{name: string(name), raw: bytes.Clone(line), counted: primary}, nil
			}
			rec, err := h.ParseLine(line)
			var bad *samfile.LineError
			if errors.As(err, &bad) {
				return samLine{name: bad.Name, err: bad.Err}, nil
			}
			if rec.Primary() {
				primaries[rec.Name]++
			}
			// the third bit (== 4) in the sam flag is set if the read is unmapped
			if rec.Flags&samfile.FlagUnmapped != 0 {
				src.note(noteIdx(), "info: skipping unmapped read: "+rec.Name+"\n")
				continue
			}
			// the 9th bit (== 256) in the sam flag is set if the mapping is secondary
			if rec.Flags&samfile.FlagSecondary != 0 {
				src.note(noteIdx(), "info: ignoring secondary mapping: "+rec.Name+"\n")
				continue
			}
			// only one reference sequence is supported: records mapped to any other @SQ are skipped
			if rec.Ref > 0 {
				src.note(noteIdx(), "warning: skipping record mapped to a reference other than the first @SQ ("+h.Refs[rec.Ref].Name+"): "+rec.Name+"\n")
				continue
			}
			return samLine{name: rec.Name, rec: rec}, nil
		}
	}

	var pending *samLine // the first line of the next query, once it has been read
	finished := false

	next := func() (samRecords, error) {
		group := samRecords{idx: counter, refName: h.Refs[0].Name}
		started = false
		for !finished {
			var l samLine
			if pending != nil {
				l = *pending
				pending = nil
			} else {
				l, err = readUsable()
				if err == io.EOF {
					finished = true
					break
				}
				if err != nil {
					return samRecords{}, err
				}
			}
			if started && l.name != group.name {
				pending = &l
				break
			}
			started = true
			group.name = l.name
			group.lines = append(group.lines, l)
			group.size += len(l.raw) + len(l.rec.Seq)
		}
		group.primaries = primaries[group.name]
		// (the lines of the next query read so far, its first usable line included, stay counted)
		next := 0
		if pending != nil {
			next = primaries[pending.name]
		}
		clear(primaries)
		if next > 0 {
			primaries[pending.name] = next
		}
		if !started {
			src.mu.Lock()
			src.tail = append(src.tail, src.notes[counter]...)
			delete(src.notes, counter)
			src.mu.Unlock()
			return samRecords{}, io.EOF
		}
		counter++
		return group, nil
	}

	src.next = next
	return src, nil
}

// checkRefLength checks that a reference sequence of length n is as long as the sam header's (first) @SQ
func (s *samSource) checkRefLength(n int) error {
	if l := s.header.Refs[0].Length; l != n {
		return errors.New("the length of the reference sequence (" + strconv.Itoa(n) + ") does not match the length in the sam header (" + strconv.Itoa(l) + ")")
	}
	return nil
}

// warnGappedReference warns, if the reference has gaps ('-'), that what (such as "--start and --end") is
// in ungapped reference coordinates. An aligner keeps each gap as a position, so the SAM file's coordinates
// count them.
func warnGappedReference(gaps int, what string) {
	if gaps > 0 {
		fmt.Fprintf(gfio.Stderr, "warning: --reference has %d gap characters ('-'): %s are in ungapped reference coordinates, which don't count them (the SAM file's do)\n", gaps, what)
	}
}

// prepareQuery checks the records for one query against a reference of length refLen (its bases, ref, may be
// nil), replaces each "=" in their SEQ by the reference base (or by N if ref is nil; group.equals says
// whether there were any), and resolves the overlaps between them. The error, if any, carries the query's
// name. A query it accepts whose SEQ had characters the specification does not allow is counted for the
// warning written by writeTail.
func (s *samSource) prepareQuery(group samRecords, ref []byte, refLen int) (samRecords, error) {
	group = s.parseLines(group)
	if group.err != nil {
		return samRecords{}, pipeline.Named(group.name, group.err)
	}
	if group.primaries != 1 {
		return samRecords{}, pipeline.Named(group.name, errors.New("bad sam records: the query has "+
			strconv.Itoa(group.primaries)+" primary lines (FLAG & 0x900 == 0), and the SAM specification requires exactly one"))
	}
	for i := range group.records {
		if err := validateRecord(&group.records[i], refLen); err != nil {
			return samRecords{}, pipeline.Named(group.name, err)
		}
		had, err := group.records[i].ResolveEquals(ref)
		if err != nil {
			return samRecords{}, pipeline.Named(group.name, err)
		}
		group.equals = group.equals || had
	}
	var notes []string
	group.records, notes = resolveOverlaps(group.records)
	for _, n := range notes { // (written with the query's result, in input order)
		s.note(group.idx, n)
	}
	if group.otherSeq {
		s.otherSeq.Add(1)
	}
	return group, nil
}

// parseLines parses the query's lines that the reader kept as they are, in order: the query's records, and its
// error (the first line that could not be parsed, whether here or by the reader), are as if the reader had parsed
// every line. A line that cannot be parsed is not a primary line, so it is taken back off the reader's count.
// Each record takes over its line's copy (see samfile.Header.ParseRecordInPlace).
func (s *samSource) parseLines(group samRecords) samRecords {
	for _, l := range group.lines {
		rec, err := l.rec, l.err
		if l.raw != nil {
			rec, err = s.header.ParseRecordInPlace(l.raw)
			if err != nil && l.counted {
				group.primaries--
			}
		}
		if err != nil {
			if group.err == nil {
				group.err = err
			}
			continue
		}
		group.records = append(group.records, rec)
		group.otherSeq = group.otherSeq || rec.OtherSeq
	}
	group.lines = nil
	return group
}

// queryNoun names the records of the sam pipelines (one query's records) in warnings
var queryNoun = pipeline.Noun{One: "query", Many: "queries"}
