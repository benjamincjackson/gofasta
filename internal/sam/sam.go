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
}

// RecordName returns the query's name (see pipeline.Namer)
func (g samRecords) RecordName() string { return g.name }

// isLetter reports whether b is an ASCII letter (a base or an ambiguity code, as opposed to '-' or '*')
func isLetter(b byte) bool { return 'A' <= b && b <= 'Z' || 'a' <= b && b <= 'z' }

// getNucFromSite flattens a site to a single nucleotide when a query sequence
// has secondary mappings (multiple records/lines) in the SAM file.
// * If there is more than one distinct alphabetic character at this site, an N is returned, with a
// message for stderr listing the distinct characters, in byte order (otherwise the message is "").
// * Otherwise the largest byte at the site is returned, so alphabetic characters override '-'s and '*'s.
func getNucFromSite(s []byte, qname string, pos int) (byte, string) {
	var m byte
	var seen [256]bool
	letters := 0
	for _, e := range s {
		if e > m {
			m = e
		}
		if !seen[e] {
			seen[e] = true
			if isLetter(e) {
				letters++
			}
		}
	}

	if letters > 1 {
		distinct := make([]byte, 0, len(s))
		for b := range seen {
			if seen[b] {
				distinct = append(distinct, byte(b))
			}
		}
		return 'N', "warning: ambiguous overlapping alignment: " + qname + ": " + strconv.Itoa(pos+1) + ": " + string(distinct) + "\n"
	}

	return m, ""
}

// checkAndGetFlattenedSeq applies getNucFromSite over all sites in a block
// of SAM records to get a single flattened sequence for one query, and its messages for stderr
func checkAndGetFlattenedSeq(block [][]byte, qname string) ([]byte, []string) {

	seq := make([]byte, len(block[0]))
	if len(block) == 1 {
		copy(seq, block[0])
		return seq, nil
	}
	var notes []string
	site := make([]byte, len(block))

	for j := range block[0] {
		if b, ok := agreedNuc(block, j); ok {
			seq[j] = b
			continue
		}
		for i := range block {
			site[i] = block[i][j]
		}
		var note string
		if seq[j], note = getNucFromSite(site, qname, j); note != "" {
			notes = append(notes, note)
		}
	}

	return seq, notes
}

// agreedNuc returns what getNucFromSite would for column j of block when every row has the same byte
// there, or '*' (not covered): that byte, or the larger of it and '*' where some rows have '*'. It
// reports false if two rows have different bytes other than '*', for getNucFromSite to settle.
func agreedNuc(block [][]byte, j int) (byte, bool) {
	v, star := byte('*'), false
	for _, row := range block {
		switch b := row[j]; {
		case b == '*':
			star = true
		case v == '*':
			v = b
		case b != v:
			return 0, false
		}
	}
	if star {
		v = max(v, '*')
	}
	return v, true
}

// getSeqFromBlock gets the aligned sequence of one query from its SAM records, flattening them into one
// sequence if there is more than one: in one row (paintRecords) where they do not overlap, as after
// resolveOverlaps, and otherwise one row per record, flattened column by column. It also returns the
// messages for stderr that flattening gives (see getNucFromSite).
func getSeqFromBlock(records []samfile.Record, refLen int, includeInsertions bool) ([]byte, []string, error) {
	if !includeInsertions {
		row, _, ok, err := paintRecords(records, refLen)
		if err != nil {
			return nil, nil, err
		}
		if ok {
			return row, nil, nil
		}
	}
	return seqFromRows(records, refLen, includeInsertions)
}

// seqFromRows is getSeqFromBlock with one row per record (alignRecord), flattened column by column, which
// is right for any block of records, overlapping or not
func seqFromRows(records []samfile.Record, refLen int, includeInsertions bool) ([]byte, []string, error) {
	block := make([][]byte, len(records))
	for i, line := range records {
		row, _, err := alignRecord(line, nil, refLen, includeInsertions)
		if err != nil {
			return nil, nil, err
		}
		block[i] = row
	}
	seq, notes := checkAndGetFlattenedSeq(block, records[0].Name)
	return seq, notes, nil
}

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
// read, so that the next query starts in the right place). The records are not checked here: see
// prepareQuery. An error from the returned function means the file could not be read.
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

	// a parsed line: its QNAME, and the record or why it could not be parsed
	type samLine struct {
		name string
		rec  samfile.Record
		err  error
	}

	// readUsable returns the next line that is not skipped, or io.EOF
	readUsable := func() (samLine, error) {
		for {
			rec, err := r.Next()
			var bad *samfile.LineError
			if errors.As(err, &bad) {
				return samLine{name: bad.Name, err: bad.Err}, nil
			}
			if err != nil {
				return samLine{}, err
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
			if l.err != nil {
				if group.err == nil {
					group.err = l.err
				}
				continue
			}
			group.records = append(group.records, l.rec)
			group.otherSeq = group.otherSeq || l.rec.OtherSeq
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

// queryNoun names the records of the sam pipelines (one query's records) in warnings
var queryNoun = pipeline.Noun{One: "query", Many: "queries"}
