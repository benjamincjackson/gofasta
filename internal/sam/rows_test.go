package sam

// The alignments of a query built the other way: one row per record (alignRecord), merged column by column
// (checkAndGetFlattenedSeq), which is right for any records, overlapping or not. The commands build one row
// (paintRecords), which needs records whose overlaps resolveOverlaps has resolved; the tests check it against
// these (paint_test.go), and check these on overlapping records too.

import (
	"bytes"
	"errors"
	"sort"
	"strconv"

	"github.com/benjamincjackson/gofasta/v2/internal/samfile"
)

// alignRecord builds the aligned query row of a SAM record from its CIGAR, in reference coordinates:
// reference positions before the record and (if insertions are not kept) after it are '*', deletions
// are '-', and skipped regions (N) are '*'. If reference is not nil it also builds the aligned
// reference row, which starts with the reference bases before the record and has '-' opposite kept
// insertions; refLen is then len(reference). Insertions relative to the reference are kept if
// includeInsertions, and otherwise left out (so the query row has refLen columns).
func alignRecord(rec samfile.Record, reference []byte, refLen int, includeInsertions bool) ([]byte, []byte, error) {
	if rec.Pos < 0 {
		return nil, nil, errors.New("unmapped read")
	}
	withRef := reference != nil
	seq := rec.Seq

	query := bytes.Repeat([]byte{'*'}, rec.Pos)
	var ref []byte
	if withRef {
		ref = append(make([]byte, 0, len(reference)), reference[:rec.Pos]...)
	}

	q, r := 0, rec.Pos // the next query and reference positions
	for _, op := range rec.Cigar {
		n := op.Len()
		switch op.Type() {
		case samfile.CigarMatch, samfile.CigarEqual, samfile.CigarMismatch:
			query = append(query, seq[q:q+n]...)
			if withRef {
				ref = append(ref, reference[r:r+n]...)
			}
			q, r = q+n, r+n
		case samfile.CigarInsertion:
			if includeInsertions {
				query = append(query, seq[q:q+n]...)
				if withRef {
					ref = append(ref, bytes.Repeat([]byte{'-'}, n)...)
				}
			}
			q += n
		case samfile.CigarDeletion, samfile.CigarSkipped:
			fill := byte('-')
			if op.Type() == samfile.CigarSkipped {
				fill = '*'
			}
			query = append(query, bytes.Repeat([]byte{fill}, n)...)
			if withRef {
				ref = append(ref, reference[r:r+n]...)
			}
			r += n
		case samfile.CigarSoftClipped:
			q += n
		case samfile.CigarHardClipped, samfile.CigarPadded:
		default:
			// (samfile.Header.ParseRecord has already rejected these)
			return nil, nil, errors.New("unsupported CIGAR operation " + op.Type().String())
		}
	}

	if !includeInsertions {
		query = append(query, bytes.Repeat([]byte{'*'}, refLen-len(query))...)
	}
	return query, ref, nil
}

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

// seqFromRows is the aligned sequence of one query from its records, with one row per record (alignRecord),
// flattened column by column, which is right for any block of records, overlapping or not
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

// insertionOccurence stores information about a single insertion from cigars in a block of SAM records,
// which is used to appropriately gap the other sam lines belonging to the same query sequence
type insertionOccurence struct {
	start     int
	length    int
	rowNumber int
}

// pairFromRows is blockToPairwiseAlignment with one row per record (alignRecord), merged column by column,
// which is right for any block of records, overlapping or not (blockToPairwiseAlignment needs them resolved)
func pairFromRows(group samRecords, ref []byte, omitIns bool) (alignPair, error) {
	qname := group.records[0].Name
	refname := group.refName
	if omitIns {
		Q := make([][]byte, 0, len(group.records))
		for _, line := range group.records {
			seq, _, err := alignRecord(line, ref, len(ref), false)
			if err != nil {
				return alignPair{}, err
			}
			Q = append(Q, seq)
		}
		Qflat, _ := checkAndGetFlattenedSeq(Q, qname)
		return alignPair{ref: ref, query: swapInNs(Qflat), refname: refname, queryname: qname, idx: group.idx}, nil
	}

	refRows := make([][]byte, len(group.records))
	queRows := make([][]byte, len(group.records))
	for i, line := range group.records {
		var err error
		if queRows[i], refRows[i], err = alignRecord(line, ref, len(ref), true); err != nil {
			return alignPair{}, err
		}
	}

	pair := blockToSeqPair(refRows, queRows, group.records, ref)
	pair.refname = refname
	pair.queryname = qname
	pair.idx = group.idx
	return pair, nil
}

// blockToSeqPair merges the aligned rows of one query's sam records (refRows[i] and queRows[i] from
// records[i], each with its own insertions) into one pairwise alignment between the reference and the
// query, including the query's insertions relative to the reference
func blockToSeqPair(refRows, queRows [][]byte, records []samfile.Record, ref []byte) alignPair {
	// Each row already has its own insertions; the other rows must be gapped for them, in order, left-most
	// first. If there are insertions and several rows, every row has to be rebuilt so that they all share
	// the same columns (a single row already has its own insertions in place).
	insertions := blockInsertions(records)
	if len(insertions) > 0 && len(refRows) > 1 {
		for j := range refRows {
			refRows[j], queRows[j] = gapRowForInsertions(refRows[j], queRows[j], j, insertions)
		}
	}

	width := 0
	for _, row := range refRows {
		width = max(width, len(row))
	}
	R, _ := checkAndGetFlattenedSeq(padTo(refRows, width), "reference")
	Q, _ := checkAndGetFlattenedSeq(padTo(queRows, width), records[0].Name)

	// extend the alignment to the reference length plus the total length of the insertions
	totalInsertionLength := 0
	for _, I := range insertions {
		totalInsertionLength += I.length
	}
	if diff := totalInsertionLength + len(ref) - len(R); diff > 0 {
		Q = append(Q, bytes.Repeat([]byte{'*'}, diff)...)
		R = append(R, ref[len(ref)-diff:]...)
	}

	return alignPair{ref: R, query: swapInNs(Q)}
}

// blockInsertions returns every insertion in records, sorted by the reference position it follows. The
// sort is stable, so insertions at the same position stay in the order they were found (row order, then
// cigar order), which is the order their columns are laid out in.
func blockInsertions(records []samfile.Record) []insertionOccurence {
	var insertions []insertionOccurence
	for i, r := range records {
		pos := r.Pos
		for _, op := range r.Cigar {
			if op.Type() == samfile.CigarInsertion {
				insertions = append(insertions, insertionOccurence{start: pos, length: op.Len(), rowNumber: i})
			}
			if _, r := op.Type().Consumes(); r == 1 {
				pos += op.Len()
			}
		}
	}
	sort.SliceStable(insertions, func(i, j int) bool { return insertions[i].start < insertions[j].start })
	return insertions
}

// gapRowForInsertions returns a copy of one row (a reference/query pair from a single SAM record) that
// has been given the columns for every insertion in the block: the row's own insertions keep their
// query bases, and gaps are added for everyone else's. Rows are built from reference coordinates (the
// n-th reference base), so a row's own earlier insertions, and insertions added for other rows, cannot
// shift a later insertion to the wrong column.
//
// refRow and queRow are as returned by alignRecord (the reference row has a '-' for each base the
// row has inserted), row is the index of this row in the block, and insertions are all of the insertions
// in the block, sorted by start (a stable sort of row order then cigar order, so this row's own are in
// cigar order). Insertions that start after the end of the row are not added (the row is padded later).
func gapRowForInsertions(refRow, queRow []byte, row int, insertions []insertionOccurence) ([]byte, []byte) {
	extra := 0
	for _, ins := range insertions {
		if ins.rowNumber != row {
			extra += ins.length
		}
	}
	outRef := make([]byte, 0, len(refRow)+extra)
	outQue := make([]byte, 0, len(queRow)+extra)

	// i is the next column of the row to copy, and c the number of reference bases copied so far; the
	// row's own inserted columns sit after reference base ins.start, where the walk reaches them
	i, c := 0, 0
	bases := len(refRow) // the reference bases in the row: its columns less its own inserted ones
	for _, ins := range insertions {
		if ins.rowNumber == row {
			bases -= ins.length
		}
	}
	for _, ins := range insertions {
		if ins.start > bases {
			break
		}
		n := ins.start - c
		outRef = append(outRef, refRow[i:i+n]...)
		outQue = append(outQue, queRow[i:i+n]...)
		i += n
		c = ins.start
		if ins.rowNumber == row {
			outRef = appendGaps(outRef, ins.length)
			outQue = append(outQue, queRow[i:i+ins.length]...)
			i += ins.length
		} else {
			outRef = appendGaps(outRef, ins.length)
			outQue = appendGaps(outQue, ins.length)
		}
	}
	outRef = append(outRef, refRow[i:]...)
	outQue = append(outQue, queRow[i:]...)
	return outRef, outQue
}

// padTo pads each row to length n with '*' (positions it does not cover)
func padTo(rows [][]byte, n int) [][]byte {
	for i, row := range rows {
		if len(row) < n {
			rows[i] = append(row, bytes.Repeat([]byte{'*'}, n-len(row))...)
		}
	}
	return rows
}
