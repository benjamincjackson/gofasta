package sam

import (
	"bytes"
	"cmp"
	"errors"
	"slices"

	"github.com/benjamincjackson/gofasta/internal/samfile"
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

// insertedBases is one insertion of a query's records: the query bases inserted before reference position
// start (0-based, so after start reference bases)
type insertedBases struct {
	start int
	bases []byte
}

// paintRecords builds the aligned query row of one query's records in a single row of refLen columns,
// '*' where no record aligns, '-' for deletions, and '*' for skipped regions (N), as alignRecord does for
// each record, and also returns the records' insertions, sorted by start (a stable sort of record order,
// then CIGAR order). It reports false if two records align something at the same reference position:
// resolveOverlaps prevents that, and only then is the row what flattening the records' alignRecord rows
// gives (checkAndGetFlattenedSeq). Building one row rather than one per record keeps a query that is split
// over many records of a long genome to the memory of one row.
func paintRecords(records []samfile.Record, refLen int) ([]byte, []insertedBases, bool, error) {
	row := bytes.Repeat([]byte{'*'}, refLen)
	var insertions []insertedBases
	for _, rec := range records {
		if rec.Pos < 0 {
			return nil, nil, false, errors.New("unmapped read")
		}
		seq := rec.Seq
		q, r := 0, rec.Pos // the next query and reference positions
		for _, op := range rec.Cigar {
			n := op.Len()
			switch op.Type() {
			case samfile.CigarMatch, samfile.CigarEqual, samfile.CigarMismatch, samfile.CigarDeletion:
				for k := r; k < r+n; k++ {
					if row[k] != '*' {
						return nil, nil, false, nil
					}
				}
				if op.Type() == samfile.CigarDeletion {
					for k := r; k < r+n; k++ {
						row[k] = '-'
					}
				} else {
					copy(row[r:r+n], seq[q:q+n])
					q += n
				}
				r += n
			case samfile.CigarInsertion:
				insertions = append(insertions, insertedBases{start: r, bases: seq[q : q+n]})
				q += n
			case samfile.CigarSkipped:
				r += n
			case samfile.CigarSoftClipped:
				q += n
			case samfile.CigarHardClipped, samfile.CigarPadded:
			default:
				// (samfile.Header.ParseRecord has already rejected these)
				return nil, nil, false, errors.New("unsupported CIGAR operation " + op.Type().String())
			}
		}
	}
	slices.SortStableFunc(insertions, func(a, b insertedBases) int { return cmp.Compare(a.start, b.start) })
	return row, insertions, true, nil
}
