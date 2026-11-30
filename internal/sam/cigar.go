package sam

import (
	"bytes"
	"cmp"
	"errors"
	"slices"
	"strconv"

	"github.com/benjamincjackson/gofasta/internal/samfile"
)

// insertedBases is one insertion of a query's records: the query bases inserted before reference position
// start (0-based, so after start reference bases)
type insertedBases struct {
	start int
	bases []byte
}

// paintRecords builds the aligned query row of one query's records in a single row of refLen columns:
// '*' where no record aligns, '-' for deletions, and '*' for skipped regions (N); it also returns the
// records' insertions, sorted by start (a stable sort of record order, then CIGAR order). The records must
// not align anything at the same reference position, as resolveOverlaps leaves them: two that do are a bug,
// and paintRecords panics. Building one row rather than one per record keeps a query that is split over many
// records of a long genome to the memory of one row. (The tests check it against building one row per record
// and merging them column by column, which is right for any records.)
func paintRecords(records []samfile.Record, refLen int) ([]byte, []insertedBases, error) {
	row := bytes.Repeat([]byte{'*'}, refLen)
	var insertions []insertedBases
	for _, rec := range records {
		if rec.Pos < 0 {
			return nil, nil, errors.New("unmapped read")
		}
		seq := rec.Seq
		q, r := 0, rec.Pos // the next query and reference positions
		for _, op := range rec.Cigar {
			n := op.Len()
			switch op.Type() {
			case samfile.CigarMatch, samfile.CigarEqual, samfile.CigarMismatch, samfile.CigarDeletion:
				for k := r; k < r+n; k++ {
					if row[k] != '*' {
						panic("sam: two records of query " + rec.Name + " align at reference position " + strconv.Itoa(k+1) + " after resolveOverlaps")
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
				return nil, nil, errors.New("unsupported CIGAR operation " + op.Type().String())
			}
		}
	}
	slices.SortStableFunc(insertions, func(a, b insertedBases) int { return cmp.Compare(a.start, b.start) })
	return row, insertions, nil
}
