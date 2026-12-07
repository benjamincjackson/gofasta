package closest

import (
	"errors"
	"io"
	"math"
	"slices"
	"sort"
	"strings"

	"github.com/benjamincjackson/gofasta/v2/internal/fasta"
	"github.com/benjamincjackson/gofasta/v2/internal/gfio"
)

// catchmentStruct contains information about the closest sequences to a particular query
type catchmentStruct struct {
	qname     string
	catchment []resultsStruct // once full, sorted (see rearrangeCatchment), so the last is the least close
}

// consider adds target to the catchment if there is room, or if it is closer than the furthest member
// (or as close and more complete). A distance that is undefined (NaN) or greater than maxdist (unless
// maxdist is -1) never qualifies.
func (neighbours *catchmentStruct) consider(target fasta.EncodedRecord, distance float64, catchmentSize int, maxdist float64) {
	if maxdist != -1.0 {
		// an undefined distance (NaN) can't be said to be within maxdist
		if math.IsNaN(distance) || distance > maxdist {
			return
		}
	}
	rs := resultsStruct{tname: target.ID, completeness: target.Score, distance: distance}
	if len(neighbours.catchment) < catchmentSize {
		neighbours.catchment = append(neighbours.catchment, rs)
		if len(neighbours.catchment) == catchmentSize {
			rearrangeCatchment(neighbours, catchmentSize)
		}
		return
	}
	if closer(rs, neighbours.catchment[catchmentSize-1]) {
		neighbours.insert(rs, catchmentSize)
	}
}

// insert puts rs into a full catchment, which is sorted, after every member at least as close (where sorting
// the catchment with rs added last would put it), and drops the least close
func (neighbours *catchmentStruct) insert(rs resultsStruct, catchmentSize int) {
	c := neighbours.catchment
	i := sort.Search(len(c), func(i int) bool { return closer(rs, c[i]) })
	neighbours.catchment = slices.Insert(c, i, rs)[:catchmentSize]
}

// closer reports whether a is closer than b: at a smaller genetic distance (see lessDistance), or at the same
// distance and more complete
func closer(a, b resultsStruct) bool {
	return lessDistance(a.distance, b.distance) || (a.distance == b.distance && a.completeness > b.completeness)
}

// ClosestN finds the closest sequence(s) by genetic distance to a query/queries. It writes the results
// to stdout or to file. Ties for distance are broken by genome completeness.
// threads is the number of goroutines that process records (fewer than 1 means 1).
func ClosestN(catchmentSize int, maxdist float64, query, target io.Reader, measure string, out io.Writer, sep byte, table bool, threads int, strict bool) error {
	if catchmentSize < 0 {
		return errors.New("the number of neighbours to find must not be negative")
	}

	if maxdist != -1.0 && catchmentSize == 0 {
		catchmentSize = math.MaxInt
	}

	queries, err := loadQueries(query, strict)
	if err != nil {
		return err
	}

	QResultsArray := make([]catchmentStruct, len(queries))
	for i, q := range queries {
		QResultsArray[i] = catchmentStruct{qname: q.ID, catchment: make([]resultsStruct, 0)}
	}

	err = scanTargets(queries, target, measure, threads, strict, func(st scoredTarget) {
		for i := range QResultsArray {
			QResultsArray[i].consider(st.target, st.distances[i], catchmentSize, maxdist)
		}
	})
	if err != nil {
		return err
	}

	// a catchment that never filled up has not been sorted yet
	for i := range QResultsArray {
		if n := len(QResultsArray[i].catchment); n < catchmentSize && n > 0 {
			rearrangeCatchment(&QResultsArray[i], n)
		}
	}

	if table {
		return writeClosestNTable(QResultsArray, out, sep, measure)
	}
	return writeClosestN(QResultsArray, out, sep)
}

// rearrangeCatchment sorts a catchmentStruct so that the sequences in its catchment field are in order of
// genetic distance, with ties broken by genome completeness (see closer). It is called when the catchment
// fills up, and before one that never filled up is written to output
func rearrangeCatchment(nS *catchmentStruct, catchmentSize int) {
	sort.SliceStable(nS.catchment, func(i, j int) bool { return closer(nS.catchment[i], nS.catchment[j]) })
	nS.catchment = nS.catchment[0:catchmentSize]
}

// writeClosestNTable writes one line per query and neighbour, with the distance between them, with
// delimiter sep
func writeClosestNTable(results []catchmentStruct, w io.Writer, sep byte, measure string) error {
	if err := gfio.WriteRow(w, sep, "query", "target", "distance"); err != nil {
		return err
	}
	for _, result := range results {
		for _, hit := range result.catchment {
			if err := gfio.WriteRow(w, sep, result.qname, hit.tname, formatDistance(hit.distance, measure)); err != nil {
				return err
			}
		}
	}
	return nil
}

// writeClosestN writes each query's neighbours, closest first, on one line, with delimiter sep
func writeClosestN(results []catchmentStruct, w io.Writer, sep byte) error {
	if err := gfio.WriteRow(w, sep, "query", "closest"); err != nil {
		return err
	}
	for _, result := range results {
		names := make([]string, len(result.catchment))
		for i, hit := range result.catchment {
			names[i] = hit.tname
		}
		if err := gfio.WriteRow(w, sep, result.qname, strings.Join(names, ";")); err != nil {
			return err
		}
	}
	return nil
}
