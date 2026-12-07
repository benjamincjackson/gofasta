package closest

import (
	"math"
	"math/rand"
	"slices"
	"sort"
	"strconv"
	"testing"

	"github.com/benjamincjackson/gofasta/v2/internal/fasta"
)

// A catchment holds the closest targets in order, ties kept in the order they came: the first catchmentSize
// of a stable sort of all the targets, whatever order they came in and however many ties there are
// (undefined distances, NaN, last)
func TestCatchmentIsTheClosestInOrder(t *testing.T) {
	r := rand.New(rand.NewSource(1))
	for trial := 0; trial < 2000; trial++ {
		size := 1 + r.Intn(6)
		var all []resultsStruct
		var c catchmentStruct
		for i := 0; i < r.Intn(40); i++ {
			d := float64(r.Intn(5))
			if r.Intn(8) == 0 {
				d = math.NaN()
			}
			rs := resultsStruct{tname: strconv.Itoa(i), completeness: int64(r.Intn(3)), distance: d}
			all = append(all, rs)
			c.consider(fasta.EncodedRecord{ID: rs.tname, Score: rs.completeness}, d, size, -1)
		}
		if n := len(c.catchment); n < size && n > 0 {
			rearrangeCatchment(&c, n)
		}
		sort.SliceStable(all, func(i, j int) bool { return closer(all[i], all[j]) })
		want := all[:min(size, len(all))]
		if !slices.EqualFunc(c.catchment, want, func(a, b resultsStruct) bool { return a.tname == b.tname }) {
			t.Fatalf("size %d: got %v, want %v", size, c.catchment, want)
		}
	}
}
