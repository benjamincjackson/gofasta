package updown

import (
	"math/rand"
	"slices"
	"sort"
	"strconv"
	"testing"
)

// A bin holds the closest targets in order, ties kept in the order they came: the first size of a stable sort
// of all the targets, whatever order they came in and however many ties there are
func TestCatchmentIsTheClosestInOrder(t *testing.T) {
	r := rand.New(rand.NewSource(1))
	for trial := 0; trial < 2000; trial++ {
		size := 1 + r.Intn(6)
		var all []resultsStruct
		var c updownCatchmentSubStruct
		for i := 0; i < r.Intn(40); i++ {
			rs := resultsStruct{tname: strconv.Itoa(i), distance: r.Intn(5), ambCount: r.Intn(3)}
			all = append(all, rs)
			c.consider(rs, size)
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
