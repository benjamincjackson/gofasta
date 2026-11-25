package genbank

import (
	"errors"
	"slices"
	"strconv"
	"strings"
)

// locationErr is the error for a location that cannot be parsed
var locationErr = errors.New("Error parsing Genbank location")

// Location is a feature's location, as written in the GenBank file (for example "complement(join(1..5,9..12))")
type Location struct {
	Representation string
}

// String returns the location as written
func (l Location) String() string {
	return l.Representation
}

// maxLocationSpan is the largest number of positions one range may cover. It stops a typo such as
// "1..122222222222222222" from allocating all of memory.
const maxLocationSpan = 100_000_000

// GetPositions lists every position, 1-based, that the location spans, in the feature's own direction: a
// complemented location lists its positions in reverse order (3' to 5' on the forward strand). Supported are
// ranges ("5..9", with "<" before a start or ">" before a stop for an end that is partial, "<5..>9"),
// join(...) and complement(...), nested to a bounded depth.
func (l Location) GetPositions() ([]int, error) {
	pos, err := parseLocation(strings.TrimSpace(l.Representation), 0, nil)
	if err != nil || len(pos) == 0 {
		return []int{}, locationErr
	}
	return pos, nil
}

// Partial reports whether the location is partial at its 5' end (the first of GetPositions, the start of
// the feature in its own direction) and at its 3' end (the last): whether "<" or ">" marks that position.
func (l Location) Partial() (fivePrime, threePrime bool, err error) {
	marked := make(map[int]bool)
	pos, err := parseLocation(strings.TrimSpace(l.Representation), 0, marked)
	if err != nil || len(pos) == 0 {
		return false, false, locationErr
	}
	return marked[pos[0]], marked[pos[len(pos)-1]], nil
}

// IsReverse reports whether the location is on the reverse strand: its first two positions descend, as they do in
// complement(...), so a forward join across the origin of a circular genome, such as
// join(9000..9100,1..50), is forward. A single position is forward.
func (l Location) IsReverse() (bool, error) {
	pos, err := l.GetPositions()
	if err != nil {
		return true, err
	}
	return len(pos) > 1 && pos[1] < pos[0], nil
}

// maxLocationDepth bounds the nesting of join/complement
const maxLocationDepth = 32

// parseLocation lists the positions of location s (see GetPositions), adding the positions that "<" or ">"
// marks as partial to marked if it is not nil
func parseLocation(s string, depth int, marked map[int]bool) ([]int, error) {
	if depth > maxLocationDepth {
		return nil, locationErr
	}
	s = strings.TrimSpace(s)
	switch {
	case strings.HasPrefix(s, "complement(") && strings.HasSuffix(s, ")"):
		pos, err := parseLocation(s[len("complement("):len(s)-1], depth+1, marked)
		if err != nil {
			return nil, err
		}
		slices.Reverse(pos)
		return pos, nil
	case strings.HasPrefix(s, "join(") && strings.HasSuffix(s, ")"):
		fields, err := splitOnOuterCommas(s[len("join(") : len(s)-1])
		if err != nil {
			return nil, err
		}
		pos := make([]int, 0)
		for _, f := range fields {
			p, err := parseLocation(f, depth+1, marked)
			if err != nil {
				return nil, err
			}
			if len(pos)+len(p) > maxLocationSpan {
				return nil, locationErr
			}
			pos = append(pos, p...)
		}
		return pos, nil
	default:
		return posFromRange(s, marked)
	}
}

// posFromRange lists the positions of "start..stop" (1-based, inclusive, start <= stop), where "<" before
// start or ">" before stop marks that end as partial (added to marked, if it is not nil)
func posFromRange(s string, marked map[int]bool) ([]int, error) {
	fields := strings.Split(s, "..")
	if len(fields) != 2 {
		return nil, locationErr
	}
	a, b := strings.TrimSpace(fields[0]), strings.TrimSpace(fields[1])
	startPartial, stopPartial := strings.HasPrefix(a, "<"), strings.HasPrefix(b, ">")
	start, err := strconv.Atoi(strings.TrimPrefix(a, "<"))
	if err != nil {
		return nil, err
	}
	stop, err := strconv.Atoi(strings.TrimPrefix(b, ">"))
	if err != nil {
		return nil, err
	}
	if marked != nil {
		if startPartial {
			marked[start] = true
		}
		if stopPartial {
			marked[stop] = true
		}
	}
	if start < 1 || stop < start || stop-start >= maxLocationSpan {
		return nil, locationErr
	}
	pos := make([]int, 0, stop-start+1)
	for i := start; i <= stop; i++ {
		pos = append(pos, i)
	}
	return pos, nil
}

// splitOnOuterCommas divides the inside of a join(...) into its top-level fields, separated by commas; the
// commas inside a nested join(...) or complement(...) do not split it. Unbalanced brackets are an error.
func splitOnOuterCommas(s string) ([]string, error) {
	fields := make([]string, 0)
	open, start := 0, 0
	for i, r := range s {
		switch r {
		case '(':
			open++
		case ')':
			open--
			if open < 0 {
				return nil, locationErr
			}
		case ',':
			if open == 0 {
				fields = append(fields, s[start:i])
				start = i + 1
			}
		}
	}
	if open != 0 {
		return nil, locationErr
	}
	return append(fields, s[start:]), nil
}
