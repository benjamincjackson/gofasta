package genbank

import (
	"fmt"
	"reflect"
	"testing"
)

func TestGetPositions(t *testing.T) {
	l := Location{Representation: "1..5"}
	p, err := l.GetPositions()
	if err != nil {
		t.Error(err)
	}
	if !reflect.DeepEqual(p, []int{1, 2, 3, 4, 5}) {
		t.Errorf("Problem in TestGetPositions()")
		fmt.Println(p)
	}

	l = Location{Representation: "join(12..14,18..20)"}
	p, err = l.GetPositions()
	if err != nil {
		t.Error(err)
	}
	if !reflect.DeepEqual(p, []int{12, 13, 14, 18, 19, 20}) {
		t.Errorf("Problem in TestGetPositions()")
		fmt.Println(p)
	}

	l = Location{Representation: "complement(1..5)"}
	p, err = l.GetPositions()
	if err != nil {
		t.Error(err)
	}
	if !reflect.DeepEqual(p, []int{5, 4, 3, 2, 1}) {
		t.Errorf("Problem in TestGetPositions()")
		fmt.Println(p)
	}

	l = Location{Representation: "complement(join(1..5,8..10))"}
	p, err = l.GetPositions()
	if err != nil {
		t.Error(err)
	}
	if !reflect.DeepEqual(p, []int{10, 9, 8, 5, 4, 3, 2, 1}) {
		t.Errorf("Problem in TestGetPositions()")
		fmt.Println(p)
	}

	l = Location{Representation: "join(complement(8..10),complement(1..5))"}
	p, err = l.GetPositions()
	if err != nil {
		t.Error(err)
	}
	if !reflect.DeepEqual(p, []int{10, 9, 8, 5, 4, 3, 2, 1}) {
		t.Errorf("Problem in TestGetPositions()")
		fmt.Println(p)
	}

	l = Location{Representation: "join(complement(join(11..12,15..17)),complement(1..3))"}
	p, err = l.GetPositions()
	if err != nil {
		t.Error(err)
	}
	if !reflect.DeepEqual(p, []int{17, 16, 15, 12, 11, 3, 2, 1}) {
		t.Errorf("Problem in TestGetPositions()")
		fmt.Println(p)
	}
}

func TestIsReverse(t *testing.T) {
	l := Location{Representation: "1..5"}
	rev, err := l.IsReverse()
	if err != nil {
		t.Error(err)
	}
	if rev {
		t.Errorf("Problem in TestIsReverse()")
	}

	l = Location{Representation: "complement(join(1..5,8..10))"}
	rev, err = l.IsReverse()
	if err != nil {
		t.Error(err)
	}
	if !rev {
		t.Errorf("Problem in TestIsReverse()")
	}

	l = Location{Representation: "join(complement(join(11..12,15..17)),complement(1..3))"}
	rev, err = l.IsReverse()
	if err != nil {
		t.Error(err)
	}
	if !rev {
		t.Errorf("Problem in TestIsReverse()")
	}
}

// The strand comes from the direction of the location's first positions
func TestIsReverseFromFirstPositions(t *testing.T) {
	for loc, want := range map[string]bool{
		"1..9":                                    false,
		"complement(1..9)":                        true,
		"join(9000..9100,1..50)":                  false,
		"complement(join(1..50,9000..9100))":      true,
		"join(complement(5..9),complement(1..3))": true,
		"5..5": false,
	} {
		got, err := Location{Representation: loc}.IsReverse()
		if err != nil || got != want {
			t.Errorf("%s: got %v, %v, want %v", loc, got, err, want)
		}
	}
}

// "<" and ">" mark a range's start or stop as partial: the positions are those of the range without them,
// and Partial says which ends of the feature, in its own direction, are partial.
func TestLocationPartial(t *testing.T) {
	for _, tc := range []struct {
		loc               string
		first, last       int
		fivePrime, threep bool
	}{
		{"5..9", 5, 9, false, false},
		{"<5..9", 5, 9, true, false},
		{"5..>9", 5, 9, false, true},
		{"<5..>9", 5, 9, true, true},
		{"complement(<5..9)", 9, 5, false, true}, // the lowest position is the 3' end on the minus strand
		{"complement(5..>9)", 9, 5, true, false},
		{"join(<5..9,20..>30)", 5, 30, true, true},
		{"complement(join(<5..9,20..30))", 30, 5, false, true},
	} {
		l := Location{Representation: tc.loc}
		pos, err := l.GetPositions()
		if err != nil {
			t.Fatalf("%s: %v", tc.loc, err)
		}
		if pos[0] != tc.first || pos[len(pos)-1] != tc.last {
			t.Errorf("%s: positions %d..%d, want %d..%d", tc.loc, pos[0], pos[len(pos)-1], tc.first, tc.last)
		}
		five, three, err := l.Partial()
		if err != nil || five != tc.fivePrime || three != tc.threep {
			t.Errorf("%s: Partial gives %v, %v (%v), want %v, %v", tc.loc, five, three, err, tc.fivePrime, tc.threep)
		}
	}
	for _, bad := range []string{"<5..<9", ">5..9", "5..9>", "<..9"} {
		if _, err := (Location{Representation: bad}).GetPositions(); err == nil {
			t.Errorf("%s: want an error", bad)
		}
	}
}
