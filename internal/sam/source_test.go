package sam

import (
	"errors"
	"fmt"
	"io"
	"reflect"
	"strings"
	"testing"

	"github.com/benjamincjackson/gofasta/v2/internal/pipeline"
	"github.com/benjamincjackson/gofasta/v2/internal/samfile"
)

// samLineFor returns a sam alignment line for query name with the given flag and position
func samLineFor(name, flag, pos string) string {
	return name + "\t" + flag + "\tr\t" + pos + "\t60\t10M\t*\t0\t0\tATGAAACCCG\t*"
}

// readAllQueries calls src.next until io.EOF and returns the queries in order
func readAllQueries(t *testing.T, src *samSource) []samRecords {
	t.Helper()
	var groups []samRecords
	for {
		g, err := src.next()
		g = src.parseLines(g) // as a worker does first
		if err == io.EOF {
			return groups
		}
		if err != nil {
			t.Fatalf("next: unexpected error: %v", err)
		}
		groups = append(groups, g)
	}
}

func TestSamSourceGroupsConsecutiveRecordsByName(t *testing.T) {
	in := "@SQ\tSN:r\tLN:45\n" + strings.Join([]string{
		samLineFor("q1", "0", "1"),
		samLineFor("q1", "2048", "20"),
		samLineFor("q2", "0", "5"),
		samLineFor("q3", "0", "1"),
		samLineFor("q3", "2048", "30"),
		samLineFor("q3", "2048", "10"),
	}, "\n") + "\n"
	src, err := newSamSource(strings.NewReader(in))
	if err != nil {
		t.Fatal(err)
	}
	groups := readAllQueries(t, src)

	type summary struct {
		idx  int
		name string
		pos  []int
	}
	var got []summary
	for _, g := range groups {
		if g.err != nil {
			t.Errorf("%s: unexpected error: %v", g.name, g.err)
		}
		s := summary{idx: g.idx, name: g.name}
		for _, r := range g.records {
			s.pos = append(s.pos, r.Pos)
		}
		got = append(got, s)
	}
	want := []summary{
		{0, "q1", []int{0, 19}},
		{1, "q2", []int{4}},
		{2, "q3", []int{0, 29, 9}},
	}
	if !reflect.DeepEqual(got, want) {
		t.Errorf("got %v, want %v", got, want)
	}
}

// A line that can't be parsed becomes the error of the query it belongs to (by QNAME); that query's other
// lines are still consumed, so the queries after it are read normally.
func TestSamSourceParseErrorStaysWithItsQuery(t *testing.T) {
	in := "@SQ\tSN:r\tLN:45\n" + strings.Join([]string{
		samLineFor("q1", "0", "1"),
		samLineFor("q2", "0", "1"),
		samLineFor("q2", "notaflag", "1"),
		samLineFor("q2", "2048", "20"),
		samLineFor("q3", "0", "1"),
	}, "\n") + "\n"
	src, err := newSamSource(strings.NewReader(in))
	if err != nil {
		t.Fatal(err)
	}
	groups := readAllQueries(t, src)
	if len(groups) != 3 {
		t.Fatalf("got %d queries, want 3", len(groups))
	}
	if groups[0].name != "q1" || groups[0].err != nil || len(groups[0].records) != 1 {
		t.Errorf("q1: got %+v", groups[0])
	}
	if groups[1].name != "q2" || groups[1].err == nil {
		t.Errorf("q2: want a parse error, got name %q err %v", groups[1].name, groups[1].err)
	}
	if len(groups[1].records) != 2 {
		t.Errorf("q2: got %d parsed records, want 2", len(groups[1].records))
	}
	if groups[2].name != "q3" || groups[2].err != nil || groups[2].idx != 2 {
		t.Errorf("q3: got %+v", groups[2])
	}

	// the error makes prepareQuery fail with the query's name attached
	_, err = src.prepareQuery(groups[1], nil, 45)
	var recErr *pipeline.RecordError
	if !errors.As(err, &recErr) || recErr.Name != "q2" {
		t.Errorf("prepareQuery(q2): want a RecordError named q2, got %#v", err)
	}
}

// Blank lines are ignored, CRLF line endings are accepted, and a last line without a newline is read.
func TestSamSourceBlankLinesCRLFAndNoFinalNewline(t *testing.T) {
	in := "@SQ\tSN:r\tLN:45\r\n" +
		"\n" + samLineFor("q1", "0", "1") + "\r\n" +
		"\r\n\n" + samLineFor("q2", "0", "1") + "\n" +
		"\n" + samLineFor("q3", "0", "1")
	src, err := newSamSource(strings.NewReader(in))
	if err != nil {
		t.Fatal(err)
	}
	groups := readAllQueries(t, src)
	var names []string
	for _, g := range groups {
		if g.err != nil {
			t.Errorf("%s: unexpected error: %v", g.name, g.err)
		}
		names = append(names, g.name)
	}
	if want := []string{"q1", "q2", "q3"}; !reflect.DeepEqual(names, want) {
		t.Errorf("got queries %v, want %v", names, want)
	}
}

func TestSamSourceHeaderOnly(t *testing.T) {
	src, err := newSamSource(strings.NewReader("@SQ\tSN:r\tLN:45\n"))
	if err != nil {
		t.Fatal(err)
	}
	if groups := readAllQueries(t, src); len(groups) != 0 {
		t.Errorf("got %d queries, want 0", len(groups))
	}
}

// The messages about skipped lines are kept with the first query that comes after them in the file, and
// those after the last query go to the tail.
func TestSamSourceNotesOrdering(t *testing.T) {
	in := "@SQ\tSN:r\tLN:45\n@SQ\tSN:s\tLN:90\n" + strings.Join([]string{
		"u0\t4\t*\t0\t0\t*\t*\t0\t0\tATGAAACCCG\t*", // before q1: noted with q1
		samLineFor("q1", "0", "1"),
		samLineFor("q1", "256", "5"), // after q1 has started: noted with the next query
		samLineFor("q1", "2048", "20"),
		"o1\t0\ts\t1\t60\t10M\t*\t0\t0\tATGAAACCCG\t*", // other @SQ: noted with q2
		samLineFor("q2", "0", "1"),
		"u2\t4\t*\t0\t0\t*\t*\t0\t0\tATGAAACCCG\t*", // after the last query: tail
	}, "\n") + "\n"
	src, err := newSamSource(strings.NewReader(in))
	if err != nil {
		t.Fatal(err)
	}
	groups := readAllQueries(t, src)
	if len(groups) != 2 || len(groups[0].records) != 2 || len(groups[1].records) != 1 {
		t.Fatalf("unexpected queries: %+v", groups)
	}

	wantNotes := map[int][]string{
		0: {"info: skipping unmapped read: u0\n"},
		1: {
			"info: ignoring secondary mapping: q1\n",
			"warning: skipping record mapped to a reference other than the first @SQ (s): o1\n",
		},
	}
	if !reflect.DeepEqual(src.notes, wantNotes) {
		t.Errorf("notes: got %q, want %q", src.notes, wantNotes)
	}
	if want := []string{"info: skipping unmapped read: u2\n"}; !reflect.DeepEqual(src.tail, want) {
		t.Errorf("tail: got %q, want %q", src.tail, want)
	}
}

// An empty sam file is an error that says so
func TestSamSourceEmptyFile(t *testing.T) {
	if _, err := newSamSource(strings.NewReader("")); !errors.Is(err, samfile.ErrEmpty) {
		t.Errorf("want samfile.ErrEmpty, got %v", err)
	}
}

// Exactly one primary line (FLAG & 0x900 == 0) per query, counting a line on another @SQ, which is skipped
func TestPrimaryLines(t *testing.T) {
	text := "@HD\tVN:1.6\n@SQ\tSN:ref\tLN:100\n@SQ\tSN:other\tLN:50\n" +
		"one\t0\tref\t1\t60\t4M\t*\t0\t0\tACGT\t*\n" +
		"one\t2048\tref\t10\t60\t4M\t*\t0\t0\tACGT\t*\n" +
		"none\t2048\tref\t1\t60\t4M\t*\t0\t0\tACGT\t*\n" +
		"two\t0\tref\t1\t60\t4M\t*\t0\t0\tACGT\t*\n" +
		"two\t0\tref\t10\t60\t4M\t*\t0\t0\tACGT\t*\n" +
		"elsewhere\t0\tother\t1\t60\t4M\t*\t0\t0\tACGT\t*\n" + // the primary line is on another reference
		"elsewhere\t2048\tref\t1\t60\t4M\t*\t0\t0\tACGT\t*\n"
	src, err := newSamSource(strings.NewReader(text))
	if err != nil {
		t.Fatal(err)
	}
	want := map[string]bool{"one": true, "none": false, "two": false, "elsewhere": true}
	for {
		g, err := src.next()
		g = src.parseLines(g) // as a worker does first
		if err != nil {
			break
		}
		_, err = src.prepareQuery(g, nil, 100)
		if (err == nil) != want[g.name] {
			t.Errorf("%s: got error %v, want ok = %v", g.name, err, want[g.name])
		}
		delete(want, g.name)
	}
	if len(want) != 0 {
		t.Errorf("queries not read: %v", want)
	}
}

// Only the queries that prepareQuery accepts are counted for the warning about characters in SEQ that the
// specification does not allow: a query skipped as bad is not.
func TestOtherSeqCountsAcceptedQueries(t *testing.T) {
	text := "@HD\tVN:1.6\n@SQ\tSN:ref\tLN:100\n" +
		"good\t0\tref\t1\t60\t4M\t*\t0\t0\tAC-T\t*\n" +
		"bad\t0\tref\t1\t60\t5M\t*\t0\t0\tAC-T\t*\n" + // the CIGAR is longer than SEQ
		"plain\t0\tref\t1\t60\t4M\t*\t0\t0\tACGT\t*\n"
	src, err := newSamSource(strings.NewReader(text))
	if err != nil {
		t.Fatal(err)
	}
	want := map[string]bool{"good": true, "bad": false, "plain": true}
	for {
		g, err := src.next()
		g = src.parseLines(g) // as a worker does first
		if err != nil {
			break
		}
		_, err = src.prepareQuery(g, nil, 100)
		if (err == nil) != want[g.name] {
			t.Errorf("%s: got error %v, want ok = %v", g.name, err, want[g.name])
		}
	}
	if n := src.otherSeq.Load(); n != 1 {
		t.Errorf("got %d queries counted, want 1 (only good)", n)
	}
}

// samLineWith is a line of query name with the given FLAG, POS, CIGAR and SEQ (RNAME r)
func samLineWith(name, flag, pos, cigar, seq string) string {
	return name + "\t" + flag + "\tr\t" + pos + "\t60\t" + cigar + "\t*\t0\t0\t" + seq + "\t*"
}

// The reader reads only a line's first fields and the worker parses the rest (parseLines), but a query comes out
// as if every line had been parsed by the reader: a line that can't be parsed is never skipped, whatever its FLAG
// says, and the query's error is that of its first such line in the file, whether the reader or the worker found
// it. (The primary lines are compared only for a query without an error: they are not looked at otherwise.)
func TestSamSourceWorkersParseAsTheReaderWould(t *testing.T) {
	good := samLineWith("q1", "0", "1", "10M", "ATGAAACCCG")
	badCigar := samLineWith("q1", "0", "1", "10Z", "ATGAAACCCG")             // found by the worker
	badSeqLen := samLineWith("q1", "2048", "1", "10M", "ATGA")               // found by the worker
	badFlag := samLineWith("q1", "notaflag", "1", "10M", "ATGAAACCCG")       // found by the reader
	unmappedBad := samLineWith("q1", "4", "1", "10Z", "ATGAAACCCG")          // to skip, but can't be parsed
	secondaryBad := samLineWith("q1", "256", "notapos", "10M", "ATGAAACCCG") // to skip, but can't be parsed
	unmapped := samLineWith("q1", "4", "0", "*", "ATGAAACCCG")
	for _, c := range []struct {
		name      string
		lines     []string
		firstBad  string // the line whose error is the query's ("" for none)
		records   int
		primaries int
		notes     int
	}{
		{"a primary line with a bad CIGAR", []string{badCigar}, badCigar, 0, 0, 0},
		{"a bad supplementary line after a good one", []string{good, badSeqLen}, badSeqLen, 1, 1, 0},
		{"an unmapped line that can't be parsed", []string{good, unmappedBad}, unmappedBad, 1, 1, 0},
		{"a secondary line that can't be parsed", []string{secondaryBad, good}, secondaryBad, 1, 1, 0},
		{"the worker's error before the reader's", []string{badCigar, badFlag, good}, badCigar, 1, 1, 0},
		{"the reader's error before the worker's", []string{badFlag, badCigar, good}, badFlag, 1, 1, 0},
		{"an unmapped line is skipped, and counted", []string{unmapped, good}, "", 1, 2, 1},
	} {
		in := "@SQ\tSN:r\tLN:45\n" + strings.Join(c.lines, "\n") + "\n" + samLineFor("q2", "0", "1") + "\n"
		src, err := newSamSource(strings.NewReader(in))
		if err != nil {
			t.Fatal(err)
		}
		groups := readAllQueries(t, src)
		if len(groups) != 2 || groups[1].name != "q2" || groups[1].err != nil {
			t.Fatalf("%s: got %+v, want q1 and a good q2", c.name, groups)
		}
		g := groups[0]
		var want error
		if c.firstBad != "" {
			_, want = src.header.ParseRecord([]byte(c.firstBad))
		}
		if fmt.Sprint(g.err) != fmt.Sprint(want) || len(g.records) != c.records || want == nil && g.primaries != c.primaries {
			t.Errorf("%s: got error %v, %d records, %d primaries; want %v, %d, %d", c.name, g.err, len(g.records), g.primaries, want, c.records, c.primaries)
		}
		if n := len(src.notes[0]); n != c.notes {
			t.Errorf("%s: %d notes about skipped lines, want %d: %v", c.name, n, c.notes, src.notes)
		}
	}
}
