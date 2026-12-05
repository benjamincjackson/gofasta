package samfile

import (
	"bytes"
	"errors"
	"fmt"
	"io"
	"reflect"
	"regexp"
	"strconv"
	"strings"
	"testing"

	biogosam "github.com/biogo/hts/sam"
)

// The SAM parser follows the SAM specification (SAMv1). It is checked against the specification's own
// regular expressions, and against biogo/hts (a test-only dependency): whatever the parser accepts, biogo must
// accept too (the parser is stricter) and read the same way.

// The mandatory fields of an alignment line, as the specification gives them (section 1.4), with
// [:rname:^*=][:rname:]* written out (section 1.2.1)
var specFields = func() []*regexp.Regexp {
	rname := `[0-9A-Za-z!#$%&+./:;?@^_|~-][0-9A-Za-z!#$%&*+./:;=?@^_|~-]*`
	var out []*regexp.Regexp
	for _, e := range []string{
		`[!-?A-~]{1,254}`, `[0-9]+`, `\*|` + rname, `[0-9]+`, `[0-9]+`,
		`\*|([0-9]+[MIDNSHP=X])+`, `\*|=|` + rname, `[0-9]+`, `-?[0-9]+`, `\*|[A-Za-z=.]+`, `[!-~]+`,
	} {
		out = append(out, regexp.MustCompile(`^(`+e+`)$`))
	}
	return out
}()

// A header line, as the specification gives it (section 1.3), with non-ASCII allowed in values: the
// expression allows only printable ASCII, but the field descriptions allow UTF-8 in @PG CL and DS
var specHeaderLine = regexp.MustCompile(`^@(HD|SQ|RG|PG)(\t[A-Za-z][A-Za-z0-9]:([ -~]|[^\x00-\x7f])+)+$|^@CO\t.*$`)

func biogoHeader(text []byte) (h *biogosam.Header, err error) {
	defer func() {
		if p := recover(); p != nil {
			err = fmt.Errorf("panic: %v", p)
		}
	}()
	h, err = biogosam.NewHeader(nil, nil)
	if err != nil {
		return nil, err
	}
	return h, h.UnmarshalText(text)
}

func biogoRecord(h *biogosam.Header, line []byte) (r biogosam.Record, err error) {
	defer func() {
		if p := recover(); p != nil {
			err = fmt.Errorf("panic: %v", p)
		}
	}()
	err = r.UnmarshalSAM(h, line)
	return r, err
}

// sameRecord reports how our record differs from biogo's, if it does
func sameRecord(ours Record, theirs biogosam.Record) error {
	ref := -1
	if theirs.Ref != nil {
		ref = theirs.Ref.ID()
	}
	switch {
	case ours.Name != theirs.Name:
		return fmt.Errorf("name %q, biogo %q", ours.Name, theirs.Name)
	case ours.Flags != uint16(theirs.Flags):
		return fmt.Errorf("flags %d, biogo %d", ours.Flags, theirs.Flags)
	case ours.Ref != ref:
		return fmt.Errorf("reference %d, biogo %d", ours.Ref, ref)
	case ours.Pos != theirs.Pos:
		return fmt.Errorf("position %d, biogo %d", ours.Pos, theirs.Pos)
	case !bytes.Equal(ours.Seq, theirs.Seq.Expand()):
		return fmt.Errorf("SEQ %q, biogo %q", ours.Seq, theirs.Seq.Expand())
	}
	// biogo splits operations longer than 2^28-1 (a BAM limit) into several
	var theirOps []CigarOp
	for _, op := range theirs.Cigar {
		if n := len(theirOps); n > 0 && theirOps[n-1].Type() == CigarType(op.Type()) && theirOps[n-1].Len() > 0 && theirOps[n-1].Len()%(1<<28-1) == 0 {
			theirOps[n-1] = NewCigarOp(CigarType(op.Type()), theirOps[n-1].Len()+op.Len())
			continue
		}
		theirOps = append(theirOps, NewCigarOp(CigarType(op.Type()), op.Len()))
	}
	if fmt.Sprint(ours.Cigar) != fmt.Sprint(theirOps) {
		return fmt.Errorf("CIGAR %v, biogo %v", ours.Cigar, theirOps)
	}
	return nil
}

const testHeader = "@HD\tVN:1.6\n@SQ\tSN:ref\tLN:100\n@SQ\tSN:other\tLN:50\n"

func TestRecordsFollowTheSpecification(t *testing.T) {
	cases := []struct {
		line string
		ok   bool
	}{
		{"q\t0\tref\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\t*", true},
		{"q\t2048\tref\t5\t60\t3S10M2H\t*\t0\t0\tTTTACGTACGTAC\t*\tNM:i:0\tms:i:10", true},
		{"q\t0016\tother\t1\t60\t4M\t=\t1\t-4\tacgt\tIIII", true},  // leading zeros are decimal; lower case
		{"q\t0\tref\t1\t60\t4M\t*\t0\t0\tAC=.\t*", true},           // = and .
		{"q\t0\tref\t1\t60\t4M\t*\t0\t0\tACUX\t*", true},           // letters that are not IUPAC codes
		{"q\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*", true},                  // unmapped
		{"q\t0\tref\t1\t60\t4M\t*\t0\t0\tACGT\t*\tXX:i:abc", true}, // optional fields are not checked
		{"q\t0x10\tref\t1\t60\t4M\t*\t0\t0\tACGT\t*", false},       // FLAG is decimal
		{"q\t70000\tref\t1\t60\t4M\t*\t0\t0\tACGT\t*", false},
		{"q\t0\tref\t+1\t60\t4M\t*\t0\t0\tACGT\t*", false}, // no sign
		{"q\t0\tref\t2147483648\t60\t4M\t*\t0\t0\tACGT\t*", false},
		{"q\t0\tref\t1\t256\t4M\t*\t0\t0\tACGT\t*", false},
		{"q\t0\tref\t1\t60\t2M5\t*\t0\t0\tACGT\t*", false},    // a number after the last operation
		{"q\t0\tref\t1\t60\tM4M\t*\t0\t0\tACGT\t*", false},    // an operation with no number
		{"q\t0\tref\t1\t60\t4B\t*\t0\t0\tACGT\t*", false},     // B is not a SAM operation
		{"q\t0\tref\t1\t60\t2M2H2M\t*\t0\t0\tACGT\t*", false}, // a hard clip inside
		{"q\t0\tref\t1\t60\t1M2S1M\t*\t0\t0\tACGT\t*", false}, // a soft clip inside
		{"q\t0\tref\t1\t60\t2H2S2M\t*\t0\t0\tACGT\t*", true},
		{"q\t0\tref\t1\t60\t4M\t*\t0\t0\tACG\t*", false}, // CIGAR and SEQ disagree
		{"q\t0\tref\t1\t60\t4M\t*\t0\t0\tACGT\tIII", false},
		{"q\t0\tref\t1\t60\t4M\t*\t0\t0\tACGT\t", false},  // empty QUAL
		{"q\t0\tref\t1\t60\t4M\t*\t0\t0\t*\tIIII", false}, // QUAL without SEQ
		{"\t0\tref\t1\t60\t4M\t*\t0\t0\tACGT\t*", false},  // empty QNAME
		{"@q\t0\tref\t1\t60\t4M\t*\t0\t0\tACGT\t*", false},
		{"q r\t0\tref\t1\t60\t4M\t*\t0\t0\tACGT\t*", false},
		{"q\t0\tnowhere\t1\t60\t4M\t*\t0\t0\tACGT\t*", false},
		{"q\t0\tref\t1\t60\t4M\tnowhere\t0\t0\tACGT\t*", false},
		{"q\t0\tref\t1\t60\t4M\t*\t-1\t0\tACGT\t*", false},
		{"q\t0\tref\t1\t60\t4M\t*\t0\t+5\tACGT\t*", false},
		{"q\t0\tref\t1\t60\t4M\t*\t0\t0\tACGT", false}, // ten fields
	}
	h, err := ParseHeader([]byte(testHeader))
	if err != nil {
		t.Fatal(err)
	}
	for _, c := range cases {
		_, err := h.ParseRecord([]byte(c.line))
		if (err == nil) != c.ok {
			t.Errorf("%q: got error %v, want ok = %v", c.line, err, c.ok)
		}
	}
}

func TestHeadersFollowTheSpecification(t *testing.T) {
	cases := []struct {
		header string
		ok     bool
	}{
		{"@HD\tVN:1.6\tSO:unsorted\tGO:query\n@SQ\tSN:ref\tLN:29903\n@PG\tID:minimap2\tPN:minimap2\tVN:2.28\tCL:minimap2 -a\n", true},
		{"@SQ\tSN:ref\tLN:10\n@CO\tany text\n@RG\tID:a\tDT:yesterday\n", true},
		{"@SQ\tSN:ref\tLN:10\r\n", true},
		{"@SQ\tSN:chr1\tLN:10\tAN:1,chrA\n@SQ\tSN:chr2\tLN:5\n", true},
		{"@SQ\tSN:ref\tLN:10\n@SQ\tSN:ref\tLN:10\n", false},  // a name used twice
		{"@SQ\tSN:a\tLN:10\tAN:b\n@SQ\tSN:b\tLN:5\n", false}, // an alternative name used again
		{"@SQ\tSN:*ref\tLN:10\n", false},
		{"@SQ\tSN:re,f\tLN:10\n", false},
		{"@SQ\tSN:ref\n", false},
		{"@SQ\tLN:10\n", false},
		{"@SQ\tSN:ref\tLN:0\n", false},
		{"@SQ\tSN:ref\tLN:2147483648\n", false},
		{"@SQ\tSN:ref\tLN:10\tLN:10\n", false},
		{"@SQ\tSN:ref\tLN:10\txy:\n", false},  // an empty value
		{"@SQ\tSN:ref\tLN:10\t1x:a\n", false}, // a tag must start with a letter
		{"@HD\tSO:unsorted\n", false},         // no VN
		{"@HD\tVN:1.6\tVN:1.6\n", false},
		{"@HD\tVN:v1\n", false},
		{"@SQ\tSN:ref\tLN:10\n@HD\tVN:1.6\n", false}, // @HD not first
		{"@HD\tVN:1.6\n@HD\tVN:1.6\n", false},
		{"@CO\n", false},
		{"@XX\tAB:c\n", false},
		{"@RG\tID:a\n@RG\tID:a\n", false},
		{"@RG\tSM:x\n", false},
		{"@PG\tID:a\n@PG\tID:a\n", false},
		{"@SQ\tSN:ref\tLN:10\n@PG\tID:minimap2\tCL:minimap2 -a /data/r\xc3\xa9f.fa q.fa\n", true}, // UTF-8 in CL
		{"@SQ\tSN:ref\tLN:10\tDS:\xe2\x80\x9cthe\xe2\x80\x9d reference\n", true},                  // and in DS
		{"@RG\tID:a\tSM:\xff\n", true},                 // any byte from 0x80
		{"@SQ\tSN:r\xc3\xa9f\tLN:10\n", false},         // but not in a reference name
		{"@SQ\tSN:ref\tLN:10\tAN:r\xc3\xa9f\n", false}, // nor an alternative one
		{"@SQ\tSN:ref\tLN:10\tDS:a\x01b\n", false},     // control characters still not
		{"@SQ\tSN:ref\tLN:10\tDS:a\x7fb\n", false},
	}
	for _, c := range cases {
		_, err := ParseHeader([]byte(c.header))
		if (err == nil) != c.ok {
			t.Errorf("%q: got error %v, want ok = %v", c.header, err, c.ok)
		}
	}
}

func TestSeqTableFollowsTheSpecification(t *testing.T) {
	for c := 0; c < 256; c++ {
		allowed := 'A' <= c && c <= 'Z' || 'a' <= c && c <= 'z' || c == '=' || c == '.'
		if (seqTable[c] != 0) != allowed {
			t.Errorf("SEQ character %q: allowed = %v, want %v", byte(c), seqTable[c] != 0, allowed)
		}
	}
}

// A SEQ character the specification does not allow (such as a FASTA alignment's "-") is read as N, and marked,
// wherever it is: first, last, or several apart, in sequences short and long
func TestOtherSeqCharacters(t *testing.T) {
	h, err := ParseHeader([]byte(testHeader))
	if err != nil {
		t.Fatal(err)
	}
	long := strings.Repeat("acgt", 50) // 200 bases
	for _, c := range []struct {
		seq, want string
		other     bool
	}{
		{"AC-T", "ACNT", true},
		{"AC0T", "ACNT", true},
		{"_c*\xe9", "NCNN", true},
		{"acg.", "ACGN", false},
		{"-", "N", true},
		{"-ACGT", "NACGT", true},
		{"ACGT-", "ACGTN", true},
		{long, strings.ToUpper(long), false},
		{"-" + long[1:], "N" + strings.ToUpper(long[1:]), true},
		{long[:199] + "-", strings.ToUpper(long[:199]) + "N", true},
		{long[:70] + "-" + long[71:150] + "\x00" + long[151:], strings.ToUpper(long[:70]) + "N" + strings.ToUpper(long[71:150]) + "N" + strings.ToUpper(long[151:]), true},
	} {
		rec, err := h.ParseRecord([]byte("q\t0\tref\t1\t60\t" + strconv.Itoa(len(c.seq)) + "M\t*\t0\t0\t" + c.seq + "\t*"))
		if err != nil || string(rec.Seq) != c.want || rec.OtherSeq != c.other {
			t.Errorf("SEQ %q: got %q, OtherSeq %v, %v; want %q, %v", c.seq, rec.Seq, rec.OtherSeq, err, c.want, c.other)
		}
	}
}

func TestResolveEquals(t *testing.T) {
	h, err := ParseHeader([]byte(testHeader))
	if err != nil {
		t.Fatal(err)
	}
	ref := []byte(strings.Repeat("ACGT", 25))
	for _, c := range []struct {
		line, withRef, withoutRef string
		bad                       bool
	}{
		{line: "q\t0\tref\t3\t60\t6M\t*\t0\t0\tGT=CG=\t*", withRef: "GTACGT", withoutRef: "GTNCGN"},
		{line: "q\t0\tref\t1\t60\t2S2M2D2M\t*\t0\t0\tTT==C=\t*", withRef: "TTACCC", withoutRef: "TTNNCN"},
		{line: "q\t0\tref\t1\t60\t2M1I2M\t*\t0\t0\tAC=GT\t*", bad: true}, // in an insertion
		{line: "q\t0\tref\t1\t60\t1S3M\t*\t0\t0\t=CGT\t*", bad: true},    // in a soft clip
		{line: "q\t0\tref\t1\t60\t4M\t*\t0\t0\tACGT\t*", withRef: "ACGT", withoutRef: "ACGT"},
	} {
		for _, r := range [][]byte{ref, nil} {
			rec, err := h.ParseRecord([]byte(c.line))
			if err != nil {
				t.Fatal(err)
			}
			_, err = rec.ResolveEquals(r)
			want := c.withRef
			if r == nil {
				want = c.withoutRef
			}
			if c.bad {
				if err == nil {
					t.Errorf("%q: want an error", c.line)
				}
			} else if err != nil || string(rec.Seq) != want {
				t.Errorf("%q (reference given: %v): got %q, %v; want %q", c.line, r != nil, rec.Seq, err, want)
			}
		}
	}
}

// ParseRecordInPlace gives the record ParseRecord gives; without qualities its Seq is part of the line (with no
// spare capacity, so that nothing appended to it reaches the rest of the line), and with them its own
func TestParseRecordInPlace(t *testing.T) {
	h, err := ParseHeader([]byte(testHeader))
	if err != nil {
		t.Fatal(err)
	}
	within := func(sub, line []byte) bool {
		return len(sub) > 0 && &sub[0] == &line[len(line)-len(sub)-2] // SEQ is followed by "\t*"
	}
	noQual := "q\t0\tref\t1\t60\t4M\t*\t0\t0\tac-t\t*"
	withQual := "q\t0\tref\t1\t60\t4M\t*\t0\t0\tACGT\tIIII"
	for _, c := range []struct {
		line   string
		inLine bool
	}{{noQual, true}, {withQual, false}} {
		want, err := h.ParseRecord([]byte(c.line))
		if err != nil {
			t.Fatal(err)
		}
		line := []byte(c.line)
		got, err := h.ParseRecordInPlace(line)
		if err != nil || !reflect.DeepEqual(got, want) {
			t.Errorf("%q: got %+v, %v; want %+v", c.line, got, err, want)
		}
		if in := c.inLine && within(got.Seq, line); in != c.inLine || (c.inLine && cap(got.Seq) != len(got.Seq)) {
			t.Errorf("%q: Seq in the line %v (want %v), cap %d", c.line, in, c.inLine, cap(got.Seq))
		}
	}
}

// For any line, ParseRecordInPlace gives what ParseRecord gives: the same record, or the same error
func FuzzParseRecordInPlaceMatchesParseRecord(f *testing.F) {
	for _, s := range []string{
		"q\t0\tref\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\t*",
		"q\t2048\tref\t5\t60\t3S10M2H\t*\t0\t0\tTTTACGTACGTAC\t*\tNM:i:0",
		"q\t16\tother\t1\t60\t2M1I1D1M\t=\t1\t-5\tacgt\tIIII",
		"q\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*",
		"q\t0\tref\t1\t60\t4M\t*\t0\t0\tA-G=\t*",
	} {
		f.Add(s)
	}
	h, err := ParseHeader([]byte(testHeader))
	if err != nil {
		f.Fatal(err)
	}
	f.Fuzz(func(t *testing.T, line string) {
		want, wantErr := h.ParseRecord([]byte(line))
		got, err := h.ParseRecordInPlace([]byte(line))
		if fmt.Sprint(err) != fmt.Sprint(wantErr) || !reflect.DeepEqual(got, want) {
			t.Fatalf("%q: in place %+v, %v; copied %+v, %v", line, got, err, want, wantErr)
		}
	})
}

// HeadFields reads QNAME, FLAG and RNAME as ParseRecord does, and gives up when they are missing or invalid,
// whatever the rest of the line holds
func TestHeadFields(t *testing.T) {
	h, err := ParseHeader([]byte(testHeader))
	if err != nil {
		t.Fatal(err)
	}
	for _, c := range []struct {
		line  string
		name  string
		flags uint16
		ref   int
		ok    bool
	}{
		{"q\t0\tref\t1\t60\t4M\t*\t0\t0\tACGT\t*", "q", 0, 0, true},
		{"q2\t2064\tother\t1\t60\t4M\t*\t0\t0\tACGT\t*", "q2", 2064, 1, true},
		{"q\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*", "q", 4, -1, true},
		{"q\t0\tref\tthe rest is not checked", "q", 0, 0, true},
		{"q\t0\tref", "", 0, 0, false},        // RNAME is not followed by a tab
		{"q\t65536\tref\t1", "", 0, 0, false}, // FLAG out of range
		{"q\t-1\tref\t1", "", 0, 0, false},    // FLAG not an integer from 0
		{"q\t0\tnowhere\t1", "", 0, 0, false}, // RNAME not an @SQ
		{"", "", 0, 0, false},
	} {
		name, flags, ref, ok := h.HeadFields([]byte(c.line))
		if string(name) != c.name || flags != c.flags || ref != c.ref || ok != c.ok {
			t.Errorf("%q: got %q %d %d %v, want %q %d %d %v", c.line, name, flags, ref, ok, c.name, c.flags, c.ref, c.ok)
		}
	}
}

// Of any line ParseRecord accepts, HeadFields gives the record's Name, Flags and Ref
func FuzzHeadFieldsMatchParseRecord(f *testing.F) {
	for _, s := range []string{
		"q\t0\tref\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\t*",
		"q\t2048\tref\t5\t60\t3S10M2H\t*\t0\t0\tTTTACGTACGTAC\t*\tNM:i:0",
		"q\t16\tother\t1\t60\t2M1I1D1M\t=\t1\t-5\tacgt\tIIII",
		"q\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*",
		"q\t00004\tref\t1\t60\t4M\t*\t0\t0\tACGT\t*",
	} {
		f.Add(s)
	}
	h, err := ParseHeader([]byte(testHeader))
	if err != nil {
		f.Fatal(err)
	}
	f.Fuzz(func(t *testing.T, line string) {
		rec, err := h.ParseRecord([]byte(line))
		if err != nil {
			return
		}
		name, flags, ref, ok := h.HeadFields([]byte(line))
		if !ok || string(name) != rec.Name || flags != rec.Flags || ref != rec.Ref {
			t.Fatalf("%q: HeadFields gives %q %d %d %v, ParseRecord %q %d %d", line, name, flags, ref, ok, rec.Name, rec.Flags, rec.Ref)
		}
	})
}

// FuzzRecordsFollowTheSpecification: every line the parser accepts has mandatory fields that match the
// specification's expressions, and biogo (which is less strict) reads it the same way (its optional fields
// aside, which neither checks the same way)
func FuzzRecordsFollowTheSpecification(f *testing.F) {
	for _, s := range []string{
		"q\t0\tref\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\t*",
		"q\t2048\tref\t5\t60\t3S10M2H\t*\t0\t0\tTTTACGTACGTAC\t*\tNM:i:0",
		"q\t16\tother\t1\t60\t2M1I1D1M\t=\t1\t-5\tacgt\tIIII",
		"q\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*",
	} {
		f.Add(s)
	}
	bh, err := biogoHeader([]byte(testHeader))
	if err != nil {
		f.Fatal(err)
	}
	h, err := ParseHeader([]byte(testHeader))
	if err != nil {
		f.Fatal(err)
	}
	f.Fuzz(func(t *testing.T, line string) {
		if strings.Contains(line, "\n") {
			return
		}
		ours, err := h.ParseRecord([]byte(line))
		if err != nil {
			return
		}
		fields := strings.SplitN(line, "\t", 12)
		// SEQ may hold characters the specification does not allow (read as N, and marked): biogo reads some
		// of them as bases, so it is given N there
		if seqOK := specFields[9].MatchString(fields[9]); seqOK == ours.OtherSeq {
			t.Fatalf("%q: OtherSeq is %v, but SEQ %q matches the specification: %v", line, ours.OtherSeq, fields[9], seqOK)
		}
		if ours.OtherSeq {
			seq := []byte(fields[9])
			for i, c := range seq {
				if seqTable[c] == 0 {
					seq[i] = 'N'
				}
			}
			fields[9] = string(seq)
		}
		for i, re := range specFields {
			if !re.MatchString(fields[i]) {
				t.Fatalf("%q: field %d (%q) does not match the specification's %v", line, i+1, fields[i], re)
			}
		}
		if strings.HasPrefix(fields[1], "0") && fields[1] != "0" {
			fields[1] = strings.TrimLeft(fields[1], "0") // (biogo reads a leading 0 as octal)
			if fields[1] == "" {
				fields[1] = "0"
			}
		}
		theirs, err := biogoRecord(bh, []byte(strings.Join(fields[:11], "\t")))
		if err != nil {
			t.Fatalf("%q: accepted, but biogo rejects it: %v", line, err)
		}
		if err := sameRecord(ours, theirs); err != nil {
			t.Fatalf("%q: %v", line, err)
		}
	})
}

// FuzzHeadersFollowTheSpecification: every header the parser accepts has lines that match the
// specification's expression, and biogo reads the same references from it (where biogo accepts it at all:
// it also checks the contents of @RG, @PG and some @SQ fields)
func FuzzHeadersFollowTheSpecification(f *testing.F) {
	for _, s := range []string{testHeader, "@SQ\tSN:ref\tLN:10\tAN:r1,r2\n", "@CO\tx\n@RG\tID:a\n"} {
		f.Add(s)
	}
	f.Fuzz(func(t *testing.T, header string) {
		ours, err := ParseHeader([]byte(header))
		if err != nil {
			return
		}
		for _, l := range strings.Split(header, "\n") {
			if l = strings.TrimSuffix(l, "\r"); l != "" && !specHeaderLine.MatchString(l) {
				t.Fatalf("%q: line %q does not match the specification's expression", header, l)
			}
		}
		theirs, err := biogoHeader([]byte(header))
		if err != nil {
			return
		}
		refs := theirs.Refs()
		if len(refs) != len(ours.Refs) {
			t.Fatalf("%q: %d references, biogo %d", header, len(ours.Refs), len(refs))
		}
		for i, r := range refs {
			if ours.Refs[i].Name != r.Name() || ours.Refs[i].Length != r.Len() {
				t.Fatalf("%q: reference %d is %v, biogo %s:%d", header, i, ours.Refs[i], r.Name(), r.Len())
			}
		}
	})
}

// Lines are read in place, and a line longer than the buffer is gathered from its pieces into a reused buffer:
// reading through a 16-byte buffer gives the same records, errors and header as through the full one, also when
// every record is kept until the end (so a record that still referred to the line buffer would show up here)
func TestReaderSmallBuffer(t *testing.T) {
	seq := strings.Repeat("ACGT", 25)
	text := "@HD\tVN:1.6\n@SQ\tSN:ref\tLN:100\n@PG\tID:minimap2\tCL:" + strings.Repeat("x", 100) + "\r\n" +
		"long1\t0\tref\t1\t60\t100M\t*\t0\t0\t" + seq + "\t*\r\n" +
		"\n" +
		"bad\t0\tnowhere\t1\t60\t4M\t*\t0\t0\tACGT\t*\n" +
		"short\t0\tref\t5\t60\t2M\t*\t0\t0\tAC\t*\n" +
		"long2\t16\tref\t1\t60\t100M\t*\t0\t0\t" + strings.Repeat("T", 100) + "\t*" // no final newline
	read := func(r *Reader) ([]Record, []string) {
		var recs []Record
		var errs []string
		for {
			rec, err := next(r)
			if err == io.EOF {
				return recs, errs
			}
			if err != nil {
				errs = append(errs, err.Error())
				continue
			}
			recs = append(recs, rec)
		}
	}
	full, err := NewReader(strings.NewReader(text))
	if err != nil {
		t.Fatal(err)
	}
	small, err := newReaderSize(strings.NewReader(text), 16)
	if err != nil {
		t.Fatal(err)
	}
	if fmt.Sprint(full.Header) != fmt.Sprint(small.Header) {
		t.Errorf("headers differ:\n%v\n%v", full.Header, small.Header)
	}
	r1, e1 := read(full)
	r2, e2 := read(small)
	if fmt.Sprint(r1, e1) != fmt.Sprint(r2, e2) {
		t.Errorf("16-byte buffer:\n%v %v\nfull buffer:\n%v %v", r2, e2, r1, e1)
	}
	if len(r1) != 3 || string(r1[0].Seq) != seq || string(r1[2].Seq) != strings.Repeat("T", 100) || len(e1) != 1 {
		t.Errorf("got %d records, %d errors: %v %v", len(r1), len(e1), r1, e1)
	}
}

// next reads the next alignment line and parses it; a line that can't be parsed gives a *badLine
func next(r *Reader) (Record, error) {
	line, err := r.NextLine()
	if err != nil {
		return Record{}, err
	}
	rec, err := r.Header.ParseRecord(line)
	if err != nil {
		name, _, _ := strings.Cut(string(line), "\t")
		return Record{}, &badLine{name, err}
	}
	return rec, nil
}

// badLine is an alignment line that can't be parsed: its first field (QNAME), and why
type badLine struct {
	name string
	err  error
}

func (e *badLine) Error() string { return e.err.Error() }

// The Reader reads the header, then one alignment line at a time, skipping blank lines; after a line that can't
// be parsed, the lines after it can still be read
func TestReader(t *testing.T) {
	if _, err := NewReader(strings.NewReader("")); !errors.Is(err, ErrEmpty) {
		t.Errorf("empty file: got %v, want ErrEmpty", err)
	}
	if _, err := NewReader(strings.NewReader("@SQ\tSN:ref\n")); err == nil {
		t.Error("bad header: want an error")
	}
	text := testHeader +
		"a\t0\tref\t1\t60\t4M\t*\t0\t0\tACGT\t*\r\n" +
		"\n" +
		"b\t0\tref\t1\t60\t4X\t*\t0\t0\tACGT\t*\n" + // the next line is bad (RNAME is not an @SQ)
		"c\t0\tnowhere\t1\t60\t4M\t*\t0\t0\tACGT\t*\n" +
		"d\t16\tref\t5\t60\t2M\t*\t0\t0\tAC\t*" // no final newline
	r, err := NewReader(strings.NewReader(text))
	if err != nil {
		t.Fatal(err)
	}
	if len(r.Header.Refs) != 2 || r.Header.Refs[0] != (Reference{Name: "ref", Length: 100}) {
		t.Errorf("header references: %v", r.Header.Refs)
	}
	var got []string
	for {
		rec, err := next(r)
		if err == io.EOF {
			break
		}
		var bad *badLine
		switch {
		case errors.As(err, &bad):
			got = append(got, "bad "+bad.name)
		case err != nil:
			t.Fatal(err)
		default:
			got = append(got, fmt.Sprintf("%s %d %d %s", rec.Name, rec.Flags, rec.Pos, rec.Seq))
		}
	}
	want := []string{"a 0 0 ACGT", "b 0 0 ACGT", "bad c", "d 16 4 AC"}
	if fmt.Sprint(got) != fmt.Sprint(want) {
		t.Errorf("got %q, want %q", got, want)
	}
}

// RNAME and RNEXT are looked up among the @SQ names, SN and AN: RNAME gives the reference's index (-1 for
// "*"), and a name that is neither an SN nor an AN is an error.
func TestReferenceLookup(t *testing.T) {
	h, err := ParseHeader([]byte("@HD\tVN:1.6\n@SQ\tSN:a\tLN:10\n@SQ\tSN:b\tLN:10\n@SQ\tSN:c\tLN:10\tAN:alt\n"))
	if err != nil {
		t.Fatal(err)
	}
	for _, tc := range []struct {
		rname, rnext string
		want         int
		ok           bool
	}{
		{"a", "*", 0, true},
		{"b", "=", 1, true},
		{"c", "a", 2, true},
		{"*", "*", -1, true},
		{"d", "*", 0, false},
		{"a", "d", 0, false},
		{"alt", "*", 2, true}, // an AN name of the third @SQ
		{"b", "alt", 1, true},
	} {
		line := "q\t0\t" + tc.rname + "\t1\t60\t4M\t" + tc.rnext + "\t0\t0\tACGT\t*"
		if tc.rname == "*" {
			line = "q\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*"
		}
		r, err := h.ParseRecord([]byte(line))
		if (err == nil) != tc.ok {
			t.Errorf("RNAME %s, RNEXT %s: got error %v, want ok = %v", tc.rname, tc.rnext, err, tc.ok)
			continue
		}
		if tc.ok && r.Ref != tc.want {
			t.Errorf("RNAME %s: got reference %d, want %d", tc.rname, r.Ref, tc.want)
		}
	}
}
