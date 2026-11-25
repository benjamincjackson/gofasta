package sam

import (
	"bytes"
	"math/rand"
	"strconv"
	"strings"
	"testing"
)

// randomQuerySam is the SAM text of one query with one to four records over a random reference of 20 to 60
// bases: matches with some mismatches, insertions, deletions, skipped regions, soft clipping, and records that
// overlap one another (so that resolveOverlaps has something to do)
func randomQuerySam(rng *rand.Rand) (string, string) {
	refLen := 20 + rng.Intn(40)
	refB := make([]byte, refLen)
	for i := range refB {
		refB[i] = "ACGT"[rng.Intn(4)]
	}
	ref := string(refB)
	var sb strings.Builder
	sb.WriteString("@SQ\tSN:ref\tLN:" + strconv.Itoa(refLen) + "\n")
	for r, n := 0, 1+rng.Intn(4); r < n; r++ {
		pos := rng.Intn(refLen - 5)
		rpos := pos
		var cigar, seq strings.Builder
		if rng.Intn(3) == 0 {
			l := 1 + rng.Intn(4)
			cigar.WriteString(strconv.Itoa(l) + "S")
			seq.WriteString(strings.Repeat("T", l))
		}
		ops := 0
		for rpos < refLen && (ops == 0 || rng.Intn(5) != 0) {
			l := 1 + rng.Intn(6)
			switch op := rng.Intn(6); {
			case op == 0 && ops > 0: // insertion
				cigar.WriteString(strconv.Itoa(l) + "I")
				for k := 0; k < l; k++ {
					seq.WriteByte("ACGT"[rng.Intn(4)])
				}
			case op == 1 && ops > 0 && rpos+l < refLen: // deletion
				cigar.WriteString(strconv.Itoa(l) + "D")
				rpos += l
			case op == 2 && ops > 0 && rpos+l < refLen: // skipped region
				cigar.WriteString(strconv.Itoa(l) + "N")
				rpos += l
			default: // match, with a mismatch now and then
				l = min(l, refLen-rpos)
				cigar.WriteString(strconv.Itoa(l) + "M")
				for k := rpos; k < rpos+l; k++ {
					b := ref[k]
					if rng.Intn(8) == 0 {
						b = "ACGT"[rng.Intn(4)]
					}
					seq.WriteByte(b)
				}
				rpos += l
			}
			ops++
		}
		if !strings.HasSuffix(cigar.String(), "M") { // end on a match (or, at the reference's end, start again)
			if rpos == refLen {
				return randomQuerySam(rng)
			}
			cigar.WriteString("1M")
			seq.WriteByte(ref[rpos])
		}
		if rng.Intn(3) == 0 {
			l := 1 + rng.Intn(4)
			cigar.WriteString(strconv.Itoa(l) + "S")
			seq.WriteString(strings.Repeat("G", l))
		}
		flag := 0
		if r > 0 {
			flag = 2048
		}
		sb.WriteString("q\t" + strconv.Itoa(flag) + "\tref\t" + strconv.Itoa(pos+1) + "\t60\t" + cigar.String() + "\t*\t0\t0\t" + seq.String() + "\t*\n")
	}
	return sb.String(), ref
}

// After resolveOverlaps no two records of a query align something at the same reference position, so
// paintRecords always builds the row, and the alignments built from it are exactly those built from one row
// per record and flattened (seqFromRows, pairFromRows), with and without insertions.
func TestPaintedRowsMatchFlattenedRows(t *testing.T) {
	rng := rand.New(rand.NewSource(20261121))
	for iter := 0; iter < 5000; iter++ {
		text, ref := randomQuerySam(rng)
		h, recs := readTestSam(t, text)
		recs, _ = resolveOverlaps(recs)
		if _, _, ok, err := paintRecords(recs, len(ref)); err != nil || !ok {
			t.Fatalf("iteration %d: records overlap after resolveOverlaps (err %v)\n%s", iter, err, text)
		}
		got, _, err := getSeqFromBlock(recs, len(ref), false)
		if err != nil {
			t.Fatal(err)
		}
		want, _, err := seqFromRows(recs, len(ref), false)
		if err != nil {
			t.Fatal(err)
		}
		if !bytes.Equal(got, want) {
			t.Fatalf("iteration %d: toMultiAlign row\n got  %s\n want %s\n%s", iter, got, want, text)
		}
		group := samRecords{records: recs, refName: h.Refs[0].Name}
		for _, omitIns := range []bool{true, false} {
			got, err := blockToPairwiseAlignment(group, []byte(ref), omitIns)
			if err != nil {
				t.Fatal(err)
			}
			want, err := pairFromRows(group, []byte(ref), omitIns)
			if err != nil {
				t.Fatal(err)
			}
			if !bytes.Equal(got.ref, want.ref) || !bytes.Equal(got.query, want.query) {
				t.Fatalf("iteration %d (omitIns %v):\n got  %s\n      %s\n want %s\n      %s\n%s", iter, omitIns, got.ref, got.query, want.ref, want.query, text)
			}
		}
	}
}
