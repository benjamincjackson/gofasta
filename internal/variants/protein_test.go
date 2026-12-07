package variants

import (
	"math/rand"
	"strings"
	"testing"

	"github.com/benjamincjackson/gofasta/v2/internal/alphabet"
	"github.com/benjamincjackson/gofasta/v2/internal/encoding"
)

// The amino acid changes reported for a query, applied to the reference protein, give the query's protein: for
// random queries with in-frame deletions and insertions (alone, next to each other, in runs of a residue or a
// motif) and SNPs, on either strand. This holds whatever the rules for placing a change, so it checks them
// independently of how they are written.
func TestChangesGiveTheQueryProtein(t *testing.T) {
	rng := rand.New(rand.NewSource(20261128))
	checked, changed := 0, 0
	for i := range 20000 {
		refSeq, r := proteinTestCDS(rng, i%2 == 1)
		que, ins := randomInFrameQuery(rng, refSeq, r)
		want, ok := queryProtein(que, ins, r)
		if !ok {
			continue
		}
		refRow, queRow := alignmentRows(refSeq, que, ins)
		vs := pairChanges(t, refRow, queRow, r, len(refSeq))
		got := strings.TrimSuffix(applyChanges(r.Translation, vs), "*")
		if got != want {
			var texts []string
			for _, v := range vs {
				s, _ := FormatVariant(v, true)
				texts = append(texts, s)
			}
			t.Fatalf("query %d (strand %d): the changes give\n%s\nbut the query's protein is\n%s\nreference %s\nref row %s\nque row %s\nchanges %s",
				i, r.Strand, got, want, r.Translation, refRow, queRow, strings.Join(texts, "|"))
		}
		checked++
		if want+"*" != r.Translation {
			changed++
		}
	}
	if checked < 10000 || changed < checked/2 {
		t.Errorf("only %d queries checked, %d with a changed protein", checked, changed)
	}
}

// proteinTestCDS returns a reference of 5 non-coding bases, a CDS of 40 codons (ATG, 38 codons from a few that
// make runs and repeats, a stop) and 5 more, and the CDS: on the plus strand, or else on the minus strand of
// the reference (the reverse complement of the one built)
func proteinTestCDS(rng *rand.Rand, minus bool) (string, Region) {
	pool := []string{"GCT", "GCC", "GGA", "GGC", "AAA", "AAG", "CAT", "GAA", "TTC", "CTG"}
	cds := []string{"ATG"}
	for len(cds) < 39 {
		c := pool[rng.Intn(len(pool))]
		for range 1 + rng.Intn(4) {
			cds = append(cds, c)
		}
		if rng.Intn(3) == 0 && len(cds) > 3 { // a motif of two codons again
			cds = append(cds, cds[len(cds)-2], cds[len(cds)-1])
		}
	}
	cds = append(cds[:39], "TAA")
	coding := strings.Join(cds, "")
	tr, _ := alphabet.Translate(coding, false)
	seq := "CCCCC" + coding + "CCCCC"
	pos := make([]int, len(coding))
	if !minus {
		for k := range pos {
			pos[k] = 6 + k
		}
		return seq, Region{Name: "g", Start: 6, Stop: 5 + len(coding), Strand: 1, Positions: pos, Translation: tr}
	}
	seq = revComp(seq)
	for k := range pos {
		pos[k] = len(seq) - 5 - k
	}
	return seq, Region{Name: "g", Start: 6, Stop: 5 + len(coding), Strand: -1, Positions: pos, Translation: tr}
}

// randomInFrameQuery makes a query of ref: que[i] is the query's base at reference position i+1 ("" deleted)
// and ins[i] the bases inserted after it. Its changes are in the CDS r, away from the start and stop codons:
// up to four deletions and insertions of 3, 6 or 9 bases (a copy of the bases next to them, or random) and up
// to three SNPs.
func randomInFrameQuery(rng *rand.Rand, ref string, r Region) ([]string, []string) {
	que, ins := make([]string, len(ref)), make([]string, len(ref))
	for i := range ref {
		que[i] = ref[i : i+1]
	}
	lo, hi := min(r.Positions[0], r.Positions[len(r.Positions)-1]), max(r.Positions[0], r.Positions[len(r.Positions)-1])
	lo, hi = lo+3, hi-3 // (1-based) the CDS without its first and last codon
	for range rng.Intn(5) {
		n := 3 * (1 + rng.Intn(3))
		p := lo + rng.Intn(hi-lo-n+1) // the first deleted base, or the base the insertion follows
		if rng.Intn(2) == 0 {
			for j := p; j < p+n; j++ {
				que[j-1] = ""
			}
			continue
		}
		if p == hi { // (an insertion after the last base before the stop codon would be next to it)
			continue
		}
		x := ref[p-n : p] // a copy of the bases before it: a repeat
		if rng.Intn(3) == 0 {
			b := make([]byte, n)
			for j := range b {
				b[j] = "ACGT"[rng.Intn(4)]
			}
			x = string(b)
		}
		ins[p-1] += x
	}
	for range rng.Intn(4) {
		p := lo + rng.Intn(hi-lo+1)
		if que[p-1] != "" {
			que[p-1] = string("ACGT"[rng.Intn(4)])
		}
	}
	return que, ins
}

// queryProtein translates the query's bases in CDS r, with the bases inserted between them, without the stop;
// ok is false if it has a stop codon before the CDS's own (then the changes after it are not a protein's)
func queryProtein(que, ins []string, r Region) (string, bool) {
	var b strings.Builder
	for k, p := range r.Positions {
		if r.Strand == 1 {
			b.WriteString(que[p-1])
			if k+1 < len(r.Positions) {
				b.WriteString(ins[p-1])
			}
			continue
		}
		b.WriteString(alphabet.Complement(que[p-1]))
		if k+1 < len(r.Positions) { // the bases inserted between p-1 and p, read on the minus strand
			b.WriteString(alphabet.Complement(reverse(ins[p-2])))
		}
	}
	tr, err := alphabet.Translate(b.String(), true)
	if err != nil || strings.Index(tr, "*") != len(tr)-1 {
		return "", false
	}
	return tr[:len(tr)-1], true
}

func reverse(s string) string {
	b := []byte(s)
	for i, j := 0, len(b)-1; i < j; i, j = i+1, j-1 {
		b[i], b[j] = b[j], b[i]
	}
	return string(b)
}

// alignmentRows writes the reference and the query as an aligned pair
func alignmentRows(ref string, que, ins []string) (string, string) {
	var r, q strings.Builder
	for i := range ref {
		r.WriteByte(ref[i])
		r.WriteString(strings.Repeat("-", len(ins[i])))
		if que[i] == "" {
			q.WriteByte('-')
		} else {
			q.WriteString(que[i])
		}
		q.WriteString(ins[i])
	}
	return r.String(), q.String()
}

// pairChanges runs GetVariantsPair on one aligned pair with the CDS r
func pairChanges(t *testing.T, refRow, queRow string, r Region, refLen int) []Variant {
	t.Helper()
	EA := encoding.MakeEncodingArray()
	ref, que := []byte(refRow), []byte(queRow)
	for i := range ref {
		ref[i], que[i] = EA[ref[i]], EA[que[i]]
	}
	off := GetMSAOffsets(ref)
	AS, err := GetVariantsPair(nil, ref, que, ungappedBases(ref), "q", 0, []Region{r}, codes([]Region{r}, refLen), off)
	if err != nil {
		t.Fatal(err)
	}
	return AS.Vs
}

// applyChanges applies amino acid changes to the protein prot: a substitution replaces a residue, a deletion
// (QueAl "-") removes one, and an insertion (RefAl "") puts residues after one
func applyChanges(prot string, vs []Variant) string {
	sub, after := map[int]string{}, map[int]string{}
	for _, v := range vs {
		if v.Kind != KindAA {
			continue
		}
		switch {
		case v.RefAl == "":
			after[v.Residue] += v.QueAl
		case v.QueAl == "-":
			sub[v.Residue] = ""
		default:
			sub[v.Residue] = v.QueAl
		}
	}
	var b strings.Builder
	for i := 1; i <= len(prot); i++ {
		if s, ok := sub[i]; ok {
			b.WriteString(s)
		} else {
			b.WriteByte(prot[i-1])
		}
		b.WriteString(after[i])
	}
	return b.String()
}
