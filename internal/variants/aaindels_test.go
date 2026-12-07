package variants

import (
	"slices"
	"strings"
	"testing"

	"github.com/benjamincjackson/gofasta/v2/internal/alphabet"
	"github.com/benjamincjackson/gofasta/v2/internal/encoding"
)

// aaIndelRef has a CDS at 1..27 (ATG GAG TTC AGA CAT CAT CAT GGT TAA: M E F R H H H G *) and three
// non-coding bases after it.
const aaIndelRef = "ATGGAGTTCAGACATCATCATGGTTAAAAA"

func plusCDS() Region {
	pos := make([]int, 27)
	for i := range pos {
		pos[i] = i + 1
	}
	return Region{Name: "g", Start: 1, Stop: 27, Strand: 1, Positions: pos, Translation: "MEFRHHHG*"}
}

// minusCDS is the same CDS on the reverse complement of aaIndelRef: plus-strand position p is 31-p
func minusCDS() Region {
	pos := make([]int, 27)
	for i := range pos {
		pos[i] = 30 - i
	}
	return Region{Name: "g", Start: 4, Stop: 30, Strand: -1, Positions: pos, Translation: "MEFRHHHG*"}
}

func revComp(s string) string {
	comp := map[byte]byte{'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G', '-': '-'}
	b := make([]byte, len(s))
	for i := range s {
		b[len(s)-1-i] = comp[s[i]]
	}
	return string(b)
}

// callPair runs GetVariantsPair on one pairwise alignment and returns the formatted variants
func callPair(t *testing.T, refRow, queRow string, r Region, appendNuc bool) string {
	t.Helper()
	EA := encoding.MakeEncodingArray()
	ref, que := []byte(refRow), []byte(queRow)
	refLen := 0
	for i := range ref {
		if ref[i] != '-' {
			refLen++
		}
		ref[i] = EA[ref[i]]
		que[i] = EA[que[i]]
	}
	off := GetMSAOffsets(ref)
	AS, err := GetVariantsPair(nil, ref, que, ungappedBases(ref), "q", 0, []Region{r}, codes([]Region{r}, refLen), off)
	if err != nil {
		t.Fatal(err)
	}
	out := make([]string, 0)
	for _, v := range AS.Vs {
		s, err := FormatVariant(v, appendNuc)
		if err != nil {
			t.Fatal(err)
		}
		out = append(out, s)
	}
	return strings.Join(out, "|")
}

// del replaces the 1-based positions a..b of s with gaps; ins puts x after 1-based position p and returns
// the reference and query rows
func del(s string, a, b int) string { return s[:a-1] + strings.Repeat("-", b-a+1) + s[b:] }
func ins(s string, p int, x string) (string, string) {
	return s[:p] + strings.Repeat("-", len(x)) + s[p:], s[:p] + x + s[p:]
}
func snp(s string, p int, b string) string { return s[:p-1] + b + s[p:] }

func TestInFrameIndelAAsPlusStrand(t *testing.T) {
	r := plusCDS()
	ref := aaIndelRef
	insRef, insQue := ins(ref, 12, "GCT")
	repRef, repQue := ins(ref, 12, "CAT")
	stopRef, stopQue := ins(ref, 11, "CTG")
	stopCodonRef, stopCodonQue := ins(ref, 12, "TAA")
	// GGC (G) inserted after 18, between two Hs of the run
	laterRef, laterQue := ins(ref, 18, "GGC")
	// ATC inside the first H's codon (C|ATC|AT: CAT CAT, an H inserted) and GGC (G) between the second and third Hs
	twoRef, twoQue := ins(ref, 13, "ATC")
	twoRef, twoQue = twoRef[:21]+"---"+twoRef[21:], twoQue[:21]+"GGC"+twoQue[21:]
	// a 1-base deletion at 7 and a 1-base insertion after 11 (the row is unchanged in length by del)
	restoreRef, _ := ins(ref, 11, "G")
	_, restoreQue := ins(del(ref, 7, 7), 11, "G")
	for _, tc := range []struct {
		name, refRow, queRow, want string
	}{
		{"codon deletion", ref, del(ref, 7, 9), "aa:g:F3-|del:7:3"},
		{"deletion across codons changes a residue", ref, del(ref, 5, 10), "aa:g:E2G|del:5:6|aa:g:F3-|aa:g:R4-"},
		{"deletion in a repeat is placed 3'", ref, del(ref, 13, 15), "del:13:3|aa:g:H7-"},
		{"deletion in a repeat, other copy", ref, del(ref, 16, 18), "del:16:3|aa:g:H7-"},
		{"codon insertion", insRef, insQue, "aa:g:4A|ins:12:3"},
		{"insertion in a repeat is placed 3'", repRef, repQue, "ins:12:3|aa:g:7H"},
		{"insertion inside a codon with a stop", stopRef, stopQue, "aa:g:R4S|aa:g:4*|ins:11:3"},
		{"inserted stop codon: nothing after it", stopCodonRef, stopCodonQue, "ins:12:3|aa:g:H5*"},
		{"frameshift: no amino acid call", ref, del(ref, 7, 7), "del:7:1"},
		{"after a frameshift: no amino acid call", ref, del(del(ref, 7, 7), 13, 15), "del:7:1|del:13:3"},
		{"frame restored in the next codon", ref, del(del(ref, 7, 7), 11, 12), "aa:g:F3S|del:7:1|aa:g:R4-|del:11:2"},
		{"frame restored 3 codons on", ref, del(del(ref, 7, 7), 17, 18), "aa:g:F3S|del:7:1|aa:g:R4D|aa:g:H5I|aa:g:H6-|del:17:2"},
		{"frame restored 4 codons on: still a frameshift", ref, del(del(ref, 7, 7), 20, 21), "del:7:1|del:20:2"},
		{"frame restored by three 1-base deletions", ref, del(del(del(ref, 7, 7), 11, 11), 14, 14), "aa:g:F3S|del:7:1|aa:g:R4T|del:11:1|aa:g:H5-|del:14:1"},
		{"indel after a restored frame is called", ref, del(del(del(ref, 7, 7), 11, 12), 16, 18), "aa:g:F3S|del:7:1|aa:g:R4-|del:11:2|del:16:3|aa:g:H7-"},
		{"insertion restores a deletion's frame", restoreRef, restoreQue, "aa:g:F3S|del:7:1|aa:g:R4G|ins:11:1"},
		{"touches the stop codon", ref, del(ref, 22, 27), "del:22:6"},
		{"touches the start codon", ref, del(ref, 2, 4), "del:2:3"},
		{"SNP in the window is part of the call", ref, snp(del(ref, 5, 10), 4, "T"), "aa:g:E2*|del:5:6|aa:g:F3-|aa:g:R4-"},
		{"synonymous SNP in the window stays a nuc", insRef, snp(insQue, 18, "C"), "aa:g:4A|ins:12:3|nuc:T15C"},
		{"uncovered start is not a deletion", ref, del(ref, 1, 9), ""},
		{"deletion next to an uncovered start", ref, del(del(ref, 1, 6), 13, 15), "del:13:3|aa:g:H7-"},
		{"N in the window: no amino acid call", ref, snp(del(ref, 5, 10), 11, "N"), "del:5:6"},
		{"deletion is not shifted across an N", ref, snp(del(ref, 13, 15), 20, "N"), "del:13:3|aa:g:H6-"},
		{"deletion is not shifted across a later insertion", laterRef, del(laterQue, 13, 15), "del:13:3|aa:g:H6-|aa:g:6G|ins:18:3"},
		{"insertion is not shifted across a later insertion", twoRef, twoQue, "ins:13:3|aa:g:6H|aa:g:6G|ins:18:3"},
	} {
		if got := callPair(t, tc.refRow, tc.queRow, r, false); got != tc.want {
			t.Errorf("%s: got %q, want %q", tc.name, got, tc.want)
		}
	}
}

// --append-nuc gives the nucleotide indels (and SNPs) behind an amino acid change caused by an indel
func TestInFrameIndelAAsAppendSNPs(t *testing.T) {
	r := plusCDS()
	ref := aaIndelRef
	if got, want := callPair(t, ref, del(ref, 5, 10), r, true), "aa:g:E2G(del:5:6)|del:5:6|aa:g:F3-(del:5:6)|aa:g:R4-(del:5:6)"; got != want {
		t.Errorf("got %q, want %q", got, want)
	}
	if got, want := callPair(t, ref, snp(del(ref, 5, 10), 4, "T"), r, true), "aa:g:E2*(del:5:6;nuc:G4T)|del:5:6|aa:g:F3-(del:5:6;nuc:G4T)|aa:g:R4-(del:5:6;nuc:G4T)"; got != want {
		t.Errorf("got %q, want %q", got, want)
	}
}

// The same changes on the minus strand give the same amino acid calls
func TestInFrameIndelAAsMinusStrand(t *testing.T) {
	r := minusCDS()
	ref := revComp(aaIndelRef)
	// plus-strand insertion of GCT after 12 is AGC between minus-strand 18 and 19
	insRef, insQue := ins(ref, 18, "AGC")
	for _, tc := range []struct {
		name, refRow, queRow, want string
	}{
		{"codon deletion", ref, del(ref, 22, 24), "del:22:3|aa:g:F3-"},
		{"deletion across codons changes a residue", ref, del(ref, 21, 26), "aa:g:R4-|del:21:6|aa:g:F3-|aa:g:E2G"},
		{"deletion in a repeat is placed 3'", ref, del(ref, 16, 18), "aa:g:H7-|del:16:3"},
		{"codon insertion", insRef, insQue, "ins:18:3|aa:g:4A"},
		{"frame restored in the next codon", ref, del(del(ref, 24, 24), 19, 20), "del:19:2|aa:g:R4-|aa:g:F3S|del:24:1"},
	} {
		if got := callPair(t, tc.refRow, tc.queRow, r, false); got != tc.want {
			t.Errorf("%s: got %q, want %q", tc.name, got, tc.want)
		}
	}
}

// An amino acid change records its codon's reference positions in CDS order, and its position is the
// first of them, on either strand and when a join splits the codon
func TestAAChangeCodonPositions(t *testing.T) {
	// a join that skips 11..13 splits the codon 10,14,15
	split := Region{Name: "g", Start: 1, Stop: 30, Strand: 1}
	for p := 1; p <= 30; p++ {
		if p < 11 || p > 13 {
			split.Positions = append(split.Positions, p)
		}
	}
	split.Positions = split.Positions[:27]
	minusRef := revComp(aaIndelRef)
	for _, tc := range []struct {
		name, ref, query string
		r                Region
		want             [3]int
	}{
		// F3 is at 24,23,22 on the minus strand
		{"minus strand", minusRef, snp(minusRef, 23, "C"), minusCDS(), [3]int{24, 23, 22}},
		{"split codon", aaIndelRef, snp(aaIndelRef, 14, "T"), split, [3]int{10, 14, 15}},
	} {
		var nuc strings.Builder
		for _, p := range tc.r.Positions {
			nuc.WriteByte(tc.ref[p-1])
		}
		cds := nuc.String()
		if tc.r.Strand == -1 {
			cds = alphabet.Complement(cds)
		}
		var err error
		if tc.r.Translation, err = alphabet.Translate(cds, false); err != nil {
			t.Fatal(err)
		}
		EA := encoding.MakeEncodingArray()
		ref, que := []byte(tc.ref), []byte(tc.query)
		for i := range ref {
			ref[i], que[i] = EA[ref[i]], EA[que[i]]
		}
		off := GetMSAOffsets(ref)
		AS, err := GetVariantsPair(nil, ref, que, ungappedBases(ref), "q", 0, []Region{tc.r}, codes([]Region{tc.r}, len(ref)), off)
		if err != nil {
			t.Fatal(err)
		}
		aas := 0
		for _, v := range AS.Vs {
			if v.Kind != KindAA {
				continue
			}
			aas++
			if v.Codon != tc.want || v.Position != tc.want[0] {
				t.Errorf("%s: got position %d, codon %v, want codon %v", tc.name, v.Position, v.Codon, tc.want)
			}
		}
		if aas != 1 {
			t.Errorf("%s: got %d amino acid changes, want 1: %v", tc.name, aas, AS.Vs)
		}
	}
}

// lineUp returns the indelCDS of CDS r lined up with a query, as getIndelAAsPair makes it
func lineUp(t *testing.T, refRow, queRow string, r Region) *indelCDS {
	t.Helper()
	EA := encoding.MakeEncodingArray()
	ref, que := []byte(refRow), []byte(queRow)
	for i := range ref {
		ref[i], que[i] = EA[ref[i]], EA[que[i]]
	}
	off := RefToMSAOffsets(nil, ref)
	slots := cdsSlots(ref, que, r, off, nil)
	return &indelCDS{region: r, query: que, offsets: off, slots: slots, refAA: r.Translation[:len(slots)/3], handled: map[int]bool{}}
}

// Windows: one per group of indels touching the same codons; a frameshift joined with the indels that restore
// the frame within restoreWithin codons; none from the first frameshift that is not restored
func TestIndelCDSWindows(t *testing.T) {
	r, ref := plusCDS(), aaIndelRef
	for _, tc := range []struct {
		name, que string
		want      []indelWindow
	}{
		{"two in-frame deletions", del(del(ref, 7, 9), 16, 18), []indelWindow{{2, 2}, {5, 5}}},
		{"a deletion across two codons", del(ref, 5, 10), []indelWindow{{1, 3}}},
		{"frame restored 3 codons on", del(del(ref, 7, 7), 17, 18), []indelWindow{{2, 5}}},
		{"frame restored 4 codons on: none", del(del(ref, 7, 7), 20, 21), []indelWindow{}},
		{"after an unrestored frameshift: none", del(del(ref, 4, 4), 22, 24), []indelWindow{}},
		{"an in-frame deletion before an unrestored frameshift", del(del(ref, 4, 6), 16, 16), []indelWindow{{1, 1}}},
	} {
		if got := lineUp(t, ref, tc.que, r).windows(); !slices.Equal(got, tc.want) {
			t.Errorf("%s: got %v, want %v", tc.name, got, tc.want)
		}
	}
}

// Windows left alone: those touching missing data, the start or stop codon, or running outside the CDS
func TestIndelCDSLeftAlone(t *testing.T) {
	r, ref := plusCDS(), aaIndelRef
	partial := plusCDS()
	partial.Partial5 = true
	for _, tc := range []struct {
		name, que string
		r         Region
		want      bool
	}{
		{"a codon deletion", del(ref, 7, 9), r, false},
		{"touches the start codon", del(ref, 2, 4), r, true},
		{"touches the first codon of a CDS partial at its 5' end", del(ref, 2, 4), partial, false},
		{"touches the stop codon", del(ref, 22, 27), r, true},
		{"N in the window", snp(del(ref, 5, 10), 11, "N"), r, true},
		{"runs past the CDS's 3' end", del(ref, 25, 29), r, true},
	} {
		c := lineUp(t, ref, tc.que, tc.r)
		w := c.windows()
		if len(w) != 1 {
			t.Fatalf("%s: got windows %v, want one", tc.name, w)
		}
		if got := c.leftAlone(w[0]); got != tc.want {
			t.Errorf("%s: got %v, want %v", tc.name, got, tc.want)
		}
	}
}

// shiftRight moves a pure indel's residues towards the C-terminus while the next residue is their first and its
// codon is as in the reference, and stops at a stop codon or a changed codon
func TestIndelCDSShiftRight(t *testing.T) {
	r, ref := plusCDS(), aaIndelRef // M E F R H H H G *
	for _, tc := range []struct {
		name, que string
		x         string
		next      int
		wantX     string
		wantSteps int
	}{
		{"H in a run of three, from the first", ref, "H", 5, "H", 2},
		{"from the last H: G follows", ref, "H", 7, "H", 0},
		{"not across a SNP", snp(ref, 21, "C"), "H", 5, "H", 1},
		{"not onto the stop codon", ref, "G", 8, "G", 0},
	} {
		x, steps := lineUp(t, ref, tc.que, r).shiftRight(tc.x, tc.next)
		if x != tc.wantX || steps != tc.wantSteps {
			t.Errorf("%s: got %q, %d, want %q, %d", tc.name, x, steps, tc.wantX, tc.wantSteps)
		}
	}
}

// queryResidues: the query's residues over a window, in the CDS's frame and code, X for a codon with none,
// nothing after a stop codon, on either strand
func TestIndelCDSQueryResidues(t *testing.T) {
	ref := aaIndelRef
	stopRef, stopQue := ins(ref, 12, "TAA")
	for _, tc := range []struct {
		name, refRow, queRow string
		r                    Region
		w                    indelWindow
		want                 string
	}{
		{"a deletion across codons", ref, del(ref, 5, 10), plusCDS(), indelWindow{1, 3}, "G"},
		{"an inserted stop codon", stopRef, stopQue, plusCDS(), indelWindow{3, 4}, "R*"},
		{"an ambiguity code", ref, snp(del(ref, 7, 9), 11, "R"), plusCDS(), indelWindow{2, 3}, "X"},
		{"an N: missing, no base", ref, snp(del(ref, 7, 9), 11, "N"), plusCDS(), indelWindow{2, 3}, ""},
		{"the minus strand", revComp(ref), revComp(del(ref, 7, 9)), minusCDS(), indelWindow{2, 2}, ""},
	} {
		if got := lineUp(t, tc.refRow, tc.queRow, tc.r).queryResidues(tc.w); got != tc.want {
			t.Errorf("%s: got %q, want %q", tc.name, got, tc.want)
		}
	}
}
