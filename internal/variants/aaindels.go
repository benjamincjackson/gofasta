package variants

import (
	"sort"
	"strconv"
	"strings"
	"sync"

	"github.com/virus-evolution/gofasta/internal/alphabet"
)

// cdsSlot is one reference base of a CDS, in CDS order, with what the query has there
type cdsSlot struct {
	refPos   int    // 1-based reference position
	refBase  string // the reference base
	queBase  string // the query base, "" if it is deleted or missing
	missing  bool   // the query has no data here: N, or a gap that runs to the start or end of the alignment
	snp      bool   // the query base certainly differs from the reference base
	inserted string // query bases inserted between this base and the next one of the CDS, in CDS order
}

// cdsSlots lines up the query with each base of a CDS. Insertions are recorded only between two bases
// of the CDS that are next to each other in the reference.
// Every slot is overwritten, so buf (whose length is ignored) may hold slots from an earlier call; it is
// grown if it is too small.
func cdsSlots(ref, query []byte, region Region, offsetRefCoord []int, buf []cdsSlot) []cdsSlot {
	// the query's first and last bases: gaps outside them are missing data, not deletions
	first, last := -1, -1
	for i := 0; i < len(query) && first < 0; i++ {
		if query[i] != 244 {
			first = i
		}
	}
	for i := len(query) - 1; i >= 0 && last < 0; i-- {
		if query[i] != 244 {
			last = i
		}
	}

	col := func(p int) int { return (p - 1) + offsetRefCoord[p-1] }
	slots := buf[:0]
	if cap(slots) < len(region.Positions) {
		slots = make([]cdsSlot, len(region.Positions))
	}
	slots = slots[:len(region.Positions)]
	for k, p := range region.Positions {
		c := col(p)
		s := cdsSlot{refPos: p, refBase: decodingArray[ref[c]]}
		switch {
		case decodingArray[query[c]] == "N":
			s.missing = true
		case query[c] != 244:
			s.queBase = decodingArray[query[c]]
			s.snp = (query[c] & ref[c]) < 16
		case c < first || c > last || first < 0:
			s.missing = true
		}
		if k+1 < len(region.Positions) && region.Positions[k+1] == p+region.Strand {
			next := col(region.Positions[k+1])
			var b strings.Builder
			for i := c + region.Strand; i != next; i += region.Strand {
				if ref[i] == 244 && query[i] != 244 {
					b.WriteString(decodingArray[query[i]])
				}
			}
			s.inserted = b.String()
		}
		slots[k] = s
	}
	return slots
}

// slotPool holds slot buffers for cdsSlots, so that a long CDS does not need a new one for each query
var slotPool = sync.Pool{New: func() any { return new([]cdsSlot) }}

// indelWindow is a group of indels in a CDS together with the codons they touch (0-based codon indices,
// inclusive)
type indelWindow struct {
	first, last int
}

// indelWindows groups the indels in a CDS by the codons they touch: a deletion touches the codons of its
// bases, an insertion the codons of the bases either side of it. Indels whose codons overlap are grouped.
func indelWindows(slots []cdsSlot) []indelWindow {
	windows := make([]indelWindow, 0)
	add := func(first, last int) {
		if n := len(windows); n > 0 && first <= windows[n-1].last {
			windows[n-1].last = max(windows[n-1].last, last)
			return
		}
		windows = append(windows, indelWindow{first, last})
	}
	for k := 0; k < len(slots); k++ {
		if slots[k].queBase == "" && !slots[k].missing {
			start := k
			for k+1 < len(slots) && slots[k+1].queBase == "" && !slots[k+1].missing {
				k++
			}
			add(start/3, k/3)
			if slots[k].inserted != "" {
				add(k/3, (k+1)/3)
			}
			continue
		}
		if slots[k].inserted != "" {
			add(k/3, (k+1)/3)
		}
	}
	return windows
}

// restoreWithin is how far (in codons, from the last codon of one to the first of the next) a frameshifting
// indel window is joined with the indels after it that restore the frame
const restoreWithin = 3

// indelCDS is one CDS lined up with a query, base by base (slots), for getIndelAAsPair; handled are the codons
// whose changes it has reported, which getAAsPair must skip
type indelCDS struct {
	region  Region
	query   []byte
	offsets []int // offsetRefCoord, from reference positions to alignment columns
	slots   []cdsSlot
	refAA   string // the reference's residues, one for each codon
	handled map[int]bool
}

// getIndelAAsPair finds the amino acid changes caused by in-frame indels in one CDS: deleted residues
// (aa:GENE:H69-), inserted residues (aa:GENE:214EPE, inserted after residue 214) and residues changed
// next to them (aa:GENE:E156G). It returns those changes, the nucleotide changes in the codons the indels
// touch that are not part of one of them, and the codons it has dealt with, which getAAsPair must skip.
// Its steps: the windows of indels, frameshifts joined with the indels that restore the frame (windows); the
// windows left alone (leftAlone); the query's residues over a window (queryResidues); and its changes (report).
// The changes are appended to dst, which is returned with the codons.
func getIndelAAsPair(dst []Variant, ref, query []byte, region Region, offsetRefCoord []int) ([]Variant, map[int]bool) {
	buf := slotPool.Get().(*[]cdsSlot)
	slots := cdsSlots(ref, query, region, offsetRefCoord, *buf)
	defer func() {
		*buf = slots
		slotPool.Put(buf)
	}()
	c := indelCDS{region: region, query: query, offsets: offsetRefCoord, slots: slots, handled: make(map[int]bool)}
	nCodons := len(slots) / 3
	variants := dst
	if nCodons == 0 || len(region.Translation) < nCodons {
		return variants, c.handled
	}
	c.refAA = region.Translation[:nCodons]
	for _, w := range c.windows() {
		if !c.leftAlone(w) {
			variants = c.report(variants, w)
		}
	}
	return variants, c.handled
}

// windows returns the CDS's indel windows (indelWindows), each frameshifting one joined with the windows that
// follow while the next starts within restoreWithin codons of it, until the frame is restored. The windows stop
// at the first whose frame is not restored: its indels, and all those after it, are left alone (no amino acid
// change is reported for them, and their codons are left to getAAsPair).
func (c *indelCDS) windows() []indelWindow {
	nCodons := len(c.refAA)
	all := indelWindows(c.slots)
	out := make([]indelWindow, 0, len(all))
	for i := 0; i < len(all); i++ {
		w := all[i]
		if w.last >= nCodons {
			continue
		}
		for c.shiftsFrame(w) && i+1 < len(all) && all[i+1].first-w.last <= restoreWithin && all[i+1].last < nCodons {
			i++
			w.last = all[i].last
		}
		if c.shiftsFrame(w) {
			break
		}
		out = append(out, w)
	}
	return out
}

// count returns the bases deleted and inserted in w, and whether it touches missing data
func (c *indelCDS) count(w indelWindow) (deleted, inserted int, missing bool) {
	for k := 3 * w.first; k < 3*w.last+3; k++ {
		if c.slots[k].missing {
			missing = true
		} else if c.slots[k].queBase == "" {
			deleted++
		}
		if k < 3*w.last+2 {
			inserted += len(c.slots[k].inserted)
		}
	}
	return deleted, inserted, missing
}

// shiftsFrame reports whether the indels of w shift the reading frame
func (c *indelCDS) shiftsFrame(w indelWindow) bool {
	deleted, inserted, _ := c.count(w)
	return (inserted-deleted)%3 != 0
}

// leftAlone reports whether no amino acid change is reported for the indels of w, which leaves its codons to
// getAAsPair: if it touches a missing stretch of the query (N, or uncovered ends), runs outside the CDS (at its
// ends, or from one of its parts into the bases between two parts: an intron, which removes the splice site, or a
// base skipped by a +1 frameshift), or touches the start codon (a first residue M, unless the CDS is partial at
// its 5' end) or the stop codon (a last residue *)
func (c *indelCDS) leftAlone(w indelWindow) bool {
	last := len(c.refAA) - 1
	_, _, missing := c.count(w)
	return missing || c.outside(w) || c.crossesJunction(w) ||
		(w.first == 0 && c.refAA[0] == 'M' && !c.region.Partial5) || (w.last == last && c.refAA[last] == '*')
}

// deletedAt reports whether reference position p is deleted in the query
func (c *indelCDS) deletedAt(p int) bool {
	return p >= 1 && p <= len(c.offsets) && c.query[(p-1)+c.offsets[p-1]] == 244
}

// outside reports whether a deletion at the 5' or 3' end of the CDS carries on beyond it
func (c *indelCDS) outside(w indelWindow) bool {
	r := c.region
	ends := []int{}
	if w.first == 0 && c.slots[0].queBase == "" {
		ends = append(ends, r.Positions[0]-r.Strand)
	}
	if w.last == len(c.refAA)-1 && c.slots[len(c.slots)-1].queBase == "" {
		ends = append(ends, r.Positions[len(c.slots)-1]+r.Strand)
	}
	for _, p := range ends {
		if p < 1 || p > len(c.offsets) || c.deletedAt(p) {
			return true
		}
	}
	return false
}

// crossesJunction reports whether a deletion in w runs from a part of the CDS into the reference bases between
// it and the next part (parts that follow each other directly, or read a base twice, have none)
func (c *indelCDS) crossesJunction(w indelWindow) bool {
	r, slots := c.region, c.slots
	for k := max(0, 3*w.first-1); k < min(3*w.last+3, len(slots)-1); k++ {
		p, q := r.Positions[k], r.Positions[k+1]
		if (q-p)*r.Strand <= 1 {
			continue
		}
		if (slots[k].queBase == "" && !slots[k].missing && c.deletedAt(p+r.Strand)) ||
			(slots[k+1].queBase == "" && !slots[k+1].missing && c.deletedAt(q-r.Strand)) {
			return true
		}
	}
	return false
}

// clean reports whether codon j is exactly as in the reference (so an indel may be shifted across it)
func (c *indelCDS) clean(j int) bool {
	for k := 3 * j; k < 3*j+3; k++ {
		s := c.slots[k]
		if s.queBase == "" || s.missing || s.snp || (k < 3*j+2 && s.inserted != "") {
			return false
		}
	}
	return !c.handled[j]
}

// queryResidues translates the query's bases over the codons of w (with the bases inserted between them) in
// the CDS's frame and genetic code: X for a codon with no amino acid, and nothing after a stop codon, as
// translation stops there
func (c *indelCDS) queryResidues(w indelWindow) string {
	var q strings.Builder
	for k := 3 * w.first; k < 3*w.last+3; k++ {
		q.WriteString(c.slots[k].queBase)
		if k < 3*w.last+2 {
			q.WriteString(c.slots[k].inserted)
		}
	}
	nuc := q.String()
	if c.region.Strand == -1 {
		nuc = alphabet.Complement(nuc)
	}
	var aa strings.Builder
	for i := 0; i+3 <= len(nuc); i += 3 {
		a := c.region.Code.TranslateCodon(nuc[i], nuc[i+1], nuc[i+2])
		if a == 0 {
			a = 'X'
		}
		aa.WriteByte(a)
		if a == '*' {
			break
		}
	}
	return aa.String()
}

// shiftRight moves a pure deletion or insertion of the residues x, whose first residue would otherwise be
// followed by codon next, towards the C-terminus while the next residue is x's first, so is the same residue
// again (a run of a residue, or of a motif), and its codon is exactly as in the reference and not a stop
// codon; x rotates by one each step. A deletion also stops before a codon with bases inserted just before it
// (another window's insertion): moving across them would put them on the wrong side of the deleted residues.
// It returns the rotated x and the number of steps.
func (c *indelCDS) shiftRight(x string, next int, deletion bool) (string, int) {
	steps := 0
	for next < len(c.refAA) && c.refAA[next] != '*' && x[0] == c.refAA[next] && c.clean(next) &&
		!(deletion && c.slots[3*next-1].inserted != "") {
		x = x[1:] + x[:1]
		next++
		steps++
	}
	return x, steps
}

// report appends the changes of window w: the residues that differ between the reference and the query over its
// codons, after trimming the residues they share at either end (first at the N-terminal end, then at the
// C-terminal end), as substitutions, deletions and inserted residues; a pure deletion or insertion moved as far
// towards the C-terminus as it can go (shiftRight); and, for each SNP in its codons, a note in the parentheses of
// the changes (--append-nuc) if its codon has a reported change, or else a nucleotide change of its own. It marks
// the window's codons handled.
func (c *indelCDS) report(variants []Variant, w indelWindow) []Variant {
	r, slots, refAA := c.region, c.slots, c.refAA
	qAA := c.queryResidues(w)
	rAA := refAA[w.first : w.last+1]
	a := 0
	for a < len(rAA) && a < len(qAA) && rAA[a] == qAA[a] {
		a++
	}
	b := 0
	for b < len(rAA)-a && b < len(qAA)-a && rAA[len(rAA)-1-b] == qAA[len(qAA)-1-b] {
		b++
	}
	rChanged := rAA[a : len(rAA)-b]
	qChanged := qAA[a : len(qAA)-b]
	firstChanged := w.first + a // codon index of the first reference residue in rChanged

	for j := w.first; j <= w.last; j++ {
		c.handled[j] = true
	}

	entry := func(j int, refAl, queAl string) Variant {
		return Variant{Kind: KindAA, Feature: r.Name, RefAl: refAl, QueAl: queAl, Position: r.Positions[3*j], Codon: codonPositions(r, j), Residue: j + 1}
	}
	// residue firstChanged+i of the reference: changed to qChanged[i], or deleted if i >= len(qChanged)
	reported := make(map[int]bool) // codon indices with a reported change (before any shift: the SNP notes)
	paired := min(len(rChanged), len(qChanged))
	newVariants := make([]Variant, 0)
	for i := 0; i < len(rChanged); i++ {
		j := firstChanged + i
		que := "-"
		if i < paired {
			que = string(qChanged[i])
			// (no substitution from or to an unknown residue; a deleted unknown residue is still reported)
			if que == "X" || rChanged[i] == 'X' || que == string(rChanged[i]) {
				continue
			}
		}
		reported[j] = true
		newVariants = append(newVariants, entry(j, string(rChanged[i]), que))
	}
	switch {
	case len(qChanged) > paired: // inserted residues, after residue after (a codon index)
		ins, after := qChanged[paired:], firstChanged+paired-1
		if len(rChanged) == 0 {
			var steps int
			ins, steps = c.shiftRight(ins, after+1, false)
			after += steps
		}
		if after >= 0 { // (an insertion before the first residue can't be numbered)
			newVariants = append(newVariants, entry(after, "", ins))
		}
	case len(qChanged) == 0 && len(rChanged) > 0: // deleted residues only
		if _, steps := c.shiftRight(rChanged, firstChanged+len(rChanged), true); steps > 0 {
			newVariants = newVariants[:0]
			for j := firstChanged + steps; j < firstChanged+steps+len(rChanged); j++ {
				newVariants = append(newVariants, entry(j, string(refAA[j]), "-"))
			}
		}
	}

	notes := windowIndels(slots, w, r.Strand) // the nucleotide indels in the window, for --append-nuc
	for k := 3 * w.first; k < 3*w.last+3; k++ {
		s := slots[k]
		if !s.snp {
			continue
		}
		if reported[k/3] {
			notes = append(notes, "nuc:"+s.refBase+strconv.Itoa(s.refPos)+s.queBase)
		} else {
			variants = append(variants, Variant{Kind: KindNuc, RefAl: s.refBase, QueAl: s.queBase, Position: s.refPos})
		}
	}
	for i := range newVariants {
		newVariants[i].SNPs = strings.Join(notes, ";")
	}
	groupWindow(newVariants, r, refAA, firstChanged, qChanged)
	return append(variants, newVariants...)
}

// groupWindow gives the entries of one indel window, if there are several, the grouped entry that stands
// for them with --group-aa: the reference residues from the first changed residue to the last (an
// unchanged one between them included), its number, and the query's residues over them ('-' for each
// deleted one, the query's own residue for an unchanged one) followed by any inserted residues. A pure
// insertion is a single entry. firstChanged and qChanged are the window's first changed codon and the
// query residues paired with the reference from there.
func groupWindow(entries []Variant, region Region, refAA string, firstChanged int, qChanged string) {
	if len(entries) < 2 {
		return
	}
	lo, hi := 0, 0 // residue numbers (1-based) of the first and last changed reference residues
	var inserted *Variant
	que := map[int]string{}
	for i := range entries {
		v := &entries[i]
		if v.RefAl == "" {
			inserted = v
			continue
		}
		if lo == 0 || v.Residue < lo {
			lo = v.Residue
		}
		hi = max(hi, v.Residue)
		que[v.Residue] = v.QueAl
	}
	if lo == 0 {
		return
	}
	var q strings.Builder
	if inserted != nil {
		hi = max(hi, inserted.Residue)
	}
	for r := lo; r <= hi; r++ {
		if a, ok := que[r]; ok {
			q.WriteString(a)
		} else if i := r - 1 - firstChanged; i >= 0 && i < len(qChanged) {
			q.WriteByte(qChanged[i])
		} else {
			q.WriteByte(refAA[r-1])
		}
	}
	if inserted != nil {
		q.WriteString(inserted.QueAl)
	}
	g := &Variant{Kind: KindAA, Feature: region.Name, RefAl: refAA[lo-1 : hi], QueAl: q.String(), Residue: lo,
		Position: region.Positions[3*(lo-1)], Codon: codonPositions(region, lo-1), SNPs: entries[0].SNPs}
	for i := range entries {
		entries[i].Group = g
	}
}

// codonPositions returns the reference positions of codon j (0-based) of a CDS, in CDS order
func codonPositions(region Region, j int) [3]int {
	return [3]int{region.Positions[3*j], region.Positions[3*j+1], region.Positions[3*j+2]}
}

// windowIndels describes the nucleotide deletions and insertions in a window, as they are reported
// (del:POS:LEN, ins:POS:LEN), in order of reference position: a deletion is a run of deleted bases that are
// next to each other in the reference (or the same base, read twice at a -1 frameshift), its length counted in
// reference bases, so one on both sides of a junction between two parts of a CDS is two
func windowIndels(slots []cdsSlot, w indelWindow, strand int) []string {
	type note struct {
		pos  int
		text string
	}
	notes := make([]note, 0)
	end := 3*w.last + 3
	for k := 3 * w.first; k < end; k++ {
		if slots[k].queBase == "" {
			start := k
			for k+1 < end && slots[k+1].queBase == "" && (slots[k+1].refPos == slots[k].refPos+strand || slots[k+1].refPos == slots[k].refPos) {
				k++
			}
			lo, hi := min(slots[start].refPos, slots[k].refPos), max(slots[start].refPos, slots[k].refPos)
			notes = append(notes, note{lo, "del:" + strconv.Itoa(lo) + ":" + strconv.Itoa(hi-lo+1)})
		}
		if k < end-1 && slots[k].inserted != "" {
			pos := slots[k].refPos
			if strand == -1 {
				pos = slots[k+1].refPos
			}
			notes = append(notes, note{pos, "ins:" + strconv.Itoa(pos) + ":" + strconv.Itoa(len(slots[k].inserted))})
		}
	}
	sort.SliceStable(notes, func(i, j int) bool { return notes[i].pos < notes[j].pos })
	texts := make([]string, len(notes))
	for i, n := range notes {
		texts[i] = n.text
	}
	return texts
}
