package variants

import (
	"encoding/binary"
	"slices"
	"strings"
)

// VariantsNoAnnotation is the changes in query relative to ref (an aligned pair, encoded, which may have
// gap columns in ref for insertions) without an annotation, as getVariantsNoAnnotation finds them, for the
// query named queryID at index idx of its input, written over dst (nil for a new slice)
func VariantsNoAnnotation(dst []Variant, ref, query []byte, queryID string, idx int) AnnoStructs {
	return AnnoStructs{Queryname: queryID, Vs: getVariantsNoAnnotation(dst, ref, query), Idx: idx}
}

// getVariantsNoAnnotation finds the changes in query relative to ref (an aligned pair, encoded) when
// there is no annotation: the same Variants as GetVariantsPair with every position intergenic (nuc:,
// del:, ins:), in one pass over the columns. Runs where the query equals the reference, with no gap in
// the reference, are skipped eight columns at a time, which makes this about as fast as comparing the
// two sequences. They are written over dst (nil for a new slice), whose Variants must no longer be in use.
func getVariantsNoAnnotation(dst []Variant, ref, query []byte) []Variant {
	// counted first, so that the slice is made once at its final size (a query far from the reference
	// can have thousands of changes)
	n := 0
	scanNoAnnotation(ref, query, func(Variant) { n++ })
	variants := dst[:0]
	if cap(variants) < n || dst == nil {
		variants = make([]Variant, 0, n)
	}
	scanNoAnnotation(ref, query, func(v Variant) { variants = append(variants, v) })

	// the order GetVariantsPair gives: by position, then type. The variants are found in that order except
	// that an insertion after a SNP's position is found after the SNP, so they are rarely out of order.
	cmp := func(a, b Variant) int {
		if a.Position != b.Position {
			return a.Position - b.Position
		}
		return strings.Compare(a.Changetype, b.Changetype)
	}
	for i := 1; i < len(variants); i++ {
		if a, b := &variants[i-1], &variants[i]; b.Position < a.Position || (b.Position == a.Position && b.Changetype < a.Changetype) {
			slices.SortStableFunc(variants, cmp)
			break
		}
	}
	return variants
}

// scanNoAnnotation passes each change in query relative to ref to add, in the order found (see
// getVariantsNoAnnotation)
func scanNoAnnotation(ref, query []byte, add func(Variant)) {
	const gaps = 0xf4f4f4f4f4f4f4f4 // a gap (244) in every byte
	refPos := 0                     // the number of reference bases so far: the reference coordinate of the last one
	insLen, insAt := 0, 0
	delLen, delStart := 0, 0
	seenBase, delAfterBase := false, false // the query has had a base; it had one before the open deletion
	for i := 0; i < len(query); {
		if insLen == 0 && delLen == 0 && i+8 <= len(query) {
			r, q := binary.LittleEndian.Uint64(ref[i:]), binary.LittleEndian.Uint64(query[i:])
			if r == q && zeroBytes(r^gaps) == 0 {
				refPos += 8
				i += 8
				seenBase = true
				continue
			}
		}
		r, q := ref[i], query[i]
		i++
		if r == 244 { // a column with a gap in the reference: an insertion, if the query has a base
			if q != 244 {
				if insLen == 0 {
					insAt = refPos
				}
				insLen++
				seenBase = true
			}
			continue
		}
		if insLen > 0 {
			add(Variant{Changetype: "ins", Position: insAt, Length: insLen})
			insLen = 0
		}
		refPos++
		if q == 244 {
			if delLen == 0 {
				delStart, delAfterBase = refPos, seenBase
			}
			delLen++
			continue
		}
		seenBase = true
		if delLen > 0 {
			// a deletion at the start of the alignment with no query base before it is not reported (nor one
			// at the end with none after it, which is never closed)
			if delStart > 1 || delAfterBase {
				add(Variant{Changetype: "del", Position: delStart, Length: delLen})
			}
			delLen = 0
		}
		if (q & r) < 16 {
			add(Variant{Changetype: "nuc", RefAl: decodingArray[r], QueAl: decodingArray[q], Position: refPos})
		}
	}
	// a deletion just before an insertion at the end of the alignment is reported (query bases follow it)
	if delLen > 0 && insLen > 0 && (delStart > 1 || delAfterBase) {
		add(Variant{Changetype: "del", Position: delStart, Length: delLen})
	}
	if insLen > 0 {
		add(Variant{Changetype: "ins", Position: insAt, Length: insLen})
	}
}

// zeroBytes sets the top bit of each byte of x that is 0
func zeroBytes(x uint64) uint64 {
	const lo7, hi1 = 0x7f7f7f7f7f7f7f7f, 0x8080808080808080
	return ^(((x & lo7) + lo7) | x) & hi1
}
