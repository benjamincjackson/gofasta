package variants

import (
	"encoding/binary"
	"slices"
	"strconv"
	"strings"
)

// getIndelsPair finds the insertions and deletions in query relative to ref (an aligned pair, encoded). An
// insertion is reported at the reference base before it, a deletion at its first missing base; a deletion
// at the start or end of the alignment, with no query base before or after it (the query's own leading or
// trailing gaps), is not reported. Inserted bases end a deletion, so deletions either side of an insertion
// are two. Query bases before the reference's first base or after its last (an
// insertion there) make a deletion next to them part of the query's alignment, so it is reported. A
// deletion's RefAl is the deleted bases, a substring of refBases (the reference's bases, from
// ungappedBases); an insertion's QueAl is the inserted bases. The indels are appended to dst, which is
// returned.
func getIndelsPair(dst []Variant, ref, query []byte, refBases string) []Variant {
	var (
		// the number of reference bases seen so far: the 1-based reference coordinate of the last
		// reference base before the current alignment column
		refPos                 int
		insOpen, delOpen       bool
		insRefPos, insLength   int
		insCol                 int // the alignment column of the open insertion's first base
		delRefPos, delLength   int
		seenBase, delAfterBase bool // the query has had a base; it had one before the open deletion
	)
	variants := dst

	const gaps = 0xf4f4f4f4f4f4f4f4 // a gap (244) in every byte
	for pos := 0; pos < len(ref); pos++ {
		// skip eight columns at a time where neither sequence has a gap and no indel is open
		for !insOpen && !delOpen && pos+8 <= len(ref) &&
			zeroBytes(binary.LittleEndian.Uint64(ref[pos:])^gaps) == 0 && zeroBytes(binary.LittleEndian.Uint64(query[pos:])^gaps) == 0 {
			refPos += 8
			pos += 8
			seenBase = true
		}
		if pos == len(ref) {
			break
		}
		if ref[pos] == 244 { // a gap in the reference: an insertion, if the query has a base here
			if query[pos] != 244 {
				if !insOpen {
					// the inserted bases end an open deletion: the query has a base after it
					if delOpen {
						if delRefPos != 0 || delAfterBase {
							variants = append(variants, Variant{Kind: KindDel, RefAl: refBases[delRefPos : delRefPos+delLength], Position: delRefPos + 1, Length: delLength})
						}
						delOpen = false
					}
					insRefPos, insLength, insCol, insOpen = refPos, 0, pos, true
				}
				insLength++
				seenBase = true
			}
			continue
		}
		if insOpen {
			variants = append(variants, Variant{Kind: KindIns, QueAl: insertedBases(ref, query, insCol, pos, insLength), Position: insRefPos, Length: insLength})
			insOpen = false
		}
		if query[pos] == 244 { // a deletion
			if !delOpen {
				delRefPos, delLength, delOpen, delAfterBase = refPos, 0, true, seenBase
			}
			delLength++
		} else {
			if delOpen {
				if delRefPos != 0 || delAfterBase {
					variants = append(variants, Variant{Kind: KindDel, RefAl: refBases[delRefPos : delRefPos+delLength], Position: delRefPos + 1, Length: delLength})
				}
				delOpen = false
			}
			seenBase = true
		}
		refPos++
	}

	// an insertion at the end of the alignment is reported; a deletion at the end (with no query base after
	// it) is not
	if insOpen {
		variants = append(variants, Variant{Kind: KindIns, QueAl: insertedBases(ref, query, insCol, len(ref), insLength), Position: insRefPos, Length: insLength})
	}
	return variants
}

// ungappedBases is the bases of an encoded alignment row, decoded and without its gaps: for a reference row,
// the reference's bases, reference position p at index p-1
func ungappedBases(row []byte) string {
	var b strings.Builder
	b.Grow(len(row))
	for _, c := range row {
		if c != 244 {
			b.WriteByte(decodingByte[c])
		}
	}
	return b.String()
}

// insertedBases is the n bases, decoded, that query has in the gap columns of ref from column from up to
// (not including) column to: an insertion, whose columns may also include gaps in both rows
func insertedBases(ref, query []byte, from, to, n int) string {
	var b strings.Builder
	b.Grow(n)
	for i := from; i < to; i++ {
		if ref[i] == 244 && query[i] != 244 {
			b.WriteByte(decodingByte[query[i]])
		}
	}
	return b.String()
}

// getNucsPair appends to dst the nucleotide changes in query relative to ref (an aligned pair, encoded) at
// the reference positions pos, and returns it.
func getNucsPair(dst []Variant, ref, query []byte, pos []int, offsetRefCoord []int) []Variant {
	variants := dst
	for _, p := range pos {
		alignPos := (p - 1) + offsetRefCoord[p-1]
		if (ref[alignPos] & query[alignPos]) < 16 { // check for SNPs
			variants = append(variants, Variant{Kind: KindNuc, RefAl: decodingArray[ref[alignPos]], QueAl: decodingArray[query[alignPos]], Position: p})
		}
	}
	return variants
}

// getAAsPair reports the amino acid changes in a CDS codon by codon, and the nucleotide changes in codons
// whose amino acid is unchanged, leaving out the codons in skip (0-based codon indices) and those another CDS
// works out for it (Region.skipsShared). They are appended to dst, which is returned. The amino acid changes it
// finds in codons it owns are recorded in share (nil: none are shared).
func getAAsPair(dst []Variant, ref, query []byte, region Region, offsetRefCoord []int, skip map[int]bool, share *codonShare) []Variant {

	variants := dst
	codonSNPs := make([]Variant, 0, 3) // reused for each codon
	var codon [3]byte                  // the query's codon, as IUPAC characters, in CDS order
	var refCodon [3]byte               // the reference's first codon, likewise

	for aaCounter := range len(region.Positions) / 3 {
		if skip[aaCounter] || region.skipsShared(aaCounter, share) {
			continue
		}
		codonSNPs = codonSNPs[:0]
		for i := range 3 {
			refPos := region.Positions[3*aaCounter+i]
			// here is the actual position in the msa:
			alignmentPos := (refPos - 1) + offsetRefCoord[refPos-1]

			// alignmentPos is the column of a reference base, so the reference is never a gap here: insertions
			// relative to the reference are not visited.
			if (query[alignmentPos] & ref[alignmentPos]) < 16 {
				codonSNPs = append(codonSNPs, Variant{Kind: KindNuc, RefAl: decodingArray[ref[alignmentPos]], QueAl: decodingArray[query[alignmentPos]], Position: refPos})
			}
			codon[i] = decodingByte[query[alignmentPos]]
			if aaCounter == 0 {
				refCodon[i] = decodingByte[ref[alignmentPos]]
			}
		}

		// on the reverse strand the positions already run 3' to 5' on the forward strand, so the
		// complement (not the reverse complement) gives the codon
		if region.Strand == -1 {
			for i := range codon {
				codon[i] = compArray[codon[i]]
				if aaCounter == 0 {
					refCodon[i] = compArray[refCodon[i]]
				}
			}
		}
		aa := region.Code.TranslateCodon(codon[0], codon[1], codon[2]) // (0 if it has none)
		// where the reference's CDS starts with an alternative start codon (GTG, TTG, ... read as M), a
		// start codon of its genetic code is M in the query too; a CDS that starts with ATG is translated
		// as usual, so a lost ATG start is reported
		if aaCounter == 0 && refCodon != [3]byte{'A', 'T', 'G'} && slices.Contains(region.StartCodons, codon) {
			aa = 'M'
		}
		refaa := region.Translation[aaCounter : aaCounter+1]

		// (no change from an unknown reference residue: an X in /translation, or an ambiguous codon)
		if aa != 0 && aa != refaa[0] && refaa[0] != 'X' {
			temp := make([]string, 0, len(codonSNPs))
			for _, v := range codonSNPs {
				temp = append(temp, "nuc:"+v.RefAl+strconv.Itoa(v.Position)+v.QueAl)
			}
			v := Variant{Kind: KindAA, Feature: region.Name, RefAl: refaa, QueAl: string(rune(aa)), Position: region.Positions[3*aaCounter], Codon: codonPositions(region, aaCounter), Residue: aaCounter + 1, SNPs: strings.Join(temp, ";")}
			variants = append(variants, v)
			if region.shared != nil && region.shared[aaCounter].owner && share != nil {
				share.found = append(share.found, ownedChange{region.shared[aaCounter].slot, v})
			}
		} else {
			variants = append(variants, codonSNPs...)
		}
	}

	return variants
}
