package variants

// Codons that several CDSs read identically (ORF1a and ORF1ab of SARS-CoV-2, gag and gag-pol of HIV-1, or a
// polyprotein and its mature proteins written as CDSs of their own) are worked out once for each query, by the
// first CDS that reads them (their owner), and the others use the result.

import (
	"slices"

	"github.com/benjamincjackson/gofasta/v2/internal/alphabet"
)

// A sharedCodon marks a codon of a CDS that another CDS reads identically (see shareCodons)
type sharedCodon struct {
	slot  int32 // the codon's slot (-1: not shared), numbered in the order their owners work them out
	owner bool  // whether this CDS works the codon out; the others use its result
}

// codonShare holds, for one query, what the owners of shared codons found: their amino acid changes, and the
// slots they did not work out codon by codon (codons of an in-frame indel's window)
type codonShare struct {
	found   []ownedChange
	skipped []int32
}

// An ownedChange is the amino acid change the owner of a shared codon found there, as the owner reports it
type ownedChange struct {
	slot int32
	v    Variant
}

// unreported reports whether CDS r is reported under no name of its own or of its proteins: a GFF3 CDS with
// no name and no peptides, whose bases are coding but whose amino acid changes are not reported (its changes
// that leave the amino acid unchanged are reported as nuc:, as for any CDS)
func (r *Region) unreported() bool { return r.Name == "" && r.codonProteins == nil }

// inSharingOrder calls f for each CDS in the order the codons are worked out in: the reported ones in order,
// then the unreported ones, so that a codon an unreported CDS shares with a reported one is owned by the
// reported one
func inSharingOrder(cds []Region, f func(*Region)) {
	for k := range cds {
		if !cds[k].unreported() {
			f(&cds[k])
		}
	}
	for k := range cds {
		if cds[k].unreported() {
			f(&cds[k])
		}
	}
}

// shareCodons marks the codons that more than one CDS reads identically: the same three reference positions in
// the same order, on the same strand, with the same genetic code and the same reference residue. The first codon
// of a CDS with start codons of its own (Region.StartCodons) is never shared, as it is read by its own rule.
// The first CDS to read a codon, in the order inSharingOrder gives, owns it.
func shareCodons(cds []Region) {
	type key struct {
		p      [3]int
		strand int
		code   alphabet.Code
		ref    byte
	}
	type loc struct {
		r     *Region
		codon int
	}
	keyOf := func(r *Region, c int) (key, bool) {
		if c == 0 && len(r.StartCodons) > 0 {
			return key{}, false
		}
		return key{[3]int{r.Positions[3*c], r.Positions[3*c+1], r.Positions[3*c+2]}, r.Strand, r.Code, r.Translation[c]}, true
	}
	readers := make(map[key][]loc)
	inSharingOrder(cds, func(r *Region) {
		for c := range len(r.Positions) / 3 {
			if k, ok := keyOf(r, c); ok {
				readers[k] = append(readers[k], loc{r, c})
			}
		}
	})
	slots := make(map[key]int32)
	inSharingOrder(cds, func(r *Region) {
		for c := range len(r.Positions) / 3 {
			k, ok := keyOf(r, c)
			if !ok || len(readers[k]) < 2 {
				continue
			}
			if r.shared == nil {
				r.shared = make([]sharedCodon, len(r.Positions)/3)
				for i := range r.shared {
					r.shared[i].slot = -1
				}
			}
			owner := readers[k][0] == loc{r, c}
			if owner {
				slots[k] = int32(len(slots))
			}
			r.shared[c] = sharedCodon{slot: slots[k], owner: owner}
			if !owner {
				if r.followers == nil {
					r.followers = make(map[int32]int32)
				}
				r.followers[slots[k]] = int32(c)
			}
		}
	})
}

// skipsShared reports whether CDS r, a follower of codon c's slot, need not work codon c out: its owner did, codon
// by codon
func (r *Region) skipsShared(c int, share *codonShare) bool {
	if r.shared == nil || share == nil {
		return false
	}
	s := r.shared[c]
	return s.slot >= 0 && !s.owner && !slices.Contains(share.skipped, s.slot)
}

// noteSkipped records, for the codons of CDS r that an in-frame indel's window took (handled), the slots r owns,
// so that their followers work them out themselves
func (r *Region) noteSkipped(handled map[int]bool, share *codonShare) {
	if r.shared == nil {
		return
	}
	for c := range handled {
		if c < len(r.shared) && r.shared[c].slot >= 0 && r.shared[c].owner {
			share.skipped = append(share.skipped, r.shared[c].slot)
		}
	}
}

// useShared appends, for each codon of CDS r that it skipped as a follower (skipsShared), the amino acid change
// its owner found there, under r's name and numbered in r; handled are the codons of r that an in-frame indel's
// window took, which r did not skip. (A slot in share.found was worked out codon by codon by its owner, so it is
// never in share.skipped.) A codon whose owner found no amino acid change needs nothing: any nucleotide change
// there is the owner's nuc:, the same entry r would give.
func (r *Region) useShared(vs []Variant, handled map[int]bool, share *codonShare) []Variant {
	if r.followers == nil {
		return vs
	}
	for _, o := range share.found {
		c, ok := r.followers[o.slot]
		if !ok || handled[int(c)] {
			continue
		}
		v := o.v
		v.Feature, v.Residue = r.Name, int(c)+1
		v.Position, v.Codon = r.Positions[3*c], codonPositions(*r, int(c))
		vs = append(vs, v)
	}
	return vs
}
