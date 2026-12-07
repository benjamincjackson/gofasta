// Package alphabet provides mappings between codons and
// amino acids
package alphabet

import (
	"errors"
	"slices"
	"strings"
	"sync"
	"unicode"

	"github.com/benjamincjackson/gofasta/v2/internal/encoding"
)

// ErrorCDSNotModThree is Translate's error for a sequence whose length is not a multiple of three
var ErrorCDSNotModThree error = errors.New("the nucleotide sequence's length is not a multiple of 3")

// codonDict is MakeCodonDict's table, built once and only read
var codonDict = MakeCodonDict()

// iupacIndex gives each upper-case IUPAC nucleotide code an index from 1 to 15; any other byte is 0
var iupacIndex = func() (idx [256]uint8) {
	for i, c := range []byte("ACGTRYSWKMBDHVN") {
		idx[c] = uint8(i + 1)
	}
	return idx
}()

// codonTable is codonDict indexed by codonKey (4 KiB): the amino acid of each codon, or 0 if it has none
var codonTable = func() (t [4096]byte) {
	for codon, aa := range codonDict {
		t[codonKey(codon[0], codon[1], codon[2])] = aa[0]
	}
	return t
}()

// codonKey is a codon's index in codonTable: the iupacIndex of each of its bases, in four bits each
func codonKey(a, b, c byte) int {
	return int(iupacIndex[a])<<8 | int(iupacIndex[b])<<4 | int(iupacIndex[c])
}

// TranslateCodon returns the amino acid of a codon of upper-case IUPAC nucleotide codes, as in
// MakeCodonDict, or 0 if it has none (a codon with any other character, or with ambiguity codes that
// stand for more than one amino acid). It is a lookup in a small table, without the map's hashing.
func TranslateCodon(a, b, c byte) byte {
	return codonTable[codonKey(a, b, c)]
}

// Translate translates a nucleotide sequence (in upper or lower case) to a protein sequence with the standard
// genetic code (see Code.Translate).
func Translate(nuc string, strict bool) (string, error) { return Code{}.Translate(nuc, strict) }

// Translate translates a nucleotide sequence (in upper or lower case) to a protein sequence in this genetic
// code. A codon with ambiguous nucleotides is translated if it can only stand for one amino acid; a codon
// that cannot be translated is an error if strict, else X.
func (c Code) Translate(nuc string, strict bool) (string, error) {
	if len(nuc)%3 != 0 {
		return "", ErrorCDSNotModThree
	}
	nuc = strings.ToUpper(nuc) // the codon table is upper case
	var translation strings.Builder
	translation.Grow(len(nuc) / 3)
	for i := 0; i+3 <= len(nuc); i += 3 {
		if aa := c.TranslateCodon(nuc[i], nuc[i+1], nuc[i+2]); aa != 0 {
			translation.WriteByte(aa)
		} else if strict {
			return "", errors.New("Translation error: Untranslatable codon: " + nuc[i:i+3])
		} else {
			translation.WriteByte('X')
		}
	}

	return translation.String(), nil
}

// Complement returns the complement of a nucleotide sequence (IUPAC codes, gaps and '?', in upper or
// lower case; any other character becomes 0)
func Complement(nuc string) string {
	ba := make([]byte, len(nuc))
	for i := 0; i < len(nuc); i++ {
		ba[i] = compArrayTable[nuc[i]]
	}
	return string(ba)
}

// ReverseComplement returns the reverse complement of a nucleotide sequence (see Complement)
func ReverseComplement(nuc string) string {
	ba := []byte(Complement(nuc))
	slices.Reverse(ba)
	return string(ba)
}

// complementPairs lists each IUPAC code (and '?' and '-') followed by its complement
const complementPairs = "ATTAGCCGRYYRSSWWKMMKBVVBDHHDNN??--"

// buildCompArray returns the table of complements: for each IUPAC code, '?' and '-', in upper and lower
// case, its complement in the same case; 0 for any other byte
func buildCompArray() [256]byte {
	var compArray [256]byte
	for i := 0; i < len(complementPairs); i += 2 {
		c, comp := complementPairs[i], complementPairs[i+1]
		compArray[c] = comp
		compArray[unicode.ToLower(rune(c))] = byte(unicode.ToLower(rune(comp)))
	}
	return compArray
}

var compArrayTable = buildCompArray()

// MakeCompArray returns a copy of the table buildCompArray builds, which is built only once
func MakeCompArray() [256]byte { return compArrayTable }

// buildEncodedCompArray is buildCompArray's table for nucleotides encoded by encoding.MakeEncodingArray
func buildEncodedCompArray() [256]byte {
	var compArray [256]byte
	EA := encoding.MakeEncodingArray()
	for c, comp := range compArrayTable {
		if comp != 0 {
			compArray[EA[c]] = EA[comp]
		}
	}
	return compArray
}

var encodedCompArrayTable = buildEncodedCompArray()

// MakeEncodedCompArray returns a copy of the table buildEncodedCompArray builds, which is built only once
func MakeEncodedCompArray() [256]byte { return encodedCompArrayTable }

// standardCode gives the amino acid of each codon of the standard genetic code: codon i has the bases
// codeBases[i/16], codeBases[i/4%4] and codeBases[i%4]
const (
	codeBases    = "TCAG"
	standardCode = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
)

// iupacBases gives the bases each IUPAC nucleotide code stands for
var iupacBases = map[byte]string{
	'A': "A", 'C': "C", 'G': "G", 'T': "T",
	'R': "AG", 'Y': "CT", 'S': "CG", 'W': "AT", 'K': "GT", 'M': "AC",
	'B': "CGT", 'D': "AGT", 'H': "ACT", 'V': "ACG", 'N': "ACGT",
}

// geneticCodes gives the amino acids of each NCBI genetic code (GenBank /transl_table), codon by codon in
// the order of standardCode, from NCBI's genetic code tables
var geneticCodes = map[int]string{
	1:  "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", // Standard
	2:  "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG", // Vertebrate Mitochondrial
	3:  "FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG", // Yeast Mitochondrial
	4:  "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", // Mold Mitochondrial
	5:  "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG", // Invertebrate Mitochondrial
	6:  "FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", // Ciliate Nuclear
	9:  "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG", // Echinoderm Mitochondrial
	10: "FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", // Euplotid Nuclear
	11: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", // Bacterial
	12: "FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", // Alternative Yeast Nuclear
	13: "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG", // Ascidian Mitochondrial
	14: "FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG", // Alternative Flatworm Mitochondrial
	15: "FFLLSSSSYY*QCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", // Blepharisma Macronuclear
	16: "FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", // Chlorophycean Mitochondrial
	21: "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG", // Trematode Mitochondrial
	22: "FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", // Scenedesmus obliquus Mitochondrial
	23: "FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", // Thraustochytrium Mitochondrial
	24: "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG", // Pterobranchia Mitochondrial
	25: "FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", // Candidate Division SR1
	26: "FFLLSSSSYY**CC*WLLLAPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", // Pachysolen tannophilus Nuclear
	27: "FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", // Karyorelict Nuclear
	28: "FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", // Condylostoma Nuclear
	29: "FFLLSSSSYYYYCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", // Mesodinium Nuclear
	30: "FFLLSSSSYYEECC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", // Peritrich Nuclear
	31: "FFLLSSSSYYEECCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", // Blastocrithidia Nuclear
	32: "FFLLSSSSYY*WCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", // Balanophoraceae Plastid
	33: "FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG", // Cephalodiscidae Mitochondrial
}

// A Code translates codons by one genetic code. The zero Code is the standard code.
type Code struct {
	table *[4096]byte // indexed by codonKey; nil for the standard code
}

// codeTables builds each genetic code's table the first time it is asked for
var codeTables = func() map[int]func() *[4096]byte {
	m := make(map[int]func() *[4096]byte, len(geneticCodes))
	for id, code := range geneticCodes {
		m[id] = sync.OnceValue(func() *[4096]byte {
			var t [4096]byte
			for codon, aa := range makeCodonDict(code) {
				t[codonKey(codon[0], codon[1], codon[2])] = aa[0]
			}
			return &t
		})
	}
	return m
}()

// GeneticCode returns NCBI genetic code id (a GenBank /transl_table), and false if there is no such code
func GeneticCode(id int) (Code, bool) {
	if id == 1 {
		return Code{}, true
	}
	f, ok := codeTables[id]
	if !ok {
		return Code{}, false
	}
	return Code{f()}, true
}

// TranslateCodon returns the amino acid of a codon of upper-case IUPAC nucleotide codes in this genetic
// code, or 0 if it has none, as TranslateCodon does for the standard code
func (c Code) TranslateCodon(a, b, x byte) byte {
	if c.table == nil {
		return TranslateCodon(a, b, x)
	}
	return c.table[codonKey(a, b, x)]
}

// MakeCodonDict returns a map from codon (string, upper case) to amino acid code (string) for the
// standard genetic code. A codon with ambiguity codes is in it if every codon it can stand for gives
// the same amino acid.
func MakeCodonDict() map[string]string {
	return makeCodonDict(standardCode)
}

// makeCodonDict is MakeCodonDict for the genetic code given as in standardCode
func makeCodonDict(code string) map[string]string {
	plain := make(map[string]byte, 64)
	for i := range code {
		plain[string([]byte{codeBases[i/16], codeBases[i/4%4], codeBases[i%4]})] = code[i]
	}
	codonAA := make(map[string]string)
	for c1, b1 := range iupacBases {
		for c2, b2 := range iupacBases {
			for c3, b3 := range iupacBases {
				aa := byte(0)
				unique := true
				for _, x := range []byte(b1) {
					for _, y := range []byte(b2) {
						for _, z := range []byte(b3) {
							a := plain[string([]byte{x, y, z})]
							unique = unique && (aa == 0 || a == aa)
							aa = a
						}
					}
				}
				if unique {
					codonAA[string([]byte{c1, c2, c3})] = string(aa)
				}
			}
		}
	}
	return codonAA
}
