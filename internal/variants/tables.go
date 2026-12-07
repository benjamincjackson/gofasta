package variants

import (
	"github.com/benjamincjackson/gofasta/v2/internal/alphabet"
	"github.com/benjamincjackson/gofasta/v2/internal/encoding"
)

// Lookup tables, built once and only read (so they are safe to share between goroutines)
var (
	decodingArray = encoding.MakeDecodingArray() // encoded base -> IUPAC character, as a string
	decodingByte  = makeDecodingBytes()          // encoded base -> IUPAC character
	compArray     = alphabet.MakeCompArray()     // IUPAC character -> its complement
)

// makeDecodingBytes returns decodingArray's table as single bytes (0 for a byte that decodes to nothing)
func makeDecodingBytes() [256]byte {
	var b [256]byte
	for i, s := range decodingArray {
		if len(s) > 0 {
			b[i] = s[0]
		}
	}
	return b
}

// startCodons are the codons that can start a CDS in each NCBI genetic code (GenBank /transl_table), from
// NCBI's genetic code tables: at the start of a CDS each is read as M
var startCodons = map[int][][3]byte{
	1:  {{'A', 'T', 'G'}, {'C', 'T', 'G'}, {'T', 'T', 'G'}},
	2:  {{'A', 'T', 'A'}, {'A', 'T', 'C'}, {'A', 'T', 'G'}, {'A', 'T', 'T'}, {'G', 'T', 'G'}},
	3:  {{'A', 'T', 'A'}, {'A', 'T', 'G'}, {'G', 'T', 'G'}},
	4:  {{'A', 'T', 'A'}, {'A', 'T', 'C'}, {'A', 'T', 'G'}, {'A', 'T', 'T'}, {'C', 'T', 'G'}, {'G', 'T', 'G'}, {'T', 'T', 'A'}, {'T', 'T', 'G'}},
	5:  {{'A', 'T', 'A'}, {'A', 'T', 'C'}, {'A', 'T', 'G'}, {'A', 'T', 'T'}, {'G', 'T', 'G'}, {'T', 'T', 'G'}},
	6:  {{'A', 'T', 'G'}},
	9:  {{'A', 'T', 'G'}, {'G', 'T', 'G'}},
	10: {{'A', 'T', 'G'}},
	11: {{'A', 'T', 'A'}, {'A', 'T', 'C'}, {'A', 'T', 'G'}, {'A', 'T', 'T'}, {'C', 'T', 'G'}, {'G', 'T', 'G'}, {'T', 'T', 'G'}},
	12: {{'A', 'T', 'G'}, {'C', 'T', 'G'}},
	13: {{'A', 'T', 'A'}, {'A', 'T', 'G'}, {'G', 'T', 'G'}, {'T', 'T', 'G'}},
	14: {{'A', 'T', 'G'}},
	15: {{'A', 'T', 'G'}},
	16: {{'A', 'T', 'G'}},
	21: {{'A', 'T', 'G'}, {'G', 'T', 'G'}},
	22: {{'A', 'T', 'G'}},
	23: {{'A', 'T', 'G'}, {'A', 'T', 'T'}, {'G', 'T', 'G'}},
	24: {{'A', 'T', 'G'}, {'C', 'T', 'G'}, {'G', 'T', 'G'}, {'T', 'T', 'G'}},
	25: {{'A', 'T', 'G'}, {'G', 'T', 'G'}, {'T', 'T', 'G'}},
	26: {{'A', 'T', 'G'}, {'C', 'T', 'G'}},
	27: {{'A', 'T', 'G'}},
	28: {{'A', 'T', 'G'}},
	29: {{'A', 'T', 'G'}},
	30: {{'A', 'T', 'G'}},
	31: {{'A', 'T', 'G'}},
	32: {{'A', 'T', 'A'}, {'A', 'T', 'C'}, {'A', 'T', 'G'}, {'A', 'T', 'T'}, {'C', 'T', 'G'}, {'G', 'T', 'G'}, {'T', 'T', 'G'}},
	33: {{'A', 'T', 'G'}, {'C', 'T', 'G'}, {'G', 'T', 'G'}, {'T', 'T', 'G'}},
}
