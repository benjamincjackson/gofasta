package fasta

import (
	"fmt"
	"slices"
	"strings"
	"unicode/utf8"

	"github.com/benjamincjackson/gofasta/internal/alphabet"
	"github.com/benjamincjackson/gofasta/internal/encoding"
)

// A Record is one fasta record
type Record struct {
	ID          string // the first word of the header line
	Description string // the whole header line, without its ">"
	Seq         string
	Idx         int // the record's place in its input, from 0
}

// RecordName returns the record's ID (see pipeline.Namer)
func (r Record) RecordName() string { return r.ID }

// An EncodedRecord is a fasta record whose sequence is encoded with Emmanuel Paradis' scheme (see the encoding
// package)
type EncodedRecord struct {
	ID          string
	Description string
	Seq         []byte
	Idx         int
	Score       int64 // the record's completeness, set by CalculateCompleteness
	Count_A     int   // the number of each base known for sure, set by CalculateBaseContent
	Count_T     int
	Count_G     int
	Count_C     int
}

// encode encodes the record's sequence (with hard gaps if hardGaps) over dst's array if it is big enough, else
// into a new one
func (FR Record) encode(dst []byte, hardGaps bool) (EncodedRecord, error) {
	EA := encoding.MakeEncodingArray()
	if hardGaps {
		EA = encoding.MakeEncodingArrayHardGaps()
	}
	seq := dst[:0]
	if cap(seq) < len(FR.Seq) || dst == nil {
		seq = make([]byte, len(FR.Seq))
	}
	seq = seq[:len(FR.Seq)]
	for i := 0; i < len(FR.Seq); i++ {
		if seq[i] = EA[FR.Seq[i]]; seq[i] == 0 {
			// (every byte of a character that is not ASCII is 0 in the table)
			r, _ := utf8.DecodeRuneInString(FR.Seq[i:])
			return EncodedRecord{}, fmt.Errorf("invalid nucleotide in fasta record (\"%c\")", r)
		}
	}
	return EncodedRecord{ID: FR.ID, Description: FR.Description, Seq: seq, Idx: FR.Idx}, nil
}

// Encode returns the record with its sequence encoded, or an error for a character that is not a nucleotide
// code, a gap or '?'
func (FR Record) Encode() (EncodedRecord, error) {
	return FR.encode(nil, false)
}

// EncodeOver is Encode, with the encoded sequence written over dst's array if it is big enough (nil for a new
// one), whose contents must no longer be in use
func (FR Record) EncodeOver(dst []byte) (EncodedRecord, error) {
	return FR.encode(dst, false)
}

// EncodeHardGaps is Encode with gaps given Emmanuel Paradis' original code (see
// encoding.MakeEncodingArrayHardGaps)
func (FR Record) EncodeHardGaps() (EncodedRecord, error) {
	return FR.encode(nil, true)
}

// Degap returns the record with the gaps ('-') removed from its sequence
func (FR Record) Degap() Record {
	FR.Seq = strings.ReplaceAll(FR.Seq, "-", "")
	return FR
}

// Complement returns the record with its sequence complemented (see alphabet.Complement)
func (FR Record) Complement() Record {
	FR.Seq = alphabet.Complement(FR.Seq)
	return FR
}

// ReverseComplement returns the record with its sequence reverse complemented
func (FR Record) ReverseComplement() Record {
	FR.Seq = alphabet.ReverseComplement(FR.Seq)
	return FR
}

// Decode returns the record with its sequence decoded
func (EFR EncodedRecord) Decode() Record {
	return Record{ID: EFR.ID, Description: EFR.Description, Seq: encoding.DecodeToString(EFR.Seq), Idx: EFR.Idx}
}

// CalculateBaseContent sets the record's Count_A, Count_T, Count_G and Count_C: the number of sites at which
// its base is that base for sure
func (EFR *EncodedRecord) CalculateBaseContent() {
	var counting [256]int
	for _, nuc := range EFR.Seq {
		counting[nuc]++
	}
	EFR.Count_A = counting[136]
	EFR.Count_T = counting[24]
	EFR.Count_G = counting[72]
	EFR.Count_C = counting[40]
}

// CalculateCompleteness sets the record's Score: the sum of its bases' scores (see
// encoding.MakeEncodedScoreArray), so the more of its bases are known, the higher
func (EFR *EncodedRecord) CalculateCompleteness() {
	var score int64
	scoring := encoding.MakeEncodedScoreArray()
	for _, nuc := range EFR.Seq {
		score += scoring[nuc]
	}
	EFR.Score = score
}

// Complement returns the record with its sequence complemented, in a new array (without base content or
// score)
func (EFR EncodedRecord) Complement() EncodedRecord {
	CA := alphabet.MakeEncodedCompArray()
	seq := make([]byte, len(EFR.Seq))
	for i, nuc := range EFR.Seq {
		seq[i] = CA[nuc]
	}
	return EncodedRecord{ID: EFR.ID, Description: EFR.Description, Seq: seq, Idx: EFR.Idx}
}

// ReverseComplement returns the record with its sequence reverse complemented (see Complement)
func (EFR EncodedRecord) ReverseComplement() EncodedRecord {
	NEFR := EFR.Complement()
	slices.Reverse(NEFR.Seq)
	return NEFR
}
