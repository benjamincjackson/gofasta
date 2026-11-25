package fasta

import (
	"reflect"
	"testing"
)

func TestEncodeDecode(t *testing.T) {
	FR := Record{ID: "Seq1", Description: "Seq1", Idx: 0, Seq: "ATGCRMWSKYVHDBN-?"}

	desiredResult := EncodedRecord{ID: "Seq1", Description: "Seq1", Idx: 0, Seq: []byte{136, 24, 72, 40, 192, 160, 144, 96, 80, 48, 224, 176, 208, 112, 240, 244, 242}}
	actualResult, err := FR.Encode()
	if err != nil {
		t.Error(err)
	}
	if !reflect.DeepEqual(desiredResult, actualResult) {
		t.Errorf("problem in TestEncodeDecode - Encode")
	}

	if !reflect.DeepEqual(FR, actualResult.Decode()) {
		t.Errorf("problem in TestEncodeDecode - Decode")
	}

	FR = Record{ID: "Seq1", Description: "Seq1", Idx: 0, Seq: "atgcrmwskyvhdbn"}
	_, err = FR.Encode()
	if err != nil {
		t.Error(err)
	}
}

func TestEncodeError(t *testing.T) {
	FR := Record{ID: "Seq1", Description: "Seq1", Idx: 0, Seq: "ATGCRMWSKYVHDBN-?J"}
	_, err := FR.Encode()
	if err.Error() != "invalid nucleotide in fasta record (\"J\")" {
		t.Error(err)
	}

	FR = Record{ID: "Seq1", Description: "Seq1", Idx: 0, Seq: "ATGCRMWSKYVHDBN-?Å"}
	_, err = FR.Encode()
	if err.Error() != "invalid nucleotide in fasta record (\"Å\")" {
		t.Error(err)
	}
}

func TestDegap(t *testing.T) {
	in := Record{Seq: "ACGT-ACGT-ACGT"}
	out := Record{Seq: "ACGTACGTACGT"}

	if !reflect.DeepEqual(in.Degap(), out) {
		t.Errorf("problem in TestDegap()")
	}
}

func TestRecordComplement(t *testing.T) {
	inn := Record{Seq: "ACGTRYSWKMBDHVN-?acgtryswkmbdhvn-?"}
	out := Record{Seq: "TGCAYRSWMKVHDBN-?tgcayrswmkvhdbn-?"}

	if !reflect.DeepEqual(inn.Complement(), out) {
		t.Errorf("problem in TestFRComplement()")
	}
}

func TestRecordReverseComplement(t *testing.T) {
	inn := Record{Seq: "ACGTRYSWKMBDHVN-?acgtryswkmbdhvn-?"}
	out := Record{Seq: "?-nbdhvkmwsryacgt?-NBDHVKMWSRYACGT"}

	if !reflect.DeepEqual(inn.ReverseComplement(), out) {
		t.Errorf("problem in TestFRReverseComplement()")
	}
}

func TestEncodedRecordComplement(t *testing.T) {
	inn, err := Record{Seq: "ACGTRYSWKMBDHVN-?acgtryswkmbdhvn-?"}.Encode()
	if err != nil {
		t.Error(err)
	}
	out, err := Record{Seq: "TGCAYRSWMKVHDBN-?TGCAYRSWMKVHDBN-?"}.Encode()
	if err != nil {
		t.Error(err)
	}

	if !reflect.DeepEqual(inn.Complement(), out) {
		t.Errorf("problem in TestEFRComplement()")
	}
}

func TestEncodedRecordReverseComplement(t *testing.T) {
	inn, err := Record{Seq: "ACGTRYSWKMBDHVN-?acgtryswkmbdhvn-?"}.Encode()
	if err != nil {
		t.Error(err)
	}
	out, err := Record{Seq: "?-NBDHVKMWSRYACGT?-NBDHVKMWSRYACGT"}.Encode()
	if err != nil {
		t.Error(err)
	}

	if !reflect.DeepEqual(inn.ReverseComplement(), out) {
		t.Errorf("problem in TestEFRReverseComplement()")
	}
}

func TestCalculateBaseContent(t *testing.T) {
	FR := Record{ID: "Seq1", Description: "Seq1", Idx: 0, Seq: "ATGCATGATA"}
	EFR, err := FR.Encode()
	if err != nil {
		t.Error(err)
	}
	EFR.CalculateBaseContent()

	if EFR.Count_A != 4 {
		t.Errorf("problem in TestCalculateBaseContent()")
	}

	if EFR.Count_T != 3 {
		t.Errorf("problem in TestCalculateBaseContent()")
	}

	if EFR.Count_G != 2 {
		t.Errorf("problem in TestCalculateBaseContent()")
	}

	if EFR.Count_C != 1 {
		t.Errorf("problem in TestCalculateBaseContent()")
	}
}

func TestScore(t *testing.T) {
	FR := Record{ID: "Seq1", Description: "Seq1", Idx: 0, Seq: "ATGCATGATA"}
	EFR, err := FR.Encode()
	if err != nil {
		t.Error(err)
	}
	EFR.CalculateCompleteness()

	if EFR.Score != 120 {
		t.Errorf("problem in TestScore() (1)")
	}

	FR = Record{ID: "Seq1", Description: "Seq1", Idx: 0, Seq: "----"}
	EFR, err = FR.Encode()
	if err != nil {
		t.Error(err)
	}
	EFR.CalculateCompleteness()

	if EFR.Score != 12 {
		t.Errorf("problem in TestScore() (2)")
	}

	FR = Record{ID: "Seq1", Description: "Seq1", Idx: 0, Seq: "NNnn----"}
	EFR, err = FR.Encode()
	if err != nil {
		t.Error(err)
	}
	EFR.CalculateCompleteness()

	if EFR.Score != 24 {
		t.Errorf("problem in TestScore() (3)")
	}

	FR = Record{ID: "Seq1", Description: "Seq1", Idx: 0, Seq: "NNnn----ATGC"}
	EFR, err = FR.Encode()
	if err != nil {
		t.Error(err)
	}
	EFR.CalculateCompleteness()

	if EFR.Score != 72 {
		t.Errorf("problem in TestScore() (4)")
	}
}

func TestEncodeOver(t *testing.T) {
	rec := Record{ID: "q", Description: "q d", Seq: "ACGTN-acgtRY", Idx: 3}
	want, err := rec.Encode()
	if err != nil {
		t.Fatal(err)
	}

	// over an array big enough, holding another record's bases: the same record, in that array
	used := []byte("TTTTTTTTTTTTTTTTTTTT")
	got, err := rec.EncodeOver(used)
	if err != nil {
		t.Fatal(err)
	}
	if !reflect.DeepEqual(got, want) {
		t.Errorf("over a used array got %+v, want %+v", got, want)
	}
	if &got.Seq[0] != &used[0] {
		t.Error("did not use the array it was given")
	}

	// over one too small, and over nil: a new array
	small := make([]byte, 4)
	if got, err = rec.EncodeOver(small); err != nil || !reflect.DeepEqual(got, want) || &got.Seq[0] == &small[0] {
		t.Errorf("over a small array got %+v (err %v), want %+v in a new array", got, err, want)
	}
	if got, err = rec.EncodeOver(nil); err != nil || !reflect.DeepEqual(got, want) {
		t.Errorf("over nil got %+v (err %v), want %+v", got, err, want)
	}

	// an invalid character is still an error
	if _, err := (Record{Seq: "ACJT"}).EncodeOver(make([]byte, 10)); err == nil {
		t.Error("no error for an invalid character")
	}
}
