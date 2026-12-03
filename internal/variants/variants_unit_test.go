package variants

import (
	"bytes"
	"fmt"
	"reflect"
	"slices"
	"strings"
	"testing"

	"github.com/benjamincjackson/gofasta/internal/encoding"
	"github.com/benjamincjackson/gofasta/internal/fasta"
	"github.com/benjamincjackson/gofasta/internal/genbank"
	"github.com/benjamincjackson/gofasta/internal/gff"
)

// TO DO: maybe move this to the genbank package?
func TestGetRegionsGenbank(t *testing.T) {
	genbankReader := bytes.NewReader(genbankDataShort)
	gb, err := genbank.ReadGenBank(genbankReader)
	if err != nil {
		t.Error(err)
	}

	cdsregions, intregions, err := RegionsFromGenbank(gb, 23, ProteinOptions{})
	if err != nil {
		t.Error(err)
	}

	var desiredCDSResult = []Region{
		{Name: "gene1", Strand: 1, Start: 6, Stop: 17, Translation: "MMM*", Positions: []int{6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17}, StartCodons: startCodons[1]},
	}

	if !reflect.DeepEqual(cdsregions, desiredCDSResult) {
		t.Errorf("problem in TestGetRegionsGenbank")
		fmt.Println(cdsregions)
	}

	var desiredInterResult = []int{1, 2, 3, 4, 5, 18, 19, 20, 21, 22, 23}
	if !reflect.DeepEqual(intregions, desiredInterResult) {
		t.Errorf("problem in TestGetRegionsGenbank")
		fmt.Println(intregions)
	}
}

func TestGetRegionsGFF(t *testing.T) {
	gffReader := bytes.NewReader(gffDataShort)
	GFF, err := gff.ReadGFF(gffReader)
	if err != nil {
		t.Error(err)
	}

	cdsregions, intregions, err := RegionsFromGFF(GFF, GFF.FASTA["somefakething"].Seq, ProteinOptions{})
	if err != nil {
		t.Error(err)
	}

	desiredCDSResult := []Region{
		{Name: "gene1", ID: "gene1", Strand: 1, Start: 6, Stop: 17, Translation: "MMM*", Positions: []int{6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17}, label: `gff CDS "gene1" at 6..17`},
	}

	if !reflect.DeepEqual(cdsregions, desiredCDSResult) {
		t.Errorf("problem in TestGetRegionsGFF()")
		fmt.Println(cdsregions)
	}

	desiredInterResult := []int{1, 2, 3, 4, 5, 18, 19, 20, 21, 22, 23}
	if !reflect.DeepEqual(intregions, desiredInterResult) {
		t.Errorf("problem in TestGetRegionsGFF()")
		fmt.Println(intregions)
	}

	gffReader = bytes.NewReader(gffDataShortRev)
	GFF, err = gff.ReadGFF(gffReader)
	if err != nil {
		t.Error(err)
	}

	cdsregions, intregions, err = RegionsFromGFF(GFF, GFF.FASTA["somefakething"].Seq, ProteinOptions{})
	if err != nil {
		t.Error(err)
	}

	desiredCDSResult = []Region{
		{Name: "gene1", ID: "gene1", Strand: -1, Start: 7, Stop: 18, Translation: "MMM*", Positions: []int{18, 17, 16, 15, 14, 13, 12, 11, 10, 9, 8, 7}, label: `gff CDS "gene1" at 7..18`},
	}

	if !reflect.DeepEqual(cdsregions, desiredCDSResult) {
		t.Errorf("problem in TestGetRegionsGFF(rev)")
		fmt.Println(cdsregions)
	}

	desiredInterResult = []int{1, 2, 3, 4, 5, 6, 19, 20, 21, 22, 23}
	if !reflect.DeepEqual(intregions, desiredInterResult) {
		t.Errorf("problem in TestGetRegionsGFF(rev)")
		fmt.Println(intregions)
	}
}

func TestFindReference(t *testing.T) {
	msaData := []byte(`>MN908947.3
ATGATGATG
>nottheref hey
AAAAAAAAA
>stillnottheref
CCCCCCCCC
`)

	msaReader := bytes.NewReader(msaData)

	ref, err := findReference(msaReader, "MN908947.3")
	if err != nil {
		t.Error(err)
	}

	desiredResult := fasta.EncodedRecord{ID: "MN908947.3", Description: "MN908947.3", Seq: []byte{136, 24, 72, 136, 24, 72, 136, 24, 72}, Idx: 0}
	if !reflect.DeepEqual(ref, desiredResult) {
		t.Errorf("problem in TestfindReference")
	}

	msaReader = bytes.NewReader(msaData)
	ref, err = findReference(msaReader, "nottheref")
	if err != nil {
		t.Error(err)
	}

	desiredResult = fasta.EncodedRecord{ID: "nottheref", Description: "nottheref hey", Seq: []byte{136, 136, 136, 136, 136, 136, 136, 136, 136}, Idx: 1}
	if !reflect.DeepEqual(ref, desiredResult) {
		t.Errorf("problem in TestfindReference")
	}
}

func TestGetMSAOffsets(t *testing.T) {
	msaData := []byte(`>MN908947.3
ATG-ATG-ATG
>nottheref hey
ATGAATGAATG
>stillnottheref
ATGAATGAA-G
`)

	msaReader := bytes.NewReader(msaData)

	ref, err := findReference(msaReader, "MN908947.3")
	if err != nil {
		t.Error(err)
	}

	// the number of columns to add to each reference position to get its column in the alignment
	refToMSA := GetMSAOffsets(ref.Seq)

	if !reflect.DeepEqual(refToMSA, []int{0, 0, 0, 1, 1, 1, 2, 2, 2}) {
		t.Errorf("problem in TestGetMSAOffsets (refToMSA)")
	}
}

func TestGetVariantsPair(t *testing.T) {
	/*
		>seq1
		nuc:C2T, gene1:M1L, nuc:A19T
		>seq2
		del:6:3
		>seq3
		ins:14:1
		>seq4
		nuc:T13G, del:14:1, nuc:A15T, del:19:1, nuc:A20T
	*/
	msaData := []byte(`>reference
ACGTAATGATGATGTAG-AAAAAA
>seq1
ATGTATTGATGATGTAG-AAAATA
>seq2
ACGTA---ATGATGTAG-AAAAAA
>seq3
ACGTAATGATGATGTAGAAAAAAA
>seq4
ACGTAATGATGAG-TAG-TAAA-T
`)

	genbankReader := bytes.NewReader(genbankDataShort)
	gb, err := genbank.ReadGenBank(genbankReader)
	if err != nil {
		t.Error(err)
	}

	msaReader := bytes.NewReader(msaData)
	ref, err := findReference(msaReader, "reference")
	if err != nil {
		t.Error(err)
	}
	refToMSA := GetMSAOffsets(ref.Seq)
	refLenDegapped := len(ref.Decode().Degap().Seq)

	cdsregions, intregions, err := RegionsFromGenbank(gb, refLenDegapped, ProteinOptions{})
	if err != nil {
		t.Error(err)
	}

	msaReader = bytes.NewReader(msaData)

	queries, err := fasta.LoadEncodeAlignment(msaReader, false, false, false)
	if err != nil {
		t.Error(err)
	}

	mutations, err := GetVariantsPair(nil, ref.Seq, queries[1].Seq, ungappedBases(ref.Seq), queries[1].ID, 1, cdsregions, intregions, refToMSA)
	if err != nil {
		t.Error(err)
	}

	desiredResult := AnnoStructs{Queryname: "seq1", Vs: []Variant{
		{RefAl: "C", QueAl: "T", Position: 2, Kind: KindNuc},
		{RefAl: "M", QueAl: "L", Position: 6, Codon: [3]int{6, 7, 8}, Residue: 1, Kind: KindAA, Feature: "gene1", SNPs: "nuc:A6T"},
		{RefAl: "A", QueAl: "T", Position: 22, Kind: KindNuc},
	}, Idx: 1}
	if !reflect.DeepEqual(mutations, desiredResult) {
		t.Errorf("problem in TestGetVariantsPair (seq1)")
		fmt.Println(mutations)
	}

	mutations, err = GetVariantsPair(nil, ref.Seq, queries[2].Seq, ungappedBases(ref.Seq), queries[2].ID, 2, cdsregions, intregions, refToMSA)
	if err != nil {
		t.Error(err)
	}

	desiredResult = AnnoStructs{Queryname: "seq2", Vs: []Variant{
		{Position: 6, Length: 3, Kind: KindDel, RefAl: "ATG"},
	}, Idx: 2}
	if !reflect.DeepEqual(mutations, desiredResult) {
		t.Errorf("problem in TestGetVariantsPair (seq2)")
	}

	mutations, err = GetVariantsPair(nil, ref.Seq, queries[3].Seq, ungappedBases(ref.Seq), queries[3].ID, 3, cdsregions, intregions, refToMSA)
	if err != nil {
		t.Error(err)
	}

	desiredResult = AnnoStructs{Queryname: "seq3", Vs: []Variant{
		{Position: 17, Length: 1, Kind: KindIns, QueAl: "A"},
	}, Idx: 3}
	if !reflect.DeepEqual(mutations, desiredResult) {
		t.Errorf("problem in TestGetVariantsPair (seq3)")
	}

	mutations, err = GetVariantsPair(nil, ref.Seq, queries[4].Seq, ungappedBases(ref.Seq), queries[4].ID, 4, cdsregions, intregions, refToMSA)
	if err != nil {
		t.Error(err)
	}

	desiredResult = AnnoStructs{Queryname: "seq4", Vs: []Variant{
		{Position: 13, RefAl: "T", QueAl: "G", Kind: KindNuc},
		{Position: 14, Length: 1, Kind: KindDel, RefAl: "G"},
		{Position: 18, RefAl: "A", QueAl: "T", Kind: KindNuc},
		{Position: 22, Length: 1, Kind: KindDel, RefAl: "A"},
		{Position: 23, RefAl: "A", QueAl: "T", Kind: KindNuc},
	}, Idx: 4}
	if !reflect.DeepEqual(mutations, desiredResult) {
		t.Errorf("problem in TestGetVariantsPair (seq4)")
	}
}

func TestFormatVariant(t *testing.T) {
	msaData := []byte(`>reference
ACGTAATGATGATGTAG-AAAAAA
>seq1
ATGTATTGATGATGTAG-AAAATA
>seq2
ACGTA---ATGATGTAG-AAAAAA
>seq3
ACGTAATGATGATGTAGAAAAAAA
>seq4
ACGTAATGATGAG-TAG-TAAA-T
`)

	genbankReader := bytes.NewReader(genbankDataShort)
	gb, err := genbank.ReadGenBank(genbankReader)
	if err != nil {
		t.Error(err)
	}

	msaReader := bytes.NewReader(msaData)
	ref, err := findReference(msaReader, "reference")
	if err != nil {
		t.Error(err)
	}
	refToMSA := GetMSAOffsets(ref.Seq)
	refLenDegapped := len(ref.Decode().Degap().Seq)

	cdsregions, intregions, err := RegionsFromGenbank(gb, refLenDegapped, ProteinOptions{})
	if err != nil {
		t.Error(err)
	}

	msaReader = bytes.NewReader(msaData)

	queries, err := fasta.LoadEncodeAlignment(msaReader, false, false, false)
	if err != nil {
		t.Error(err)
	}

	mutations, err := GetVariantsPair(nil, ref.Seq, queries[1].Seq, ungappedBases(ref.Seq), queries[1].ID, 1, cdsregions, intregions, refToMSA)
	if err != nil {
		t.Error(err)
	}

	/*
		>seq1
		nuc:C2T, gene1:M1L, nuc:A22T
		>seq2
		del:6:3
		>seq3
		ins:17:1
		>seq4
		nuc:T13G, del:14:1, nuc:A18T, del:22:1, nuc:A23T
	*/
	desiredResult := []string{"nuc:C2T", "aa:gene1:M1L", "nuc:A22T"}
	for i, mutation := range mutations.Vs {
		mut, err := FormatVariant(mutation, false)
		if err != nil {
			t.Error(err)
		}
		if mut != desiredResult[i] {
			t.Errorf("problem in TestFormatVariant 1")
		}
	}

	desiredResult = []string{"nuc:C2T", "aa:gene1:M1L(nuc:A6T)", "nuc:A22T"}
	for i, mutation := range mutations.Vs {
		mut, err := FormatVariant(mutation, true)
		if err != nil {
			t.Error(err)
		}
		if mut != desiredResult[i] {
			t.Errorf("problem in TestFormatVariant 2")
		}
	}

	mutations, err = GetVariantsPair(nil, ref.Seq, queries[4].Seq, ungappedBases(ref.Seq), queries[4].ID, 4, cdsregions, intregions, refToMSA)
	if err != nil {
		t.Error(err)
	}

	desiredResult = []string{"nuc:T13G", "del:14:1", "nuc:A18T", "del:22:1", "nuc:A23T"}
	for i, mutation := range mutations.Vs {
		mut, err := FormatVariant(mutation, false)
		if err != nil {
			t.Error(err)
		}
		if mut != desiredResult[i] {
			t.Errorf("problem in TestFormatVariant 3")
		}
	}
}

var genbankDataShort []byte
var gffDataShort []byte
var gffDataShortRev []byte

func init() {
	genbankDataShort = []byte(`LOCUS       TEST               23 bp ss-RNA     linear   VRL 21-MAR-1987
FEATURES             Location/Qualifiers
		source          1..23
						/organism="Not a real organism"
		5'UTR           1..5
		gene            6..17
						/gene="gene1"
		CDS             6..17
						/gene="gene1"
						/codon_start=1
						/translation="MMM"
		3'UTR           18..23
ORIGIN      
		1 acgtaatgat gatgtagaaa aaa 
`)

	gffDataShort = []byte(`##gff-version 3
##sequence-region somefakething 1 23
somefakething	RefSeq	region	1	23	.	+	.	ID=somefakething:1..23
somefakething	RefSeq	five_prime_UTR	1	5	.	+	.	ID=somefakething:1..5
somefakething	RefSeq	gene	6	17	.	+	.	ID=gene1
somefakething	RefSeq	CDS	6	17	.	+	0	ID=CDS-gene1;Parent=gene1;Name=gene1
somefakething	RefSeq	three_prime_UTR	18	23	.	+	.	ID=somefakething:18..23
##FASTA
>somefakething
acgtaatgatgatgtagaaaaaa
`)

	gffDataShortRev = []byte(`##gff-version 3
##sequence-region somefakething 1 23
somefakething	RefSeq	region	1	23	.	+	.	ID=somefakething:1..23
somefakething	RefSeq	five_prime_UTR	1	6	.	+	.	ID=somefakething:1..5
somefakething	RefSeq	gene	7	18	.	-	.	ID=gene1
somefakething	RefSeq	CDS	7	18	.	-	0	ID=CDS-gene1;Parent=gene1;Name=gene1
somefakething	RefSeq	three_prime_UTR	19	23	.	+	.	ID=somefakething:18..23
##FASTA
>somefakething
ttttttctacatcatcattacgt
`)
}

func TestOutsideRange(t *testing.T) {
	for _, c := range []struct {
		pos, start, end int
		want            bool
	}{
		{5, -1, -1, false}, // no bounds
		{5, 6, -1, true},   // --start only
		{6, 6, -1, false},
		{99999, 6, -1, false},
		{5, -1, 4, true}, // --end only
		{4, -1, 4, false},
		{1, -1, 4, false},
		{5, 2, 8, false}, // both
		{1, 2, 8, true},
		{9, 2, 8, true},
	} {
		if got := outsideRange(&Variant{Kind: KindNuc, Position: c.pos}, c.start, c.end); got != c.want {
			t.Errorf("outsideRange(%d, %d, %d) = %v, want %v", c.pos, c.start, c.end, got, c.want)
		}
	}
}

// An amino acid change is in the range if any base of its codon is, whatever the strand or however the
// codon is split; a deletion is in the range if any deleted base is
func TestOutsideRangeCodonsAndDeletions(t *testing.T) {
	plus := Variant{Kind: KindAA, Position: 100, Codon: [3]int{100, 101, 102}}
	minus := Variant{Kind: KindAA, Position: 102, Codon: [3]int{102, 101, 100}}
	split := Variant{Kind: KindAA, Position: 10, Codon: [3]int{10, 20, 21}}
	del := Variant{Kind: KindDel, Position: 100, Length: 3}
	ins := Variant{Kind: KindIns, Position: 100, Length: 3}
	for _, c := range []struct {
		name       string
		v          Variant
		start, end int
		want       bool
	}{
		{"plus, --end inside the codon", plus, -1, 101, false},
		{"minus, --end inside the codon", minus, -1, 101, false},
		{"plus, --start inside the codon", plus, 102, -1, false},
		{"minus, --start inside the codon", minus, 102, -1, false},
		{"plus, before --start", plus, 103, -1, true},
		{"minus, after --end", minus, -1, 99, true},
		{"split, range between its bases", split, 12, 18, true},
		{"split, range holding its later bases", split, 15, 20, false},
		{"deletion running into --start", del, 102, -1, false},
		{"deletion before --start", del, 103, -1, true},
		{"deletion running past --end", del, -1, 100, false},
		{"deletion after --end", del, -1, 99, true},
		{"insertion after --end", ins, -1, 99, true},
		{"insertion at --end", ins, -1, 100, false},
	} {
		if got := outsideRange(&c.v, c.start, c.end); got != c.want {
			t.Errorf("%s: got %v, want %v", c.name, got, c.want)
		}
	}
}

// RefToMSAOffsets gives GetMSAOffsets's refToMSA, with or without gaps in the reference, whatever buffer it is
// given; with gaps the offsets are made in the buffer (grown if needed), which is returned for reuse, and without
// them they are the shared zeros and the buffer is returned untouched. The shared zeros have no spare capacity,
// so appending to them can't change them.
func TestRefToMSAOffsets(t *testing.T) {
	EA := encoding.MakeEncodingArray()
	encode := func(s string) []byte {
		b := []byte(s)
		for i := range b {
			b[i] = EA[b[i]]
		}
		return b
	}
	dirty := func(n int) []int {
		b := make([]int, n)
		for i := range b {
			b[i] = -7
		}
		return b
	}
	for _, s := range []string{"ACGTACGTAC", "ACG--TAC-GT", "ACGTA", "-ACGT-", ""} {
		want := GetMSAOffsets(encode(s))
		gapped := strings.Contains(s, "-")
		for _, buf := range [][]int{nil, dirty(2), dirty(40)} {
			got, owned := RefToMSAOffsets(buf, encode(s))
			if !slices.Equal(got, want) {
				t.Errorf("%q (buffer of %d): got %v, want %v", s, len(buf), got, want)
			}
			switch {
			case gapped && (len(owned) != len(got) || &owned[0] != &got[0]):
				t.Errorf("%q (buffer of %d): the buffer returned does not hold the offsets", s, len(buf))
			case gapped && cap(buf) >= len(got) && &owned[0] != &buf[0]:
				t.Errorf("%q (buffer of %d): a big enough buffer was not used", s, len(buf))
			case !gapped && (len(owned) != len(buf) || len(buf) > 0 && &owned[0] != &buf[0] || slices.ContainsFunc(buf, func(v int) bool { return v != -7 })):
				t.Errorf("%q (buffer of %d): without gaps the buffer was not returned untouched", s, len(buf))
			}
		}
	}
	long, _ := RefToMSAOffsets(nil, encode("ACGTACGTAC"))
	short, _ := RefToMSAOffsets(nil, encode("ACGT"))
	_ = append(short, 7)
	if cap(short) != 4 || long[4] != 0 {
		t.Errorf("appending to the shared zeros changed them: cap %d, long %v", cap(short), long)
	}
}
