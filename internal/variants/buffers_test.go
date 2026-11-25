package variants

import (
	"reflect"
	"testing"
)

// reuseQueries are aligned to aaIndelRef (plusCDS at 1..27): a SNP that changes a residue, an in-frame
// deletion of a codon, SNPs inside and outside the CDS, and the reference itself
var reuseQueries = []string{
	"ATGGCGTTCAGACATCATCATGGTTAAAAA",
	"ATGGAGTTCAGACAT---CATGGTTAAAAA",
	"ATGGAGTTTAGACATCATCATGGTTAAAGA",
	"ATGGAGTTCAGACATCATCATGGTTAAAAA",
}

// junk is a slice already holding Variants, as a slice handed back after an earlier query does
func junk() []Variant {
	v := make([]Variant, 40)
	for i := range v {
		v[i] = Variant{Changetype: "nuc", RefAl: "X", QueAl: "Y", Position: 99, Feature: "old", SNPs: "nuc:X99Y", Group: &Variant{}}
	}
	return v
}

func TestGetVariantsPairOverAUsedSlice(t *testing.T) {
	ref := encodeString(aaIndelRef)
	off, _ := GetMSAOffsets(ref)
	r := plusCDS()
	inter := codes([]Region{r}, len(aaIndelRef))
	dst := junk()
	for _, q := range reuseQueries {
		que := encodeString(q)
		fresh, err := GetVariantsPair(nil, ref, que, "ref", "q", 0, []Region{r}, inter, off)
		if err != nil {
			t.Fatal(err)
		}
		reused, err := GetVariantsPair(dst, ref, que, "ref", "q", 0, []Region{r}, inter, off)
		if err != nil {
			t.Fatal(err)
		}
		if !reflect.DeepEqual(fresh.Vs, reused.Vs) {
			t.Errorf("%s: over a used slice got %+v, want %+v", q, reused.Vs, fresh.Vs)
		}
		if reused.Vs == nil {
			t.Errorf("%s: got a nil slice", q)
		}
		// the next query fills the slice this one used
		dst = reused.Vs
	}
}

func TestVariantsNoAnnotationOverAUsedSlice(t *testing.T) {
	ref := encodeString(aaIndelRef)
	dst := junk()
	for _, q := range reuseQueries {
		que := encodeString(q)
		fresh := getVariantsNoAnnotation(nil, ref, que)
		reused := getVariantsNoAnnotation(dst, ref, que)
		if !reflect.DeepEqual(fresh, reused) {
			t.Errorf("%s: over a used slice got %+v, want %+v", q, reused, fresh)
		}
		dst = reused
	}
}

func TestVariantBuffers(t *testing.T) {
	b := NewVariantBuffers(2)
	if v := b.Get(); v != nil {
		t.Errorf("Get with nothing handed back = %v, want nil", v)
	}

	// a slice handed back comes back empty, with its array
	v := make([]Variant, 5, 10)
	b.Put(v)
	got := b.Get()
	if len(got) != 0 || cap(got) != 10 {
		t.Errorf("Get = len %d cap %d, want len 0 cap 10", len(got), cap(got))
	}

	// a slice far bigger than the query it held is dropped
	b.Put(make([]Variant, 1, 2000))
	if v := b.Get(); v != nil {
		t.Errorf("Get after handing back an oversized slice = cap %d, want nil", cap(v))
	}

	// nil is ignored, and a full VariantBuffers drops what is handed back rather than block
	b.Put(nil)
	b.Put(make([]Variant, 1))
	b.Put(make([]Variant, 1))
	b.Put(make([]Variant, 1))
	if n := len(b); n != 2 {
		t.Errorf("holds %d slices, want 2", n)
	}
}

func TestVariantBuffersWriting(t *testing.T) {
	b := NewVariantBuffers(1)
	var written AnnoStructs
	write := b.Writing(func(AS AnnoStructs) error {
		written = AS
		if len(b) != 0 {
			t.Error("the slice was handed back before it was written")
		}
		return nil
	})
	vs := make([]Variant, 3)
	if err := write(AnnoStructs{Queryname: "q", Vs: vs}); err != nil {
		t.Fatal(err)
	}
	if written.Queryname != "q" || len(written.Vs) != 3 {
		t.Errorf("write got %+v", written)
	}
	if got := b.Get(); cap(got) != 3 {
		t.Errorf("after writing, Get = cap %d, want the written slice (cap 3)", cap(got))
	}
}
