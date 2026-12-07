package variants

import (
	"bytes"
	"math/rand"
	"os"
	"strconv"
	"strings"
	"testing"

	"github.com/benjamincjackson/gofasta/v2/internal/alphabet"
	"github.com/benjamincjackson/gofasta/v2/internal/encoding"
	"github.com/benjamincjackson/gofasta/v2/internal/fasta"
)

// withoutSharing returns a copy of the CDSs with no codon shared, so that every CDS works out all its codons
func withoutSharing(cds []Region) []Region {
	out := make([]Region, len(cds))
	copy(out, cds)
	for i := range out {
		out[i].shared, out[i].followers = nil, nil
	}
	return out
}

// randomQuery returns the aligned reference and a query made from it: SNPs (some to ambiguity codes), runs of
// N, deletions of 1 to 12 bases and insertions of 1 to 9 (gap columns in the reference row)
func randomQuery(rng *rand.Rand, ref string) (string, string) {
	r, q := []byte(ref), []byte(ref)
	for range rng.Intn(40) {
		i := rng.Intn(len(q))
		q[i] = "ACGTRYN"[rng.Intn(7)]
	}
	for range rng.Intn(3) {
		i := rng.Intn(len(q) - 50)
		for j := range rng.Intn(30) {
			q[i+j] = 'N'
		}
	}
	for range rng.Intn(4) {
		i, n := rng.Intn(len(q)-20), 1+rng.Intn(12)
		for j := range n {
			q[i+j] = '-'
		}
	}
	for range rng.Intn(3) {
		i, n := 1+rng.Intn(len(q)-2), 1+rng.Intn(9)
		ins := make([]byte, n)
		for j := range ins {
			ins[j] = "ACGT"[rng.Intn(4)]
		}
		r = append(r[:i], append(bytes.Repeat([]byte("-"), n), r[i:]...)...)
		q = append(q[:i], append(ins, q[i:]...)...)
	}
	return string(r), string(q)
}

// variantsText writes a query's changes as gofasta would, with and without --group-aa and --append-nuc
func variantsText(t *testing.T, refRow, queRow string, cds []Region, inter []int) string {
	t.Helper()
	EA := encoding.MakeEncodingArray()
	ref, que := []byte(refRow), []byte(queRow)
	for i := range ref {
		ref[i], que[i] = EA[ref[i]], EA[que[i]]
	}
	off := GetMSAOffsets(ref)
	AS, err := GetVariantsPair(nil, ref, que, ungappedBases(ref), "q", 0, cds, inter, off)
	if err != nil {
		t.Fatal(err)
	}
	var out strings.Builder
	for _, group := range []bool{false, true} {
		for _, appendNuc := range []bool{false, true} {
			var b bytes.Buffer
			lw, err := NewLineWriter(&b, ',', -1, -1, AllKinds, appendNuc, group, "ref")
			if err != nil {
				t.Fatal(err)
			}
			if err := lw.Write(AS); err != nil {
				t.Fatal(err)
			}
			out.WriteString(b.String())
		}
	}
	return out.String()
}

// sharingGenBank has CDSs that share codons in the ways that matter: gp (21..62) and gpx (21..41 joined to
// 41..61, a -1 frameshift) read 21..41 alike under different names; rv (complement(70..96)) and rv2
// (complement(70..90)) share codons on the reverse strand; alt (100..117) starts with GTG under /transl_table=11,
// and alt2 (100..111) with the same first codon but no start codons of its own.
const sharingGenBank = `LOCUS       X                        130 bp    DNA     linear   VRL 28-NOV-2026
FEATURES             Location/Qualifiers
     CDS             21..62
                     /gene="gp"
                     /codon_start=1
                     /translation="%s"
     CDS             join(21..41,41..61)
                     /gene="gpx"
                     /codon_start=1
                     /translation="%s"
     CDS             complement(70..96)
                     /gene="rv"
                     /codon_start=1
                     /translation="%s"
     CDS             complement(70..90)
                     /gene="rv2"
                     /codon_start=1
                     /translation="%s"
     CDS             100..117
                     /gene="alt"
                     /codon_start=1
                     /transl_table=11
                     /translation="%s"
     CDS             100..111
                     /gene="alt2"
                     /codon_start=1
                     /translation="%s"
ORIGIN
`

// Sharing a codon's result between the CDSs that read it identically gives the same output as working it out
// in each, for random queries, at both protein levels and with both naming options: on the annotations in
// resources/ and on CDSs made to share codons in every way the rules distinguish
func TestSharingChangesNothing(t *testing.T) {
	rng := rand.New(rand.NewSource(20261128))
	type annotation struct {
		name, format, text string
	}
	var annos []annotation
	for _, f := range []string{"NC_045512.2.gb", "MN908947.gb", "NC_045512.2_nsps.gff3", "NC_045512.2_ORF1a_ORF1b.gff3"} {
		b, err := os.ReadFile("../../resources/" + f)
		if err != nil {
			t.Fatal(err)
		}
		format := "gff"
		if strings.HasSuffix(f, ".gb") {
			format = "gb"
		}
		annos = append(annos, annotation{f, format, string(b)})
	}
	annos = append(annos, annotation{"synthetic", "gb", sharingAnnotation(rng)})
	for _, a := range annos {
		for _, opts := range []ProteinOptions{{}, {Level: LevelCDS}, {Names: NamesID}} {
			ref, cds, inter, err := LoadAnnotation(strings.NewReader(a.text), a.format, fasta.EncodedRecord{}, opts)
			if err != nil {
				t.Fatalf("%s: %v", a.name, err)
			}
			shared := 0
			for _, r := range cds {
				shared += len(r.followers)
			}
			if a.name != "MN908947.gb" && a.name != "NC_045512.2_ORF1a_ORF1b.gff3" && shared == 0 {
				t.Errorf("%s: no codon is shared", a.name)
			}
			if a.name == "synthetic" && len(cds) != 6 {
				t.Fatalf("synthetic: got %d CDSs, want 6", len(cds))
			}
			plain := withoutSharing(cds)
			refSeq := ref.Decode().Seq
			n := 200
			if len(refSeq) < 1000 {
				n = 3000
			}
			for i := range n {
				refRow, queRow := randomQuery(rng, refSeq)
				if got, want := variantsText(t, refRow, queRow, cds, inter), variantsText(t, refRow, queRow, plain, inter); got != want {
					t.Fatalf("%s, %+v, query %d: with sharing\n%s\nwithout\n%s", a.name, opts, i, got, want)
				}
			}
		}
	}
}

// sharingAnnotation fills sharingGenBank with a random sequence whose CDSs have the translations their codons
// give (the first codon of alt and alt2 GTG, read as M by alt's genetic code)
func sharingAnnotation(rng *rand.Rand) string {
	seq := []byte(strings.Repeat("A", 130))
	for i := range seq {
		seq[i] = "ACGT"[rng.Intn(4)]
	}
	// no stop codons inside the CDSs, and stops at their ends
	codons := []string{"GCT", "GAA", "TTC", "CGT", "CAT", "AAA", "GGC", "TCT", "CTG", "ATG", "TGG", "CAG"}
	for i := 20; i < 59; i += 3 {
		copy(seq[i:], codons[rng.Intn(len(codons))])
	}
	copy(seq[59:], "TAA")
	for i := 69; i < 99; i += 3 {
		copy(seq[i:], codons[rng.Intn(len(codons))])
	}
	copy(seq[69:], "TTA") // complement of TAA read 3' to 5': the stop of rv and rv2
	copy(seq[99:], "GTG")
	for i := 102; i < 114; i += 3 {
		copy(seq[i:], codons[rng.Intn(len(codons))])
	}
	copy(seq[114:], "TAA")
	copy(seq[108:], "TAA") // alt2's stop, inside alt, which then reads it as its own
	translate := func(pos []int, reverse bool, table11 bool) string {
		var b strings.Builder
		comp := map[byte]byte{'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
		for i := 0; i+2 < len(pos); i += 3 {
			c := []byte{seq[pos[i]-1], seq[pos[i+1]-1], seq[pos[i+2]-1]}
			if reverse {
				for j := range c {
					c[j] = comp[c[j]]
				}
			}
			tr, err := alphabet.Translate(string(c), false)
			if err != nil || len(tr) != 1 {
				panic("bad codon " + string(c))
			}
			aa := tr[0]
			if i == 0 && table11 && string(c) == "GTG" {
				aa = 'M'
			}
			b.WriteByte(aa)
		}
		return strings.TrimSuffix(b.String(), "*")
	}
	span := func(from, to int) []int {
		p := []int{}
		if from <= to {
			for i := from; i <= to; i++ {
				p = append(p, i)
			}
		} else {
			for i := from; i >= to; i-- {
				p = append(p, i)
			}
		}
		return p
	}
	gp := span(21, 62)
	gpx := append(span(21, 41), span(41, 61)...)
	trans := []any{
		translate(gp, false, false), translate(gpx, false, false), translate(span(96, 70), true, false),
		translate(span(90, 70), true, false), translate(span(100, 117), false, true), translate(span(100, 111), false, false),
	}
	text := sharingGenBank
	for _, tr := range trans {
		text = strings.Replace(text, "%s", tr.(string), 1)
	}
	var origin strings.Builder
	low := strings.ToLower(string(seq))
	for i := 0; i < len(low); i += 60 {
		chunk := low[i:min(i+60, len(low))]
		var parts []string
		for j := 0; j < len(chunk); j += 10 {
			parts = append(parts, chunk[j:min(j+10, len(chunk))])
		}
		origin.WriteString(strings.Repeat(" ", 9-len(strconv.Itoa(i+1))) + strconv.Itoa(i+1) + " " + strings.Join(parts, " ") + "\n")
	}
	return text + origin.String() + "//\n"
}
