/*
Package variants implements functionality to annotate mutations relative
to a reference sequence for all records in a multiple sequence alignment
in fasta format.
*/
package variants

import (
	"bytes"
	"cmp"
	"context"
	"errors"
	"fmt"
	"io"
	"slices"
	"sort"
	"strconv"
	"strings"
	"sync/atomic"

	"github.com/benjamincjackson/gofasta/internal/alphabet"
	"github.com/benjamincjackson/gofasta/internal/fasta"
	"github.com/benjamincjackson/gofasta/internal/genbank"
	"github.com/benjamincjackson/gofasta/internal/gff"
	"github.com/benjamincjackson/gofasta/internal/gfio"
	"github.com/benjamincjackson/gofasta/internal/pipeline"
)

// A Region is one CDS of the annotation
type Region struct {
	Name        string // the name changes in it are reported under ("" for a GFF CDS without one: see unreported)
	ID          string // its unique identifier, if it has one (its protein accession), for CDSs that share a Name
	Product     string // its product, for --protein-names id when it has no ID
	Start       int    // the lowest of Positions
	Stop        int    // the highest of Positions
	Translation string // the reference's residues: GenBank's /translation with '*' added, or the GFF CDS translated
	Strand      int    // 1 (forward) or -1 (reverse)
	Positions   []int  // the CDS's 1-based reference positions, in CDS order (3' to 5' on the forward strand if reverse)
	label       string // names a GFF CDS in messages (see gffCDSLabel)
	// StartCodons, if set, are the codons read as M in the first codon where the reference's first codon is
	// not ATG (a GenBank CDS that starts with a complete codon whose /translation starts with M: the start
	// codons of its /transl_table)
	StartCodons [][3]byte
	// Code is the genetic code the query's codons (and a GFF CDS's reference) are translated with: a GenBank
	// CDS's /transl_table or a GFF CDS's transl_table (the zero Code, the standard one, by default)
	Code alphabet.Code
	// Partial5 is true for a CDS whose 5' end is not in the annotation (GenBank "<" or ">" there, GFF
	// start_range or end_range): its first codon is not a start codon, so the start-codon rules do not apply
	Partial5 bool
	// proteins are the peptides of the CDS that its codons are reported under at the lowest level, and
	// codonProteins, for each codon (0-based), the indices in proteins of those that report it (none: the CDS
	// itself); both nil if every codon is reported under the CDS (see attachProteins and remap)
	proteins      []protein
	codonProteins [][]int32
	// shared marks, for each codon, whether another CDS reads it identically, and followers gives, for each
	// slot this CDS takes another's result for, its codon (see shareCodons); both nil if none is shared
	shared    []sharedCodon
	followers map[int32]int32
}

// A Variant is one change between the reference and a query: a nucleotide change, an amino acid change, an
// insertion or a deletion
type Variant struct {
	RefAl          string // the reference's base or residue(s); for a deletion, the deleted bases
	QueAl          string // the query's base or residue(s) ("-" for a deleted residue); for an insertion, the inserted bases
	Position       int    // 1-based reference position (for an amino acid change, the codon's first base in CDS order)
	Codon          [3]int // for an amino acid change, the reference positions of the codon, in CDS order
	Residue        int    // for an amino acid change, the 1-based residue number in the CDS
	Kind           Kinds  // one kind of mutation: KindAA, KindDel, KindIns or KindNuc
	Feature        string // for an amino acid change, the name of the CDS
	Length         int    // for an insertion or deletion, the number of bases
	SNPs           string // for an amino acid change, the nucleotide changes (and indels) behind it, joined with ';'
	Representation string // the change as the output writes it: set only for --aggregate's count
	// for an amino acid change from an indel window with several, the one entry that stands for all of
	// them with --group-aa (shared by the window's entries). Its RefAl is the reference residues from the first
	// changed one to the last, and its QueAl the query's residue over each of them, one character each ('-'
	// for a deleted one), followed by any inserted residues: splitGroup relies on that, to cut it at a cleavage
	// site (groupWindow builds it)
	Group *Variant
}

// VariantBuffers holds the Variant slices of queries that have been written, for later queries to fill (see
// pipeline.Buffers).
type VariantBuffers struct{ pipeline.Buffers[Variant] }

// NewVariantBuffers returns a VariantBuffers that holds up to n slices: as many as can be on their way to
// being written at once.
func NewVariantBuffers(n int) VariantBuffers { return VariantBuffers{pipeline.NewBuffers[Variant](n)} }

// Writing returns a function that passes a query's changes to write and then hands their slice back.
func (b VariantBuffers) Writing(write func(AnnoStructs) error) func(AnnoStructs) error {
	return func(AS AnnoStructs) error {
		err := write(AS)
		b.Put(AS.Vs)
		return err
	}
}

// AnnoStructs is for passing groups of Variant structs around with an index which is used to retain input
// order in the output
type AnnoStructs struct {
	Queryname string
	Vs        []Variant
	Idx       int
}

// Variants annotates the mutations in each record of a multiple sequence alignment in fasta format,
// relative to a reference sequence: the record refID in the alignment, else the one record of refIn (if
// not nil), else the sequence in the annotation. annoSuffix is the annotation's format, "gb" or "gff", or
// "" for no annotation, when only nucleotide changes, deletions and insertions are reported (and a
// reference must be given); proteins says how amino acid changes are reported under the annotation's proteins. A record that can't be processed (an invalid character, or a different
// width from the reference) is reported on stderr and skipped, unless strict, when it stops the run with
// an error.
// threads is the number of goroutines that process records (fewer than 1 means 1).
func Variants(msaIn io.Reader, stdin bool, refID string, refIn io.Reader, annoIn io.Reader, annoSuffix string, proteins ProteinOptions, out io.Writer, sep byte, start int, end int, kinds Kinds, aggregate bool, threshold float64, appendNuc, groupAA bool, threads int, strict bool) error {

	var (
		ref fasta.EncodedRecord
		err error
	)

	// Find the reference: in an alignment that can be read again, by scanning through it and then moving back
	// to its start
	rewind, canRewind := msaIn.(io.Seeker)
	canRewind = canRewind && !stdin
	if refID != "" && canRewind {
		ref, err = findReference(msaIn, refID)
		if err != nil {
			return err
		}
		_, err = rewind.Seek(0, io.SeekStart)
		if err != nil {
			return err
		}
	}

	next := fasta.NewRecordSource(msaIn)

	// from stdin or a pipe, the reference must be the first record; it is read here, and handed on again as
	// the first record of the alignment
	if refID != "" && !canRewind {
		first, err := next()
		if err != nil {
			return err
		}
		if first.ID != refID {
			return errors.New("--reference-id is not the first record in --query")
		}
		ref, err = first.Encode()
		if err != nil {
			return err
		}
		rest := next
		handedOn := false
		next = func() (fasta.Record, error) {
			if !handedOn {
				handedOn = true
				return first, nil
			}
			return rest()
		}
	}

	// or from its own file
	if refID == "" && refIn != nil {
		refs, err := fasta.LoadEncodeAlignment(refIn, false, false, false)
		if err != nil {
			return err
		}
		if len(refs) != 1 {
			return errors.New("--reference must have one record (it has " + strconv.Itoa(len(refs)) + ")")
		}
		ref = refs[0]
	}
	var (
		cdsregions []Region
		intregions []int
		refToMSA   []int
	)
	if annoSuffix == "" {
		if len(ref.Seq) == 0 {
			return errors.New("no reference sequence: give --reference, --reference-id or an annotation that contains the reference sequence")
		}
	} else {
		ref, cdsregions, intregions, err = LoadAnnotation(annoIn, annoSuffix, ref, proteins)
		if err != nil {
			return err
		}
		// the offsets accounting for insertions relative to the reference
		refToMSA, _ = GetMSAOffsets(ref.Seq)
	}
	// an insertion is a gap column in the reference: with none (as in toMultiAlign's output), --type ins can
	// report nothing
	if kinds != AllKinds && kinds&KindIns != 0 && bytes.IndexByte(ref.Seq, 244) < 0 {
		io.WriteString(gfio.Stderr, "warning: --type includes ins, but the reference has no gap columns in the alignment, so there are no insertions to report (gofasta sam toMultiAlign leaves them out)\n")
	}

	refBases := ungappedBases(ref.Seq) // shared by the workers, for the bases of deletions
	bufs := NewVariantBuffers(pipeline.MaxInFlight(threads))
	seqBufs := pipeline.NewBuffers[byte](threads) // for the encoded queries, which are used only in work
	work := func(raw fasta.Record) (AnnoStructs, error) {
		record, err := raw.EncodeOver(seqBufs.Get())
		if err != nil {
			return AnnoStructs{}, pipeline.Named(raw.ID, err)
		}
		// nothing found from the encoded query refers to it, so its array is handed back for the next one
		defer seqBufs.Put(record.Seq)
		if len(record.Seq) != len(ref.Seq) {
			return AnnoStructs{}, pipeline.Named(raw.ID, errors.New("not the same width as the reference"))
		}
		if annoSuffix == "" {
			return AnnoStructs{Queryname: record.ID, Vs: getVariantsNoAnnotation(bufs.Get(), ref.Seq, record.Seq, refBases), Idx: record.Idx}, nil
		}
		AS, err := GetVariantsPair(bufs.Get(), ref.Seq, record.Seq, refBases, record.ID, record.Idx, cdsregions, intregions, refToMSA)
		return AS, pipeline.Named(raw.ID, err)
	}

	var write func(AnnoStructs) error
	var agg *Aggregator
	if aggregate {
		agg, err = NewAggregator(out, sep, start, end, kinds, appendNuc, groupAA, refID)
		if err != nil {
			return err
		}
		write = agg.Add
	} else {
		lw, err := NewLineWriter(out, sep, start, end, kinds, appendNuc, groupAA, refID)
		if err != nil {
			return err
		}
		write = lw.Write
	}

	h := pipeline.NewHandler(strict, gfio.Stderr, pipeline.Noun{One: "record", Many: "records"}, bufs.Writing(write))
	if err := pipeline.Run(context.Background(), threads, next, work, h.Sink); err != nil {
		return err
	}
	if err := h.Finish(); err != nil {
		return err
	}
	if aggregate {
		return agg.Write(threshold)
	}
	return nil
}

// LoadAnnotation reads an annotation in format "gb" (GenBank) or "gff" (GFF3) and returns the reference
// sequence and the annotation's CDS and intergenic regions, with its proteins as opts says. The reference is ref, unless ref has no
// sequence, when it is the annotation's own sequence (with a note on stderr). Without its gaps, the
// reference must be as long as the annotation's sequence and as its ##sequence-region, where the
// annotation has them (an annotation without a sequence needs ref).
func LoadAnnotation(annoIn io.Reader, format string, ref fasta.EncodedRecord, opts ProteinOptions) (fasta.EncodedRecord, []Region, []int, error) {
	fail := func(err error) (fasta.EncodedRecord, []Region, []int, error) {
		return fasta.EncodedRecord{}, nil, nil, err
	}
	explicitRef := len(ref.Seq) > 0
	switch format {
	case "gb":
		gb, err := genbank.ReadGenBank(annoIn)
		if err != nil {
			return fail(err)
		}
		if !explicitRef {
			if ref, err = annotationReference(string(gb.ORIGIN), "genbank"); err != nil {
				return fail(err)
			}
		}
		// (a file without a sequence, no ORIGIN, is checked only against the CDSs, as a GFF3 file without one)
		refLenDegapped := len(ref.Decode().Degap().Seq)
		if len(gb.ORIGIN) > 0 && refLenDegapped != len(gb.ORIGIN) {
			return fail(errors.New("the degapped reference sequence (" + ref.ID + ", " + strconv.Itoa(refLenDegapped) + " bases) is not the same length as the genbank annotation's sequence (" + strconv.Itoa(len(gb.ORIGIN)) + " bases)"))
		}
		cdsregions, intregions, err := RegionsFromGenbank(gb, refLenDegapped, opts)
		if err != nil {
			return fail(err)
		}
		return ref, cdsregions, intregions, nil

	case "gff":
		gff, err := gff.ReadGFF(annoIn)
		if err != nil {
			return fail(err)
		}
		var annoSeq *string // the gff's own sequence, if it has exactly one
		if len(gff.FASTA) == 1 {
			for _, v := range gff.FASTA {
				annoSeq = &v.Seq
			}
		}
		if !explicitRef {
			if len(gff.FASTA) > 1 {
				return fail(errors.New("more than one sequence in gff ##FASTA section"))
			}
			if annoSeq == nil {
				return fail(errors.New("couldn't find a reference sequence in the gff, and none was given"))
			}
			if ref, err = annotationReference(*annoSeq, "gff"); err != nil {
				return fail(err)
			}
		}
		refSeqDegapped := ref.Decode().Degap().Seq
		if explicitRef && annoSeq != nil && len(refSeqDegapped) != len(*annoSeq) {
			return fail(errors.New("the degapped reference sequence (" + ref.ID + ", " + strconv.Itoa(len(refSeqDegapped)) + " bases) is not the same length as the gff annotation's sequence (" + strconv.Itoa(len(*annoSeq)) + " bases)"))
		}
		if len(gff.SequenceRegions) > 1 {
			return fail(errors.New("more than one sequence-region in gff header"))
		}
		for _, region := range gff.SequenceRegions {
			if len(refSeqDegapped) != region.End {
				return fail(errors.New("the degapped reference sequence (" + ref.ID + ") is not the same length as the gff annotation"))
			}
		}
		cdsregions, intregions, err := RegionsFromGFF(gff, refSeqDegapped, opts)
		if err != nil {
			return fail(err)
		}
		return ref, cdsregions, intregions, nil
	}
	return fail(errors.New("couldn't tell if --annotation was a .gb or a .gff file"))
}

// annotationReference is the reference sequence taken from the annotation (of the format named, for
// errors), encoded, with a note on stderr
func annotationReference(seq, format string) (fasta.EncodedRecord, error) {
	ref, err := fasta.Record{ID: "annotation_fasta", Seq: seq}.Encode()
	if err != nil {
		return ref, errors.New("the " + format + " annotation's sequence: " + err.Error())
	}
	io.WriteString(gfio.Stderr, "info: using --annotation fasta as reference\n")
	return ref, nil
}

// findReference gets the reference sequence from the msa if it is in there. Only the reference itself
// is checked: the other records are checked when they are processed.
func findReference(msaIn io.Reader, referenceID string) (fasta.EncodedRecord, error) {
	next := fasta.NewRecordSource(msaIn)
	for {
		record, err := next()
		if err == io.EOF || errors.Is(err, fasta.ErrEmptyFasta) {
			return fasta.EncodedRecord{}, errors.New("Couldn't find --reference-id (" + referenceID + ") in --query")
		}
		if err != nil {
			return fasta.EncodedRecord{}, err
		}
		if record.ID == referenceID {
			return record.Encode()
		}
	}
}

// RegionsFromGFF returns the CDSs of a GFF3 annotation, sorted by start (a CDS with no name and no peptides is
// unreported: see Region.unreported), and the positions of the reference (refSeqDegapped) that no CDS covers. CDS rows are CDSs; rows that share an ID are
// one CDS. Peptide rows (mature_protein_region_of_CDS, signal_peptide_region_of_CDS, propeptide_region_of_CDS)
// are reported as the options say (see ProteinOptions); one that lies in no CDS is skipped with a warning. A
// pseudogene's rows (pseudo=true) are left out, and a CDS that is not a whole number of codons is skipped with
// a warning.
func RegionsFromGFF(anno gff.GFF, refSeqDegapped string, opts ProteinOptions) ([]Region, []int, error) {
	if err := gffOneSequence(anno); err != nil {
		return nil, nil, err
	}
	cdsGroups := gffGroups(anno, func(t string) bool { return t == "CDS" })
	pepGroups := gffGroups(anno, func(t string) bool { return slices.Contains(gffPeptideTypes, t) })

	circular := gffIsCircular(anno)
	tempcds := make([]Region, 0)
	for _, fs := range cdsGroups {
		r, err := CDSRegionfromGFF(fs, refSeqDegapped, circular)
		if errors.Is(err, errNotWholeCodons) {
			skipCDS(err)
			continue
		}
		if err != nil {
			return nil, nil, err
		}
		tempcds = append(tempcds, r)
	}
	peps, err := gffPeptides(pepGroups, refSeqDegapped, circular, opts.Names)
	if err != nil {
		return nil, nil, err
	}
	cds := tempcds
	finishRegions(cds, peps, opts)

	// the positions that are not coding: those that no CDS covers, named or not
	inter := codes(cds, len(refSeqDegapped))

	// sort by start position
	sort.SliceStable(cds, func(j, k int) bool {
		return cds[j].Start < cds[k].Start
	})
	shareCodons(cds)

	return cds, inter, nil
}

// gffOneSequence checks that the rows gofasta reads (CDSs and peptides) are all on one sequence (seqid), and,
// if the annotation has one ##sequence-region, on that one: they are all placed on the one reference, so rows
// of another sequence (a merged or hand-written file) would be annotated in the wrong place.
func gffOneSequence(anno gff.GFF) error {
	seqid := ""
	for _, f := range anno.Features {
		if f.Type != "CDS" && !slices.Contains(gffPeptideTypes, f.Type) {
			continue
		}
		if seqid == "" {
			seqid = f.Seqid
		} else if f.Seqid != seqid {
			return errors.New("the gff's CDS and peptide rows are on more than one sequence (" + strconv.Quote(seqid) + " and " + strconv.Quote(f.Seqid) + "): gofasta annotates one reference")
		}
	}
	if len(anno.SequenceRegions) == 1 && seqid != "" {
		for _, region := range anno.SequenceRegions {
			if region.Seqid != seqid {
				return errors.New("the gff's CDS and peptide rows are on sequence " + strconv.Quote(seqid) + ", but its ##sequence-region is " + strconv.Quote(region.Seqid))
			}
		}
	}
	return nil
}

// gffGroups returns the rows of a GFF3 annotation whose type is one that keep says to keep, grouped: rows
// that share an ID are one group, a row without an ID is a group by itself; groups are in order of their
// first row, so that CDSs with the same start are reported in file order. A pseudogene's rows (pseudo=true,
// as NCBI's GFF3 marks them) are left out: changes there are reported as if they were not annotated, as for
// a GenBank /pseudo CDS.
func gffGroups(anno gff.GFF, keep func(string) bool) [][]gff.Feature {
	groups := make([][]gff.Feature, 0)
	groupOfID := make(map[string]int)
	for _, f := range anno.Features {
		if !keep(f.Type) {
			continue
		}
		if v := f.Attributes["pseudo"]; len(v) > 0 && strings.EqualFold(v[0], "true") {
			continue
		}
		id := f.Attributes["ID"]
		if len(id) == 0 {
			groups = append(groups, []gff.Feature{f})
			continue
		}
		if g, ok := groupOfID[id[0]]; ok {
			groups[g] = append(groups[g], f)
			continue
		}
		groupOfID[id[0]] = len(groups)
		groups = append(groups, []gff.Feature{f})
	}
	return groups
}

// CDSRegionfromGFF makes the Region of the CDS whose rows are fs. On a circular sequence (circular), a row
// that crosses the origin ends past the sequence's end (GFF3: its end plus the sequence's length), and its
// positions after the last base continue from the first.
func CDSRegionfromGFF(fs []gff.Feature, refSeqDegapped string, circular bool) (Region, error) {
	r := Region{}
	r.Name = gffFeatureName(fs[0])
	r.ID = gffFeatureID(fs[0])
	if v := fs[0].Attributes["product"]; len(v) > 0 {
		r.Product = v[0]
	}
	label := gffCDSLabel(fs)
	r.label = label
	// the genetic code (NCBI's GFF3 gives transl_table on each CDS row, as GenBank's /transl_table), or the
	// standard one
	if v := fs[0].Attributes["transl_table"]; len(v) > 0 {
		table, err := strconv.Atoi(v[0])
		code, ok := alphabet.GeneticCode(table)
		if err != nil || !ok {
			io.WriteString(gfio.Stderr, "warning: "+label+": unknown transl_table "+strconv.Quote(v[0])+", translated with the standard code\n")
		} else {
			r.Code = code
		}
	}
	pos, strand, err := gffPositions(fs, label, len(refSeqDegapped), circular)
	if err != nil {
		return r, err
	}
	r.Strand = strand
	// the rows in coordinate order, as gffPositions reads them (round the circle for a CDS across the origin)
	fs = slices.Clone(fs)
	slices.SortStableFunc(fs, func(a, b gff.Feature) int { return cmp.Compare(a.Start, b.Start) })
	lowestStart := fs[0].Start
	if circular {
		fs = acrossTheOrigin(fs, len(refSeqDegapped))
	}
	// the phase of the 5' segment (the first on the plus strand, the last on the minus strand); the phases of
	// the other segments are not used
	phase := fs[0].Phase
	if strand == -1 {
		phase = fs[len(fs)-1].Phase
	}

	// partial ends (NCBI's GFF3: start_range on the row with the lowest start, end_range on the one with the
	// highest end; for a CDS across the origin, the first and last rows round the circle): the 5' and 3' ends
	// depend on the strand
	highest := 0
	for _, f := range fs {
		highest = max(highest, f.End)
	}
	if fs[0].Start != lowestStart {
		highest = fs[len(fs)-1].End
	}
	low, high := false, false
	for _, f := range fs {
		low = low || (f.Start == fs[0].Start && len(f.Attributes["start_range"]) > 0)
		high = high || (f.End == highest && len(f.Attributes["end_range"]) > 0)
	}
	partial3 := high
	r.Partial5 = low
	if r.Strand == -1 {
		partial3, r.Partial5 = low, high
	}
	r.Positions, err = codingPositions(pos, phase, partial3)
	if err != nil {
		return r, fmt.Errorf("%s: %w", label, err)
	}
	r.Start = slices.Min(r.Positions)
	r.Stop = slices.Max(r.Positions)
	feat := make([]byte, len(r.Positions))
	for i, p := range r.Positions {
		feat[i] = refSeqDegapped[p-1]
	}
	refSeqFeat := strings.ToUpper(string(feat))
	if r.Strand == -1 {
		refSeqFeat = alphabet.Complement(refSeqFeat)
	}
	// a codon that cannot be translated (an ambiguity code or N in the reference) is X, as in a GenBank
	// /translation: no amino acid change is reported from it
	r.Translation, err = r.Code.Translate(refSeqFeat, false)
	if err != nil {
		return r, fmt.Errorf("%s: %w", label, err)
	}

	return r, nil
}

// gffPositions returns the positions of a feature in the rows fs (one or several), 5' to 3', and its strand (1
// or -1); label names it in errors. On a circular sequence (circular), a row that crosses the origin ends past
// the sequence's end (GFF3: its end plus the sequence's length, n), and its positions after the last base
// continue from the first.
func gffPositions(fs []gff.Feature, label string, n int, circular bool) ([]int, int, error) {
	maxEnd := n
	if circular {
		maxEnd = 2 * n
	}
	// every feature must lie within the reference (start on it, end at most once round a circular one)
	for _, f := range fs {
		if f.Start < 1 || f.End < f.Start || f.Start > n || f.End > maxEnd {
			return nil, 0, errors.New(label + ": not within the reference sequence (length " + strconv.Itoa(n) + ")")
		}
	}
	wrap := func(i int) int { return (i-1)%n + 1 }
	// the segments in coordinate order, whatever their order in the file (NCBI writes a minus-strand CDS's
	// 5' segment first); then the positions in 5' to 3' order
	fs = slices.Clone(fs)
	slices.SortStableFunc(fs, func(a, b gff.Feature) int { return cmp.Compare(a.Start, b.Start) })
	if circular {
		fs = acrossTheOrigin(fs, n)
	}
	pos := make([]int, 0)
	switch fs[0].Strand {
	case "+":
		for _, f := range fs {
			if f.Strand != "+" {
				return nil, 0, errors.New(label + ": its rows are on different strands")
			}
			for i := f.Start; i <= f.End; i++ {
				pos = append(pos, wrap(i))
			}
		}
		return pos, 1, nil
	case "-":
		for j := len(fs) - 1; j >= 0; j-- {
			f := fs[j]
			if f.Strand != "-" {
				return nil, 0, errors.New(label + ": its rows are on different strands")
			}
			for i := f.End; i >= f.Start; i-- {
				pos = append(pos, wrap(i))
			}
		}
		return pos, -1, nil
	}
	return nil, 0, errors.New(label + ": its strand must be + or -, got \"" + fs[0].Strand + "\"")
}

// acrossTheOrigin puts the rows of a CDS on a circular sequence of length n, sorted by start, in their order
// round the circle: a CDS written as rows that run to the sequence's end and on from its start (such as
// 25..30 then 1..6 on a 30-base sequence, which NCBI writes as one row, 25..36) starts at the row after the
// largest gap between consecutive rows, so the rows from there come first. Any other CDS is returned as it is.
func acrossTheOrigin(fs []gff.Feature, n int) []gff.Feature {
	if len(fs) < 2 || fs[0].Start != 1 {
		return fs
	}
	reachesEnd := false
	for _, f := range fs {
		reachesEnd = reachesEnd || f.End == n
	}
	if !reachesEnd {
		return fs
	}
	gap, after := 0, -1
	reached := fs[0].End // the furthest end so far, as rows may overlap
	for i := 1; i < len(fs); i++ {
		if g := fs[i].Start - reached; g > gap {
			gap, after = g, i
		}
		reached = max(reached, fs[i].End)
	}
	if after < 0 {
		return fs // the rows leave no gap: they cover the whole sequence
	}
	return append(slices.Clone(fs[after:]), fs[:after]...)
}

// gffIsCircular reports whether the annotation's sequence is circular: a feature (NCBI: its region) has
// Is_circular=true
func gffIsCircular(anno gff.GFF) bool {
	for _, f := range anno.Features {
		if v := f.Attributes["Is_circular"]; len(v) > 0 && strings.EqualFold(v[0], "true") {
			return true
		}
	}
	return false
}

// gffCDSLabel names a CDS (its rows) in messages: gff CDS, its name (gffFeatureName, or else its ID), and
// the coordinates of its rows in file order, e.g. gff CDS "g1" at 12..21,33..40
func gffCDSLabel(fs []gff.Feature) string {
	label := "gff CDS"
	if name := gffFeatureName(fs[0]); name != "" {
		label += " " + strconv.Quote(name)
	} else if v := fs[0].Attributes["ID"]; len(v) > 0 {
		label += " " + strconv.Quote(v[0])
	}
	spans := make([]string, len(fs))
	for i, f := range fs {
		spans[i] = strconv.Itoa(f.Start) + ".." + strconv.Itoa(f.End)
	}
	return label + " at " + strings.Join(spans, ",")
}

// errNotWholeCodons is the error for a CDS whose length, after its GFF phase or GenBank codon_start of 1,
// is not a whole number of codons (RNA editing written as a plain range, or a malformed annotation). Such
// a CDS is skipped, with a note on stderr: changes in it are reported as if it were not annotated.
var errNotWholeCodons = errors.New("not a whole number of codons")

// skipCDS writes the note for a CDS that is skipped (err names it) to stderr
func skipCDS(err error) {
	io.WriteString(gfio.Stderr, "warning: skipping "+err.Error()+"\n")
}

// codingPositions returns the positions of a CDS's complete codons, given all its positions in 5' to 3'
// order and the number of bases before its first complete codon (its GFF phase, or GenBank codon_start
// minus 1). With an offset, or if the CDS is marked partial at its 3' end (partial3), a partial codon at
// its 3' end is left out; otherwise its length must be a whole number of codons (errNotWholeCodons).
func codingPositions(pos []int, offset int, partial3 bool) ([]int, error) {
	if len(pos)-offset < 3 {
		return nil, errors.New("CDS of " + strconv.Itoa(len(pos)) + " bases has no complete codon after its first " + strconv.Itoa(offset))
	}
	coding := pos[offset:]
	if offset > 0 || partial3 {
		coding = coding[:len(coding)-len(coding)%3]
	} else if len(coding)%3 != 0 {
		return nil, fmt.Errorf("its %d bases are %w", len(coding), errNotWholeCodons)
	}
	return coding, nil
}

// gffFeatureName is the name used to report a CDS, as for GenBank (genbankCDSName): a CDS row's gene, or else
// its locus_tag, or else its Name (in NCBI's GFF3, the protein accession), or else its protein_id (as in
// Ensembl's GFF3, whose CDS rows have only ID, Parent and protein_id); a mature_protein_region_of_CDS row's
// Name. It is "" if there is none of them: such a CDS's amino acid changes are not reported. Only the first
// row of a CDS in several rows is consulted.
func gffFeatureName(f gff.Feature) string {
	tags := []string{"Name"}
	if f.Type == "CDS" {
		tags = []string{"gene", "locus_tag", "Name", "protein_id"}
	}
	for _, tag := range tags {
		if v := f.Attributes[tag]; len(v) > 0 && v[0] != "" {
			return v[0]
		}
	}
	return ""
}

// gffFeatureID is a CDS's unique identifier (Region.ID): its protein_id, or else its Name (in NCBI's GFF3,
// the protein accession), or "" if it has neither
func gffFeatureID(f gff.Feature) string {
	for _, tag := range []string{"protein_id", "Name"} {
		if v := f.Attributes[tag]; len(v) > 0 && v[0] != "" {
			return v[0]
		}
	}
	return ""
}

// RegionsFromGenbank returns the CDSs of a GenBank record, in file order, and the positions of the reference
// (refLength bases long) that no CDS covers. Its peptides (mat_peptide, sig_peptide, proprotein) are reported
// as the options say (see ProteinOptions); one that lies in no CDS is skipped with a warning. A pseudogene's
// CDS (/pseudo or /pseudogene) is left out, a CDS that is not a whole number of codons is skipped with a
// warning, and one outside the reference is an error.
func RegionsFromGenbank(gb genbank.Genbank, refLength int, opts ProteinOptions) ([]Region, []int, error) {

	if refLength < 0 {
		return nil, nil, errors.New("negative reference length")
	}

	cds := make([]Region, 0)
	for _, f := range gb.FEATURES {
		// a CDS marked as a pseudogene (/pseudo or /pseudogene) is not protein-coding: it has no
		// /translation, and changes in it are reported as if it were not annotated
		if f.Feature == "CDS" && !f.HasAttribute("pseudo") && !f.HasAttribute("pseudogene") {
			REGION, err := CDSRegionfromGenbank(f)
			if errors.Is(err, errNotWholeCodons) {
				skipCDS(err)
				continue
			}
			if err != nil {
				return nil, nil, err
			}
			// every position must lie within the reference
			if len(REGION.Positions) > 0 && (slices.Min(REGION.Positions) < 1 || slices.Max(REGION.Positions) > refLength) {
				return nil, nil, errors.New(genbankCDSLabel(f) + ": not within the reference sequence (length " + strconv.Itoa(refLength) + ")")
			}
			cds = append(cds, REGION)
		}
	}

	peps, err := genbankPeptides(gb, refLength, opts.Names)
	if err != nil {
		return nil, nil, err
	}
	finishRegions(cds, peps, opts)
	shareCodons(cds)

	// Get a slice of the intergenic regions
	inter := codes(cds, refLength)

	return cds, inter, nil
}

// CDSRegionfromGenbank makes the Region of a GenBank CDS feature: its name (/gene, else /locus_tag, else
// /protein_id), its /translation with the stop added, its coding positions from its location and /codon_start,
// and its genetic code and start codons from /transl_table.
func CDSRegionfromGenbank(f genbank.GenbankFeature) (Region, error) {

	label := genbankCDSLabel(f)
	name := genbankCDSName(f)
	if name == "" {
		return Region{}, errors.New(label + ": no /gene, /locus_tag or /protein_id qualifier")
	}
	for _, q := range []string{"codon_start", "translation"} {
		if !f.HasAttribute(q) {
			return Region{}, errors.New(label + ": no /" + q + " qualifier")
		}
	}

	r := Region{
		Name:        name,
		ID:          f.Value("protein_id"),
		Product:     f.Value("product"),
		Translation: f.Value("translation") + "*",
	}

	temp, err := f.Location.GetPositions()
	if err != nil {
		return Region{}, fmt.Errorf("%s: %w", label, err)
	}
	codon_start, err := strconv.Atoi(f.Value("codon_start"))
	if err != nil || codon_start < 1 || codon_start > 3 || codon_start > len(temp) {
		return Region{}, errors.New(label + ": invalid /codon_start " + strconv.Quote(f.Value("codon_start")))
	}
	partial5, partial3, err := f.Location.Partial()
	if err != nil {
		return Region{}, fmt.Errorf("%s: %w", label, err)
	}
	r.Partial5 = partial5
	r.Positions, err = codingPositions(temp, codon_start-1, partial3)
	if err != nil {
		return Region{}, fmt.Errorf("%s: %w", label, err)
	}
	if len(r.Translation) < len(r.Positions)/3 {
		return Region{}, errors.New(label + ": its /translation is shorter than the CDS")
	}
	// the start codons of the CDS's genetic code (getAAsPair reads them as M where the reference's own
	// first codon is not ATG, as in its /translation, so a kept GTG start in a bacterial CDS is no change);
	// a genetic code that is not known gets none
	table := 1
	if f.HasAttribute("transl_table") {
		var ok bool
		table, err = strconv.Atoi(f.Value("transl_table"))
		if r.Code, ok = alphabet.GeneticCode(table); err != nil || !ok {
			io.WriteString(gfio.Stderr, "warning: "+label+": unknown /transl_table "+strconv.Quote(f.Value("transl_table"))+", translated with the standard code\n")
			table = 0
		}
	}
	if codon_start == 1 && r.Translation[0] == 'M' && !partial5 {
		r.StartCodons = startCodons[table]
	}

	r.Start = slices.Min(r.Positions)
	r.Stop = slices.Max(r.Positions)

	reverse, err := f.Location.IsReverse()
	if err != nil {
		return Region{}, fmt.Errorf("%s: %w", label, err)
	}
	r.Strand = 1
	if reverse {
		r.Strand = -1
	}

	return r, nil
}

// genbankCDSLabel names a CDS in messages: genbank CDS, its name (genbankCDSName, if it has one) and its
// location, e.g. genbank CDS "V/P" at 1979..3153
func genbankCDSLabel(f genbank.GenbankFeature) string {
	label := "genbank CDS"
	if name := genbankCDSName(f); name != "" {
		label += " " + strconv.Quote(name)
	}
	return label + " at " + strings.TrimSpace(f.Location.String())
}

// genbankCDSName is the name a CDS is reported under: its /gene, or else its /locus_tag, or else its
// /protein_id (the first with a non-empty value), or "" if it has none of them
func genbankCDSName(f genbank.GenbankFeature) string {
	for _, q := range []string{"gene", "locus_tag", "protein_id"} {
		if v := f.Value(q); v != "" {
			return v
		}
	}
	return ""
}

// nameApart gives proteins (CDSs, and peptides at the lowest level) that share a name but start at different
// positions (or on different strands) their unique identifiers (their protein IDs) as their names, so that their
// changes, numbered from different first codons, can be told apart; it says so on stderr. Proteins that share a
// name and a first codon number their residues alike and keep the name. If the proteins of a name don't all have
// different identifiers, they keep the name, with a warning.
func nameApart(items []nameItem) {
	type first struct{ pos, strand int }
	starts := make(map[string][]first)
	order := make([]string, 0)
	for _, it := range items {
		f := first{it.first, it.strand}
		if _, ok := starts[*it.name]; !ok {
			order = append(order, *it.name)
		}
		if !slices.Contains(starts[*it.name], f) {
			starts[*it.name] = append(starts[*it.name], f)
		}
	}
	for _, name := range order {
		if len(starts[name]) < 2 {
			continue
		}
		ids := make([]string, 0)
		for _, it := range items {
			if *it.name == name {
				ids = append(ids, it.id)
			}
		}
		if slices.Contains(ids, "") || len(slices.Compact(slices.Sorted(slices.Values(ids)))) < len(ids) {
			io.WriteString(gfio.Stderr, "warning: proteins named "+strconv.Quote(name)+" start at different positions, but have no unique protein IDs to tell them apart: their changes are all reported under "+strconv.Quote(name)+"\n")
			continue
		}
		for _, it := range items {
			if *it.name == name {
				*it.name = it.id
			}
		}
		io.WriteString(gfio.Stderr, "info: proteins named "+strconv.Quote(name)+" start at different positions, so their changes are reported under their protein IDs: "+strings.Join(ids, ", ")+"\n")
	}
}

// codes returns the 1-based positions of a reference refLength bases long that none of the CDSs proteincoding
// covers: the positions whose changes are reported as nuc:
func codes(proteincoding []Region, refLength int) []int {

	// true/false this site codes for a protein:
	codes := make([]bool, refLength) // initialises as falses
	for _, feature := range proteincoding {
		for _, pos := range feature.Positions {
			codes[pos-1] = true
		}
	}
	// then iterate over the genome and retain 1-based positions of sites that don't code for a protein
	intergenicregions := make([]int, 0)
	for i, b := range codes {
		if !b {
			intergenicregions = append(intergenicregions, i+1)
		}
	}

	return intergenicregions
}

// indelInSpan reports whether one of the indels (from getIndelsPair) touches start..stop: a deletion
// with a deleted base there, or an insertion after a base there. getIndelAAsPair can only find
// something in a CDS for which this is true, so it is skipped for the others.
func indelInSpan(indels []Variant, start, stop int) bool {
	for _, v := range indels {
		switch v.Kind {
		case KindDel:
			if v.Position <= stop && v.Position+v.Length-1 >= start {
				return true
			}
		case KindIns:
			if v.Position >= start && v.Position <= stop {
				return true
			}
		}
	}
	return false
}

// Kinds is a set of the kinds of mutation (aa, del, ins, nuc); a Variant's Kind has one of them
type Kinds uint8

// The kinds of mutation, and all of them. They are in the alphabetical order of their names, so that
// sorting by Kind sorts by name.
const (
	KindAA Kinds = 1 << iota
	KindDel
	KindIns
	KindNuc
	AllKinds = KindAA | KindDel | KindIns | KindNuc
)

// kindNames are the names of the kinds of mutation, as --type takes them and as the output writes them
var kindNames = map[string]Kinds{"aa": KindAA, "nuc": KindNuc, "ins": KindIns, "del": KindDel}

// ParseKinds is the set of kinds named (each "aa", "nuc", "ins" or "del", with any spaces around it), or
// AllKinds if none are; any other name, or an empty one, is an error
func ParseKinds(names []string) (Kinds, error) {
	if len(names) == 0 {
		return AllKinds, nil
	}
	var k Kinds
	for _, n := range names {
		n = strings.TrimSpace(n)
		if n == "" {
			return 0, errors.New("--type has an empty value (a stray comma?)")
		}
		kind, ok := kindNames[n]
		if !ok {
			return 0, errors.New("--type must be aa, nuc, ins or del (or several of them), got " + strconv.Quote(n))
		}
		k |= kind
	}
	return k, nil
}

// has reports whether the set includes kind
func (k Kinds) has(kind Kinds) bool { return k&kind != 0 }

// outsideRange reports whether a variant has no reference base in start..end: the bases of its codon for
// an amino acid change, the deleted bases for a deletion, and its position otherwise (for an insertion,
// the base it follows). A bound that is not > 0 is not applied, so either bound can be used on its own.
func outsideRange(v *Variant, start, end int) bool {
	out := func(pos int) bool { return (start > 0 && pos < start) || (end > 0 && pos > end) }
	switch v.Kind {
	case KindAA:
		return out(v.Codon[0]) && out(v.Codon[1]) && out(v.Codon[2])
	case KindDel:
		return (start > 0 && v.Position+v.Length-1 < start) || (end > 0 && v.Position > end)
	}
	return out(v.Position)
}

// GetMSAOffsets returns two arrays which contain coordinate shifting information that can be used to
// convert reference to msa coordinates, and vice versa: refToMSA, the number of columns to add to each
// (0-based) reference position, and MSAToRef, the number to subtract from each column (0 for a column
// that is a gap in the reference)
func GetMSAOffsets(refseq []byte) ([]int, []int) {
	refToMSA := make([]int, 0, len(refseq))
	MSAToRef := make([]int, len(refseq))
	gaps := 0
	for i, nuc := range refseq {
		if nuc == 244 { // 244 is a gap ('-')
			gaps++
			continue
		}
		refToMSA = append(refToMSA, gaps)
		MSAToRef[i] = gaps
	}
	return refToMSA, MSAToRef
}

// zeroOffsets is a slice of zeros shared by RefToMSAOffsets
var zeroOffsets atomic.Pointer[[]int]

// RefToMSAOffsets returns GetMSAOffsets's first result, refToMSA, without the second. If refseq has no
// gaps every offset is 0, and the slice returned is shared: callers must not change it.
func RefToMSAOffsets(refseq []byte) []int {
	if bytes.IndexByte(refseq, 244) >= 0 {
		refToMSA, _ := GetMSAOffsets(refseq)
		return refToMSA
	}
	n := len(refseq)
	if z := zeroOffsets.Load(); z != nil && len(*z) >= n {
		return (*z)[:n:n]
	}
	z := make([]int, n)
	zeroOffsets.Store(&z)
	return z
}

// GetVariantsPair finds the changes in query relative to ref (an aligned pair, encoded, with offsetRefCoord
// from reference positions to alignment columns, and refBases the reference's bases, as ungappedBases gives
// them): amino acid changes in cdsregions, nucleotide changes at the positions intregions, and indels,
// sorted by position and then type. They are written over dst (nil for a new slice), whose Variants must
// no longer be in use.
func GetVariantsPair(dst []Variant, ref, query []byte, refBases, queryID string, idx int, cdsregions []Region, intregions []int, offsetRefCoord []int) (AnnoStructs, error) {
	if dst == nil {
		dst = make([]Variant, 0)
	}

	// one slice for every change, in the order the stable sort below starts from: the indels, the nucleotide
	// changes outside CDSs, then each CDS's in turn (never nil, even with no variants)
	variants := getIndelsPair(dst[:0], ref, query, refBases)
	indels := variants[:len(variants):len(variants)]
	variants = getNucsPair(variants, ref, query, intregions, offsetRefCoord)
	// the codons that several CDSs read identically are worked out once, by their owner (see shareCodons)
	var share codonShare
	inSharingOrder(cdsregions, func(r *Region) {
		from := len(variants)
		var handled map[int]bool
		if indelInSpan(indels, r.Start, r.Stop) {
			variants, handled = getIndelAAsPair(variants, ref, query, *r, offsetRefCoord)
		}
		r.noteSkipped(handled, &share)
		variants = getAAsPair(variants, ref, query, *r, offsetRefCoord, handled, &share)
		variants = r.useShared(variants, handled, &share)
		// under the CDS's proteins, at the lowest level
		variants = r.remap(variants, from)
	})

	slices.SortStableFunc(variants, func(a, b Variant) int {
		if c := cmp.Compare(a.Position, b.Position); c != 0 {
			return c
		}
		return cmp.Compare(a.Kind, b.Kind)
	})

	return AnnoStructs{Queryname: queryID, Vs: dropRepeats(variants), Idx: idx}, nil
}

// dropRepeats removes the changes that repeat an earlier one at the same position, keeping the rest in
// order: the same change from a base that a join reads twice, or from two CDSs with the same name and first
// codon. Changes are compared by value, their groups (Variant.Group) included.
func dropRepeats(vs []Variant) []Variant {
	out := vs[:0]
	run := 0 // the start, in out, of the changes at the current position
	for _, v := range vs {
		if len(out) > 0 && (out[len(out)-1].Position != v.Position || out[len(out)-1].Kind != v.Kind) {
			run = len(out)
		}
		if !slices.ContainsFunc(out[run:], func(w Variant) bool { return sameVariant(&w, &v) }) {
			out = append(out, v)
		}
	}
	return out
}

// sameVariant reports whether two changes are the same: equal in every field, with their groups equal by value
func sameVariant(a, b *Variant) bool {
	ga, gb := a.Group, b.Group
	if (ga == nil) != (gb == nil) || (ga != nil && *ga != *gb) {
		return false
	}
	x, y := *a, *b
	x.Group, y.Group = nil, nil
	return x == y
}

// FormatVariant returns a string representation of a single mutation, the format
// of which varies given its type (aa/nuc/indel)
func FormatVariant(v Variant, appendNuc bool) (string, error) {
	b, err := appendVariant(nil, &v, appendNuc)
	return string(b), err
}

// appendVariant appends FormatVariant's representation of *v to b
func appendVariant(b []byte, v *Variant, appendNuc bool) ([]byte, error) {
	switch v.Kind {
	case KindDel, KindIns:
		if v.Kind == KindDel {
			b = append(b, "del:"...)
		} else {
			b = append(b, "ins:"...)
		}
		b = append(strconv.AppendInt(b, int64(v.Position), 10), ':')
		b = strconv.AppendInt(b, int64(v.Length), 10)
	case KindNuc:
		b = append(append(b, "nuc:"...), v.RefAl...)
		b = append(strconv.AppendInt(b, int64(v.Position), 10), v.QueAl...)
	case KindAA:
		b = append(append(append(append(b, "aa:"...), v.Feature...), ':'), v.RefAl...)
		b = append(strconv.AppendInt(b, int64(v.Residue), 10), v.QueAl...)
		if appendNuc {
			b = append(append(append(b, '('), v.SNPs...), ')')
		}
	default:
		return b, errors.New("couldn't parse variant type")
	}
	return b, nil
}

// LineWriter writes each query's mutations as one line of CSV.
type LineWriter struct {
	w          io.Writer
	start, end int
	kinds      Kinds // the kinds of mutation written
	appendNuc  bool
	groupAA    bool
	refID      string
	sep        byte       // the delimiter (gfio.Comma or gfio.Tab)
	buf        []byte     // the line being written, reused (Write is called from one goroutine at a time)
	field      []byte     // the mutations field being written, reused
	groups     []*Variant // the grouped entries to write on the line (any of their entries in range), reused
	written    []*Variant // and those written so far, reused
}

// NewLineWriter writes the header to w and returns a LineWriter that writes to w, with delimiter sep. Only mutations
// of the kinds given, within start..end (either may be -1 for no limit), are written, and the reference itself (the
// record named refID, unless refID is "") is not. With groupAA, the amino acid changes from one indel window are written as one
// entry (see Variant.Group).
func NewLineWriter(w io.Writer, sep byte, start, end int, kinds Kinds, appendNuc, groupAA bool, refID string) (*LineWriter, error) {
	if err := gfio.WriteRow(w, sep, "query", "mutations"); err != nil {
		return nil, err
	}
	return &LineWriter{w: w, sep: sep, start: start, end: end, kinds: kinds, appendNuc: appendNuc, groupAA: groupAA, refID: refID}, nil
}

// Write writes one query's mutations.
func (lw *LineWriter) Write(AS AnnoStructs) error {
	if lw.refID != "" && AS.Queryname == lw.refID {
		return nil
	}
	b := lw.field[:0]
	first := true
	// a grouped entry is written, at its first entry, if any of its entries is in range
	lw.groups, lw.written = lw.groups[:0], lw.written[:0]
	if lw.groupAA && lw.kinds.has(KindAA) {
		for i := range AS.Vs {
			if g := AS.Vs[i].Group; g != nil && !outsideRange(&AS.Vs[i], lw.start, lw.end) && !slices.Contains(lw.groups, g) {
				lw.groups = append(lw.groups, g)
			}
		}
	}
	for i := range AS.Vs {
		v := &AS.Vs[i]
		if lw.groupAA && v.Group != nil {
			if !slices.Contains(lw.groups, v.Group) || slices.Contains(lw.written, v.Group) {
				continue
			}
			lw.written = append(lw.written, v.Group)
			v = v.Group
		} else if outsideRange(v, lw.start, lw.end) || !lw.kinds.has(v.Kind) {
			continue
		}
		if !first {
			b = append(b, '|')
		}
		first = false
		var err error
		if b, err = appendVariant(b, v, lw.appendNuc); err != nil {
			return err
		}
	}
	lw.field = b
	line := gfio.AppendField(lw.buf[:0], AS.Queryname, lw.sep)
	line = gfio.AppendField(append(line, lw.sep), lw.field, lw.sep)
	lw.buf = append(line, '\n')
	_, err := lw.w.Write(lw.buf)
	return err
}

// Aggregator counts how many queries have each mutation, and writes their frequencies.
type Aggregator struct {
	w          io.Writer
	sep        byte // the delimiter (gfio.Comma or gfio.Tab)
	start, end int
	kinds      Kinds // the kinds of mutation counted
	appendNuc  bool
	groupAA    bool
	refID      string
	counts     map[Variant]float64
	n          float64
}

// NewAggregator writes the header to w and returns an Aggregator that will write to w, with delimiter sep. Only
// mutations of the kinds given, within start..end (either may be -1 for no limit), are counted, and the reference itself
// (the record named refID, unless refID is "") is not counted. With groupAA, the amino acid changes from one indel window
// are counted as one entry (see Variant.Group).
func NewAggregator(w io.Writer, sep byte, start, end int, kinds Kinds, appendNuc, groupAA bool, refID string) (*Aggregator, error) {
	if err := gfio.WriteRow(w, sep, "mutation", "frequency"); err != nil {
		return nil, err
	}
	return &Aggregator{w: w, sep: sep, start: start, end: end, kinds: kinds, appendNuc: appendNuc, groupAA: groupAA, refID: refID, counts: make(map[Variant]float64)}, nil
}

// Add counts one query's mutations.
func (a *Aggregator) Add(AS AnnoStructs) error {
	if a.refID != "" && AS.Queryname == a.refID {
		return nil
	}
	a.n++
	var groups []*Variant
	for _, v := range AS.Vs {
		if outsideRange(&v, a.start, a.end) || !a.kinds.has(v.Kind) {
			continue
		}
		if a.groupAA && v.Group != nil {
			if slices.Contains(groups, v.Group) {
				continue
			}
			groups = append(groups, v.Group)
			v = *v.Group
		}
		rep, err := FormatVariant(v, a.appendNuc)
		if err != nil {
			return err
		}
		Vskinny := Variant{RefAl: v.RefAl, QueAl: v.QueAl, Position: v.Position, Residue: v.Residue, Kind: v.Kind, Feature: v.Feature, Length: v.Length, Representation: rep}
		// counted as written: an indel's bases are not in the output, so indels that differ only in their
		// bases are one entry
		if v.Kind == KindDel || v.Kind == KindIns {
			Vskinny.RefAl, Vskinny.QueAl = "", ""
		}
		a.counts[Vskinny]++
	}
	return nil
}

// Write writes the frequency of each mutation that is at least threshold, ordered by position and then
// by the other fields of the mutation.
func (a *Aggregator) Write(threshold float64) error {
	order := make([]Variant, 0, len(a.counts))
	for k := range a.counts {
		order = append(order, k)
	}

	// The entries came out of a map, so the order must be fully determined by the key: every field
	// that can differ between two entries has to be compared, otherwise ties come out in random order.
	sort.Slice(order, func(i, j int) bool {
		a, b := order[i], order[j]
		switch {
		case a.Position != b.Position:
			return a.Position < b.Position
		case a.Kind != b.Kind:
			return a.Kind < b.Kind
		case a.QueAl != b.QueAl:
			return a.QueAl < b.QueAl
		case a.Length != b.Length:
			return a.Length < b.Length
		case a.Feature != b.Feature:
			return a.Feature < b.Feature
		case a.Residue != b.Residue:
			return a.Residue < b.Residue
		case a.RefAl != b.RefAl:
			return a.RefAl < b.RefAl
		}
		return a.Representation < b.Representation
	})

	for _, V := range order {
		if a.counts[V]/a.n < threshold {
			continue
		}
		if err := gfio.WriteRow(a.w, a.sep, V.Representation, strconv.FormatFloat(a.counts[V]/a.n, 'f', 9, 64)); err != nil {
			return err
		}
	}
	return nil
}
