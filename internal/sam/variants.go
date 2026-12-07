package sam

import (
	"context"
	"errors"
	"io"
	"strings"

	"github.com/benjamincjackson/gofasta/v2/internal/encoding"
	"github.com/benjamincjackson/gofasta/v2/internal/fasta"
	"github.com/benjamincjackson/gofasta/v2/internal/gfio"
	"github.com/benjamincjackson/gofasta/v2/internal/pipeline"
	"github.com/benjamincjackson/gofasta/v2/internal/variants"
)

// Variants annotates amino acid, insertion, deletion, and nucleotide (anything
// outside of codons with an amino acid change) mutations relative to a reference
// sequence from pairwise alignments in sam format. Genome annotations are
// derived from a annotation file in genbank or gff version 3 format
//
// proteins says how amino acid changes are reported under the annotation's proteins (see
// variants.ProteinOptions). A query whose records can't be used is reported on stderr and skipped, unless
// strict, when it stops the run. threads is the number of goroutines that process records (fewer than 1 means 1).
func Variants(samIn, refIn io.Reader, refFromFile bool, annoIn io.Reader, annoSuffix string, proteins variants.ProteinOptions, out io.Writer, sep byte, start, end int, kinds variants.Kinds, aggregate bool, threshold float64, appendNuc, groupAA bool, threads int, strict bool) error {

	var ref fasta.EncodedRecord
	if refFromFile {
		refs, err := fasta.LoadEncodeAlignment(refIn, false, false, false)
		if err != nil {
			return err
		}
		if len(refs) > 1 {
			return errors.New("more than one record in --reference")
		}
		ref = refs[0]
	}

	// without an annotation (annoSuffix ""), the reference is --reference's, and the changes are nuc:, del:
	// and ins: only, as for variants without one
	var cdsregions []variants.Region
	var intregions []int
	var err error
	if annoSuffix == "" {
		if !refFromFile {
			return errors.New("without an annotation (--annotation, --genbank or --gff), give the reference with --reference")
		}
	} else if ref, cdsregions, intregions, err = variants.LoadAnnotation(annoIn, annoSuffix, ref, proteins); err != nil {
		return err
	}

	// the output header is written before the sam file is read
	var lw *variants.LineWriter
	var agg *variants.Aggregator
	if aggregate {
		agg, err = variants.NewAggregator(out, sep, start, end, kinds, appendNuc, groupAA, ref.ID)
	} else {
		lw, err = variants.NewLineWriter(out, sep, start, end, kinds, appendNuc, groupAA, ref.ID)
	}
	if err != nil {
		return err
	}

	src, err := newSamSource(samIn)
	if err != nil {
		return err
	}
	refSeq := ref.Decode().Seq
	if err := src.checkRefLength(len(refSeq)); err != nil {
		return err
	}
	warnGappedReference(strings.Count(refSeq, "-"), "the reported positions")

	EA := encoding.MakeEncodingArray()
	refBytes := []byte(refSeq) // shared by the workers, which only read it
	// each query's Variants, handed back once written (see variants.OwnedVariants)
	bufs := pipeline.NewBuffers[variants.Variant](pipeline.MaxInFlightBatched(threads, samBatch.Records))
	// each query's rows, used only in work (nothing found from them refers to them: the Variants hold table
	// strings and copies), so handed back when work returns: two per query being worked on, and one being painted
	rows := pipeline.NewBuffers[byte](3 * max(threads, 1))
	// each query's offsets from reference positions to alignment columns, also used only in work; a test binary
	// fills them with -1 when they are handed back, as 0 is an ordinary offset
	offsetBufs := pipeline.NewBuffers[int](max(threads, 1)).WithPoison(-1)
	work := func(group samRecords) (variants.AnnoStructs, error) {
		group, err := src.prepareQuery(group, refBytes, len(refBytes))
		if err != nil {
			return variants.AnnoStructs{}, err
		}
		pair, err := blockToPairwiseAlignment(group, refBytes, false, rows)
		if err != nil {
			return variants.AnnoStructs{}, pipeline.Named(group.records[0].Name, err)
		}
		defer func() {
			for _, b := range pair.owned {
				rows.Put(b)
			}
		}()
		for i, nuc := range pair.query {
			pair.query[i] = EA[nuc]
		}
		for i, nuc := range pair.ref {
			pair.ref[i] = EA[nuc]
		}
		if annoSuffix == "" {
			return variants.VariantsNoAnnotation(bufs.Get(), pair.ref, pair.query, refSeq, pair.queryname, pair.idx), nil
		}
		offsetRefCoord := variants.RefToMSAOffsets(offsetBufs.Get(), pair.ref)
		defer offsetBufs.Put(offsetRefCoord)
		AS, err := variants.GetVariantsPair(bufs.Get(), pair.ref, pair.query, refSeq, pair.queryname, pair.idx, cdsregions, intregions, offsetRefCoord)
		return AS, pipeline.Named(pair.queryname, err)
	}

	write := lw.Write
	if aggregate {
		write = agg.Add
	}
	h := pipeline.NewHandler(strict, gfio.Stderr, queryNoun, pipeline.HandBack(bufs, variants.OwnedVariants, write))
	if err := pipeline.RunBatched(context.Background(), threads, samBatch, src.next, work, withNotes(src, h.Sink)); err != nil {
		return err
	}
	src.writeTail()
	if err := h.Finish(); err != nil {
		return err
	}
	if aggregate {
		return agg.Write(threshold)
	}
	return nil
}
