package cmd

import (
	"errors"
	"io"

	"github.com/spf13/cobra"

	"github.com/benjamincjackson/gofasta/internal/gfio"
	"github.com/benjamincjackson/gofasta/internal/sam"
)

// samVariantsOptions holds the values of the flags of the command newSamVariantsCmd returns
type samVariantsOptions struct {
	threads   int
	reference string
	variantsOutputOptions
	annotationOptions
	strict bool
}

// newSamVariantsCmd builds the sam variants command
func newSamVariantsCmd() *cobra.Command {
	var o samVariantsOptions
	c := &cobra.Command{
		Use:   "variants",
		Short: "Annotate mutations relative to a reference from alignments in SAM format",
		Long: `Annotate mutations relative to a reference from alignments in SAM format

Example usage:

	gofasta sam variants -s aligned.sam -r reference.fasta -a annotation.gb -o variants.tsv
	gofasta sam variants -s aligned.sam -a annotation.gb -o variants.tsv
	gofasta sam variants -s aligned.sam -r reference.fasta -o variants.tsv

If --samfile and --outfile are not given, the SAM file is read from stdin and the variants are written to
stdout.

The reference is a fasta file of its own, the sequence that was used to make the --samfile alignment
(--reference). Without it, the sequence in the annotation file (--annotation, --genbank or --gff) is used,
and either way it must be in the same coordinates as the annotation. Without an annotation, --reference is
required, and only nucleotide changes, deletions and insertions are reported (nuc:, del: and ins:).

gff-format annotations must be valid version 3 files. See github.com/benjamincjackson/gofasta for more details
of the format.

You can use --aggregate to report the frequency of each mutation in the SAM file, and --threshold
to filter on frequency.

` + mutationFormatsHelp,

		PreRunE: func(cmd *cobra.Command, args []string) error {
			return firstError(
				intAtLeast(cmd, 0, "threads"),
				checkVariantsOutputFlags(cmd, o.csv),
				checkAnnotationFlags(cmd, false),
				referenceWithoutAnnotation(cmd),
				outputNotInput(cmd, "outfile", "samfile", "reference", "annotation", "genbank", "gff"),
			)
		},
		RunE: func(cmd *cobra.Command, args []string) (err error) {

			samIn, err := openIn(cmd, "samfile")
			if err != nil {
				return err
			}
			defer samIn.Close()

			refFromFile := false
			var ref io.ReadCloser // without --reference, the annotation's sequence is the reference
			if o.reference != "" {
				ref, err = openIn(cmd, "reference")
				if err != nil {
					return err
				}
				defer ref.Close()
				refFromFile = true
			}

			var anno io.ReadCloser // without an annotation, the changes are nuc:, del: and ins: only
			annoSuffix := ""
			if annotationGiven(cmd) {
				anno, annoSuffix, err = o.annotationOptions.open(cmd)
				if err != nil {
					return err
				}
				defer anno.Close()
			}

			out, err := openOut(cmd, "outfile")
			if err != nil {
				return err
			}
			defer gfio.CloseOut(out, &err)

			return sam.Variants(samIn, ref, refFromFile, anno, annoSuffix, o.proteins(), out, tableDelimiter(cmd, o.csv), o.start, o.end, kinds(o.types), o.aggregate, o.threshold, o.appendNuc, o.groupAA, resolveThreads(o.threads, cmd.Flags().Changed("threads"), samVariantsThreadLimit), o.strict)
		},
	}

	addSamfileFlag(c)
	c.Flags().StringVarP(&o.reference, "reference", "r", "", samReferenceUsage+" (required without an annotation)")
	addAnnotationFlags(c, &o.annotationOptions, false)
	addOutfileFlag(c, "the variants")
	addVariantsOutputFlags(c, &o.variantsOutputOptions)
	addStrictFlag(c, &o.strict)
	addThreadsFlag(c.Flags(), &o.threads, samVariantsThreadLimit)
	c.Flags().SortFlags = false

	return c
}

// referenceWithoutAnnotation checks that --reference is given if no annotation is: the annotation's own
// sequence can be the reference, but without one there is no other
func referenceWithoutAnnotation(cmd *cobra.Command) error {
	if !annotationGiven(cmd) && !cmd.Flags().Changed("reference") {
		return errors.New("without an annotation (--annotation, --genbank or --gff), give the reference with --reference")
	}
	return nil
}
