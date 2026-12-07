package cmd

import (
	"io"

	"github.com/spf13/cobra"

	"github.com/benjamincjackson/gofasta/v2/internal/gfio"
	"github.com/benjamincjackson/gofasta/v2/internal/variants"
)

// variantsOptions holds the values of the flags of the command newVariantsCmd returns
type variantsOptions struct {
	query       string
	referenceID string // a record of the query alignment
	reference   string // a fasta file
	threads     int
	variantsOutputOptions
	annotationOptions
	strict bool
}

// newVariantsCmd builds the variants command
func newVariantsCmd() *cobra.Command {
	var o variantsOptions
	c := &cobra.Command{
		Use:   "variants",
		Short: "Annotate mutations relative to a reference from a multiple sequence alignment in fasta format",
		Long: `Annotate mutations relative to a reference from a multiple sequence alignment in fasta format

Example usage:

	gofasta variants -q alignment.fasta -r reference.fasta -a annotation.gb -o variants.tsv
	gofasta variants -q alignment.fasta --reference-id ref -a annotation.gff -o variants.tsv
	gofasta variants -q alignment.fasta -r reference.fasta -o variants.tsv

If --query and --outfile are not given, the alignment is read from stdin and the variants are written to
stdout.

The reference is a fasta file of its own, the same width as the --query alignment (--reference), or a record
of the --query alignment (--reference-id; if --query is stdin or a pipe, it must be the first record).
Without either, the sequence in the annotation file (--annotation, --genbank or --gff) is used, in which case
the --query alignment must be in the same coordinates. Without an annotation, --reference or --reference-id is
required, and only nucleotide changes, deletions and insertions are reported (nuc:, del: and ins:).

gff-format annotations must be valid version 3 files. See github.com/benjamincjackson/gofasta for more details
of the format.

You can use --aggregate to report the frequency of each mutation in the alignment, and --threshold
to filter on frequency.

` + mutationFormatsHelp,
		PreRunE: func(cmd *cobra.Command, args []string) error {
			return firstError(
				intAtLeast(cmd, 0, "threads"),
				checkVariantsOutputFlags(cmd, o.csv),
				checkAnnotationFlags(cmd, false),
				referenceFlags(cmd, annotationGiven(cmd)),
				outputNotInput(cmd, "outfile", "query", "reference", "annotation", "genbank", "gff"),
			)
		},
		RunE: func(cmd *cobra.Command, args []string) (err error) {

			msa, err := openIn(cmd, "query")
			if err != nil {
				return err
			}
			defer msa.Close()

			stdin := gfio.IsStdin(o.query)

			var ref io.ReadCloser // nil unless --reference
			if o.reference != "" {
				ref, err = openIn(cmd, "reference")
				if err != nil {
					return err
				}
				defer ref.Close()
			}

			var anno io.ReadCloser // nil, and annoSuffix "", without an annotation
			var annoSuffix string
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

			return variants.Variants(msa, stdin, o.referenceID, ref, anno, annoSuffix, o.proteins(), out, tableDelimiter(cmd, o.csv), o.start, o.end, kinds(o.types), o.aggregate, o.threshold, o.appendNuc, o.groupAA, resolveThreads(o.threads, cmd.Flags().Changed("threads"), threadLimit), o.strict)
		},
	}

	c.Flags().StringVarP(&o.query, "query", "q", "stdin", "Alignment of the sequences to annotate, in fasta format")
	c.Flags().StringVarP(&o.reference, "reference", "r", "", "Reference sequence, in a fasta file of its own, the same width as the --query alignment (required without an annotation, unless --reference-id)")
	c.Flags().StringVar(&o.referenceID, "reference-id", "", "ID of the reference record in the --query alignment (instead of --reference)")
	addAnnotationFlags(c, &o.annotationOptions, false)
	addOutfileFlag(c, "the variants")
	addVariantsOutputFlags(c, &o.variantsOutputOptions)
	addStrictFlag(c, &o.strict)
	addThreadsFlag(c.Flags(), &o.threads, threadLimit)
	c.Flags().SortFlags = false
	return c
}
