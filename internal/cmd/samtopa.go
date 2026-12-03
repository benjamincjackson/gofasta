package cmd

import (
	"github.com/spf13/cobra"

	"github.com/benjamincjackson/gofasta/internal/sam"
)

// toPairAlignOptions holds the values of the flags of the command newToPairAlignCmd returns
type toPairAlignOptions struct {
	threads        int
	reference      string
	outpath        string
	omitReference  bool
	skipInsertions bool
	trimOptions
	strict bool
}

// newToPairAlignCmd builds the sam toPairAlign command
func newToPairAlignCmd() *cobra.Command {
	var o toPairAlignOptions
	c := &cobra.Command{
		Use:     "toPairAlign",
		Aliases: []string{"topairalign", "topa"},
		Short:   "Convert pairwise alignments in SAM format to fasta format",
		Long: `Convert pairwise alignments in SAM format to fasta format

Each query is written as a pairwise alignment with the reference: the reference sequence first (unless
--omit-reference), then the query. Unlike toMultiAlign, insertions relative to the reference are kept (unless
--skip-insertions), so the output alignment can be longer than the reference. Reference positions the
query's alignment does not cover, at its ends or between its records, are written as N.

--reference must be the fasta file that was used to make the --samfile alignment, and its sequence must be the
same length as the @SQ line in the SAM header.

Example usage:
	gofasta sam toPairAlign -s aligned.sam -r reference.fasta -o alignments

writes one file per query to the directory alignments (which is created if it doesn't exist). Each file is
named after its query, with any "/" replaced by "_", plus ".fasta". To write all the alignments to stdout
instead, use -o stdout, e.g.:
	minimap2 -a -x asm20 --score-N=0 reference.fasta unaligned.fasta | gofasta sam toPairAlign -r reference.fasta -o stdout`,

		PreRunE: func(cmd *cobra.Command, args []string) error {
			return firstError(
				flagsGiven(cmd, "reference"),
				intAtLeast(cmd, 0, "threads"),
				startNotAfterEnd(cmd),
				outputNotInput(cmd, "outpath", "samfile", "reference"),
			)
		},
		RunE: func(cmd *cobra.Command, args []string) (err error) {

			samIn, err := openIn(cmd, "samfile")
			if err != nil {
				return err
			}
			defer samIn.Close()

			ref, err := openIn(cmd, "reference")
			if err != nil {
				return err
			}
			defer ref.Close()

			return sam.ToPairAlign(samIn, ref, o.outpath, o.wrap, o.start, o.end, o.omitReference, o.skipInsertions, resolveThreads(o.threads, cmd.Flags().Changed("threads"), toPairAlignThreadLimit), o.strict)
		},
	}

	addSamfileFlag(c)
	c.Flags().StringVarP(&o.reference, "reference", "r", "", samReferenceUsage+" (required)")
	c.Flags().StringVarP(&o.outpath, "outpath", "o", "", "Directory to write one fasta file per query to, or stdout to write all the alignments to stdout")
	c.Flags().BoolVar(&o.omitReference, "omit-reference", false, "Omit the reference sequences from the output alignments")
	c.Flags().BoolVar(&o.skipInsertions, "skip-insertions", false, "Skip insertions relative to the reference from the output alignments")
	addTrimFlags(c, &o.trimOptions, false)
	addWrapFlag(c, &o.trimOptions)
	addStrictFlag(c, &o.strict)
	addThreadsFlag(c.Flags(), &o.threads, toPairAlignThreadLimit)
	requireFlags(c, "outpath")
	c.Flags().SortFlags = false
	return c
}
