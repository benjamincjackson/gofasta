package cmd

import (
	"bufio"
	"errors"
	"io"
	"strings"

	"github.com/spf13/cobra"

	"github.com/benjamincjackson/gofasta/v2/internal/gfio"
	"github.com/benjamincjackson/gofasta/v2/internal/updown"
)

// toprankingOptions holds the values of the flags of the command newToprankingCmd returns
type toprankingOptions struct {
	csv             bool
	root            string
	threads         int
	ignore          string
	table           bool
	sizeTotal       int
	sizeUp          int
	sizeDown        int
	sizeSide        int
	sizeSame        int
	noFill          bool
	distAll         int
	distUp          int
	distDown        int
	distSide        int
	distPush        int
	thresholdPair   float32
	thresholdTarget int
	strict          bool
}

// newToprankingCmd builds the updown topranking command
func newToprankingCmd() *cobra.Command {
	var o toprankingOptions
	c := &cobra.Command{
		Use:   "topranking",
		Short: updownHelpShort,
		Long: updownHelpShort + `

Example usage:
	gofasta updown topranking --query smallquery.fasta -r WH04.fasta --target mutationlist.csv --size-total 1000 -o catchment.csv

For each sequence in --query, this routine finds the closest sequences by SNP-distance in --target, binned
according to whether they are likely children, parents, siblings of, or on a polytomy with, the query
sequence. It does this by comparing SNPs relative to a common sequence which is imagined to be the
root of the tree.

--query and --target can either be alignments in fasta format, or the output of gofasta updown list (tab- or
comma-separated), or one of each; which is worked out from their content, so they can be called anything, and
either (but not both) can be stdin. If either is an alignment, you must provide --root. If only one is an alignment, --root must be
the same sequence that was used by gofasta updown list to generate the other file.

Use --dist-all, or --dist-up, --dist-down and --dist-side, to filter on SNP-distances in each direction. As
long as you haven't also used any of the --size-* flags (--size-total, --size-up, --size-down, --size-side,
--size-same), the program will return all the targets that are equal or less than the specified
SNP-distance(s) away. With only some of --dist-up, --dist-down and --dist-side, only those bins are returned,
and the same bin, whose targets are always 0 SNPs away. If --dist-push is invoked with an integer (i)
argument, the program will push the SNP-distance boundaries outwards, where needed, so that each bin covers at
least the closest i SNP-distances at which it has neighbours, and then it will return all the neighbours
within the boundary in that bin. Only the bins with a --dist-* value are pushed (up, down and side with
--dist-all); without any --dist-* flags, all three are pushed from 0, so each has the neighbours at its
closest i SNP-distances.

If you provide a number to --size-total, the output will try to include this many closest sequences to the
query, split evenly between the four bins. If one or more bins has a shortfall, the sizes of the other bins
will increase until --size-total is met, if possible, unless you use --no-fill.

You can provide --size-up, --size-down, --size-side and --size-same, instead of --size-total, if you want
different proportions for each bin. The program will aim to provide the sum of these numbers in total in the
output, and will make up for a shortfall in one bin by increasing the count of the other bins where possible,
unless --no-fill.

You can combine the two types of flag (--size-* and --dist-*), to return only the closest n sequences under a
set distance. --dist-push can't be combined with the --size-* flags.`,
		PreRunE: func(cmd *cobra.Command, args []string) error {
			return firstError(
				intAtLeast(cmd, 0, "threads", "size-total", "size-up", "size-down", "size-side", "size-same",
					"dist-all", "dist-up", "dist-down", "dist-side", "dist-push", "threshold-target"),
				floatAtLeast(cmd, 0, "threshold-pair"),
				outputNotInput(cmd, "outfile", "query", "target", "root", "ignore"),
				tableFormat(cmd, o.csv),
				updown.CheckTopRankingArgs(o.sizeTotal, o.sizeUp, o.sizeDown, o.sizeSide, o.sizeSame,
					o.distAll, o.distUp, o.distDown, o.distSide, o.distPush),
			)
		},
		RunE: func(cmd *cobra.Command, args []string) (err error) {

			// targets to ignore (potentially):
			ignoreArray := make([]string, 0)
			if len(o.ignore) != 0 {
				f, err := openIn(cmd, "ignore")
				if err != nil {
					return err
				}
				defer f.Close()
				s := bufio.NewScanner(f)
				for s.Scan() {
					// one ID per line; surrounding whitespace (including the \r of a CRLF line end) is not part of it
					if id := strings.TrimSpace(s.Text()); id != "" {
						ignoreArray = append(ignoreArray, id)
					}
				}
				err = s.Err()
				if err != nil {
					return err
				}
			}

			queryFile, err := openIn(cmd, "query")
			if err != nil {
				return err
			}
			defer queryFile.Close()
			query, qtype, err := updown.InputType(queryFile)
			if err != nil {
				return errors.New("couldn't read --query: " + err.Error())
			}

			targetFile, err := openIn(cmd, "target")
			if err != nil {
				return err
			}
			defer targetFile.Close()
			target, ttype, err := updown.InputType(targetFile)
			if err != nil {
				return errors.New("couldn't read --target: " + err.Error())
			}

			var root io.ReadCloser // only read if a fasta file is given
			if qtype == "fasta" || ttype == "fasta" {
				if o.root == "" {
					return errors.New("--query or --target is a fasta file, so --root must be given (the sequence used by gofasta updown list)")
				}
				root, err = openIn(cmd, "root")
				if err != nil {
					return err
				}
				defer root.Close()
			}

			out, err := openOut(cmd, "outfile")
			if err != nil {
				return err
			}
			defer gfio.CloseOut(out, &err)

			return updown.TopRanking(query, target, root, out, tableDelimiter(cmd, o.csv), o.table,
				qtype, ttype, ignoreArray,
				o.sizeTotal, o.sizeUp, o.sizeDown, o.sizeSide, o.sizeSame,
				o.distAll, o.distUp, o.distDown, o.distSide,
				o.thresholdPair, o.thresholdTarget, o.noFill, o.distPush, resolveThreads(o.threads, cmd.Flags().Changed("threads"), threadLimit), o.strict)
		},
	}

	c.Flags().StringP("query", "q", "", "File with sequences to find neighbours for. Either the output of gofasta updown list, or an alignment in fasta format")
	c.Flags().StringP("target", "t", "", "File of sequences to look for neighbours in. Either the output of gofasta updown list, or an alignment in fasta format")
	c.Flags().StringVar(&o.ignore, "ignore", "", "Plain text file of IDs of --target sequences to ignore when searching for neighbours")
	c.Flags().StringVarP(&o.root, "root", "r", "", "Root sequence, in fasta format (required if --query or --target is a fasta file)")
	addOutfileFlag(c, "the closest neighbours")
	addCSVFlag(c, &o.csv)
	c.Flags().BoolVar(&o.table, "table", false, "Write a long-form table of the output")
	c.Flags().IntVar(&o.sizeTotal, "size-total", 0, "Max number of neighbours to find (attempts to split equally between same/up/down/side). A hard limit")
	c.Flags().IntVar(&o.sizeUp, "size-up", 0, "Max number of closest parent sequences to find, if --size-total is not given. A soft limit unless --no-fill")
	c.Flags().IntVar(&o.sizeDown, "size-down", 0, "Max number of closest child sequences to find, if --size-total is not given. A soft limit unless --no-fill")
	c.Flags().IntVar(&o.sizeSide, "size-side", 0, "Max number of closest sibling sequences to find, if --size-total is not given. A soft limit unless --no-fill")
	c.Flags().IntVar(&o.sizeSame, "size-same", 0, "Max number of identical sequences to find, if --size-total is not given. A soft limit unless --no-fill")
	c.Flags().BoolVar(&o.noFill, "no-fill", false, "Don't make up for a shortfall in any of --size-up, --size-down, --size-side or --size-same by increasing the count for other bins")
	c.Flags().IntVar(&o.distAll, "dist-all", 0, "Maximum allowed SNP-distance between a --query and a --target sequence in any direction. Overrides the settings below")
	c.Flags().IntVar(&o.distUp, "dist-up", 0, "Maximum allowed SNP-distance from query for sequences in the parent bin")
	c.Flags().IntVar(&o.distDown, "dist-down", 0, "Maximum allowed SNP-distance from query for sequences in the child bin")
	c.Flags().IntVar(&o.distSide, "dist-side", 0, "Maximum allowed SNP-distance from query for sequences in the sibling bin")
	c.Flags().IntVar(&o.distPush, "dist-push", 0, "Push the --dist-all, --dist-up, --dist-down and --dist-side boundaries outwards so that bins have at least these many closest SNP-distances for which there are neighbours, where possible")
	c.Flags().Float32Var(&o.thresholdPair, "threshold-pair", 0.1, "Up to this proportion of consequential sites is allowed to be ambiguous in either sequence for each pairwise comparison")
	c.Flags().IntVar(&o.thresholdTarget, "threshold-target", 10000, "A --target sequence can have at most this number of ambiguities to be considered")
	addStrictFlag(c, &o.strict)
	addThreadsFlag(c.Flags(), &o.threads, threadLimit)
	requireFlags(c, "query", "target")
	c.Flags().SortFlags = false
	return c
}
