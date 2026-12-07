package cmd

import (
	"errors"
	"strconv"
	"strings"

	"github.com/spf13/cobra"

	"github.com/benjamincjackson/gofasta/v2/internal/closest"
	"github.com/benjamincjackson/gofasta/v2/internal/gfio"
)

// closestOptions holds the values of the flags of the command newClosestCmd returns
type closestOptions struct {
	csv     bool
	threads int
	n       int
	dist    string
	measure string
	table   bool
	strict  bool
}

// newClosestCmd builds the closest command
func newClosestCmd() *cobra.Command {
	var o closestOptions
	c := &cobra.Command{
		Use:   "closest",
		Short: "Find the closest sequence(s) to a query by genetic distance",
		Long: `Find the closest sequence(s) to a query by genetic distance

The usecase is imagined to be a small number of query sequences, whose nearest neighbours by genetic distance
need to be found amongst a large number of target sequences. The --query alignment is read into memory and the
--target alignment is streamed from disk and iterated over once, so it can be arbitrarily large.

You can find the single closest neighbour like:

	gofasta closest -T 2 --query query.fasta --target target.fasta -o closest.csv

and the output will be a table with the headers query, closest, distance, SNPs (comma-separated here, as the
--outfile name ends in .csv; see --csv).

Or you can find the nearest n neighbours:

	gofasta closest -T 2 -n 1000 --query query.fasta --target target.fasta -o closest.n1000.csv

or you can find all the neighbours a -d distance or less away:

	gofasta closest -T 2 --measure snp -d 5 --query query.fasta --target target.fasta -o closest.d5snps.csv

and the default output will be a table with the headers query, closest.  The 'closest' column is a
";"-delimited list of neighbours, closest first. Ties for distance are broken by genome completeness.

You can combine -d with -n to find the nearest n neighbours less than or equal to a distance, d.

Possible measures of distance are raw number of nucleotide changes per site (the default, raw), raw number of
nucleotide changes in total (snp), or Tamura and Nei's 1993 evolutionary distance (tn93).

Use --table in combination with the -n and/or -d flags to write a long-form output including the distance
between every pair.
`,
		PreRunE: func(cmd *cobra.Command, args []string) error {
			return firstError(
				intAtLeast(cmd, 0, "threads", "number"),
				limitAtLeast(cmd, 0, "max-dist"),
				outputNotInput(cmd, "outfile", "query", "target"),
				tableFormat(cmd, o.csv),
				measureErr(o.measure),
			)
		},
		RunE: func(cmd *cobra.Command, args []string) (err error) {

			queryIn, err := openIn(cmd, "query")
			if err != nil {
				return err
			}
			defer queryIn.Close()

			targetIn, err := openIn(cmd, "target")
			if err != nil {
				return err
			}
			defer targetIn.Close()

			measure, err := closestMeasureName(o.measure)
			if err != nil {
				return err
			}

			dist := -1.0
			if o.dist != "" {
				dist, err = strconv.ParseFloat(o.dist, 64)
				if err != nil {
					return err
				}
			}

			closestOut, err := openOut(cmd, "outfile")
			if err != nil {
				return err
			}
			defer gfio.CloseOut(closestOut, &err)

			threads := resolveThreads(o.threads, cmd.Flags().Changed("threads"), threadLimit)

			if o.n > 0 || dist != -1.0 {
				return closest.ClosestN(o.n, dist, queryIn, targetIn, measure, closestOut, tableDelimiter(cmd, o.csv), o.table, threads, o.strict)
			}
			return closest.Closest(queryIn, targetIn, measure, closestOut, tableDelimiter(cmd, o.csv), threads, o.strict)
		},
	}

	c.Flags().StringP("query", "q", "", "Alignment of sequences to find neighbours for, in fasta format")
	c.Flags().StringP("target", "t", "", "Alignment of sequences to search for neighbours in, in fasta format")
	addOutfileFlag(c, "the closest targets to each query")
	addCSVFlag(c, &o.csv)
	c.Flags().StringVarP(&o.measure, "measure", "m", "raw", "Which distance measure to use (raw, snp or tn93)")
	c.Flags().IntVarP(&o.n, "number", "n", 0, "Return the closest n --target sequences to each query (without --number or --max-dist, the single closest)")
	c.Flags().StringVarP(&o.dist, "max-dist", "d", "", "Return all the --target sequences this distance or less from each query (inf for no limit)")
	c.Flags().BoolVar(&o.table, "table", false, "Write a long-form table of the output (with --number or --max-dist)")
	addStrictFlag(c, &o.strict)
	addThreadsFlag(c.Flags(), &o.threads, threadLimit)
	requireFlags(c, "query", "target")
	c.Flags().SortFlags = false
	return c
}

// closestMeasureName returns the distance measure measure (-m) names: raw, snp or tn93, in any case
func closestMeasureName(measure string) (string, error) {
	switch m := strings.ToLower(measure); m {
	case "raw", "snp", "tn93":
		return m, nil
	}
	return "", errors.New("couldn't tell which distance --measure / -m to use (choose one of \"raw\", \"snp\" or \"tn93\")")
}

// measureErr is the error for a --measure that is not one of the distance measures, or nil
func measureErr(measure string) error {
	_, err := closestMeasureName(measure)
	return err
}
