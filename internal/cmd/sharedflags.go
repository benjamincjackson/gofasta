package cmd

import (
	"errors"
	"io"
	"runtime"
	"strconv"
	"strings"

	"github.com/spf13/cobra"
	"github.com/spf13/pflag"

	"github.com/benjamincjackson/gofasta/v2/internal/gfio"
	"github.com/benjamincjackson/gofasta/v2/internal/variants"
)

// The default thread limits (see resolveThreads). sam toMultiAlign and sam toPairAlign do little per query, so
// beyond about 8 threads they spend more on moving each query's data between CPUs than they gain. The other
// commands are limited to 16: their memory grows with the threads (for sam variants on a long genome, by
// about 100 MB per thread), and beyond 16 they gain little, or only on large inputs, where -T can be given.
const (
	samAlignThreadLimit = 8
	threadLimit         = 16
)

// threadsUsage is the description of a command's -T, --threads flag, whose default, 0, means all CPUs up to the
// command's default limit
func threadsUsage(limit int) string {
	return "Number of threads (and CPUs) to use (with no flag, all CPUs up to " + strconv.Itoa(limit) + "; -T 0 for all CPUs)"
}

// addThreadsFlag adds -T, --threads to flags, setting *threads; limit is the command's default limit, for its
// help (see resolveThreads)
func addThreadsFlag(flags *pflag.FlagSet, threads *int, limit int) {
	flags.IntVarP(threads, "threads", "T", 0, threadsUsage(limit))
}

// resolveThreads returns the number of threads to use, and sets the number of CPUs gofasta uses (GOMAXPROCS) to
// it, so that the thread count also limits the CPUs used (e.g. -T 1 on a shared machine). given says whether -T
// was given: then threads is used, up to the number of CPUs (0 for all CPUs), whatever the GOMAXPROCS environment
// variable says. Without -T, all CPUs are used, or as many as the GOMAXPROCS environment variable says if it is
// set to fewer, up to the command's default limit.
func resolveThreads(threads int, given bool, limit int) int {
	n := runtime.NumCPU()
	switch {
	case !given:
		threads = min(limit, runtime.GOMAXPROCS(0), n) // (GOMAXPROCS is the environment variable's, or n)
	case threads <= 0 || threads > n:
		threads = n
	}
	runtime.GOMAXPROCS(threads)
	return threads
}

// addStrictFlag adds the --strict flag, which each command that skips records it can't process has, to c,
// setting *strict
func addStrictFlag(c *cobra.Command, strict *bool) {
	c.Flags().BoolVar(strict, "strict", false, "Stop with an error at the first record that can't be processed, instead of warning and skipping it")
}

// variantsOutputOptions holds the flags that say which mutations variants and sam variants report, and how
type variantsOutputOptions struct {
	csv        bool
	start, end int
	aggregate  bool
	threshold  float64
	types      []string
	appendNuc  bool
	groupAA    bool
	// proteinLevel and proteinNames are --protein-level and --protein-names (see variants.ProteinOptions)
	proteinLevel, proteinNames string
}

// proteins is the choice of --protein-level and --protein-names (checkVariantsOutputFlags has checked them)
func (o variantsOutputOptions) proteins() variants.ProteinOptions {
	p, _ := variants.ParseProteinOptions(o.proteinLevel, o.proteinNames)
	return p
}

// addVariantsOutputFlags adds the flags of variantsOutputOptions to c (variants and sam variants), bound to o
func addVariantsOutputFlags(c *cobra.Command, o *variantsOutputOptions) {
	addCSVFlag(c, &o.csv)
	c.Flags().IntVar(&o.start, "start", -1, "Only report mutations with a reference base at or after this position")
	c.Flags().IntVar(&o.end, "end", -1, "Only report mutations with a reference base at or before this position")
	c.Flags().StringSliceVar(&o.types, "type", nil, "Only report these kinds of mutation: aa, nuc, ins, del (comma-separated, or the flag repeated; all by default)")
	c.Flags().BoolVar(&o.aggregate, "aggregate", false, "Report the frequency of each mutation")
	c.Flags().Float64Var(&o.threshold, "threshold", 0.0, "If --aggregate, only report mutations with a freq greater than or equal to this value")
	c.Flags().BoolVar(&o.appendNuc, "append-nuc", false, "Report, in parentheses after each amino acid change, the nucleotide changes behind it (nuc:, del: or ins:)")
	c.Flags().BoolVar(&o.groupAA, "group-aa", false, "Report the amino acid changes from one indel as one entry (aa:S:HV69-- instead of aa:S:H69-|aa:S:V70-)")
	c.Flags().StringVar(&o.proteinLevel, "protein-level", "lowest", "Report each amino acid change under the smallest annotated protein that contains its codon (lowest: a mature or signal peptide or precursor, where the annotation has them, else the CDS), or under its CDS (cds)")
	c.Flags().StringVar(&o.proteinNames, "protein-names", "annotation", "Name proteins as the annotation does (annotation: a CDS by its gene, a peptide by its product), or by their protein IDs (id)")
	hideDefault(c, "start", "end")
}

// checkVariantsOutputFlags checks the flags addVariantsOutputFlags adds
func checkVariantsOutputFlags(cmd *cobra.Command, csv bool) error {
	return firstError(
		floatAtLeast(cmd, 0, "threshold"),
		startNotAfterEnd(cmd),
		mutationKinds(cmd),
		proteinFlags(cmd),
		aminoAcidFlagsWithoutAnnotation(cmd),
		tableFormat(cmd, csv),
	)
}

// mutationFormatsHelp describes the mutations variants and sam variants report, for their long help
const mutationFormatsHelp = `Mutations are annotated with ins (insertion), del (deletion), aa (amino acid change) or nuc (a nucleotide
change that isn't in a codon that is represented by an amino acid change). The formats are:

	ins:2028:3 - a 3-base insertion immediately after (1-based) position 2028 in reference coordinates
	del:11288:9 - a 9-base deletion whose first missing nucleotide is at (1-based) position 11288 in reference coordinates
	aa:S:D614G - the amino acid at (1-based) residue 614 in the S gene is a D in the reference and a G in this sequence
	aa:S:H69- - the amino acid at (1-based) residue 69 in the S gene is an H in the reference and is deleted in this sequence
	aa:S:214EPE - the amino acids EPE are inserted immediately after (1-based) residue 214 in the S gene in this sequence
	nuc:C3037T - the nucleotide at (1-based) position 3037 in reference coordinates is a C in the reference and a T in this sequence

With --group-aa, the amino acid changes from one indel are one entry: aa:S:HV69-- instead of aa:S:H69-|aa:S:V70-.

An indel that shifts the reading frame of a coding sequence is reported only as an indel, as are the indels
after it in that coding sequence, unless indels within 3 codons of it restore the frame. Changes of single
bases are still reported codon by codon.
`

// hideDefault stops the help from showing the named flags' defaults, which only mean "not given"
func hideDefault(c *cobra.Command, names ...string) {
	for _, n := range names {
		c.Flags().Lookup(n).DefValue = "0"
	}
}

// requireFlags marks the named flags of c required, and says so in their help
func requireFlags(c *cobra.Command, names ...string) {
	for _, n := range names {
		c.MarkFlagRequired(n)
		f := c.Flags().Lookup(n)
		f.Usage += " (required)"
	}
}

// addOutfileFlag adds --outfile (-o, default stdout) to c, for writing what (e.g. "the variants")
func addOutfileFlag(c *cobra.Command, what string) {
	c.Flags().StringP("outfile", "o", "stdout", "Where to write "+what)
}

// addCSVFlag adds the --csv flag, which each command that writes a table has (right after --outfile), to c,
// setting *csv
func addCSVFlag(c *cobra.Command, csv *bool) {
	c.Flags().BoolVar(csv, "csv", false, "Write comma-separated values (by default tab-separated, unless --outfile ends in .csv)")
}

// tableDelimiter is the delimiter of the table a command writes: as the --outfile suffix says (.csv: comma,
// .tsv: tab, either case), otherwise a comma with --csv and a tab without (see tableFormat for the check that
// they agree)
func tableDelimiter(cmd *cobra.Command, csv bool) byte {
	switch out, _ := cmd.Flags().GetString("outfile"); {
	case strings.HasSuffix(strings.ToLower(out), ".csv"):
		return gfio.Comma
	case strings.HasSuffix(strings.ToLower(out), ".tsv"):
		return gfio.Tab
	case csv:
		return gfio.Comma
	}
	return gfio.Tab
}

// mutationKinds checks the values of --type (see variants.ParseKinds), and that aa is not asked for without
// an annotation, which there can be no amino acid changes without
func mutationKinds(cmd *cobra.Command) error {
	types, _ := cmd.Flags().GetStringSlice("type")
	k, err := variants.ParseKinds(types)
	if err != nil {
		return err
	}
	if cmd.Flags().Changed("type") && k&variants.KindAA != 0 && !annotationGiven(cmd) {
		return errors.New("--type aa needs an annotation (--annotation, --genbank or --gff)")
	}
	return nil
}

// proteinFlags checks the values of --protein-level and --protein-names (see variants.ParseProteinOptions)
func proteinFlags(cmd *cobra.Command) error {
	level, _ := cmd.Flags().GetString("protein-level")
	names, _ := cmd.Flags().GetString("protein-names")
	_, err := variants.ParseProteinOptions(level, names)
	return err
}

// kinds is the set of kinds of mutation --type names (all by default; mutationKinds has checked the names)
func kinds(types []string) variants.Kinds {
	k, _ := variants.ParseKinds(types)
	return k
}

// aminoAcidFlagsWithoutAnnotation writes a warning for each of --append-nuc, --group-aa, --protein-level and
// --protein-names given without an annotation: they change how amino acid changes are written, and there are
// none without one. It is not an
// error, as the output is still what was asked for otherwise.
func aminoAcidFlagsWithoutAnnotation(cmd *cobra.Command) error {
	if annotationGiven(cmd) {
		return nil
	}
	for _, f := range []string{"append-nuc", "group-aa", "protein-level", "protein-names"} {
		if cmd.Flags().Changed(f) {
			io.WriteString(gfio.Stderr, "warning: --"+f+" has no effect without an annotation (it changes how amino acid changes are written)\n")
		}
	}
	return nil
}
