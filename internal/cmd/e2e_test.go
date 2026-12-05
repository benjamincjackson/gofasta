package cmd

import (
	"bytes"
	"context"
	"errors"
	"flag"
	"fmt"
	"io"
	"io/fs"
	"os"
	"os/exec"
	"path/filepath"
	"sort"
	"strings"
	"testing"
	"time"
)

// End-to-end tests: each case runs gofasta (this test binary, re-executed as the command line
// program) in a fresh directory holding copies of testdata/e2e/inputs, and compares its exit
// code, stdout, stderr and any files it writes with testdata/e2e/golden/<case>.txt (only the
// exit code and stderr when it fails).
// Regenerate the golden files with: go test ./cmd -run TestEndToEnd -update
// The inputs are written by testdata/e2e/make_inputs.py (needs Biopython), except query.csv and
// target.csv, which are the output of gofasta updown list for query.fasta and target.fasta, and
// target_bad.csv, which is target.csv with two malformed lines added, and target_badfields.csv, which is
// target.csv with lines of too few and too many fields added (the last one cut off).

var updateGolden = flag.Bool("update", false, "rewrite the end-to-end golden files")

const e2eExecEnv = "GOFASTA_E2E_EXEC"

func TestMain(m *testing.M) {
	if os.Getenv(e2eExecEnv) == "1" {
		Execute()
		os.Exit(0)
	}
	os.Exit(m.Run())
}

type e2eCase struct {
	name  string
	args  []string
	stdin string // input file to use as stdin, if any
	pipe  bool   // stdin is a pipe, not the file itself (so /dev/stdin, given as a path, is a pipe)
	// threadsFlag, if set, names a threads flag: the case is also run with it set to 4 and
	// must give exactly the same result
	threadsFlag string
}

var e2eCases = []e2eCase{

	// variants
	{name: "variants_gb", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb"}, threadsFlag: "-T"},
	{name: "variants_gff", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gff"}, threadsFlag: "-T"},
	{name: "variants_stdin", args: []string{"variants", "--reference-id", "ref", "-a", "ref.gb"}, stdin: "msa.fasta"},
	{name: "variants_stdin_reference_not_first", args: []string{"variants", "--reference-id", "q1", "-a", "ref.gb"}, stdin: "msa.fasta"},
	{name: "required_closest_query", args: []string{"closest", "--target", "target.fasta"}},
	{name: "required_closest_target", args: []string{"closest", "--query", "query.fasta"}},
	{name: "required_updown_list_root", args: []string{"updown", "list", "-q", "query.fasta"}},
	{name: "required_topranking_query_target", args: []string{"updown", "topranking", "--size-total", "2"}},
	{name: "required_topa_reference", args: []string{"sam", "toPairAlign", "-s", "aln.sam", "-o", "stdout"}},
	{name: "gzip_variants_gb", args: []string{"variants", "-q", "msa.fasta.gz", "--reference-id", "ref", "-a", "ref.gb.gz"}},
	{name: "gzip_closest_n", args: []string{"closest", "--query", "query.fasta.gz", "--target", "target.fasta.gz", "-n", "2"}},
	{name: "gzip_updown_topranking_csv", args: []string{"updown", "topranking", "--query", "query.csv.gz", "--target", "target.csv.gz", "--size-total", "4"}},
	{name: "gzip_sam_toma_stdin", args: []string{"sam", "toMultiAlign"}, stdin: "aln.sam.gz"},
	{name: "variants_genbank_flag", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "--genbank", "annotation_gb.txt"}},
	{name: "variants_gff_flag", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "--gff", "annotation_gff.txt"}},
	{name: "variants_gff_stdin", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "--gff", "stdin"}, stdin: "ref.gff"},
	{name: "variants_two_stdin", args: []string{"variants", "--reference-id", "ref", "--gff", "stdin"}, stdin: "ref.gff"},
	{name: "variants_two_annotations", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb", "--gff", "ref.gff"}},
	{name: "variants_no_annotation", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref"}},
	{name: "sam_variants_genbank_flag", args: []string{"sam", "variants", "-s", "aln.sam", "-r", "ref.fasta", "--genbank", "annotation_gb.txt"}},
	// without an annotation: nucleotide changes, deletions and insertions only
	{name: "variants_reference_fasta", args: []string{"variants", "-q", "msa.fasta", "-r", "ref.fasta"}, threadsFlag: "-T"},
	{name: "variants_reference_fasta_aggregate", args: []string{"variants", "-q", "msa.fasta", "-r", "ref.fasta", "--aggregate"}},
	{name: "variants_reference_fasta_stdin", args: []string{"variants", "-q", "msa.fasta", "-r", "stdin"}, stdin: "ref.fasta"},
	{name: "variants_reference_fasta_badrow", args: []string{"variants", "-q", "msa_badrow.fasta", "-r", "ref.fasta"}},
	{name: "variants_reference_fasta_gb", args: []string{"variants", "-q", "msa.fasta", "-r", "ref.fasta", "-a", "ref.gb"}},
	{name: "variants_gb_peptides", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref_peptides.gb"}, threadsFlag: "-T"},
	{name: "variants_gff_peptides", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref_peptides.gff"}},
	{name: "variants_gb_peptides_cds", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref_peptides.gb", "--protein-level", "cds"}},
	{name: "variants_gb_peptides_ids", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref_peptides.gb", "--protein-names", "id"}},
	{name: "variants_gff_peptides_ids", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref_peptides.gff", "--protein-names", "id"}},
	{name: "variants_protein_level_bad", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref_peptides.gb", "--protein-level", "highest"}},
	{name: "variants_protein_names_bad", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref_peptides.gb", "--protein-names", "product"}},
	{name: "variants_protein_flags_no_annotation", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "--protein-level", "cds", "--protein-names", "id"}},
	{name: "sam_variants_gb_peptides", args: []string{"sam", "variants", "-s", "aln.sam", "-r", "ref.fasta", "-a", "ref_peptides.gb"}, threadsFlag: "-T"},
	{name: "sam_variants_gb_peptides_cds", args: []string{"sam", "variants", "-s", "aln.sam", "-r", "ref.fasta", "-a", "ref_peptides.gb", "--protein-level", "cds"}},
	{name: "variants_gb_same_name", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref_samename.gb"}},
	{name: "variants_reference_fasta_aligned", args: []string{"variants", "-q", "aligned.fasta", "-r", "ref.fasta", "-a", "ref.gb"}},
	{name: "variants_reference_fasta_short_gb", args: []string{"variants", "-q", "msa.fasta", "-r", "ref_short.fasta", "-a", "ref.gb"}},
	{name: "sam_variants_reference_fasta_short_gb", args: []string{"sam", "variants", "-s", "aln.sam", "-r", "ref_short.fasta", "-a", "ref.gb"}},
	{name: "variants_reference_fasta_all_bad", args: []string{"variants", "-q", "msa.fasta", "-r", "ref_short.fasta"}},
	{name: "variants_reference_fasta_msa_stdin", args: []string{"variants", "-r", "ref.fasta"}, stdin: "msa.fasta"},
	{name: "snps_removed", args: []string{"snps", "-r", "ref.fasta", "-q", "msa.fasta", "--hard-gaps"}},
	{name: "variants_reference_both", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-r", "ref.fasta"}},
	{name: "variants_no_reference", args: []string{"variants", "-q", "msa.fasta"}},
	// "-" is stdin for an input and stdout for an output; at most one input on stdin, in every command
	{name: "dash_stdin_variants", args: []string{"variants", "-q", "-", "-r", "ref.fasta", "-o", "-"}, stdin: "msa.fasta"},
	{name: "dash_stdout_sam_topa", args: []string{"sam", "toPairAlign", "-s", "aln.sam", "-r", "ref.fasta", "-o", "-"}},
	{name: "two_stdin_updown_list", args: []string{"updown", "list", "-r", "-"}, stdin: "ref.fasta"},
	{name: "two_stdin_closest", args: []string{"closest", "--query", "stdin", "--target", "-"}, stdin: "query.fasta"},
	{name: "two_stdin_sam_topa", args: []string{"sam", "toPairAlign", "-r", "stdin", "-o", "stdout"}, stdin: "ref.fasta"},
	// every command's help, so that a change to any flag (name, short form, default, description) shows up
	{name: "help_root", args: []string{"--help"}},
	{name: "help_closest", args: []string{"closest", "--help"}},
	{name: "help_variants", args: []string{"variants", "--help"}},
	{name: "help_sam", args: []string{"sam", "--help"}},
	{name: "help_sam_toma", args: []string{"sam", "toMultiAlign", "--help"}},
	{name: "help_sam_topa", args: []string{"sam", "toPairAlign", "--help"}},
	{name: "help_sam_variants", args: []string{"sam", "variants", "--help"}},
	{name: "help_updown", args: []string{"updown", "--help"}},
	{name: "help_updown_list", args: []string{"updown", "list", "--help"}},
	{name: "help_updown_topranking", args: []string{"updown", "topranking", "--help"}},
	{name: "help_licences", args: []string{"licences", "--help"}},
	{name: "variants_gb_two_records", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref_tworecords.gb"}},
	{name: "variants_csv", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb", "--csv"}},
	{name: "variants_aggregate_csv", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb", "--aggregate", "--csv"}},
	{name: "sam_variants_csv", args: []string{"sam", "variants", "-s", "aln.sam", "-r", "ref.fasta", "-a", "ref.gb", "--csv"}},
	{name: "closest_csv", args: []string{"closest", "-q", "query.fasta", "-t", "target.fasta", "--csv"}},
	{name: "closest_n_table_csv", args: []string{"closest", "-q", "query.fasta", "-t", "target.fasta", "-n", "2", "--table", "--csv"}},
	{name: "updown_list_csv", args: []string{"updown", "list", "-r", "ref.fasta", "-q", "msa.fasta", "--csv"}},
	{name: "updown_topranking_csv_output", args: []string{"updown", "topranking", "-q", "query.csv", "-t", "target.csv", "--size-total", "4", "--csv"}},
	{name: "variants_outfile_csv", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb", "-o", "out.csv"}},
	{name: "variants_outfile_tsv", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb", "-o", "OUT.TSV"}},
	{name: "variants_csv_outfile_tsv", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb", "--csv", "-o", "out.tsv"}},
	{name: "updown_topranking_tsv_inputs", args: []string{"updown", "topranking", "-q", "query.tsv", "-t", "target.tsv", "--size-total", "4"}},
	{name: "variants_type_aa", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb", "--type", "aa", "--append-nuc"}},
	{name: "variants_type_nuc_del", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb", "--type", "nuc,del"}},
	{name: "variants_type_repeated", args: []string{"variants", "-q", "msa_ins.fasta", "--reference-id", "ref", "-a", "ref.gb", "--type", "ins", "--type", "del"}},
	{name: "variants_type_group_aa", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb", "--type", "nuc", "--group-aa"}},
	{name: "variants_type_aggregate", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb", "--type", "aa", "--aggregate"}},
	{name: "variants_type_bad", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb", "--type", "snp"}},
	{name: "variants_type_aa_no_annotation", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "--type", "aa,del"}},
	{name: "variants_type_no_annotation", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "--type", "nuc, del"}},
	{name: "variants_type_empty", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb", "--type", "aa,"}},
	{name: "variants_type_ins_no_gaps", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb", "--type", "ins"}},
	{name: "variants_type_ins", args: []string{"variants", "-q", "msa_ins.fasta", "--reference-id", "ref", "--type", "ins"}},
	{name: "variants_aa_flags_no_annotation", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "--append-nuc", "--group-aa"}},
	{name: "variants_stray_argument", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb", "--type", "aa", "del"}},
	{name: "sam_toma_stray_argument", args: []string{"sam", "toMultiAlign", "-s", "aln.sam", "aligned.fasta"}},
	{name: "sam_variants_no_annotation", args: []string{"sam", "variants", "-s", "aln.sam", "-r", "ref.fasta"}, threadsFlag: "-T"},
	{name: "sam_variants_no_annotation_aggregate", args: []string{"sam", "variants", "-s", "aln.sam", "-r", "ref.fasta", "--aggregate"}},
	{name: "sam_variants_no_annotation_no_reference", args: []string{"sam", "variants", "-s", "aln.sam"}},
	{name: "sam_variants_no_annotation_type_aa", args: []string{"sam", "variants", "-s", "aln.sam", "-r", "ref.fasta", "--type", "aa"}},
	{name: "sam_variants_type", args: []string{"sam", "variants", "-s", "aln.sam", "-r", "ref.fasta", "-a", "ref.gb", "--type", "del,ins"}},
	{name: "variants_gb_locus_tag", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref_locustag.gb"}},
	{name: "variants_gb_circular", args: []string{"variants", "-q", "msa_circular.fasta", "--reference-id", "ref", "-a", "ref_circular.gb"}},
	{name: "variants_gff_circular", args: []string{"variants", "-q", "msa_circular.fasta", "--reference-id", "ref", "-a", "ref_circular.gff"}},
	{name: "variants_gb_skipped_cds", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref_editing.gb"}},
	{name: "variants_gff_skipped_cds", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref_editing.gff"}},
	{name: "variants_append_snps", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb", "--append-nuc"}},
	{name: "variants_group_aa", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb", "--group-aa", "--append-nuc"}, threadsFlag: "-T"},
	{name: "variants_group_aa_aggregate", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb", "--group-aa", "--aggregate"}},
	{name: "variants_aggregate", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb", "--aggregate"}, threadsFlag: "-T"},
	{name: "variants_aggregate_threshold", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb", "--aggregate", "--threshold", "0.2", "--append-nuc"}},
	{name: "variants_start_end", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb", "--start", "10", "--end", "90"}},
	{name: "variants_insertions", args: []string{"variants", "-q", "msa_ins.fasta", "--reference-id", "ref", "-a", "ref.gb"}, threadsFlag: "-T"},
	{name: "variants_outfile", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref.gb", "-o", "out.csv"}},
	{name: "variants_ref_not_found", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "nosuchref", "-a", "ref.gb"}},
	{name: "variants_badrow", args: []string{"variants", "-q", "msa_badrow.fasta", "--reference-id", "ref", "-a", "ref.gb"}, threadsFlag: "-T"},
	{name: "variants_badnuc", args: []string{"variants", "-q", "msa_badnuc.fasta", "--reference-id", "ref", "-a", "ref.gb"}, threadsFlag: "-T"},
	{name: "variants_badnuc_strict", args: []string{"variants", "-q", "msa_badnuc.fasta", "--reference-id", "ref", "-a", "ref.gb", "--strict"}},
	{name: "variants_badrow_strict", args: []string{"variants", "-q", "msa_badrow.fasta", "--reference-id", "ref", "-a", "ref.gb", "--strict"}},
	{name: "variants_aggregate_badrow", args: []string{"variants", "-q", "msa_badrow.fasta", "--reference-id", "ref", "-a", "ref.gb", "--aggregate"}, threadsFlag: "-T"},
	{name: "variants_ref_after_bad", args: []string{"variants", "-q", "msa_badnuc.fasta", "--reference-id", "q8", "-a", "ref.gb"}},
	// a record with an empty name is a query like any other, without --reference-id as with it
	{name: "variants_empty_name", args: []string{"variants", "-q", "msa_emptyname.fasta", "-r", "ref.fasta"}},
	{name: "variants_empty_name_aggregate", args: []string{"variants", "-q", "msa_emptyname.fasta", "-r", "ref.fasta", "--aggregate"}},
	{name: "variants_empty_name_reference_id", args: []string{"variants", "-q", "msa_emptyname.fasta", "--reference-id", "ref"}},
	// a GenBank file without a sequence (ORIGIN), with the reference given separately; without one, an error
	{name: "variants_gb_no_origin", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ref_noorigin.gb"}},
	{name: "variants_gb_no_origin_no_reference", args: []string{"variants", "-q", "aligned.fasta", "-a", "ref_noorigin.gb"}},
	{name: "sam_variants_gb_no_origin", args: []string{"sam", "variants", "-s", "aln.sam", "-r", "ref.fasta", "-a", "ref_noorigin.gb"}},
	{name: "variants_stdin_badnuc", args: []string{"variants", "--reference-id", "ref", "-a", "ref.gb"}, stdin: "msa_badnuc.fasta"},
	{name: "variants_empty", args: []string{"variants", "-q", "empty.fasta", "--reference-id", "ref", "-a", "ref.gb"}},
	{name: "variants_bad_suffix", args: []string{"variants", "-q", "msa.fasta", "--reference-id", "ref", "-a", "ignore.txt"}},

	// closest
	{name: "closest_n", args: []string{"closest", "--query", "query.fasta", "--target", "target.fasta", "-n", "2"}, threadsFlag: "-T"},
	{name: "closest_short_flags", args: []string{"closest", "-q", "query.fasta", "-t", "target.fasta", "-n", "2", "-T", "1"}},
	{name: "closest_default", args: []string{"closest", "--query", "query.fasta", "--target", "target.fasta"}, threadsFlag: "-T"},
	{name: "closest_d", args: []string{"closest", "--query", "query.fasta", "--target", "target.fasta", "-d", "0.02"}, threadsFlag: "-T"},
	{name: "closest_d_inf", args: []string{"closest", "--query", "query.fasta", "--target", "target.fasta", "-d", "inf"}},
	{name: "closest_n_table", args: []string{"closest", "--query", "query.fasta", "--target", "target.fasta", "-n", "2", "--table"}},
	{name: "closest_snp", args: []string{"closest", "--query", "query.fasta", "--target", "target.fasta", "-m", "snp", "-n", "3"}, threadsFlag: "-T"},
	{name: "closest_tn93", args: []string{"closest", "--query", "query.fasta", "--target", "target.fasta", "-m", "tn93", "-n", "3"}, threadsFlag: "-T"},
	{name: "closest_badnuc_target", args: []string{"closest", "--query", "query.fasta", "--target", "msa_badnuc.fasta", "-n", "1"}},
	{name: "closest_badnuc_target_strict", args: []string{"closest", "--query", "query.fasta", "--target", "msa_badnuc.fasta", "-n", "1", "--strict"}},
	{name: "closest_badrow_target", args: []string{"closest", "--query", "query.fasta", "--target", "msa_badrow.fasta", "-n", "2"}, threadsFlag: "-T"},
	{name: "closest_bad_queries", args: []string{"closest", "--query", "msa_badrow.fasta", "--target", "target.fasta"}, threadsFlag: "-T"},
	{name: "closest_bad_queries_strict", args: []string{"closest", "--query", "msa_badnuc.fasta", "--target", "target.fasta", "--strict"}},
	{name: "closest_empty_query", args: []string{"closest", "--query", "empty.fasta", "--target", "target.fasta", "-n", "1"}},

	// updown
	{name: "updown_list", args: []string{"updown", "list", "-r", "ref.fasta", "-q", "msa.fasta"}},
	{name: "updown_list_aligned", args: []string{"updown", "list", "-r", "ref.fasta", "-q", "aligned.fasta"}},
	{name: "updown_list_stdin", args: []string{"updown", "list", "-r", "ref.fasta"}, stdin: "msa.fasta"},
	{name: "updown_list_badnuc", args: []string{"updown", "list", "-r", "ref.fasta", "-q", "msa_badnuc.fasta"}},
	{name: "updown_list_badnuc_strict", args: []string{"updown", "list", "-r", "ref.fasta", "-q", "msa_badnuc.fasta", "--strict"}},
	{name: "updown_topranking_bad_target", args: []string{"updown", "topranking", "-r", "ref.fasta", "--query", "query.fasta", "--target", "msa_badrow.fasta", "--size-total", "4"}},
	{name: "updown_topranking_bad_csv_target", args: []string{"updown", "topranking", "--query", "query.csv", "--target", "target_bad.csv", "--size-total", "4"}},
	{name: "updown_topranking_bad_csv_query", args: []string{"updown", "topranking", "--query", "target_bad.csv", "--target", "target.csv", "--size-total", "4"}},
	{name: "updown_topranking_csv_wrong_fields", args: []string{"updown", "topranking", "--query", "query.csv", "--target", "target_badfields.csv", "--size-total", "4"}},
	{name: "updown_topranking_csv_wrong_fields_query", args: []string{"updown", "topranking", "--query", "target_badfields.csv", "--target", "target.csv", "--size-total", "4"}},
	{name: "updown_topranking_csv_wrong_fields_strict", args: []string{"updown", "topranking", "--query", "query.csv", "--target", "target_badfields.csv", "--size-total", "4", "--strict"}},
	{name: "updown_topranking_bad_csv_strict", args: []string{"updown", "topranking", "--query", "query.csv", "--target", "target_bad.csv", "--size-total", "4", "--strict"}},
	{name: "updown_topranking_fasta", args: []string{"updown", "topranking", "-r", "ref.fasta", "--query", "query.fasta", "--target", "target.fasta", "--size-total", "4"}},
	{name: "updown_topranking_short_flags", args: []string{"updown", "topranking", "-r", "ref.fasta", "-q", "query.fasta", "-t", "target.fasta", "--size-total", "4"}},
	{name: "updown_topranking_size_override", args: []string{"updown", "topranking", "--query", "query.csv", "--target", "target.csv", "--size-total", "4", "--size-up", "1"}},
	{name: "updown_topranking_dist_override", args: []string{"updown", "topranking", "--query", "query.csv", "--target", "target.csv", "--dist-all", "3", "--dist-up", "1"}},
	{name: "updown_topranking_push", args: []string{"updown", "topranking", "--query", "query.csv", "--target", "target.csv", "--dist-push", "1", "--table"}},
	{name: "updown_topranking_push_size_dist", args: []string{"updown", "topranking", "--query", "query.csv", "--target", "target.csv", "--size-total", "4", "--dist-all", "2", "--dist-push", "1"}},
	{name: "updown_topranking_push_size", args: []string{"updown", "topranking", "--query", "query.csv", "--target", "target.csv", "--size-total", "4", "--dist-push", "1"}},
	{name: "updown_topranking_push_dist_up", args: []string{"updown", "topranking", "--query", "query.csv", "--target", "target.csv", "--dist-up", "3", "--dist-push", "2", "--table"}},
	{name: "updown_topranking_table", args: []string{"updown", "topranking", "-r", "ref.fasta", "--query", "query.fasta", "--target", "target.fasta", "--size-total", "4", "--table"}},
	{name: "updown_topranking_ignore", args: []string{"updown", "topranking", "-r", "ref.fasta", "--query", "query.fasta", "--target", "target.fasta", "--size-total", "4", "--ignore", "ignore.txt"}},
	{name: "updown_topranking_ignore_crlf", args: []string{"updown", "topranking", "-r", "ref.fasta", "--query", "query.fasta", "--target", "target.fasta", "--size-total", "4", "--ignore", "ignore_crlf.txt"}},
	{name: "updown_topranking_content_types", args: []string{"updown", "topranking", "-r", "ref.fasta", "--query", "query_fasta.txt", "--target", "target_csv.txt", "--size-total", "4"}},
	{name: "updown_topranking_query_stdin", args: []string{"updown", "topranking", "-r", "ref.fasta", "--query", "-", "--target", "target.csv", "--size-total", "4"}, stdin: "query.fasta"},
	{name: "updown_topranking_not_fasta_or_csv", args: []string{"updown", "topranking", "--query", "ignore.txt", "--target", "target.csv", "--size-total", "4"}},
	{name: "updown_topranking_fasta_no_root", args: []string{"updown", "topranking", "--query", "query.fasta", "--target", "target.csv", "--size-total", "4"}},
	{name: "updown_topranking_fna_upper", args: []string{"updown", "topranking", "-r", "ref.fasta", "--query", "query.fasta", "--target", "target.FNA", "--size-total", "4"}},
	{name: "updown_topranking_csv", args: []string{"updown", "topranking", "--query", "query.csv", "--target", "target.csv", "--size-total", "4"}},
	{name: "updown_topranking_csv_query", args: []string{"updown", "topranking", "-r", "ref.fasta", "--query", "query.csv", "--target", "target.fasta", "--size-total", "4"}},
	{name: "updown_topranking_csv_target", args: []string{"updown", "topranking", "-r", "ref.fasta", "--query", "query.fasta", "--target", "target.csv", "--size-total", "4", "--table"}},
	{name: "updown_topranking_bins", args: []string{"updown", "topranking", "-r", "ref.fasta", "--query", "query.fasta", "--target", "target.fasta", "--size-up", "1", "--size-down", "1", "--size-side", "1", "--size-same", "1", "--dist-all", "3"}},

	// sam toMultiAlign
	{name: "sam_toma", args: []string{"sam", "toMultiAlign", "-s", "aln.sam"}, threadsFlag: "-T"},
	{name: "sam_toma_t_is_not_threads", args: []string{"sam", "toMultiAlign", "-s", "aln.sam", "-t", "4"}},
	{name: "sam_toma_stdin", args: []string{"sam", "toMultiAlign"}, stdin: "aln.sam"},

	// an input path that is a pipe is read like stdin, plain or gzipped
	{name: "pipe_path_sam_variants", args: []string{"sam", "variants", "-s", "/dev/stdin", "-r", "ref.fasta", "-a", "ref.gb"}, stdin: "aln.sam", pipe: true},
	{name: "pipe_path_gzip_sam_toma", args: []string{"sam", "toMultiAlign", "-s", "/dev/stdin"}, stdin: "aln.sam.gz", pipe: true},
	{name: "pipe_path_variants_reference_id", args: []string{"variants", "-q", "/dev/stdin", "--reference-id", "ref", "-a", "ref.gb"}, stdin: "msa.fasta", pipe: true},
	{name: "sam_toma_pad", args: []string{"sam", "toMultiAlign", "-s", "aln.sam", "--pad"}},
	{name: "sam_toma_start_end_pad", args: []string{"sam", "toMultiAlign", "-s", "aln.sam", "--start", "20", "--end", "100", "--pad"}},
	{name: "sam_toma_reference_rejected", args: []string{"sam", "toMultiAlign", "-s", "aln.sam", "-r", "ref.fasta"}},
	{name: "sam_toma_start_end", args: []string{"sam", "toMultiAlign", "-s", "aln.sam", "--start", "20", "--end", "100"}},
	{name: "sam_toma_start_after_end", args: []string{"sam", "toMultiAlign", "-s", "aln.sam", "--start", "100", "--end", "20"}},
	{name: "sam_toma_wrap", args: []string{"sam", "toMultiAlign", "-s", "aln.sam", "-w", "50"}},
	{name: "sam_toma_outfile", args: []string{"sam", "toMultiAlign", "-s", "aln.sam", "-o", "out.fasta"}},
	{name: "sam_toma_badrecord", args: []string{"sam", "toMultiAlign", "-s", "aln_badrecord.sam"}, threadsFlag: "-T"},
	{name: "sam_toma_badrecord_strict", args: []string{"sam", "toMultiAlign", "-s", "aln_badrecord.sam", "--strict"}},
	{name: "sam_toma_badquery", args: []string{"sam", "toMultiAlign", "-s", "aln_badquery.sam"}, threadsFlag: "-T"},
	{name: "sam_toma_badquery_strict", args: []string{"sam", "toMultiAlign", "-s", "aln_badquery.sam", "--strict"}},
	{name: "sam_toma_untidy", args: []string{"sam", "toMultiAlign", "-s", "aln_untidy.sam"}},
	{name: "sam_toma_twosq", args: []string{"sam", "toMultiAlign", "-s", "aln_twosq.sam"}},
	{name: "sam_toma_headeronly", args: []string{"sam", "toMultiAlign", "-s", "aln_headeronly.sam"}},
	{name: "sam_toma_empty", args: []string{"sam", "toMultiAlign", "-s", "empty.sam"}},
	{name: "sam_toma_otherseq", args: []string{"sam", "toMultiAlign", "-s", "aln_otherseq.sam"}, threadsFlag: "-T"},
	{name: "sam_toma_disagree", args: []string{"sam", "toMultiAlign", "-s", "aln_disagree.sam"}, threadsFlag: "-T"},
	{name: "sam_topa_disagree", args: []string{"sam", "toPairAlign", "-s", "aln_disagree.sam", "-r", "ref.fasta", "-o", "stdout"}, threadsFlag: "-T"},
	{name: "sam_variants_disagree", args: []string{"sam", "variants", "-s", "aln_disagree.sam", "-r", "ref.fasta", "-a", "ref.gb"}, threadsFlag: "-T"},
	{name: "sam_toma_equals", args: []string{"sam", "toMultiAlign", "-s", "aln_equals.sam"}, threadsFlag: "-T"},

	// sam toPairAlign
	{name: "sam_topa_stdout", args: []string{"sam", "toPairAlign", "-s", "aln.sam", "-r", "ref.fasta", "-o", "stdout"}, threadsFlag: "-T"},
	{name: "sam_topa_omitref", args: []string{"sam", "toPairAlign", "-s", "aln.sam", "-r", "ref.fasta", "-o", "stdout", "--omit-reference"}},
	{name: "sam_topa_skipins", args: []string{"sam", "toPairAlign", "-s", "aln.sam", "-r", "ref.fasta", "-o", "stdout", "--skip-insertions"}},
	{name: "sam_topa_start_end", args: []string{"sam", "toPairAlign", "-s", "aln.sam", "-r", "ref.fasta", "-o", "stdout", "--start", "20", "--end", "100"}},
	{name: "sam_topa_start_after_end", args: []string{"sam", "toPairAlign", "-s", "aln.sam", "-r", "ref.fasta", "-o", "stdout", "--start", "100", "--end", "20"}},
	{name: "sam_topa_outpath_is_input", args: []string{"sam", "toPairAlign", "-s", "aln.sam", "-r", "ref.fasta", "-o", "aln.sam"}},
	{name: "sam_topa_dir", args: []string{"sam", "toPairAlign", "-s", "aln.sam", "-r", "ref.fasta", "-o", "pairs", "-w", "60"}, threadsFlag: "-T"},
	{name: "sam_topa_dir_clash", args: []string{"sam", "toPairAlign", "-s", "aln_clash.sam", "-r", "ref.fasta", "-o", "pairs"}, threadsFlag: "-T"},
	{name: "sam_topa_dir_clash_strict", args: []string{"sam", "toPairAlign", "-s", "aln_clash.sam", "-r", "ref.fasta", "-o", "pairs", "--strict"}},
	{name: "sam_topa_badrecord", args: []string{"sam", "toPairAlign", "-s", "aln_badrecord.sam", "-r", "ref.fasta", "-o", "stdout"}},
	{name: "sam_topa_empty", args: []string{"sam", "toPairAlign", "-s", "empty.sam", "-r", "ref.fasta", "-o", "stdout"}},
	{name: "sam_topa_equals", args: []string{"sam", "toPairAlign", "-s", "aln_equals.sam", "-r", "ref.fasta", "-o", "stdout"}, threadsFlag: "-T"},
	// a reference with gaps: --start and --end are in ungapped reference coordinates, with a warning
	{name: "sam_topa_gapped_ref", args: []string{"sam", "toPairAlign", "-s", "aln_gapped.sam", "-r", "ref_gapped.fasta", "-o", "stdout"}},
	{name: "sam_topa_gapped_ref_start_end", args: []string{"sam", "toPairAlign", "-s", "aln_gapped.sam", "-r", "ref_gapped.fasta", "-o", "stdout", "--start", "10", "--end", "60"}},
	{name: "sam_topa_gapped_ref_start", args: []string{"sam", "toPairAlign", "-s", "aln_gapped.sam", "-r", "ref_gapped.fasta", "-o", "stdout", "--start", "20"}},
	{name: "sam_topa_gapped_ref_end_past_bases", args: []string{"sam", "toPairAlign", "-s", "aln_gapped.sam", "-r", "ref_gapped.fasta", "-o", "stdout", "--end", "125"}},
	{name: "sam_topa_no_outpath", args: []string{"sam", "toPairAlign", "-s", "aln.sam", "-r", "ref.fasta"}},

	// sam variants
	{name: "sam_variants_gb", args: []string{"sam", "variants", "-s", "aln.sam", "-r", "ref.fasta", "-a", "ref.gb"}, threadsFlag: "-T"},
	{name: "sam_variants_gff", args: []string{"sam", "variants", "-s", "aln.sam", "-r", "ref.fasta", "-a", "ref.gff"}, threadsFlag: "-T"},
	{name: "sam_variants_group_aa", args: []string{"sam", "variants", "-s", "aln.sam", "-r", "ref.fasta", "-a", "ref.gb", "--group-aa"}, threadsFlag: "-T"},
	{name: "sam_variants_group_aa_aggregate", args: []string{"sam", "variants", "-s", "aln.sam", "-r", "ref.fasta", "-a", "ref.gb", "--group-aa", "--aggregate"}},
	{name: "sam_variants_aggregate", args: []string{"sam", "variants", "-s", "aln.sam", "-r", "ref.fasta", "-a", "ref.gb", "--aggregate", "--append-nuc"}, threadsFlag: "-T"},
	{name: "sam_variants_ref_from_annotation", args: []string{"sam", "variants", "-s", "aln.sam", "-a", "ref.gb"}},
	{name: "sam_variants_start_end", args: []string{"sam", "variants", "-s", "aln.sam", "-r", "ref.fasta", "-a", "ref.gb", "--start", "20", "--end", "90"}},
	{name: "sam_variants_badrecord", args: []string{"sam", "variants", "-s", "aln_badrecord.sam", "-r", "ref.fasta", "-a", "ref.gb"}, threadsFlag: "-T"},
	{name: "sam_variants_badquery_aggregate", args: []string{"sam", "variants", "-s", "aln_badquery.sam", "-r", "ref.fasta", "-a", "ref.gb", "--aggregate"}, threadsFlag: "-T"},
	{name: "sam_topa_badquery_dir", args: []string{"sam", "toPairAlign", "-s", "aln_badquery.sam", "-r", "ref.fasta", "-o", "pairs"}},
	{name: "sam_variants_twosq", args: []string{"sam", "variants", "-s", "aln_twosq.sam", "-r", "ref.fasta", "-a", "ref.gb"}},
	{name: "sam_variants_empty", args: []string{"sam", "variants", "-s", "empty.sam", "-r", "ref.fasta", "-a", "ref.gb"}},
	{name: "sam_variants_otherseq", args: []string{"sam", "variants", "-s", "aln_otherseq.sam", "-r", "ref.fasta", "-a", "ref.gb"}},
	{name: "sam_variants_gapped_ref", args: []string{"sam", "variants", "-s", "aln_gapped.sam", "-r", "ref_gapped.fasta"}},
	{name: "sam_variants_equals", args: []string{"sam", "variants", "-s", "aln_equals.sam", "-r", "ref.fasta", "-a", "ref.gb"}, threadsFlag: "-T"},
}

// runE2E runs one command line in a fresh copy of the inputs and renders the result.
func runE2E(t *testing.T, args []string, stdin string, pipe bool) string {
	t.Helper()
	inputs, err := filepath.Abs(filepath.Join("testdata", "e2e", "inputs"))
	if err != nil {
		t.Fatal(err)
	}
	dir := t.TempDir()
	before := map[string]bool{}
	entries, err := os.ReadDir(inputs)
	if err != nil {
		t.Fatal(err)
	}
	for _, e := range entries {
		b, err := os.ReadFile(filepath.Join(inputs, e.Name()))
		if err != nil {
			t.Fatal(err)
		}
		if err := os.WriteFile(filepath.Join(dir, e.Name()), b, 0o644); err != nil {
			t.Fatal(err)
		}
		before[e.Name()] = true
	}

	self, err := os.Executable()
	if err != nil {
		t.Fatal(err)
	}
	ctx, cancel := context.WithTimeout(context.Background(), 60*time.Second)
	defer cancel()
	c := exec.CommandContext(ctx, self, args...)
	c.Dir = dir
	c.Env = append(os.Environ(), e2eExecEnv+"=1")
	var stdout, stderr bytes.Buffer
	c.Stdout, c.Stderr = &stdout, &stderr
	if stdin != "" {
		f, err := os.Open(filepath.Join(dir, stdin))
		if err != nil {
			t.Fatal(err)
		}
		defer f.Close()
		c.Stdin = f
		if pipe {
			// a reader that is not an *os.File is copied to the command through a pipe
			c.Stdin = struct{ io.Reader }{f}
		}
	}
	err = c.Run()
	if ctx.Err() != nil {
		t.Fatalf("%v: timed out", args)
	}
	code := 0
	var exitErr *exec.ExitError
	if errors.As(err, &exitErr) {
		code = exitErr.ExitCode()
	} else if err != nil {
		t.Fatal(err)
	}

	var b strings.Builder
	fmt.Fprintf(&b, "args: %s\n", strings.Join(args, " "))
	if stdin != "" {
		if pipe {
			fmt.Fprintf(&b, "stdin: %s (through a pipe)\n", stdin)
		} else {
			fmt.Fprintf(&b, "stdin: %s\n", stdin)
		}
	}
	fmt.Fprintf(&b, "exit: %d\n", code)
	if code != 0 {
		// how much output is written before a failure depends on goroutine timing, so only the
		// exit code and stderr are compared
		fmt.Fprintf(&b, "--- stderr\n%s", stderr.String())
		return b.String()
	}
	fmt.Fprintf(&b, "--- stdout\n%s", stdout.String())
	fmt.Fprintf(&b, "--- stderr\n%s", stderr.String())

	// any file that was not an input is an output
	var outputs []string
	err = filepath.WalkDir(dir, func(path string, d fs.DirEntry, err error) error {
		if err != nil {
			return err
		}
		rel, _ := filepath.Rel(dir, path)
		if d.IsDir() || before[rel] {
			return nil
		}
		outputs = append(outputs, rel)
		return nil
	})
	if err != nil {
		t.Fatal(err)
	}
	sort.Strings(outputs)
	for _, o := range outputs {
		content, err := os.ReadFile(filepath.Join(dir, o))
		if err != nil {
			t.Fatal(err)
		}
		fmt.Fprintf(&b, "--- file %s\n%s", filepath.ToSlash(o), content)
	}
	return b.String()
}

func TestEndToEnd(t *testing.T) {
	seen := map[string]bool{}
	for _, tc := range e2eCases {
		if seen[tc.name] {
			t.Fatalf("duplicate case name %s", tc.name)
		}
		seen[tc.name] = true
		t.Run(tc.name, func(t *testing.T) {
			t.Parallel()
			got := runE2E(t, tc.args, tc.stdin, tc.pipe)
			golden := filepath.Join("testdata", "e2e", "golden", tc.name+".txt")
			if *updateGolden {
				if err := os.MkdirAll(filepath.Dir(golden), 0o755); err != nil {
					t.Fatal(err)
				}
				if err := os.WriteFile(golden, []byte(got), 0o644); err != nil {
					t.Fatal(err)
				}
			} else {
				want, err := os.ReadFile(golden)
				if err != nil {
					t.Fatalf("%v (run with -update to create it)", err)
				}
				if got != string(want) {
					t.Errorf("output differs from %s:\n%s", golden, lineDiff(string(want), got))
				}
			}
			if tc.threadsFlag != "" {
				args := append(append([]string{}, tc.args...), tc.threadsFlag, "4")
				threaded := runE2E(t, args, tc.stdin, tc.pipe)
				// the recorded command line differs; everything after it must not
				_, a, _ := strings.Cut(got, "\n")
				_, b, _ := strings.Cut(threaded, "\n")
				if a != b {
					t.Errorf("%s 4 gives a different result:\n%s", tc.threadsFlag, lineDiff(a, b))
				}
			}
		})
	}
}

// lineDiff shows the first differing line of want and got, with a little context.
func lineDiff(want, got string) string {
	w, g := strings.Split(want, "\n"), strings.Split(got, "\n")
	for i := 0; i < len(w) || i < len(g); i++ {
		var wl, gl string
		if i < len(w) {
			wl = w[i]
		}
		if i < len(g) {
			gl = g[i]
		}
		if wl != gl {
			return fmt.Sprintf("line %d:\n  want: %q\n  got:  %q", i+1, wl, gl)
		}
	}
	return "(no line differs; check line endings)"
}
