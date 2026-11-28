package variants

// Proteins below the level of the CDS: the peptides a CDS's product is cut into (mature peptides, signal
// peptides and precursors), and the reporting of amino acid changes under them (see ProteinOptions).

import (
	"errors"
	"fmt"
	"io"
	"slices"
	"strconv"
	"strings"

	"github.com/virus-evolution/gofasta/internal/genbank"
	"github.com/virus-evolution/gofasta/internal/gff"
	"github.com/virus-evolution/gofasta/internal/gfio"
)

// ProteinLevel is the level amino acid changes are reported at
type ProteinLevel uint8

const (
	// LevelLowest reports each codon under the smallest annotated protein that contains it in frame (a
	// mature peptide, signal peptide or precursor of its CDS), or under the CDS if none does
	LevelLowest ProteinLevel = iota
	// LevelCDS reports every codon under its CDS
	LevelCDS
)

// ProteinNames says what proteins are named in amino acid changes
type ProteinNames uint8

const (
	// NamesAnnotation names a CDS by its gene, else its locus tag, else its protein ID (GFF3: gene, locus_tag,
	// Name), and a peptide by its product, else its protein ID (GFF3: else its Name)
	NamesAnnotation ProteinNames = iota
	// NamesID names every protein by its protein ID, else its product
	NamesID
)

// ProteinOptions are the --protein-level and --protein-names choices; the zero value is the default
type ProteinOptions struct {
	Level ProteinLevel
	Names ProteinNames
}

// ParseProteinOptions reads the values of --protein-level and --protein-names
func ParseProteinOptions(level, names string) (ProteinOptions, error) {
	var o ProteinOptions
	switch strings.ToLower(level) {
	case "lowest":
		o.Level = LevelLowest
	case "cds":
		o.Level = LevelCDS
	default:
		return o, errors.New("--protein-level must be lowest or cds, got " + strconv.Quote(level))
	}
	switch strings.ToLower(names) {
	case "annotation":
		o.Names = NamesAnnotation
	case "id":
		o.Names = NamesID
	default:
		return o, errors.New("--protein-names must be annotation or id, got " + strconv.Quote(names))
	}
	return o, nil
}

// A peptide is a protein made by cutting up a CDS's product: a mature peptide, signal peptide or precursor
// (GenBank mat_peptide, sig_peptide, proprotein; GFF3 mature_protein_region_of_CDS,
// signal_peptide_region_of_CDS, propeptide_region_of_CDS)
type peptide struct {
	name    string // its own name for the options in use ("": none, so the CDS's)
	id      string // its protein ID
	pos     []int  // its 1-based reference positions, 5' to 3'
	strand  int
	gffRows []gff.Feature // its rows, for a GFF3 peptide
	label   string        // for messages
}

// peptideTypes are the feature types of peptides, in GenBank and in GFF3
var (
	genbankPeptideTypes = []string{"mat_peptide", "sig_peptide", "proprotein"}
	gffPeptideTypes     = []string{"mature_protein_region_of_CDS", "signal_peptide_region_of_CDS", "propeptide_region_of_CDS"}
)

// A protein is one of a CDS's peptides, as it reports the CDS's codons: its name, and the CDS codon (0-based)
// it starts at
type protein struct {
	name  string
	first int
}

// genbankPeptides returns the peptides of a GenBank record, in file order (a pseudogene's are left out)
func genbankPeptides(gb genbank.Genbank, refLength int, names ProteinNames) ([]peptide, error) {
	peps := make([]peptide, 0)
	for _, f := range gb.FEATURES {
		if !slices.Contains(genbankPeptideTypes, f.Feature) || f.HasAttribute("pseudo") || f.HasAttribute("pseudogene") {
			continue
		}
		label := "genbank " + f.Feature + " at " + strings.TrimSpace(f.Location.String())
		pos, err := f.Location.GetPositions()
		if err != nil {
			return nil, fmt.Errorf("%s: %w", label, err)
		}
		if slices.Min(pos) < 1 || slices.Max(pos) > refLength {
			return nil, errors.New(label + ": not within the reference sequence (length " + strconv.Itoa(refLength) + ")")
		}
		reverse, err := f.Location.IsReverse()
		if err != nil {
			return nil, fmt.Errorf("%s: %w", label, err)
		}
		p := peptide{id: f.Value("protein_id"), pos: pos, strand: 1, label: label}
		if reverse {
			p.strand = -1
		}
		p.name = peptideName(names, "", f.Value("product"), p.id)
		peps = append(peps, p)
	}
	return peps, nil
}

// gffPeptides returns the peptides of a GFF3 annotation, one for each group of rows (rows that share an ID),
// in file order
func gffPeptides(groups [][]gff.Feature, refSeqDegapped string, circular bool, names ProteinNames) ([]peptide, error) {
	peps := make([]peptide, 0, len(groups))
	for _, fs := range groups {
		label := gffCDSLabel(fs)
		label = "gff " + fs[0].Type + strings.TrimPrefix(label, "gff CDS")
		pos, strand, err := gffPositions(fs, label, len(refSeqDegapped), circular)
		if err != nil {
			return nil, err
		}
		attr := func(tag string) string {
			if v := fs[0].Attributes[tag]; len(v) > 0 {
				return v[0]
			}
			return ""
		}
		p := peptide{id: attr("protein_id"), pos: pos, strand: strand, gffRows: fs, label: label}
		p.name = peptideName(names, attr("Name"), attr("product"), p.id)
		peps = append(peps, p)
	}
	return peps, nil
}

// peptideName is the name a peptide is reported under for the options names: with NamesAnnotation its
// product, else its protein ID, else its gffName (a GFF3 Name, last as for a CDS row; NCBI's GFF3 peptides have
// none); with NamesID its protein ID, else its product, else its gffName. "" (none of them) means the CDS's name.
func peptideName(names ProteinNames, gffName, product, id string) string {
	order := []string{product, id, gffName}
	if names == NamesID {
		order = []string{id, product, gffName}
	}
	for _, n := range order {
		if n != "" {
			return n
		}
	}
	return ""
}

// withoutRepeats returns the peptides with the same positions as an earlier one left out (NCBI's SARS-CoV-2
// annotation has nsp1 to nsp10 twice, once for each of the two polyproteins)
func withoutRepeats(peps []peptide) []peptide {
	out := peps[:0:0]
	for _, p := range peps {
		if !slices.ContainsFunc(out, func(q peptide) bool { return slices.Equal(q.pos, p.pos) }) {
			out = append(out, p)
		}
	}
	return out
}

// inFrame returns the codon (0-based) of CDS r that peptide p starts at, if p lies in r in frame: its
// positions are a run of r's, starting at the first base of a codon
func inFrame(r Region, p peptide) (int, bool) {
	if p.strand != r.Strand || len(p.pos) < 3 {
		return 0, false
	}
	for i, x := range r.Positions {
		if x == p.pos[0] && i%3 == 0 && i+len(p.pos) <= len(r.Positions) && slices.Equal(r.Positions[i:i+len(p.pos)], p.pos) {
			return i / 3, true
		}
	}
	return 0, false
}

// attachProteins gives each CDS the peptides that lie in it in frame, and, for each of its codons, the
// smallest of them that contain it (those that contain no other that also contains it), for LevelLowest. It
// returns the peptides that lie in no CDS.
func attachProteins(cds []Region, peps []peptide) []peptide {
	used := make([]bool, len(peps))
	for k := range cds {
		r := &cds[k]
		type span struct{ pep, first, last int } // codons first..last of r
		spans := make([]span, 0)
		for j, p := range peps {
			if first, ok := inFrame(*r, p); ok {
				spans = append(spans, span{j, first, first + len(p.pos)/3 - 1})
				used[j] = true
			}
		}
		if len(spans) == 0 {
			continue
		}
		r.proteins = make([]protein, len(spans))
		for i, s := range spans {
			name := peps[s.pep].name
			if name == "" {
				name = r.Name
			}
			r.proteins[i] = protein{name: name, first: s.first}
		}
		r.codonProteins = make([][]int32, len(r.Positions)/3)
		for c := range r.codonProteins {
			for i, s := range spans {
				if c < s.first || c > s.last {
					continue
				}
				// a span that contains a smaller one that also covers c is not the lowest level
				smaller := slices.ContainsFunc(spans, func(t span) bool {
					return t != s && t.first <= c && c <= t.last && s.first <= t.first && t.last <= s.last
				})
				if !smaller {
					r.codonProteins[c] = append(r.codonProteins[c], int32(i))
				}
			}
		}
	}
	unused := make([]peptide, 0)
	for j, p := range peps {
		if !used[j] {
			unused = append(unused, p)
		}
	}
	return unused
}

// cdsNameForOptions renames a CDS for NamesID: its protein ID, else its product, else its own name; a CDS
// without a name (a GFF3 CDS that is not reported) keeps none
func cdsNameForOptions(r *Region, names ProteinNames) {
	if names != NamesID || r.Name == "" {
		return
	}
	if r.ID != "" {
		r.Name = r.ID
	} else if r.Product != "" {
		r.Name = r.Product
	}
}

// finishRegions completes the CDSs of an annotation for the options: names them, tells apart proteins that
// share a name (nameApart), and, for LevelLowest, gives each CDS its peptides. Peptides that lie in no CDS
// are made CDSs by asCDS (GFF3, as such rows always have been), or skipped with a warning if asCDS is nil
// (GenBank). It returns the CDSs that are reported (the unnamed ones that have peptides included, for
// LevelLowest) and all of them, named or not, for the positions that are not coding.
func finishRegions(cds []Region, peps []peptide, opts ProteinOptions, asCDS func(peptide) (Region, error)) ([]Region, []Region, error) {
	for k := range cds {
		cdsNameForOptions(&cds[k], opts.Names)
	}
	peps = withoutRepeats(peps)
	// the peptides that lie in no CDS, found as for LevelLowest whatever the level
	probe := slices.Clone(cds)
	unused := attachProteins(probe, peps)
	for _, p := range unused {
		if asCDS == nil {
			io.WriteString(gfio.Stderr, "warning: skipping "+p.label+": it does not lie in frame within a CDS\n")
			continue
		}
		r, err := asCDS(p)
		if errors.Is(err, errNotWholeCodons) {
			skipCDS(err)
			continue
		}
		if err != nil {
			return nil, nil, err
		}
		cds = append(cds, r)
	}
	inPeptides := slices.DeleteFunc(slices.Clone(peps), func(p peptide) bool {
		return slices.ContainsFunc(unused, func(u peptide) bool { return slices.Equal(u.pos, p.pos) })
	})

	// names shared by proteins that start at different codons are told apart: the CDSs that are reported
	// and, for LevelLowest, the peptides with names of their own
	items := make([]nameItem, 0, len(cds)+len(inPeptides))
	for k := range cds {
		if cds[k].Name != "" {
			items = append(items, nameItem{&cds[k].Name, cds[k].ID, cds[k].Positions[0], cds[k].Strand})
		}
	}
	if opts.Level == LevelLowest {
		for k := range inPeptides {
			if inPeptides[k].name != "" {
				items = append(items, nameItem{&inPeptides[k].name, inPeptides[k].id, inPeptides[k].pos[0], inPeptides[k].strand})
			}
		}
	}
	nameApart(items)

	all := cds
	if opts.Level == LevelLowest {
		attachProteins(cds, inPeptides)
	}
	reported := make([]Region, 0, len(cds))
	for _, r := range cds {
		if r.Name != "" || r.codonProteins != nil {
			reported = append(reported, r)
		}
	}
	return reported, all, nil
}

// remap reports the amino acid changes vs[from:] that CDS r gave under its proteins (see attachProteins):
// each under the smallest proteins that contain its codon, renamed and numbered from the protein's start,
// once for each if there are several; under r itself if none does, or not at all if r has no name. The
// changes of one indel window keep their group (Variant.Group, for --group-aa) if they are all under the
// same proteins, and are written one by one if not.
func (r *Region) remap(vs []Variant, from int) []Variant {
	if r.codonProteins == nil {
		return vs
	}
	targets := func(v *Variant) []int32 {
		if c := v.Residue - 1; c >= 0 && c < len(r.codonProteins) {
			return r.codonProteins[c]
		}
		return nil
	}
	// the groups whose changes are under different proteins
	var groupTargets map[*Variant][]int32
	var mixed map[*Variant]bool
	for i := from; i < len(vs); i++ {
		v := &vs[i]
		if v.Kind != KindAA || v.Group == nil {
			continue
		}
		if groupTargets == nil {
			groupTargets, mixed = make(map[*Variant][]int32), make(map[*Variant]bool)
		}
		if t, ok := groupTargets[v.Group]; !ok {
			groupTargets[v.Group] = targets(v)
		} else if !slices.Equal(t, targets(v)) {
			mixed[v.Group] = true
		}
	}
	type groupKey struct {
		g *Variant
		t int32
	}
	var regrouped map[groupKey]*Variant
	onProtein := func(v Variant, t int32) Variant {
		p := r.proteins[t]
		v.Feature, v.Residue = p.name, v.Residue-p.first
		if v.Group != nil {
			if regrouped == nil {
				regrouped = make(map[groupKey]*Variant)
			}
			k := groupKey{v.Group, t}
			g, ok := regrouped[k]
			if !ok {
				c := *v.Group
				c.Feature, c.Residue = p.name, c.Residue-p.first
				g = &c
				regrouped[k] = g
			}
			v.Group = g
		}
		return v
	}
	var extra []Variant
	end, w := len(vs), from
	for i := from; i < end; i++ {
		v := vs[i]
		if v.Kind == KindAA {
			if v.Group != nil && mixed[v.Group] {
				v.Group = nil
			}
			ts := targets(&v)
			if len(ts) == 0 && r.Name == "" {
				continue
			}
			if len(ts) > 0 {
				base := v
				v = onProtein(base, ts[0])
				for _, t := range ts[1:] {
					extra = append(extra, onProtein(base, t))
				}
			}
		}
		vs[w] = v
		w++
	}
	return append(vs[:w], extra...)
}

// A nameItem is a protein's name (to change if needed), its unique identifier, and the reference position
// and strand of its first coding base, for nameApart
type nameItem struct {
	name   *string
	id     string
	first  int
	strand int
}
