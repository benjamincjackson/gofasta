package fasta

import (
	"bufio"
	"bytes"
	"errors"
	"io"
	"strings"
	"unicode"
)

// Errors from reading fasta files.
var (
	ErrBadlyFormedFasta = errors.New("badly formed fasta file")
	ErrEmptyFasta       = errors.New("empty fasta file")
	ErrDiffLenSeqs      = errors.New("different length sequences in input file: is this an alignment?")
)

// Reader reads fasta records one at a time
type Reader struct {
	br  *bufio.Reader
	buf []byte // the line or sequence being read, reused for each record
}

// NewReader returns a Reader that reads from f (through a 1 MiB buffer: alignments often have one long
// line per record)
func NewReader(f io.Reader) *Reader {
	return newReaderSize(f, 1<<20)
}

// newReaderSize returns a Reader that reads from f through a buffer of size bytes (at least 16)
func newReaderSize(f io.Reader, size int) *Reader {
	return &Reader{br: bufio.NewReaderSize(f, size)}
}

// trimNewline removes a trailing "\n" or "\r\n" from a line
func trimNewline(line []byte) []byte {
	if l, ok := bytes.CutSuffix(line, []byte("\n")); ok {
		return bytes.TrimSuffix(l, []byte("\r"))
	}
	return line
}

// Read reads one fasta record from the underlying reader. The final record is
// returned with error = nil, and the next call to Read() returns an empty Record
// struct and error = io.EOF.
func (r *Reader) Read() (Record, error) {
	// the header line. One that ends the file without a newline is kept, as a record with an empty
	// sequence, the same as one that does end in a newline.
	line, n, err := r.appendLine(r.buf[:0])
	r.buf = line
	if err != nil && !(err == io.EOF && n > 0) {
		return Record{}, err
	}
	if len(line) == 0 || line[0] != '>' {
		return Record{}, ErrBadlyFormedFasta
	}
	var FR Record
	FR.Description = string(line[1:])
	FR.ID = firstField(FR.Description) // (empty if the header has nothing after the ">")

	// the sequence lines, up to the next header or the end of the file, joined in the reused buffer, so
	// that the sequence is copied once, into its string
	seq := r.buf[:0]
	for {
		peek, err := r.br.Peek(1)
		if err == io.EOF || (err == nil && peek[0] == '>') {
			break
		}
		if err != nil {
			return Record{}, err
		}
		// a final line without a newline gives io.EOF, which the next Peek sees
		if seq, _, err = r.appendLine(seq); err != nil && err != io.EOF {
			return Record{}, err
		}
	}
	r.buf = seq
	FR.Seq = string(seq)
	return FR, nil
}

// appendLine appends the next line of the input to dst without its "\n" or "\r\n" and returns the result,
// the number of bytes read (newline included) and the error from reading: io.EOF if the input ended before a
// newline. A line longer than the buffer is read in pieces.
func (r *Reader) appendLine(dst []byte) ([]byte, int, error) {
	start, n := len(dst), 0
	for {
		piece, err := r.br.ReadSlice('\n')
		dst = append(dst, piece...)
		n += len(piece)
		if err == bufio.ErrBufferFull {
			continue
		}
		return dst[:start+len(trimNewline(dst[start:]))], n, err
	}
}

// firstField is the first of the fields of s that bytes.Fields would give (runs of non-space characters,
// as unicode.IsSpace has them), or "" if there are none
func firstField(s string) string {
	start := strings.IndexFunc(s, func(c rune) bool { return !unicode.IsSpace(c) })
	if start < 0 {
		return ""
	}
	if end := strings.IndexFunc(s[start:], unicode.IsSpace); end >= 0 {
		return s[start : start+end]
	}
	return s[start:]
}

// NewRecordSource returns a function that reads the next record in fasta format each time it is called,
// setting its Idx, and returns io.EOF after the last one. It only splits the input into records (an error
// means the input could not be read as fasta); it does not check the records' sequences or lengths. It
// returns an error if the input has no records.
func NewRecordSource(f io.Reader) func() (Record, error) {
	r := NewReader(f)
	counter := 0
	return func() (Record, error) {
		record, err := r.Read()
		if err == io.EOF {
			if counter == 0 {
				return Record{}, ErrEmptyFasta
			}
			return Record{}, io.EOF
		}
		if err != nil {
			return Record{}, err
		}
		record.Idx = counter
		counter++
		return record, nil
	}
}

// EncodeRecord encodes a record (see Record.Encode; if hardGaps, with gaps given Emmanuel Paradis' original
// code, see encoding.MakeEncodingArrayHardGaps), optionally calculating its base content (atgc) and its
// completeness (score).
func EncodeRecord(record Record, hardGaps, atgc, score bool) (EncodedRecord, error) {
	encodedRecord, err := record.encode(nil, hardGaps)
	if err != nil {
		return EncodedRecord{}, err
	}
	if score {
		encodedRecord.CalculateCompleteness()
	}
	if atgc {
		encodedRecord.CalculateBaseContent()
	}
	return encodedRecord, nil
}

// NewAlignmentSource returns a function that reads the next record of an alignment in fasta format each
// time it is called, setting its Idx. After the last record it returns io.EOF. It returns an error if the
// input has no records, or if a record's length differs from the first's.
func NewAlignmentSource(f io.Reader) func() (Record, error) {
	next := NewRecordSource(f)
	var width int
	return func() (Record, error) {
		record, err := next()
		if err != nil {
			return Record{}, err
		}
		if record.Idx == 0 {
			width = len(record.Seq)
		} else if width != len(record.Seq) {
			return Record{}, ErrDiffLenSeqs
		}
		return record, nil
	}
}

// NewEncodedAlignmentSource is as NewAlignmentSource, but encodes each record (see EncodeRecord).
func NewEncodedAlignmentSource(f io.Reader, hardGaps, atgc, score bool) func() (EncodedRecord, error) {
	next := NewAlignmentSource(f)
	return func() (EncodedRecord, error) {
		record, err := next()
		if err != nil {
			return EncodedRecord{}, err
		}
		return EncodeRecord(record, hardGaps, atgc, score)
	}
}

// LoadEncodeAlignment reads and encodes every record of an alignment in fasta format (see
// NewEncodedAlignmentSource) and returns them in input order
func LoadEncodeAlignment(f io.Reader, hardGaps, atgc, score bool) ([]EncodedRecord, error) {
	next := NewEncodedAlignmentSource(f, hardGaps, atgc, score)
	encodedRecords := make([]EncodedRecord, 0)
	for {
		encodedRecord, err := next()
		if err == io.EOF {
			return encodedRecords, nil
		}
		if err != nil {
			return make([]EncodedRecord, 0), err
		}
		encodedRecords = append(encodedRecords, encodedRecord)
	}
}

// WriteRecord writes one record in fasta format: its ID on the header line, then its sequence, in lines
// of wrap characters if wrap > 0, otherwise on one line. (With wrap > 0, an empty sequence gives no
// sequence lines.) The pieces are written as they are, not joined into new strings first, so w should be
// buffered.
func WriteRecord(w io.Writer, record Record, wrap int) error {
	if err := writeHeader(w, record.ID); err != nil {
		return err
	}
	if wrap <= 0 {
		return writeLine(w, record.Seq)
	}
	for written := 0; written < len(record.Seq); written += wrap {
		if err := writeLine(w, record.Seq[written:min(written+wrap, len(record.Seq))]); err != nil {
			return err
		}
	}
	return nil
}

// WriteBytes is WriteRecord for a sequence held as bytes, which it writes without converting them to a string
func WriteBytes(w io.Writer, id string, seq []byte, wrap int) error {
	if err := writeHeader(w, id); err != nil {
		return err
	}
	if wrap <= 0 {
		return writeBytesLine(w, seq)
	}
	for written := 0; written < len(seq); written += wrap {
		if err := writeBytesLine(w, seq[written:min(written+wrap, len(seq))]); err != nil {
			return err
		}
	}
	return nil
}

// writeHeader writes a record's header line, ">ID"
func writeHeader(w io.Writer, id string) error {
	if _, err := io.WriteString(w, ">"); err != nil {
		return err
	}
	return writeLine(w, id)
}

// writeLine writes text and then a newline
func writeLine(w io.Writer, text string) error {
	if _, err := io.WriteString(w, text); err != nil {
		return err
	}
	_, err := io.WriteString(w, "\n")
	return err
}

// writeBytesLine writes text and then a newline
func writeBytesLine(w io.Writer, text []byte) error {
	if _, err := w.Write(text); err != nil {
		return err
	}
	_, err := io.WriteString(w, "\n")
	return err
}

// getAlignmentDims gets the dimensions (i.e. the number of sequences and the
// width of the alignment in number of nucleotides) of an alignment in fasta
// format
func getAlignmentDims(f io.Reader) (int, int, error) {
	n, l := 0, 0
	r := NewReader(f)
	for {
		record, err := r.Read()
		if err == io.EOF {
			break
		}
		if err != nil {
			return 0, 0, err
		}
		if n == 0 {
			l = len(record.Seq)
		}
		n++
	}
	return n, l, nil
}
