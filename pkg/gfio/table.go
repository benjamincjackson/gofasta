package gfio

import (
	"io"
	"unicode"
	"unicode/utf8"
)

// The delimiters of the tables gofasta writes: tab-separated by default, comma-separated with --csv or an
// --outfile ending in .csv
const (
	Comma byte = ','
	Tab   byte = '\t'
)

// AppendField appends field to b as one field of a row delimited by sep, quoted as RFC 4180 (and Go's
// encoding/csv) quote it: in double quotes, each double quote doubled, if it contains sep, a double quote,
// a carriage return or a newline, begins with a white space character, or is `\.`; otherwise as it is. So
// a field that needs no quoting, as every field gofasta writes normally is, is written unchanged.
func AppendField[T ~string | ~[]byte](b []byte, field T, sep byte) []byte {
	if !needsQuotes(field, sep) {
		return append(b, field...)
	}
	b = append(b, '"')
	for i := 0; i < len(field); i++ {
		if field[i] == '"' {
			b = append(b, '"')
		}
		b = append(b, field[i])
	}
	return append(b, '"')
}

// needsQuotes reports whether field must be quoted in a row delimited by sep (see AppendField)
func needsQuotes[T ~string | ~[]byte](field T, sep byte) bool {
	if len(field) == 0 {
		return false
	}
	if len(field) == 2 && field[0] == '\\' && field[1] == '.' {
		return true
	}
	for i := 0; i < len(field); i++ {
		if c := field[i]; c == sep || c == '"' || c == '\r' || c == '\n' {
			return true
		}
	}
	if field[0] < utf8.RuneSelf {
		return unicode.IsSpace(rune(field[0]))
	}
	var first [utf8.UTFMax]byte
	n := copy(first[:], field[:min(len(field), utf8.UTFMax)])
	r, _ := utf8.DecodeRune(first[:n])
	return unicode.IsSpace(r)
}

// AppendRow appends fields to b as a row delimited by sep (see AppendField), ending with a newline
func AppendRow(b []byte, sep byte, fields ...string) []byte {
	for i, f := range fields {
		if i > 0 {
			b = append(b, sep)
		}
		b = AppendField(b, f, sep)
	}
	return append(b, '\n')
}

// WriteRow writes fields to w as a row delimited by sep (see AppendRow)
func WriteRow(w io.Writer, sep byte, fields ...string) error {
	_, err := w.Write(AppendRow(nil, sep, fields...))
	return err
}
