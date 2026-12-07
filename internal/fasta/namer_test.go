package fasta

import "github.com/benjamincjackson/gofasta/v2/internal/pipeline"

// records give their name to the warning if processing them panics
var _ pipeline.Namer = Record{}
