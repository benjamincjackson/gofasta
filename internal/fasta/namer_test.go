package fasta

import "github.com/virus-evolution/gofasta/internal/pipeline"

// records give their name to the warning if processing them panics
var _ pipeline.Namer = Record{}
