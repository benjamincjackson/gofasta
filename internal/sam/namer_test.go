package sam

import "github.com/benjamincjackson/gofasta/v2/internal/pipeline"

// queries give their name to the warning if processing them panics
var _ pipeline.Namer = samRecords{}
