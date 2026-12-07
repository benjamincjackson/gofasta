package main

import (
	_ "embed"

	"github.com/benjamincjackson/gofasta/v2/internal/cmd"
)

//go:generate go run ./internal/notice/gen

// notice is the licence notices of the third-party software compiled into gofasta (see NOTICE, which
// go generate writes)
//
//go:embed NOTICE
var notice string

// main runs the gofasta command named by the arguments, with the licence notices for gofasta licences
func main() {
	cmd.Notice = notice
	cmd.Execute()
}
