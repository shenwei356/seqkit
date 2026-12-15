package cmd

import (
	"os"
	"path/filepath"
	"strings"
	"testing"
)

// TestFqidxRegions checks literal ID precedence and paired base/quality slicing
// with both index formats, including wrapped reads and the first duplicate ID.
func TestFqidxRegions(t *testing.T) {
	const reads = "@run:7\nTT\n+\n!!\n@run:7:2 extra\nAACG\nTA\n+\n1234\n56\n" +
		"@run:7:2\nCC\n+\n##\n@run:7:2-3\nGG\n+\n++\n@id:18446744073709551615\nAC\n+\n12\n"
	const want = "@run:7:2\nAACGTA\n+\n123456\n@run:7:2-3\nGG\n+\n++\n" +
		"@run:7:2:2-5\nACGT\n+\n2345\n@run:7:2:4-4\nG\n+\n4\n" +
		"@run:7:2:5-\nTA\n+\n56\n@run:7:2:-3--1\nGTA\n+\n456\n" +
		"@run:7:2:5-3\nACG\n+\n543\n@run:7:2:-1--8\nTACGTT\n+\n654321\n" +
		"@run:7:2:9-12\n\n+\n\n@id:18446744073709551615\nAC\n+\n12\n"
	for _, ext := range []string{".fqi", ".fai"} {
		t.Run(ext, func(t *testing.T) {
			file := auditInput(t, t.TempDir(), "reads.fq", reads)
			args := []string{"fqidx", file}
			if ext == ".fai" {
				args = append(args, "--fai")
			}
			if _, stderr, err := runCLI(t, "", args...); err != nil {
				t.Fatalf("index: %v %s", err, stderr)
			}
			if _, err := os.Stat(file + ext); err != nil {
				t.Fatal(err)
			}
			out, stderr, err := runCLI(t, "run:7:2\n\nrun:7:2-3\n", "fqidx", "-l", "-", file,
				"run:7:2:2-5", "run:7:2:4", "run:7:2:5-", "run:7:2:-3--1",
				"run:7:2:5-3", "run:7:2:-1--8", "run:7:2:9-12", "id:18446744073709551615")
			if err != nil || out != want {
				t.Fatalf("regions: %q %v %s", out, err, stderr)
			}
			if ext == ".fai" && !fileNotExists(file+".fqi") {
				t.Fatal("created .fqi instead of reusing .fai")
			}
		})
	}
}

// TestFqidxIndexChoice checks BGZF sidecars, explicit selection and damaged indexes.
func TestFqidxIndexChoice(t *testing.T) {
	dir := t.TempDir()
	file := filepath.Join(dir, "reads.fq.gz")
	const read = "@x:1\nACGT\n+\nABCD\n"
	if _, stderr, err := runCLI(t, read, "seq", "-o", file); err != nil {
		t.Fatalf("BGZF: %v %s", err, stderr)
	}
	query := func(flags ...string) {
		t.Helper()
		args := append([]string{"fqidx", file, "x:1:2-3"}, flags...)
		if out, stderr, err := runCLI(t, "", args...); err != nil || out != "@x:1:2-3\nCG\n+\nBC\n" {
			t.Fatalf("query %v: %q %v %s", flags, out, err, stderr)
		}
	}
	query()
	if !fileNotExists(file+".gzi") || !fileNotExists(file+".fai") {
		t.Fatal("compact BGZF query created text index sidecars")
	}
	query("--fai")
	data, err := os.ReadFile(file + ".fai")
	if err != nil || len(strings.Split(string(data), "\t")) != 6 || fileNotExists(file+".gzi") {
		t.Fatalf("missing or invalid standard BGZF indexes: %q %v", data, err)
	}
	// A corrupt preferred index must fail without falling back to the text index.
	auditInput(t, dir, "reads.fq.gz.fqi", "broken")
	if _, _, err := runCLI(t, "", "fqidx", file, "x:1"); err == nil {
		t.Fatal("silently bypassed damaged .fqi")
	}
	query("--fai")
	query("-U")
}

// TestFqidxIDModes checks ID-only matching, full headers and missing queries.
func TestFqidxIDModes(t *testing.T) {
	file := auditInput(t, t.TempDir(), "reads.fq", "@R:1 first\nAUGA\n+\n1234\n@r:1 second\nGG\n+\n!!\n")
	out, stderr, err := runCLI(t, "", "fqidx", "-i", file, "missing", "r:1:4-1")
	if err == nil || !strings.Contains(stderr, "sequence not found: missing") || out != "@R:1:4-1\nUCAU\n+\n4321\n" {
		t.Fatalf("mixed queries: %q %v %s", out, err, stderr)
	}
	out, stderr, err = runCLI(t, "", "fqidx", "-rif", file, "^r:1$", "^R:")
	if err != nil || out != "@R:1 first\nAUGA\n+\n1234\n@r:1 second\nGG\n+\n!!\n" {
		t.Fatalf("regex: %q %v %s", out, err, stderr)
	}
	out, stderr, err = runCLI(t, "", "fqidx", file, "--id-regexp", " (.+)$", "second:1-2")
	if err != nil || out != "@second:1-2\nGG\n+\n!!\n" {
		t.Fatalf("custom ID: %q %v %s", out, err, stderr)
	}
}

// TestFqidxPreflight protects the source, index, auxiliary files and output.
func TestFqidxPreflight(t *testing.T) {
	dir := t.TempDir()
	const read = "@x\nAC\n+\n12\n"
	file := auditInput(t, dir, "reads.fq", read)
	index := auditInput(t, dir, "reads.fq.fqi", "keep index\n")
	out := auditInput(t, dir, "out.fq", "keep output\n")
	alias := filepath.Join(dir, "alias")
	if err := os.Link(index, alias); err != nil {
		t.Fatal(err)
	}
	for _, args := range [][]string{
		{"-o", dir}, {"-o", file}, {"-o", alias, "--fai"}, {"-o", out, "-l", alias},
		{"-o", out, "-r", "["}, {"-o", out, "x:1-99999999999999999999999"},
	} {
		if _, _, err := runCLI(t, "", append([]string{"fqidx", file, "-U"}, args...)...); err == nil {
			t.Fatalf("accepted %v", args)
		}
		for path, want := range map[string]string{file: read, index: "keep index\n", out: "keep output\n"} {
			if data, err := os.ReadFile(path); err != nil || string(data) != want {
				t.Fatalf("%v changed %s: %v", args, path, err)
			}
		}
	}
}

// TestFqidxInvalidInput leaves previous results intact on a failed rebuild.
func TestFqidxInvalidInput(t *testing.T) {
	dir := t.TempDir()
	// Use ordinary gzip here because SeqKit writes BGZF for .gz files.
	file := auditInput(t, dir, "reads.fq.gz", string(compressedInput(t, ".gz", "@r\nAC\n+\n12\n")))
	index := auditInput(t, dir, "reads.fq.gz.fqi", "old index")
	output := auditInput(t, dir, "out.fq", "old output")
	for _, msg := range []string{"BGZF", "quality"} {
		if msg == "quality" {
			auditInput(t, dir, "reads.fq.gz", "@r\nAC\n+\n1\n")
		}
		_, stderr, err := runCLI(t, "", "fqidx", file, "-U", "r", "-o", output)
		if err == nil || !strings.Contains(stderr, msg) {
			t.Fatalf("expected %s error: %v %s", msg, err, stderr)
		}
		for path, want := range map[string]string{index: "old index", output: "old output"} {
			if data, err := os.ReadFile(path); err != nil || string(data) != want {
				t.Fatalf("failed rebuild changed %s: %v", path, err)
			}
		}
	}
}
