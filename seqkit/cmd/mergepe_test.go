package cmd

import (
	"compress/gzip"
	"io"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

// TestMergepeInterleavesFastq covers compressed input, stdin, and shared mate IDs.
func TestMergepeInterleavesFastq(t *testing.T) {
	const a1 = "@a/1\nAC\n+\nIJ\n"
	const a2 = "@a/2\nGT\n+\nKL\n"
	const b1 = "@b/1\nCG\n+\nMN\n"
	const b2 = "@b/2\nTA\n+\nOP\n"
	dir := t.TempDir()
	read1 := auditInput(t, dir, "reads_1.fq.gz", string(compressedInput(t, ".gz", a1+b1)))
	out := filepath.Join(dir, "interleaved.fq.gz")
	_, stderr, err := runCLI(t, a2+b2, "mergepe", "-1", read1, "-2", "-", "-o", out,
		"--id-regexp", `^(\S+)/[12](\s|$)`)
	if err != nil {
		t.Fatalf("mergepe: %v %s", err, stderr)
	}
	file, err := os.Open(out)
	if err != nil {
		t.Fatal(err)
	}
	defer file.Close()
	reader, err := gzip.NewReader(file)
	if err != nil {
		t.Fatal(err)
	}
	defer reader.Close()
	got, err := io.ReadAll(reader)
	if want := a1 + a2 + b1 + b2; err != nil || string(got) != want {
		t.Fatalf("interleaved FASTQ = %q, want %q: %v", got, want, err)
	}
}

// TestMergepeInterleavesFasta handles multiline records and repeated IDs in order.
func TestMergepeInterleavesFasta(t *testing.T) {
	dir := t.TempDir()
	read1 := auditInput(t, dir, "r1.fa", ">r\nAC\nGT\n>r\nTT\n")
	read2 := auditInput(t, dir, "r2.fa", ">r\nTA\n>r\nCC\n")
	got, stderr, err := runCLI(t, "", "mergepe", "-1", read1, "-2", read2)
	if want := ">r\nACGT\n>r\nTA\n>r\nTT\n>r\nCC\n"; err != nil || got != want {
		t.Fatalf("interleaved FASTA = %q, want %q: %v %s", got, want, err, stderr)
	}
}

// TestMergepeAddMateSuffix places mate suffixes before descriptions and keeps quality scores.
func TestMergepeAddMateSuffix(t *testing.T) {
	dir := t.TempDir()
	read1 := auditInput(t, dir, "r1.fq", "@a  first\nAC\n+\nIJ\n@b\nCG\n+\nMN\n")
	read2 := auditInput(t, dir, "r2.fq", "@a\tsecond\nGT\n+\nKL\n@b\nTA\n+\nOP\n")
	got, stderr, err := runCLI(t, "", "mergepe", "-1", read1, "-2", read2, "--add-mate-suffix")
	want := "@a/1  first\nAC\n+\nIJ\n@a/2\tsecond\nGT\n+\nKL\n" +
		"@b/1\nCG\n+\nMN\n@b/2\nTA\n+\nOP\n"
	if err != nil || got != want {
		t.Fatalf("interleaved FASTQ = %q, want %q: %v %s", got, want, err, stderr)
	}
}

// TestMergepeMismatchedInputs protects existing output until the first valid pair.
func TestMergepeMismatchedInputs(t *testing.T) {
	const a = "@a\nAC\n+\nIJ\n"
	const b = "@b\nTA\n+\nKL\n"
	const c = "@c\nGG\n+\nMN\n"
	for _, tc := range []struct {
		name, read1, read2, diagnostic, output string
	}{
		{"first pair IDs", a, b, "read IDs differ at pair 1", "existing"},
		{"later pair IDs", a + b, a + c, "read IDs differ at pair 2", a + a},
		{"short read2", a + b, a, "different numbers of records at pair 2", a + a},
		{"short read1", "", a, "different numbers of records at pair 1", "existing"},
		{"different formats", a, ">a\nAC\n", "both inputs must use the same format", "existing"},
		{"both empty", "", "", "", ""},
	} {
		t.Run(tc.name, func(t *testing.T) {
			dir := t.TempDir()
			read1 := auditInput(t, dir, "r1.fq", tc.read1)
			read2 := auditInput(t, dir, "r2.fq", tc.read2)
			out := auditInput(t, dir, "out.fq", "existing")
			_, stderr, err := runCLI(t, "", "mergepe", "-1", read1, "-2", read2, "-o", out)
			if (err != nil) != (tc.diagnostic != "") || !strings.Contains(stderr, tc.diagnostic) {
				t.Fatalf("mergepe: %v %s, want diagnostic %q", err, stderr, tc.diagnostic)
			}
			got, err := os.ReadFile(out)
			if err != nil || string(got) != tc.output {
				t.Fatalf("output = %q, want %q: %v", got, tc.output, err)
			}
		})
	}
}
