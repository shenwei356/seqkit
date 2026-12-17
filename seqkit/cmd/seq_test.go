package cmd

import (
	"os"
	"strings"
	"testing"
)

// TestSeqQualityThresholds applies zero limits and rejects nonfinite bounds safely.
func TestSeqQualityThresholds(t *testing.T) {
	input := "@s\nAC\n+\n55\n"
	out, stderr, err := runCLI(t, input, "seq", "-R", "0")
	if err != nil || out != "" {
		t.Fatalf("zero maximum was ignored: %v %s", err, stderr)
	}
	for _, flag := range []string{"-Q", "-R"} {
		for _, value := range []string{"NaN", "+Inf", "-Inf"} {
			output := auditInput(t, t.TempDir(), "out.fq", "keep\n")
			_, stderr, err = runCLI(t, input, "seq", flag, value, "-o", output)
			after, _ := os.ReadFile(output)
			if err == nil || !strings.Contains(stderr, "finite") || string(after) != "keep\n" {
				t.Fatalf("invalid quality bound changed output: %v %s", err, stderr)
			}
		}
	}
}

// assertEditFilterContracts checks literal/regexp strand policy and empty patterns.
func assertEditFilterContracts(t *testing.T, command []string) {
	t.Helper()
	for _, flags := range [][]string{{"--f-pattern", ","}, {"--f-pattern", ",s"}, {"--f-pattern", ",s", "--quiet"}} {
		_, stderr, err := runCLI(t, ">s\nACGT\n", append(append([]string(nil), command...), flags...)...)
		if err != nil {
			t.Fatalf("empty filter pattern crashed: %v %s", err, stderr)
		}
	}
	for _, tc := range []struct {
		input, pattern string
		edit           bool
	}{
		{">s\nTTTC\n", "GAAA", true},
		{">s\nGUUU\n", "AAAC", true},
		{">s\nEFILPQ\n", "QPLIFE", false},
	} {
		for _, regex := range []bool{false, true} {
			for _, positive := range []bool{false, true} {
				args := append([]string(nil), command...)
				args = append(args, "--f-by-seq", "--f-pattern", tc.pattern)
				if regex {
					args = append(args, "--f-use-regexp")
				}
				if positive {
					args = append(args, "--f-only-positive-strand")
				}
				out, stderr, err := runCLI(t, tc.input, args...)
				wantEdit := tc.edit && !positive
				if err != nil || (out != tc.input) != wantEdit {
					t.Fatalf("filter strand/regex mismatch: command=%s pattern=%s regex=%v positive=%v: %v %s", command[0], tc.pattern, regex, positive, err, stderr)
				}
			}
		}
	}
}

// TestSeqEditFilters covers filter behavior through the sequence-editing command.
func TestSeqEditFilters(t *testing.T) { assertEditFilterContracts(t, []string{"seq", "-l"}) }

// TestSeqLeadingEmptyRecords preserves complements and sequence-edit filters.
func TestSeqLeadingEmptyRecords(t *testing.T) {
	for _, args := range [][]string{
		{"seq", "-r", "-p"},
		{"seq", "-l", "--f-by-seq", "--f-pattern", "GAAA"},
		{"seq", "-l", "--f-by-seq", "--f-pattern", "GAAA", "--f-use-regexp"},
		{"seq", "-r", "-p", "-t", "unlimit"},
	} {
		assertLeadingEmptyRecords(t, ">r\nTTTC\n", args...)
		assertLeadingEmptyRecords(t, "@r\nUUUC\n+\nabcd\n", args...)
	}
}

// TestSeqDamagedAuxiliaryInput rejects incomplete auxiliary data.
func TestSeqDamagedAuxiliaryInput(t *testing.T) {
	assertDamagedTextInput(t, "r\n", "seq", "--f-pattern-file")
}

// TestSeqNucleotideConversion checks every selected record, not the first alphabet guess.
func TestSeqNucleotideConversion(t *testing.T) {
	for _, tc := range []struct{ flag, input, want string }{
		{"--rna2dna", "ACG", "ACG"},
		{"--rna2dna", "AUgu", "ATgt"},
		{"--dna2rna", "AUgu", "AUgu"},
		{"--dna2rna", "ATgt", "AUgu"},
	} {
		t.Run(tc.flag+tc.input, func(t *testing.T) {
			// The first record already has the target alphabet, but later records may not.
			first := "ACG"
			if tc.flag == "--dna2rna" {
				first = "AUG"
			}
			input := ">first\n" + first + "\n>second\n" + tc.input + "\n"
			want := ">first\n" + first + "\n>second\n" + tc.want + "\n"
			out, stderr, err := runCLI(t, input, "seq", tc.flag)
			if err != nil || out != want {
				t.Fatalf("conversion: %q %v %s", out, err, stderr)
			}
			out, stderr, err = runCLI(t, input, "seq", tc.flag, "--f-pattern", "first")
			if err != nil || out != input {
				t.Fatalf("unselected record changed: %q %v %s", out, err, stderr)
			}
			fq := "@first\n" + first + "\n+\nABC\n@second\n" + tc.input + "\n+\n" + strings.Repeat("I", len(tc.input)) + "\n"
			fqWant := strings.Replace(fq, "\n"+tc.input+"\n+", "\n"+tc.want+"\n+", 1)
			out, stderr, err = runCLI(t, fq, "seq", tc.flag)
			if err != nil || out != fqWant {
				t.Fatalf("FASTQ conversion: %q %v %s", out, err, stderr)
			}
		})
	}
}

// TestSeqColorQualityPositions keeps qualities aligned after uncolored bases and wrapping.
func TestSeqColorQualityPositions(t *testing.T) {
	for _, width := range []string{"0", "2"} {
		t.Run(width, func(t *testing.T) {
			// Compare C's ANSI style with its standalone rendering at the same quality.
			reference, stderr, err := runCLI(t, "@s\nC\n+\nI\n", "seq", "-k", "-s")
			if err != nil {
				t.Fatalf("reference: %v %s", err, stderr)
			}
			want := strings.TrimSuffix(reference, "\n")
			out, stderr, err := runCLI(t, "@s\nA-C\n+\nI!I\n", "seq", "-k", "-w", width)
			if err != nil || !strings.Contains(out, want) {
				t.Fatalf("quality color shifted after gap: %q, want style %q: %v %s", out, want, err, stderr)
			}
		})
	}
}

// TestSeqColorChunks compares a wrapped line crossing a color chunk boundary
// with separately colored fragments. The last base uses a distinct quality.
func TestSeqColorChunks(t *testing.T) {
	color := func(bases, scores, width string) string {
		t.Helper()
		out, stderr, err := runCLI(t, "@s\n"+bases+"\n+\n"+scores+"\n", "seq", "-k", "-s", "-w", width)
		if err != nil {
			t.Fatalf("color: %v %s", err, stderr)
		}
		return out
	}
	bases, scores := strings.Repeat("A", 4096), strings.Repeat("!", 4096)
	want := strings.TrimSuffix(color(bases, scores, "0"), "\n") + color("C", "I", "0") + color("G", "#", "0")
	if got := color(bases+"CG", scores+"I#", "4097"); got != want {
		t.Fatal("wrapping or quality colors shifted across chunks")
	}
}

// TestSeqValidateLeadingEmptyRecords applies the inferred type to later records,
// while leaving sequence validation optional.
func TestSeqValidateLeadingEmptyRecords(t *testing.T) {
	for _, bases := range []string{"ACGT", "ACGU", "EFILPQ"} {
		for _, fastq := range []bool{false, true} {
			input := ">r\n" + bases + "\n>bad\n%\n"
			empty := ">empty\n"
			if fastq {
				input = "@r\n" + bases + "\n+\n" + strings.Repeat("I", len(bases)) + "\n@bad\n%\n+\nI\n"
				empty = "@empty\n\n+\n\n"
			}
			_, baseline, err := runCLI(t, input, "seq", "-v")
			if err == nil || !strings.Contains(baseline, "invalid") {
				t.Fatalf("invalid baseline accepted: %v %s", err, baseline)
			}
			_, stderr, err := runCLI(t, empty+input, "seq", "-v")
			if err == nil || stderr != baseline {
				t.Errorf("leading empty record disabled validation: %v %s", err, stderr)
			}
			if _, stderr, err := runCLI(t, empty+input, "seq"); err != nil {
				t.Fatalf("validation was enabled implicitly: %v %s", err, stderr)
			}
		}
	}
}

// TestSeqOnlySequenceQualityLineWidth preserves single-line defaults while
// honoring explicit widths for raw sequence and quality output.
func TestSeqOnlySequenceQualityLineWidth(t *testing.T) {
	bases := strings.Repeat("ACGT", 20)
	quality := strings.Repeat("!#%&", 20)
	for _, tc := range []struct{ flag, input, want string }{
		{"-s", ">r\n" + bases + "\n", bases},
		{"-s", "@r\n" + bases + "\n+\n" + quality + "\n", bases},
		{"-q", "@r\n" + bases + "\n+\n" + quality + "\n", quality},
	} {
		for _, width := range []string{"", "0", "7"} {
			args := []string{"seq", tc.flag}
			want := tc.want + "\n"
			if width != "" {
				args = append(args, "-w", width)
			}
			if width == "7" {
				var lines []string
				for i := 0; i < len(tc.want); i += 7 {
					lines = append(lines, tc.want[i:min(i+7, len(tc.want))])
				}
				want = strings.Join(lines, "\n") + "\n"
			}
			got, stderr, err := runCLI(t, tc.input, args...)
			if err != nil || got != want {
				t.Errorf("%v: got %q, want %q: %v %s", args, got, want, err, stderr)
			}
		}
	}
}
