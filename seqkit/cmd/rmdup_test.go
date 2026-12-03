package cmd

import (
	"bytes"
	"fmt"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/cespare/xxhash/v2"
)

// TestRmdupMixedAlphabets matches either supported orientation across file types.
func TestRmdupMixedAlphabets(t *testing.T) {
	for _, second := range []struct{ name, prefix, sequence string }{
		{"protein-identical", ">p0\nMELK\n", "AAG"},
		{"protein-complement", ">p0\nMELK\n", "CTT"},
		{"rna-identical", ">p0\nUUUU\n", "AAG"},
		{"rna-complement", ">p0\nUUUU\n", "CUU"},
	} {
		for _, reverseOrder := range []bool{false, true} {
			for _, ignoreCase := range []bool{false, true} {
				for _, positive := range []bool{false, true} {
					t.Run(fmt.Sprintf("%s/reverse=%v/ignore=%v/positive=%v", second.name, reverseOrder, ignoreCase, positive), func(t *testing.T) {
						dir := t.TempDir()
						firstText := ">d\nAAG\n"
						text := second.sequence
						if ignoreCase {
							text = strings.ToLower(text)
						}
						secondText := second.prefix + ">p1\n" + text + "\n"
						first := auditInput(t, dir, "first.fa", firstText)
						last := auditInput(t, dir, "last.fa", secondText)
						files := []string{first, last}
						want := firstText + second.prefix
						wantDup, wantIDs := ">p1\n"+text+"\n", "2\td, p1\n"
						if reverseOrder {
							files = []string{last, first}
							want, wantDup, wantIDs = secondText, firstText, "2\tp1, d\n"
						}
						args := []string{"rmdup", "-s"}
						if ignoreCase {
							args = append(args, "-i")
						}
						if positive {
							args = append(args, "-P")
							if second.sequence != "AAG" {
								want += wantDup
								wantDup, wantIDs = "", ""
							}
						}
						duplicates, ids := filepath.Join(dir, "duplicates.fa"), filepath.Join(dir, "ids.tsv")
						args = append(args, "-d", duplicates, "-D", ids)
						out, stderr, err := runCLI(t, "", append(args, files...)...)
						dup, dupErr := os.ReadFile(duplicates)
						idText, idErr := os.ReadFile(ids)
						if err != nil || dupErr != nil || idErr != nil || out != want || string(dup) != wantDup || string(idText) != wantIDs {
							t.Fatalf("output=%q duplicates=%q ids=%q: %v %s", out, dup, idText, err, stderr)
						}
					})
				}
			}
		}
	}
}

// TestRmdupMixedFileFormats preserves each input file's format.
func TestRmdupMixedFileFormats(t *testing.T) {
	assertMixedFileFormats(t, "rmdup")
}

// TestRmdupDuplicateGroups keeps the first ID and encounter order within each group.
func TestRmdupDuplicateGroups(t *testing.T) {
	dir := t.TempDir()
	first := auditInput(t, dir, "first.fa", ">a\nAAG\n>b\nCCC\n>c\nAAA\n")
	second := auditInput(t, dir, "second.fa", ">d\nGGG\n>e\nctt\n>f\nAAG\n")
	report := filepath.Join(dir, "groups.tsv")
	out, stderr, err := runCLI(t, "", "rmdup", "-s", "-i", "-t", "dna", "-D", report, first, second)
	if err != nil || out != ">a\nAAG\n>b\nCCC\n>c\nAAA\n" {
		t.Fatalf("output=%q: %v %s", out, err, stderr)
	}
	got, err := os.ReadFile(report)
	if err != nil || string(got) != "3\ta, e, f\n2\tb, d\n" {
		t.Fatalf("report=%q: %v", got, err)
	}
}

// TestRmdupReportAcrossIDBlocks preserves group order across ID storage blocks.
func TestRmdupReportAcrossIDBlocks(t *testing.T) {
	// Interleave short, multibyte-length, and oversized IDs in one duplicate group.
	ids := []string{"a", strings.Repeat("b", 24000), strings.Repeat("c", 70000),
		"d", strings.Repeat("e", 24000), strings.Repeat("f", 24000), "g"}
	var input strings.Builder
	for _, id := range ids {
		fmt.Fprintf(&input, ">%s\nAC\n", id)
	}
	report := filepath.Join(t.TempDir(), "groups.tsv")
	out, stderr, err := runCLI(t, input.String(), "rmdup", "-s", "-D", report)
	if err != nil || out != ">a\nAC\n" {
		t.Fatalf("output=%q: %v %s", out, err, stderr)
	}
	got, err := os.ReadFile(report)
	if err != nil || string(got) != "7\t"+strings.Join(ids, ", ")+"\n" {
		t.Fatalf("unexpected duplicate report (%d bytes): %v", len(got), err)
	}
}

// TestRmdupHashFolding checks that the short-key path preserves Unicode and invalid UTF-8 handling.
func TestRmdupHashFolding(t *testing.T) {
	var scratch [8]byte
	for _, key := range []string{"", "aCgT", "12!XYz-_", "LONGERKEY", "AK", "A\xffB"} {
		want := xxhash.Sum64(bytes.ToLower([]byte(key)))
		if got := rmdupHash([]byte(key), true, scratch[:]); got != want {
			t.Errorf("case-insensitive hash differs for %q", key)
		}
	}
}

// TestRmdupProteinStrands keeps distinct reversed proteins and nucleotide complements.
func TestRmdupProteinStrands(t *testing.T) {
	dir := t.TempDir()
	p := auditInput(t, dir, "p.fa", ">p1\nMELK\n>p2\nKLEM\n>p3\nMELK\n")
	d := auditInput(t, dir, "d.fa", ">d1\nAACT\n>d2\nAGTT\n")
	for _, files := range [][]string{{p, d}, {d, p}} {
		out, stderr, err := runCLI(t, "", append([]string{"rmdup", "-s"}, files...)...)
		want := ">p1\nMELK\n>p2\nKLEM\n>d1\nAACT\n"
		if files[0] == d {
			want = ">d1\nAACT\n>p1\nMELK\n>p2\nKLEM\n"
		}
		if err != nil || out != want {
			t.Fatalf("per-file strand policy changed: %v %s", err, stderr)
		}
	}
	out, stderr, err := runCLI(t, "", "rmdup", "-s", "-t", "protein", p)
	if err != nil || out != ">p1\nMELK\n>p2\nKLEM\n" {
		t.Fatalf("explicit protein type failed: %v %s", err, stderr)
	}
}

// TestRmdupAuxiliaryOutputsProtectInputList checks both auxiliary writers before truncation.
func TestRmdupAuxiliaryOutputsProtectInputList(t *testing.T) {
	for _, flag := range []string{"-d", "-D"} {
		for _, alias := range []string{"same", "symlink", "hardlink"} {
			t.Run(flag+"/"+alias, func(t *testing.T) {
				dir := t.TempDir()
				input := auditInput(t, dir, "input.fa", ">r1\nAC\n>r1\nAC\n")
				listData := input + "\n"
				list := auditInput(t, dir, "inputs.txt", listData)
				output := list
				if alias != "same" {
					output = filepath.Join(dir, "alias")
					link := os.Link
					if alias == "symlink" {
						link = os.Symlink
					}
					if err := link(list, output); err != nil {
						t.Skipf("links unavailable: %v", err)
					}
				}
				main := auditInput(t, dir, "main.fa", "keep\n")
				_, stderr, err := runCLI(t, "", "rmdup", "-X", list, flag, output, "-o", main, "--skip-file-check")
				got, _ := os.ReadFile(list)
				kept, _ := os.ReadFile(main)
				if err == nil || !strings.Contains(stderr, "cannot be the same") || string(got) != listData || string(kept) != "keep\n" {
					t.Fatalf("input list or main output modified: %v %s", err, stderr)
				}
			})
		}
	}
}

// TestRmdupLeadingEmptyRecords recognizes reverse-complement duplicates.
func TestRmdupLeadingEmptyRecords(t *testing.T) {
	assertLeadingEmptyRecords(t, ">a\nTTTC\n>b\nGAAA\n", "rmdup", "-s")
	assertLeadingEmptyRecords(t, "@a\nUUUC\n+\nabcd\n@b\nGAAA\n+\ndcba\n", "rmdup", "-s")
}

// TestRmdupDuplicateFASTQWidth applies the same explicit width to both outputs.
func TestRmdupDuplicateFASTQWidth(t *testing.T) {
	for _, width := range []string{"", "0", "2", "20"} {
		dir := t.TempDir()
		duplicates := filepath.Join(dir, "duplicates.fq")
		input := "@r\nACGT\n+\n1234\n"
		want := input
		args := []string{"rmdup", "-d", duplicates}
		if width != "" {
			args = append(args, "-w", width)
		}
		if width == "2" {
			want = "@r\nAC\nGT\n+\n12\n34\n"
		}
		out, stderr, err := runCLI(t, input+input, args...)
		dup, readErr := os.ReadFile(duplicates)
		if err != nil || readErr != nil || out != want || string(dup) != want {
			t.Fatalf("width=%q output=%q duplicates=%q: %v %s", width, out, dup, err, stderr)
		}
	}
}

// TestRmdupBloomCLI exercises strand policy, mixed alphabets and duplicate output.
func TestRmdupBloomCLI(t *testing.T) {
	dir := t.TempDir()
	dna := auditInput(t, dir, "dna.fa", ">d\nAAG\n")
	protein := auditInput(t, dir, "protein.fa", ">p\nMELK\n>q\nctt\n")
	for _, tc := range []struct {
		args      []string
		kept, dup string
	}{
		{[]string{"-s", "-i", dna, protein}, ">d\nAAG\n>p\nMELK\n", ">q\nctt\n"},
		{[]string{"-s", "-i", protein, dna}, ">p\nMELK\n>q\nctt\n", ">d\nAAG\n"},
		{[]string{"-s", "-i", "-P", dna, protein}, ">d\nAAG\n>p\nMELK\n>q\nctt\n", ""},
	} {
		dup := filepath.Join(dir, "dup.fa")
		args := append([]string{"rmdup", "--use-bf", "--bf-size", "64K", "--bf-num", "3", "-d", dup}, tc.args...)
		out, stderr, err := runCLI(t, "", args...)
		got, e := os.ReadFile(dup)
		if err != nil || e != nil || out != tc.kept || string(got) != tc.dup {
			t.Fatalf("out=%q dup=%q err=%v %v: %s", out, got, err, e, stderr)
		}
	}
}

// TestRmdupBloomInvalidOptions protects outputs when the filter cannot be used.
func TestRmdupBloomInvalidOptions(t *testing.T) {
	dir := t.TempDir()
	out := auditInput(t, dir, "out.fa", "original")
	for _, tc := range []struct {
		flags      []string
		diagnostic string
	}{
		{[]string{"--bf-size", "1M"}, "requires --use-bf"},
		{[]string{"--bf-num", "2"}, "requires --use-bf"},
		{[]string{"--use-bf", "--bf-num", "0"}, "greater than 0"},
		{[]string{"--use-bf", "--bf-num", "9", "--bf-size", "8"}, "one byte per Bloom filter"},
		{[]string{"--use-bf", "-D", filepath.Join(dir, "ids.tsv")}, "cannot produce a duplicate ID report"},
		{[]string{"--use-bf", "--bf-size", "7"}, "at least 8"},
		{[]string{"--use-bf", "--bf-size", "nan"}, "invalid byte size"},
	} {
		_, stderr, err := runCLI(t, ">a\nA\n", append([]string{"rmdup", "-o", out}, tc.flags...)...)
		got, e := os.ReadFile(out)
		if err == nil || !strings.Contains(stderr, tc.diagnostic) || e != nil || string(got) != "original" {
			t.Fatalf("out=%q err=%v %v: %s", got, err, e, stderr)
		}
	}
}
