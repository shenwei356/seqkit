package cmd

import (
	"context"
	"fmt"
	"math"
	"os"
	"os/exec"
	"path/filepath"
	"sort"
	"strconv"
	"strings"
	"testing"
	"time"
)

// TestFaidxCompressedPreflight preserves outputs and indexes for unsupported inputs.
func TestFaidxCompressedPreflight(t *testing.T) {
	for _, extension := range []string{".gz", ".xz", ".zst", ".bz2", ".lz4"} {
		encoded := compressedInput(t, extension, ">r\nACGT\n")
		for _, suffix := range []string{extension, strings.ToUpper(extension)} {
			for _, fullHead := range []bool{false, true} {
				t.Run(suffix+"/"+map[bool]string{false: "id", true: "full"}[fullHead], func(t *testing.T) {
					dir := t.TempDir()
					input := auditInput(t, dir, "input.fa"+suffix, string(encoded))
					output := auditInput(t, dir, "output.fa", "keep output\n")
					indexSuffix := ".fai"
					flags := []string{"faidx", input, "-U", "--skip-file-check", "-o", output}
					if fullHead {
						indexSuffix = ".seqkit.fai"
						flags = append(flags, "-f")
					}
					index := auditInput(t, dir, "input.fa"+suffix+indexSuffix, "keep index\n")
					_, stderr, err := runCLI(t, "", flags...)
					if err == nil || !strings.Contains(stderr, "not supported") {
						t.Errorf("compressed input was not rejected early: %v %s", err, stderr)
					}
					if (strings.Contains(stderr, "bgzip") && strings.Contains(stderr, "seqkit seq")) != (extension == ".gz") {
						t.Errorf("unexpected gzip conversion advice for %s: %s", suffix, stderr)
					}
					for path, want := range map[string]string{output: "keep output\n", index: "keep index\n"} {
						data, err := os.ReadFile(path)
						if err != nil || string(data) != want {
							t.Errorf("file changed before compression validation: %s: %v", path, err)
						}
					}
				})
			}
		}
	}
}

// TestFaidxRegionStdin validates index paths before the region reader closes stdin.
func TestFaidxRegionStdin(t *testing.T) {
	dir := t.TempDir()
	input := auditInput(t, dir, "input.fa", ">r\nACGT\n")
	for _, flags := range [][]string{nil, nil, {"-U"}} {
		args := append([]string{"faidx", input, "-l", "-"}, flags...)
		output, stderr, err := runCLI(t, "r:1-2\n", args...)
		if err != nil || output != ">r:1-2\nAC\n" {
			t.Fatalf("region stdin failed with index creation/reuse/update: %v %s", err, stderr)
		}
	}
	// A redirected region stream must still be protected from index replacement.
	index := auditInput(t, dir, "input.fa.fai", "r:1-2\n")
	output := auditInput(t, dir, "out.fa", "keep\n")
	f, err := os.Open(index)
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	ctx, cancel := context.WithTimeout(context.Background(), 10*time.Second)
	defer cancel()
	command := exec.CommandContext(ctx, os.Args[0], "-test.run=^TestCLIProcess$", "--", "faidx", input, "-U", "-l", "-", "-o", output)
	command.Env = append(os.Environ(), "SEQKIT_CLI_TEST_HELPER=1")
	command.Stdin = f
	message, err := command.CombinedOutput()
	data, readErr := os.ReadFile(index)
	out, outErr := os.ReadFile(output)
	if err == nil || !strings.Contains(string(message), "cannot be the same") || readErr != nil || string(data) != "r:1-2\n" || outErr != nil || string(out) != "keep\n" {
		t.Fatalf("region stdin was not protected: %v %s", err, message)
	}
}

// TestFaidxInvalidIDRegexp rejects invalid parsers before touching outputs or indexes.
func TestFaidxInvalidIDRegexp(t *testing.T) {
	for _, fullHead := range []bool{false, true} {
		for _, reuse := range []bool{false, true} {
			for _, pattern := range []string{"[", "r"} {
				dir := t.TempDir()
				input := auditInput(t, dir, "input.fa", ">r\nACGT\n")
				output := auditInput(t, dir, "out.fa", "keep\n")
				index := input + ".fai"
				args := []string{"faidx"}
				if fullHead {
					args = append(args, "-f")
					index = input + ".seqkit.fai"
				}
				const indexData = "r\t4\t3\t4\t5\n"
				if reuse {
					if err := os.WriteFile(index, []byte(indexData), 0600); err != nil {
						t.Fatal(err)
					}
					args = append(args, "-U")
				}
				args = append(args, "--id-regexp", pattern, "-o", output, input, "r")
				_, stderr, err := runCLI(t, "", args...)
				if err == nil || strings.Contains(stderr, "panic:") || !strings.Contains(stderr, "[ERRO]") {
					t.Fatalf("invalid parser %q (full=%v reuse=%v): %v %s", pattern, fullHead, reuse, err, stderr)
				}
				data, readErr := os.ReadFile(output)
				if readErr != nil || string(data) != "keep\n" {
					t.Fatalf("output changed: %q %v", data, readErr)
				}
				data, readErr = os.ReadFile(index)
				if reuse && (readErr != nil || string(data) != indexData) || !reuse && !os.IsNotExist(readErr) {
					t.Fatalf("index changed: %q %v", data, readErr)
				}
			}
		}
	}
}

// TestFaidxLongIndexRows keeps creation and reuse results identical.
func TestFaidxLongIndexRows(t *testing.T) {
	file := auditInput(t, t.TempDir(), "input.fa", ">short1\nACGT\n>"+strings.Repeat("x", 70_001)+"\nCCCC\n>short2\nTGCA\n")
	for attempt := 0; attempt < 2; attempt++ {
		out, stderr, err := runCLI(t, "", "faidx", file, "short1", "short2")
		if err != nil || out != ">short1\nACGT\n>short2\nTGCA\n" {
			t.Fatalf("attempt=%d: records lost across index reuse: %v %s", attempt, err, stderr)
		}
	}
}

// TestFaidxUpdateProtectsWorkingDirectory rejects an index path equal to cwd.
func TestFaidxUpdateProtectsWorkingDirectory(t *testing.T) {
	dir := t.TempDir()
	input := auditInput(t, dir, "input.fa", ">a\nACGT\n")
	index := input + ".fai"
	if err := os.Mkdir(index, 0700); err != nil {
		t.Fatal(err)
	}
	marker := auditInput(t, index, "keep", "keep\n")
	_, stderr, err := auditCLI(t, index, "", "faidx", "-U", "../input.fa")
	data, readErr := os.ReadFile(marker)
	if err == nil || readErr != nil || string(data) != "keep\n" {
		t.Fatalf("working directory was not protected: %v %s; marker=%v", err, stderr, readErr)
	}
}

// TestFaidxClippedStrands clips both orientations without turning empty ranges into hits.
func TestFaidxClippedStrands(t *testing.T) {
	file := auditInput(t, t.TempDir(), "input.fa", ">r\nACGTAACCGA\n>rna\nACGUAACCGA\n")
	for _, test := range []struct{ query, sequence string }{
		{"r:-12--1", "ACGTAACCGA"},
		{"r:-1--12", "TCGGTTACGT"},
		{"r:-12--3", "ACGTAACC"},
		{"r:-3--12", "GGTTACGT"},
		{"r:1-12", "ACGTAACCGA"},
		{"r:12-1", "TCGGTTACGT"},
		{"r:-20--12", ""},
		{"r:-12--20", ""},
		{"r:12-20", ""},
		{"r:20-12", ""},
		{"r:2--2", "CGTAACCG"},
		{"rna:-1--12", "UCGGUUACGU"},
	} {
		out, stderr, err := runCLI(t, "", "faidx", "--quiet", file, test.query)
		if err != nil || out != ">"+test.query+"\n"+test.sequence+"\n" {
			t.Fatalf("query %s: %q %v %s", test.query, out, err, stderr)
		}
	}
}

// TestFaidxIndexAuxiliaryAliases protects region and input lists during index updates.
func TestFaidxIndexAuxiliaryAliases(t *testing.T) {
	for _, flag := range []string{"-l", "--infile-list"} {
		dir := t.TempDir()
		input := auditInput(t, dir, "input.fa", ">r\nACGT\n")
		data := "r\n"
		if flag == "--infile-list" {
			data = input + "\n"
		}
		index := auditInput(t, dir, "input.fa.fai", data)
		output := auditInput(t, dir, "out.fa", "keep\n")
		args := []string{"faidx", "-U", flag, index, "-o", output}
		if flag == "-l" {
			args = append(args, input)
		}
		_, stderr, err := runCLI(t, "", args...)
		after, _ := os.ReadFile(index)
		out, _ := os.ReadFile(output)
		if err == nil || string(after) != data || string(out) != "keep\n" {
			t.Fatalf("auxiliary input overwritten: %v %s", err, stderr)
		}
	}
}

// TestFaidxDamagedAuxiliaryInput rejects incomplete auxiliary data.
func TestFaidxDamagedAuxiliaryInput(t *testing.T) {
	assertDamagedTextInput(t, "r\n", "faidx", "-l")
}

// TestFaidxEmptyIndexQueries keeps missing-ID failures consistent across index reuse.
func TestFaidxEmptyIndexQueries(t *testing.T) {
	for _, fullHead := range []bool{false, true} {
		input := auditInput(t, t.TempDir(), "empty.fa", "")
		args := []string{"faidx", "--quiet"}
		if fullHead {
			args = append(args, "-f")
		}
		args = append(args, input)
		for attempt := 0; attempt < 2; attempt++ {
			out, stderr, err := runCLI(t, "", append(args, "missing")...)
			if err == nil || out != "" || !strings.Contains(stderr, "sequence not found: missing") {
				t.Fatalf("full=%v attempt=%d: missing query succeeded: %q %v %s", fullHead, attempt, out, err, stderr)
			}
		}
		// Creating or reusing an empty index without queries is still valid.
		out, stderr, err := runCLI(t, "", args...)
		if err != nil || out != "" {
			t.Fatalf("index-only command failed: %q %v %s", out, err, stderr)
		}
	}
}

// TestFaidxRegexpTextIndex checks that -r selects text even when a compact index exists.
func TestFaidxRegexpTextIndex(t *testing.T) {
	for _, tc := range []struct{ file, input, want string }{
		{"ref.fa", ">a\n>b\nAC\n", ">a\n\n"},
		{"reads.fq", "@a\nT\n+\n!\n@b\nAC\n+\n12\n", "@a\nT\n+\n!\n"},
	} {
		path := auditInput(t, t.TempDir(), tc.file, tc.input)
		if out, stderr, err := runCLI(t, "", "faidx", "--compact", path, "a"); err != nil || out != tc.want {
			t.Fatalf("compact query: %q %v %s", out, err, stderr)
		}
		if fileNotExists(path+".fai.bin") || !fileNotExists(path+".fai") {
			t.Fatal("expected only a compact index")
		}
		out, stderr, err := runCLI(t, "", "faidx", "-r", path, "^a$")
		if err != nil || out != tc.want || fileNotExists(path+".fai") {
			t.Fatalf("regexp query: %q %v %s", out, err, stderr)
		}
		if _, _, err := runCLI(t, "", "faidx", "-r", "--compact", path, "^a$"); err == nil {
			t.Fatal("accepted --compact with -r")
		}
	}
}

// TestFaidxRegexpIgnoreCase keeps case-distinct IDs and applies case folding to
// the pattern, preserving regexp escapes and explicitly scoped case flags.
func TestFaidxRegexpIgnoreCase(t *testing.T) {
	for _, full := range []bool{false, true} {
		dir := t.TempDir()
		file := auditInput(t, dir, "input.fa", ">AbC\nACGT\n>abc\nTGCA\n>other\nAAAA\n")
		for _, tc := range []struct {
			pattern string
			ignore  bool
			want    string
		}{
			{"^ABC$", true, ">AbC\nACGT\n>abc\nTGCA"},
			{"^abc$", true, ">AbC\nACGT\n>abc\nTGCA"},
			{"^AbC$", false, ">AbC\nACGT"},
			{"(?-i)^AbC$", true, ">AbC\nACGT"},
			{`^\QAbC\E$`, true, ">AbC\nACGT\n>abc\nTGCA"},
		} {
			for _, fromFile := range []bool{false, true} {
				args := []string{"faidx", file, "-r"}
				if full {
					args = append(args, "-f")
				}
				if tc.ignore {
					args = append(args, "-i")
				}
				if fromFile {
					args = append(args, "-l", auditInput(t, dir, "patterns.txt", tc.pattern+"\n"))
				} else {
					args = append(args, tc.pattern)
				}
				out, stderr, err := runCLI(t, "", args...)
				records := strings.Split(strings.TrimSpace(out), ">")
				for i := range records {
					records[i] = strings.TrimSpace(records[i])
				}
				sort.Strings(records)
				want := strings.Split(tc.want, ">")
				for i := range want {
					want[i] = strings.TrimSpace(want[i])
				}
				sort.Strings(want)
				if err != nil || strings.Join(records, ">") != strings.Join(want, ">") {
					t.Fatalf("full=%v file=%v pattern=%q: got %q, want %q; %v %s", full, fromFile, tc.pattern, out, tc.want, err, stderr)
				}
			}
		}
	}
}

// TestFaidxQueryPreflight rejects malformed queries before creating or replacing
// outputs and indexes, including errors after a valid query and list-file input.
func TestFaidxQueryPreflight(t *testing.T) {
	for _, tc := range []struct {
		name, query string
		regex       bool
	}{
		{"regex", "[", true},
		{"start-overflow", "r:999999999999999999999999-2", false},
		{"end-overflow", "r:1-999999999999999999999999", false},
	} {
		t.Run(tc.name, func(t *testing.T) {
			for _, full := range []bool{false, true} {
				for _, fromFile := range []bool{false, true} {
					for _, existing := range []bool{false, true} {
						dir := t.TempDir()
						file := auditInput(t, dir, "input.fa", ">r\nACGT\n")
						output := auditInput(t, dir, "out.fa", "keep output\n")
						suffix := ".fai"
						args := []string{"faidx", file, "-U", "-o", output}
						if full {
							suffix = ".seqkit.fai"
							args = append(args, "-f")
						}
						index := file + suffix
						if existing {
							auditInput(t, dir, filepath.Base(index), "keep index\n")
						}
						if tc.regex {
							args = append(args, "-r")
						}
						if fromFile {
							args = append(args, "-l", auditInput(t, dir, "queries.txt", "r\n"+tc.query+"\n"))
						} else {
							args = append(args, "r", tc.query)
						}
						_, stderr, err := runCLI(t, "", args...)
						if err == nil || !strings.Contains(stderr, "invalid") {
							t.Errorf("query not rejected: %v %s", err, stderr)
						}
						data, readErr := os.ReadFile(output)
						if readErr != nil || string(data) != "keep output\n" {
							t.Errorf("output changed: full=%v fromFile=%v existing=%v: %v", full, fromFile, existing, readErr)
						}
						data, readErr = os.ReadFile(index)
						if existing {
							if readErr != nil || string(data) != "keep index\n" {
								t.Errorf("index replaced: %v", readErr)
							}
						} else if !os.IsNotExist(readErr) {
							t.Errorf("index created: %v", readErr)
						}
					}
				}
			}
		})
	}
}

// TestFaidxAmbiguousIDs selects the first physical record consistently for
// case-folded and custom IDs, with both index formats and reused indexes.
func TestFaidxAmbiguousIDs(t *testing.T) {
	for _, tc := range []struct {
		ids   []string
		query string
		flags []string
	}{
		{[]string{"AbC", "abc"}, "ABC", []string{"-i"}},
		{[]string{"r.first", "r.second"}, "r", []string{"--id-regexp", `^([^.]+)`}},
	} {
		for _, reverse := range []bool{false, true} {
			for _, full := range []bool{false, true} {
				ids := append([]string(nil), tc.ids...)
				if reverse {
					ids[0], ids[1] = ids[1], ids[0]
				}
				file := auditInput(t, t.TempDir(), "input.fa", ">"+ids[0]+"\nACGT\n>"+ids[1]+"\nTGCA\n")
				args := append([]string{"faidx", file, tc.query}, tc.flags...)
				head := ids[0]
				if full {
					args = append(args, "-f")
				} else if tc.query == "r" {
					head = "r"
				}
				want := ">" + head + "\nACGT\n"
				for attempt := 0; attempt < 6; attempt++ {
					out, stderr, err := runCLI(t, "", args...)
					if err != nil || out != want {
						t.Fatalf("query=%s reverse=%v full=%v attempt=%d: got %q, want %q; %v %s", tc.query, reverse, full, attempt, out, want, err, stderr)
					}
				}
			}
		}
	}
}

// TestFaidxBGZF checks standard offsets, cross-block queries and missing GZI recovery.
func TestFaidxBGZF(t *testing.T) {
	data := ">a\r\n" + strings.Repeat("ACGA\r\n", 35000) + ">b\r\nCAGT"
	file := auditInput(t, t.TempDir(), "input.fa.gz", string(compressedInput(t, ".bgz", data)))
	for i := 0; i < 3; i++ {
		if i == 2 {
			if err := os.Remove(file + ".gzi"); err != nil {
				t.Fatal(err)
			}
		}
		out, stderr, err := runCLI(t, "", "faidx", file, "a:3-12", "a:139999-139994", "b:-3--1")
		if err != nil || out != ">a:3-12\nGAACGAACGA\n>a:139999-139994\nCGTTCG\n>b:-3--1\nAGT\n" {
			t.Fatalf("attempt %d: %q %v %s", i, out, err, stderr)
		}
		index, err := os.ReadFile(file + ".fai")
		if err != nil || string(index) != "a\t140000\t4\t4\t6\nb\t4\t210008\t4\t4\n" || fileNotExists(file+".gzi") {
			t.Fatalf("missing or incorrect standard indexes: %q %v", index, err)
		}
	}
}

// TestFaidxCompact covers physical and virtual record offsets, duplicate IDs,
// cross-block reads, explicit selection, and rebuilding a damaged index.
func TestFaidxCompact(t *testing.T) {
	const first = ">b:-1--5\nTCGTT\n>a:70001-70005\nGCACT\n"
	for _, bgzf := range []bool{false, true} {
		data := ">a\n" + strings.Repeat("A", 70000) + "GCACT\n>b\r\nAAC\r\nGA\r\n>b\nCCCC"
		if bgzf {
			data = string(compressedInput(t, ".bgzf", data))
		}
		file := auditInput(t, t.TempDir(), "input.fa", data)
		query := func(flags ...string) {
			t.Helper()
			args := append([]string{"faidx", file, "b:-1--5", "a:70001-70005"}, flags...)
			want := first
			if len(flags) > 0 && flags[0] == "--compact" {
				want = ">b:-1--5\nTCGTT\n>b:-1--5\nGGGG\n>a:70001-70005\nGCACT\n"
			}
			if out, stderr, err := runCLI(t, "", args...); err != nil || out != want {
				t.Fatalf("bgzf=%v %v: %q %v %s", bgzf, flags, out, err, stderr)
			}
		}
		query("--compact")
		query("--compact")
		if fileNotExists(file+".fai.bin") || !fileNotExists(file+".fai") || !fileNotExists(file+".gzi") {
			t.Fatal("unexpected compact sidecars")
		}
		query()
		if fileNotExists(file+".fai") || fileNotExists(file+".gzi") == bgzf {
			t.Fatal("default did not build the standard index")
		}
		if err := os.WriteFile(file+".fai.bin", []byte("bad"), 0600); err != nil {
			t.Fatal(err)
		}
		query()
		if _, _, err := runCLI(t, "", "faidx", "--compact", file, "b"); err == nil {
			t.Fatal("corrupt compact index accepted")
		}
		query("--compact", "-U")
	}
}

// TestFaidxBGZFProtection checks sidecar collisions and failed rebuilds before output.
func TestFaidxBGZFProtection(t *testing.T) {
	dir := t.TempDir()
	data := compressedInput(t, ".bgz", ">a\nACGT\n")
	file := auditInput(t, dir, "input.bgz", string(data))
	for _, flags := range [][]string{nil, {"--compact"}} {
		if _, stderr, err := runCLI(t, "", append([]string{"faidx", file}, flags...)...); err != nil {
			t.Fatalf("index: %v %s", err, stderr)
		}
	}
	saved := map[string]string{}
	for _, ext := range []string{".fai", ".gzi", ".fai.bin"} {
		raw, err := os.ReadFile(file + ext)
		if err != nil {
			t.Fatal(err)
		}
		saved[file+ext] = string(raw)
		if _, _, err := runCLI(t, "", "faidx", file, "a", "-U", "-o", file+ext); err == nil {
			t.Fatalf("overwrote %s", ext)
		}
	}
	output := auditInput(t, dir, "out", "keep")
	saved[output] = "keep"
	if err := os.WriteFile(file, data[:len(data)/2], 0600); err != nil {
		t.Fatal(err)
	}
	for _, flags := range [][]string{nil, {"--compact"}} {
		if _, _, err := runCLI(t, "", append([]string{"faidx", "-U", file, "a", "-o", output}, flags...)...); err == nil {
			t.Fatal("accepted truncated block")
		}
	}
	for path, want := range saved {
		if raw, err := os.ReadFile(path); err != nil || string(raw) != want {
			t.Fatalf("changed %s: %v", path, err)
		}
	}
}

// TestFaidxCompactPages checks many on-disk pages, long split headers, and
// output of successful queries in a batch containing a missing ID.
func TestFaidxCompactPages(t *testing.T) {
	var data strings.Builder
	data.WriteString("\xef\xbb\xbf>first\nTAGC\n")
	for i := 0; i < 1024; i++ {
		fmt.Fprintf(&data, ">r%d\nACGT\n", i)
	}
	id := strings.Repeat("x", 140000)
	data.WriteString(">" + id + "\nTAGC")
	file := auditInput(t, t.TempDir(), "input.bgzf", string(compressedInput(t, ".bgzf", data.String())))
	out, stderr, err := runCLI(t, "first\nr512\nabsent\nr1023\n"+id+":1-2\n", "faidx", "--compact", "-l", "-", file)
	if err == nil || !strings.Contains(stderr, "sequence not found: absent") || out != ">first\nTAGC\n>r512\nACGT\n>r1023\nACGT\n>"+id+":1-2\nTA\n" {
		t.Fatalf("unexpected batch result: length=%d, %v %s", len(out), err, stderr)
	}
}

// TestFaidxFastqRegions checks literal ID precedence and paired base/quality slicing
// with both index formats, including wrapped reads and differently sized duplicates.
func TestFaidxFastqRegions(t *testing.T) {
	const reads = "@run:7\nTT\n+\n!!\n@run:7:2 extra\nAACG\nTA\n+\n1234\n56\n" +
		"@run:7:2\nCC\n+\n##\n@run:7:2-3\nGG\n+\n++\n@id:18446744073709551615\nAC\n+\n12\n"
	const first = "@run:7:2\nAACGTA\n+\n123456\n@run:7:2-3\nGG\n+\n++\n" +
		"@run:7:2:2-5\nACGT\n+\n2345\n@run:7:2:4-4\nG\n+\n4\n" +
		"@run:7:2:5-\nTA\n+\n56\n@run:7:2:-3--1\nGTA\n+\n456\n" +
		"@run:7:2:5-3\nACG\n+\n543\n@run:7:2:-1--8\nTACGTT\n+\n654321\n" +
		"@run:7:2:9-12\n\n+\n\n@id:18446744073709551615\nAC\n+\n12\n"
	const all = "@run:7:2\nAACGTA\n+\n123456\n@run:7:2\nCC\n+\n##\n@run:7:2-3\nGG\n+\n++\n" +
		"@run:7:2:2-5\nACGT\n+\n2345\n@run:7:2:2-5\nC\n+\n#\n" +
		"@run:7:2:4-4\nG\n+\n4\n@run:7:2:4-4\n\n+\n\n" +
		"@run:7:2:5-\nTA\n+\n56\n@run:7:2:5-\n\n+\n\n" +
		"@run:7:2:-3--1\nGTA\n+\n456\n@run:7:2:-3--1\nCC\n+\n##\n" +
		"@run:7:2:5-3\nACG\n+\n543\n@run:7:2:5-3\n\n+\n\n" +
		"@run:7:2:-1--8\nTACGTT\n+\n654321\n@run:7:2:-1--8\nGG\n+\n##\n" +
		"@run:7:2:9-12\n\n+\n\n@run:7:2:9-12\n\n+\n\n@id:18446744073709551615\nAC\n+\n12\n"
	for ext, want := range map[string]string{".fai.bin": all, ".fai": first} {
		t.Run(ext, func(t *testing.T) {
			file := auditInput(t, t.TempDir(), "reads.fq", reads)
			args := []string{"faidx", file}
			if ext == ".fai" {
				args = append(args, "--fai")
			}
			if _, stderr, err := runCLI(t, "", args...); err != nil {
				t.Fatalf("index: %v %s", err, stderr)
			}
			if _, err := os.Stat(file + ext); err != nil {
				t.Fatal(err)
			}
			out, stderr, err := runCLI(t, "run:7:2\n\nrun:7:2-3\n", append(args, "-l", "-",
				"run:7:2:2-5", "run:7:2:4", "run:7:2:5-", "run:7:2:-3--1",
				"run:7:2:5-3", "run:7:2:-1--8", "run:7:2:9-12", "id:18446744073709551615")...)
			if err != nil || out != want {
				t.Fatalf("regions: %q %v %s", out, err, stderr)
			}
			if ext == ".fai" && !fileNotExists(file+".fai.bin") {
				t.Fatal("created .fai.bin instead of reusing .fai")
			}
		})
	}
}

// TestFaidxFastqIndexChoice checks BGZF sidecars, explicit selection and damaged indexes.
func TestFaidxFastqIndexChoice(t *testing.T) {
	dir := t.TempDir()
	file := filepath.Join(dir, "reads.fq.gz")
	const read = "@x:1\nACGT\n+\nABCD\n"
	if _, stderr, err := runCLI(t, read, "seq", "-o", file); err != nil {
		t.Fatalf("BGZF: %v %s", err, stderr)
	}
	query := func(flags ...string) {
		t.Helper()
		args := append([]string{"faidx", file, "x:1:2-3"}, flags...)
		if out, stderr, err := runCLI(t, "", args...); err != nil || out != "@x:1:2-3\nCG\n+\nBC\n" {
			t.Fatalf("query %v: %q %v %s", flags, out, err, stderr)
		}
	}
	query()
	if fileNotExists(file+".fai.bin") || !fileNotExists(file+".fqi") || !fileNotExists(file+".gzi") || !fileNotExists(file+".fai") {
		t.Fatal("expected only a .fai.bin sidecar for compact BGZF queries")
	}
	query("--fai")
	data, err := os.ReadFile(file + ".fai")
	if err != nil || len(strings.Split(string(data), "\t")) != 6 || fileNotExists(file+".gzi") {
		t.Fatalf("missing or invalid standard BGZF indexes: %q %v", data, err)
	}
	// A corrupt preferred index must fail without falling back to the text index.
	auditInput(t, dir, "reads.fq.gz.fai.bin", "broken")
	if _, _, err := runCLI(t, "", "faidx", file, "x:1"); err == nil {
		t.Fatal("silently bypassed damaged .fai.bin")
	}
	query("--fai")
	query("-U")
}

// TestFaidxFastqForeignIndex keeps existing .fqi files out of binary discovery.
func TestFaidxFastqForeignIndex(t *testing.T) {
	dir := t.TempDir()
	file := auditInput(t, dir, "reads.fq", "@r\nACG\n+\n123\n")
	const text = "r\t3\t3\t3\t4\t9\n"
	other := auditInput(t, dir, "reads.fq.fqi", text)
	out, stderr, err := runCLI(t, "", "faidx", "-U", file, "r:3-1")
	if err != nil || out != "@r:3-1\nCGT\n+\n321\n" || fileNotExists(file+".fai.bin") {
		t.Fatalf("compact query: %q %v %s", out, err, stderr)
	}
	if _, _, err := runCLI(t, "", "faidx", file, "r", "-o", other); err == nil {
		t.Fatal("allowed output to overwrite .fqi")
	}
	if data, err := os.ReadFile(other); err != nil || string(data) != text {
		t.Fatalf("changed existing .fqi: %v", err)
	}
}

// TestFaidxFastqIDModes checks ID-only matching, full headers and missing queries.
func TestFaidxFastqIDModes(t *testing.T) {
	file := auditInput(t, t.TempDir(), "reads.fq", "@R:1 first\nAUGA\n+\n1234\n@r:1 second\nGG\n+\n!!\n")
	out, stderr, err := runCLI(t, "", "faidx", "-i", file, "missing", "r:1:4-1")
	if err == nil || !strings.Contains(stderr, "sequence not found: missing") || out != "@R:1:4-1\nUCAU\n+\n4321\n" {
		t.Fatalf("mixed queries: %q %v %s", out, err, stderr)
	}
	out, stderr, err = runCLI(t, "", "faidx", "-rif", file, "^r:1$", "^R:")
	if err != nil || out != "@R:1 first\nAUGA\n+\n1234\n@r:1 second\nGG\n+\n!!\n" {
		t.Fatalf("regex: %q %v %s", out, err, stderr)
	}
	out, stderr, err = runCLI(t, "", "faidx", file, "--id-regexp", " (.+)$", "second:1-2")
	if err != nil || out != "@second:1-2\nGG\n+\n!!\n" {
		t.Fatalf("custom ID: %q %v %s", out, err, stderr)
	}
}

// TestFaidxFastqPreflight protects the source, index, auxiliary files and output.
func TestFaidxFastqPreflight(t *testing.T) {
	dir := t.TempDir()
	const read = "@x\nAC\n+\n12\n"
	file := auditInput(t, dir, "reads.fq", read)
	index := auditInput(t, dir, "reads.fq.fai.bin", "keep index\n")
	out := auditInput(t, dir, "out.fq", "keep output\n")
	alias := filepath.Join(dir, "alias")
	if err := os.Link(index, alias); err != nil {
		t.Fatal(err)
	}
	for _, args := range [][]string{
		{"-o", dir}, {"-o", file}, {"-o", alias, "--fai"}, {"-o", out, "-l", alias},
		{"-o", out, "-r", "["}, {"-o", out, "x:1-99999999999999999999999"},
	} {
		if _, _, err := runCLI(t, "", append([]string{"faidx", file, "-U"}, args...)...); err == nil {
			t.Fatalf("accepted %v", args)
		}
		for path, want := range map[string]string{file: read, index: "keep index\n", out: "keep output\n"} {
			if data, err := os.ReadFile(path); err != nil || string(data) != want {
				t.Fatalf("%v changed %s: %v", args, path, err)
			}
		}
	}
}

// TestFaidxFastqInvalidInput leaves previous results intact on a failed rebuild.
func TestFaidxFastqInvalidInput(t *testing.T) {
	dir := t.TempDir()
	// Use ordinary gzip here because SeqKit writes BGZF for .gz files.
	file := auditInput(t, dir, "reads.fq.gz", string(compressedInput(t, ".gz", "@r\nAC\n+\n12\n")))
	index := auditInput(t, dir, "reads.fq.gz.fai.bin", "old index")
	output := auditInput(t, dir, "out.fq", "old output")
	for _, msg := range []string{"BGZF", "quality"} {
		if msg == "quality" {
			auditInput(t, dir, "reads.fq.gz", "@r\nAC\n+\n1\n")
		}
		_, stderr, err := runCLI(t, "", "faidx", file, "-U", "r", "-o", output)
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

// TestFaidxFormatDefaults checks that neither a suffix nor another index selects the layout.
func TestFaidxFormatDefaults(t *testing.T) {
	dir := t.TempDir()
	for _, tc := range []struct{ file, data, flag, ext string }{
		{"reads.fa", "@r\nACGT\n+\n4321\n", "--fai", ".fai.bin"},
		{"ref.fq", ">r\nACGT\n", "--compact", ".fai"},
	} {
		file := auditInput(t, dir, tc.file, tc.data)
		if _, _, err := runCLI(t, "", "faidx", "--compact", "--fai", file); err == nil {
			t.Fatal("accepted conflicting index flags")
		}
		if _, stderr, err := runCLI(t, "", "faidx", tc.flag, file); err != nil || !fileNotExists(file+tc.ext) {
			t.Fatalf("explicit selection for %s: %v %s", tc.file, err, stderr)
		}
		out, stderr, err := runCLI(t, "", "faidx", file, "r")
		if err != nil || fileNotExists(file+tc.ext) || out != tc.data {
			t.Fatalf("default selection for %s: %q %v %s", tc.file, out, err, stderr)
		}
	}
}

// TestFaidxEmptySelections distinguishes missing keys from valid empty FASTA IDs.
func TestFaidxEmptySelections(t *testing.T) {
	dir := t.TempDir()
	file := auditInput(t, dir, "ref.fa", ">\nAC\n>r\nGT\n")
	if out, stderr, err := runCLI(t, "", "faidx", "-i", file, "absent"); err == nil || out != "" || !strings.Contains(stderr, "sequence not found") {
		t.Fatalf("missing ID: %q %v %s", out, err, stderr)
	}
	for _, path := range []string{file, auditInput(t, dir, "reads.fq", "@r\nAC\n+\n12\n")} {
		if out, stderr, err := runCLI(t, "", "faidx", "-r", "-l", "-", path); err != nil || out != "" {
			t.Fatalf("empty pattern list: %q %v %s", out, err, stderr)
		}
	}
}

// TestFaidxCompactSourceMetadata checks that a timestamp change warns once per open.
func TestFaidxCompactSourceMetadata(t *testing.T) {
	const read = "@r\nAC\n+\n12\n"
	path := auditInput(t, t.TempDir(), "reads.fq.gz", string(compressedInput(t, ".bgzf", read)))
	if _, stderr, err := runCLI(t, "", "faidx", path); err != nil || strings.Contains(stderr, "[fai warning]") {
		t.Fatalf("build: %v %s", err, stderr)
	}
	stamp := time.Unix(1700000000, 0)
	if err := os.Chtimes(path, stamp, stamp); err != nil {
		t.Fatal(err)
	}
	out, stderr, err := runCLI(t, "", "faidx", path, "r", "r")
	if err != nil || out != read+read || strings.Count(stderr, "modification time") != 1 {
		t.Fatalf("changed timestamp: %q %v %s", out, err, stderr)
	}
	if _, stderr, err := runCLI(t, "", "faidx", "-U", path, "r"); err != nil || strings.Contains(stderr, "[fai warning]") {
		t.Fatalf("rebuild: %v %s", err, stderr)
	}
	if err := os.WriteFile(path, compressedInput(t, ".bgzf", read+"@s\nT\n+\n!\n"), 0600); err != nil {
		t.Fatal(err)
	}
	out, stderr, err = runCLI(t, "", "faidx", path, "r")
	if err == nil || out != "" || !strings.Contains(stderr, "source file size") || strings.Contains(stderr, "[fai warning]") {
		t.Fatalf("changed size: %q %v %s", out, err, stderr)
	}
}

// TestFaidxDuplicates checks warnings at build time and per-query ordering on reuse.
func TestFaidxDuplicates(t *testing.T) {
	const a1 = "@a\nAC\n+\n12\n"
	const a2 = "@a\nTG\n+\n34\n"
	const b = "@b\nGG\n+\n56\n"
	data := a1 + b + a2 + b + a1
	for _, compact := range []bool{false, true} {
		path := auditInput(t, t.TempDir(), "reads.fq.gz", string(compressedInput(t, ".bgzf", data)))
		args := []string{"faidx", path, "a", "b", "a"}
		want := a1 + b + a1
		if compact {
			want = a1 + a2 + a1 + b + b + a1 + a2 + a1
		} else {
			args = append(args, "--fai")
		}
		for attempt := range 2 {
			out, stderr, err := runCLI(t, "", args...)
			if err != nil || out != want {
				t.Fatalf("compact=%v: %q %v %s", compact, out, err, stderr)
			}
			if !compact && attempt == 0 {
				if strings.Count(stderr, "[fai warning]") != 2 || !strings.Contains(stderr, `duplicate ID "a"`) || !strings.Contains(stderr, "skipped duplicate records: 3") {
					t.Fatalf("expected first duplicate ID and count: %s", stderr)
				}
			} else if strings.Contains(stderr, "[fai warning]") {
				t.Fatalf("unexpected warning: %s", stderr)
			}
		}
	}
}

// TestFaidxFastqNumericIDs checks exact IDs that look like overflowing ranges.
func TestFaidxFastqNumericIDs(t *testing.T) {
	const a = "r:999999999999999999999-1"
	const b = "r:1-999999999999999999999"
	const data = "@" + a + "\nAC\n+\n12\n@" + b + "\nGT\n+\n34\n"
	file := auditInput(t, t.TempDir(), "r.fq.gz", string(compressedInput(t, ".bgz", data)))
	for _, flag := range []string{"--compact", "--fai", "-f", "-i"} {
		got, stderr, err := runCLI(t, a+"\n", "faidx", flag, file, "-l", "-", b)
		if err != nil || got != data {
			t.Errorf("%s: %v %s", flag, err, stderr)
		}
		// A missing overflowing range must still fail before truncating -o.
		out := auditInput(t, filepath.Dir(file), "out.fq", "keep")
		_, _, err = runCLI(t, "", "faidx", flag, file, "missing:"+a, "-o", out)
		if content, readErr := os.ReadFile(out); err == nil || readErr != nil || string(content) != "keep" {
			t.Errorf("%s: invalid coordinate changed output", flag)
		}
	}
}

// TestFaidxFastqSingleCoordinateOverflow protects existing outputs and indexes.
func TestFaidxFastqSingleCoordinateOverflow(t *testing.T) {
	pos := strconv.FormatUint(uint64(math.MaxInt)+1, 10)
	literal := "@literal:" + pos + "\nGT\n+\n34\n"
	for _, mode := range []struct{ flag, ext string }{
		{"--compact", ".fai.bin"},
		{"--fai", ".fai"},
	} {
		t.Run(mode.flag, func(t *testing.T) {
			dir := t.TempDir()
			file := auditInput(t, dir, "reads.fq", "@r\nAC\n+\n12\n"+literal)
			out := auditInput(t, dir, "out.fq", "keep output\n")
			index := file + mode.ext
			checkOverflow := func(extra ...string) {
				t.Helper()
				args := []string{"faidx", mode.flag, file, "r", "r:" + pos, "-o", out}
				_, stderr, err := runCLI(t, "", append(args, extra...)...)
				if err == nil || !strings.Contains(stderr, "invalid region coordinate") {
					t.Errorf("expected coordinate error: %v %s", err, stderr)
				}
				if data, err := os.ReadFile(out); err != nil || string(data) != "keep output\n" {
					t.Errorf("output changed: %q %v", data, err)
				}
			}

			checkOverflow()
			if _, err := os.Stat(index); !os.IsNotExist(err) {
				t.Fatalf("unexpected index after failed query: %v", err)
			}
			got, stderr, err := runCLI(t, "", "faidx", mode.flag, file, "literal:"+pos)
			if err != nil || got != literal {
				t.Fatalf("literal ID: got %q, %v %s", got, err, stderr)
			}
			saved, err := os.ReadFile(index)
			if err != nil {
				t.Fatal(err)
			}
			checkOverflow()
			checkOverflow("-U")
			if data, err := os.ReadFile(index); err != nil || string(data) != string(saved) {
				t.Errorf("index changed: %v", err)
			}
		})
	}
}
