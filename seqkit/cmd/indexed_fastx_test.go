package cmd

import (
	"bytes"
	"os"
	"path/filepath"
	"runtime"
	"strings"
	"testing"
)

// TestTwoPassLongRecords splits CRLF across chunks, with an unterminated final line.
func TestTwoPassLongRecords(t *testing.T) {
	const indexedChunkSize = 1 << 20
	dir := t.TempDir()
	bases := strings.Repeat("ACGT", indexedChunkSize/4) + "TA"
	qual := strings.Repeat("!+#@", indexedChunkSize/4) + "12"
	wrap := func(s string) string {
		return s[:indexedChunkSize-1] + "\r\n" + s[indexedChunkSize-1:]
	}
	fasta := auditInput(t, dir, "ref.fa", ">long\n"+wrap(bases)+"\n>short\nT\n")
	fastq := "@long\n" + wrap(bases) + "\n+\n" + wrap(qual)
	bgzf := auditInput(t, dir, "reads.fq.gz", string(compressedInput(t, ".bgzf", fastq)))
	for _, tc := range []struct{ path, width, want string }{
		{fasta, "0", ">short\nT\n>long\n" + bases + "\n"},
		{bgzf, "64", "@long\n" + strings.Repeat(strings.Repeat("ACGT", 16)+"\n", indexedChunkSize/64) +
			"TA\n+\n" + strings.Repeat(strings.Repeat("!+#@", 16)+"\n", indexedChunkSize/64) + "12\n"},
	} {
		got, stderr, err := runCLI(t, "", "sort", "-2", "-l", "-w", tc.width, tc.path)
		if err != nil || got != tc.want {
			t.Fatalf("%s: got %d bytes, want %d: %v %s", tc.path, len(got), len(tc.want), err, stderr)
		}
	}
}

// TestTwoPassFASTQ compares reordered bases, names and qualities with one-pass
// output, including wrapped reads, a final line without LF, and gzip fallback.
func TestTwoPassFASTQ(t *testing.T) {
	dir := t.TempDir()
	data := "@b\nGA\nCT\n+\n12\n34\n@a\nACG\n+\n@+#\n@c\nTTT\n+\n789"
	plain := auditInput(t, dir, "reads.fq", data)
	bgzf := auditInput(t, dir, "blocks.fq.gz", string(compressedInput(t, ".bgz", data)))
	gzip := auditInput(t, dir, "regular.fq.gz", string(compressedInput(t, ".gz", data)))
	for _, flags := range [][]string{{"sort", "-s", "-L", "1"}, {"sort", "-l", "-w", "2"}, {"shuffle", "-s", "23", "--tmp-dir", dir}} {
		want, _, err := runCLI(t, "", append(flags, plain)...)
		if err != nil || !strings.Contains(want, "+\n") {
			t.Fatalf("single pass: %v", err)
		}
		for _, tc := range []struct{ file, mode string }{{plain, "direct"}, {bgzf, "direct"}, {bgzf, "cache"}, {bgzf, "temp"}, {gzip, "cache"}} {
			args := append(append([]string{}, flags...), "-2", "--bgzf-mode", tc.mode, tc.file)
			got, se, err := runCLI(t, "", args...)
			if err != nil || got != want {
				t.Fatalf("%s %s %s: %v %s", flags[0], tc.file, tc.mode, err, se)
			}
		}
	}
	index, err := os.ReadFile(bgzf + ".seqkit.fai")
	if err != nil || bytes.Count(index, []byte{'\t'}) != 15 {
		t.Fatalf("expected three six-column rows: %v", err)
	}
	for _, suffix := range []string{".seqkit.fai", ".gzi", ".fai.bin"} {
		_, err := os.Stat(bgzf + suffix)
		if (suffix == ".fai.bin") != os.IsNotExist(err) {
			t.Fatalf("unexpected %s state: %v", suffix, err)
		}
		if _, err = os.Stat(gzip + suffix); !os.IsNotExist(err) {
			t.Fatalf("gzip sidecar: %v", err)
		}
	}
	leftovers, err := filepath.Glob(filepath.Join(dir, "seqkit-*.fastx*"))
	if err != nil || len(leftovers) > 0 {
		t.Fatalf("temporary files remain: %v", err)
	}
}

// TestTwoPassBGZFProtection covers the extra index written alongside BGZF.
func TestTwoPassBGZFProtection(t *testing.T) {
	dir := t.TempDir()
	file := auditInput(t, dir, "in.fq.gz", string(compressedInput(t, ".bgz", "@b\nCT\n+\n34\n")))
	for _, cmd := range []string{"sort", "shuffle"} {
		if _, _, err := runCLI(t, "", cmd, "-2", "-U", file, "-o", file+".gzi"); err == nil {
			t.Fatal("accepted GZI output")
		}
		if _, err := os.Stat(file + ".seqkit.fai"); !os.IsNotExist(err) {
			t.Fatal("created index before validating output")
		}
	}
}

// TestTwoPassDirectoryPreflight rejects a working-directory alias before indexing.
func TestTwoPassDirectoryPreflight(t *testing.T) {
	dir := t.TempDir()
	alias := filepath.Join(dir, "alias")
	if err := os.Symlink(dir, alias); err != nil {
		t.Skip(err)
	}
	file := auditInput(t, dir, "reads.fq.gz", string(compressedInput(t, ".bgz", "@a\nCA\n+\n13\n")))
	for _, args := range [][]string{{"split", "-2", "-p", "1", "-f", "-O", alias, file}, {"shuffle", "-2", "--bgzf-mode", "temp", "--tmp-dir", alias, file}} {
		if _, _, err := auditCLI(t, dir, "", args...); err == nil {
			t.Fatal("accepted working directory alias")
		}
	}
	if _, err := os.Stat(file + ".seqkit.fai"); !os.IsNotExist(err) {
		t.Fatal("updated index before directory preflight")
	}
}

// TestTwoPassIndexAliases protects indexes even when the command reads a different one.
func TestTwoPassIndexAliases(t *testing.T) {
	for _, command := range []string{"sort", "shuffle", "split"} {
		t.Run(command, func(t *testing.T) {
			dir := t.TempDir()
			file := auditInput(t, dir, "r.fq", "@a\nAC\n+\n12\n")
			index := auditInput(t, dir, "r.fq.fai.bin", "keep")
			outdir := filepath.Join(dir, "parts")
			if err := os.Mkdir(outdir, 0700); err != nil {
				t.Fatal(err)
			}
			alias := filepath.Join(outdir, "piece_001.fq")
			if err := os.Link(index, alias); err != nil {
				t.Fatal(err)
			}
			args := []string{command, "-2", file, "-o", alias}
			if command == "split" {
				args = []string{"split", "-2", file, "-s", "1", "-P", "piece_", "-O", outdir, "-f"}
			}
			_, stderr, err := runCLI(t, "", append(args, "--skip-file-check")...)
			got, readErr := os.ReadFile(index)
			if err == nil || readErr != nil || string(got) != "keep" || !strings.Contains(stderr, "cannot be the same") {
				t.Fatalf("index not protected: %v %v %s", err, readErr, stderr)
			}
		})
	}
}

// TestTwoPassFailureCleanup covers errors after opening the temporary index.
func TestTwoPassFailureCleanup(t *testing.T) {
	for _, tc := range []struct {
		args []string
		keep bool
	}{
		{[]string{"sort", "-2"}, false},
		{[]string{"sort", "-2", "-k"}, true},
		{[]string{"split", "-2", "-r", "9:10"}, false},
		{[]string{"shuffle", "-2"}, false},
	} {
		t.Run(strings.Join(tc.args, "_"), func(t *testing.T) {
			dir := t.TempDir()
			reads := "@a first\nAC\n+\n12\n@a second\nTG\n+\n34\n"
			file := auditInput(t, dir, "in.fq.gz", string(compressedInput(t, ".gz", reads)))
			args := append(tc.args, file)
			if args[0] == "shuffle" {
				args = append(args, "--tmp-dir", dir, "-o", dir)
			}
			if _, _, err := runCLI(t, "", args...); err == nil {
				t.Fatal("expected failure")
			}
			files, err := filepath.Glob(filepath.Join(dir, "seqkit-*.fastx*"))
			if err != nil || tc.keep && len(files) != 2 || !tc.keep && len(files) != 0 {
				t.Fatalf("unexpected temporary files: %v %v", files, err)
			}
		})
	}
}

// TestTwoPassPrivateFiles covers the decompressed input and its full-header index.
func TestTwoPassPrivateFiles(t *testing.T) {
	if runtime.GOOS == "windows" {
		t.Skip("Unix file permissions")
	}
	for _, input := range []string{">r\nAC\n", "@r\nAC\n+\n12\n"} {
		dir := t.TempDir()
		if _, stderr, err := runCLI(t, input, "shuffle", "-2", "-k", "--tmp-dir", dir); err != nil {
			t.Fatalf("%v: %s", err, stderr)
		}
		files, err := filepath.Glob(filepath.Join(dir, "seqkit-*.fastx*"))
		if err != nil || len(files) != 2 {
			t.Fatalf("temporary files: %v %v", files, err)
		}
		for _, file := range files {
			info, err := os.Stat(file)
			if err != nil {
				t.Fatal(err)
			}
			if info.Mode().Perm()&0077 != 0 || info.Size() == 0 {
				t.Errorf("%s: mode %04o, size %d", file, info.Mode().Perm(), info.Size())
			}
		}
	}
}
