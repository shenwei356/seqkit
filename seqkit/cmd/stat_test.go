package cmd

import (
	"fmt"
	"math"
	"os"
	"strconv"
	"strings"
	"testing"
)

// TestStatsPercentageRounding checks exact decimal ties in both output modes.
func TestStatsPercentageRounding(t *testing.T) {
	for _, tc := range []struct {
		count int
		want  string
	}{
		{3, "0.02"},
		{899, "4.5"},
		{900, "4.5"},
		{901, "4.51"},
		{1100, "5.5"},
	} {
		t.Run(strconv.Itoa(tc.count), func(t *testing.T) {
			const total = 20000
			input := "@r\n" + strings.Repeat("G", tc.count) + strings.Repeat("A", total-tc.count) +
				"\n+\n" + strings.Repeat("I", tc.count) + strings.Repeat("!", total-tc.count) + "\n"
			checkStatsOutput(t, input, map[string]string{"Q20(%)": tc.want, "Q30(%)": tc.want, "GC(%)": tc.want})
		})
	}
}

// TestStatsLengthPrecision checks that the average rounds to an integer.
func TestStatsLengthPrecision(t *testing.T) {
	checkStatsOutput(t, ">a\nA\n>b\nAC\n>c\nACG\n>d\nACGT\n",
		map[string]string{"avg_len": "3", "Q1": "1.5", "Q2": "2.5", "Q3": "3.5"})
	checkStatsOutput(t, ">a\n"+strings.Repeat("A", 1000)+"\n", map[string]string{"avg_len": "1000"})
}

// checkStatsOutput compares named numeric columns across the aligned and TSV output.
func checkStatsOutput(t *testing.T, input string, want map[string]string) {
	t.Helper()
	for _, flag := range []string{"-a", "-Ta"} {
		out, stderr, err := runCLI(t, input, "stats", flag)
		if err != nil {
			t.Fatalf("stats %s: %v %s", flag, err, stderr)
		}
		rows := strings.Split(strings.TrimSpace(out), "\n")
		if len(rows) != 2 {
			t.Fatalf("expected header and one row: %q", out)
		}
		header, values := strings.Fields(rows[0]), strings.Fields(rows[1])
		if len(header) != len(values) {
			t.Fatalf("mismatched columns: %q", out)
		}
		fields := make(map[string]string, len(header))
		for i, name := range header {
			fields[name] = values[i]
		}
		for name, expected := range want {
			if strings.ReplaceAll(fields[name], ",", "") != expected {
				t.Errorf("%s %s=%q, want %q", flag, name, fields[name], expected)
			}
		}
	}
}

// TestStatsLeadingEmptyRecords keeps alphabet-dependent counts independent of
// where empty records occur, while preserving explicitly selected alphabets.
func TestStatsLeadingEmptyRecords(t *testing.T) {
	for _, tc := range []struct {
		bases, alphabet, gc, unknown string
		flags                        []string
	}{
		{"GCNN", "DNA", "50", "2", nil},
		{"GUNN", "RNA", "25", "2", nil},
		{"EFXX", "Protein", "0", "2", nil},
		{"GCNN", "Unlimit", "0", "0", []string{"-t", "unlimit"}},
	} {
		for _, fastq := range []bool{false, true} {
			t.Run(fmt.Sprintf("%s/fastq=%t", tc.alphabet, fastq), func(t *testing.T) {
				empty, record := ">empty\n", ">r\n"+tc.bases+"\n"
				if fastq {
					empty, record = "@empty\n\n+\n\n", "@r\n"+tc.bases+"\n+\nIIII\n"
				}
				args := append([]string{"stats", "-Ta"}, tc.flags...)
				var baseline string
				for _, input := range []string{record + empty, empty + record} {
					out, stderr, err := runCLI(t, input, args...)
					if err != nil {
						t.Fatalf("stats failed: %v %s", err, stderr)
					}
					rows := strings.Split(strings.TrimSpace(out), "\n")
					if len(rows) != 2 {
						t.Fatalf("expected one statistics row, got %d", len(rows)-1)
					}
					fields := make(map[string]string)
					values := strings.Split(rows[1], "\t")
					for i, name := range strings.Split(rows[0], "\t") {
						fields[name] = values[i]
					}
					for name, want := range map[string]string{"type": tc.alphabet, "GC(%)": tc.gc, "sum_n": tc.unknown, "num_seqs": "2"} {
						if fields[name] != want {
							t.Errorf("%s=%s, want %s", name, fields[name], want)
						}
					}
					if baseline != "" && out != baseline {
						t.Error("moving the empty record changed statistics")
					}
					baseline = out
				}
			})
		}
	}
}

// TestStatsZeroLengthRecords reports finite zero metrics without discarding records.
func TestStatsZeroLengthRecords(t *testing.T) {
	for _, test := range []struct {
		input string
		count int
	}{
		{"", 0}, {">a\n", 1}, {">a\n>b\n", 2},
		{"@a\n\n+\n\n", 1}, {"@a\n\n+\n\n@b\n\n+\n\n", 2},
	} {
		out, stderr, err := runCLI(t, test.input, "stats", "-Ta", "-N", "0,50,100")
		if err != nil {
			t.Fatalf("empty records rejected: %v %s", err, stderr)
		}
		rows := strings.Split(strings.TrimSpace(out), "\n")
		if len(rows) != 2 {
			t.Fatalf("expected one statistics row, got %d", len(rows)-1)
		}
		header, values := strings.Split(rows[0], "\t"), strings.Split(rows[1], "\t")
		for i := 3; i < len(header); i++ {
			want := float64(0)
			if header[i] == "num_seqs" {
				want = float64(test.count)
			}
			got, err := strconv.ParseFloat(values[i], 64)
			if err != nil || got != want {
				t.Fatalf("count=%d %s=%s, want %g", test.count, header[i], values[i], want)
			}
		}
	}
}

// TestStatsInvalidN rejects nonfinite percentiles before opening output.
func TestStatsInvalidN(t *testing.T) {
	for _, value := range []string{"NaN", "Inf", "-Inf"} {
		output := auditInput(t, t.TempDir(), "out.tsv", "keep\n")
		_, stderr, err := runCLI(t, ">r\nAC\n", "stats", "-N", value, "-o", output)
		data, readErr := os.ReadFile(output)
		if err == nil || !strings.Contains(stderr, "range of [0, 100]") || readErr != nil || string(data) != "keep\n" {
			t.Fatalf("invalid percentile changed output: %v %s", err, stderr)
		}
	}
}

// TestStatsSolexa computes Phred statistics from Solexa error probabilities.
func TestStatsSolexa(t *testing.T) {
	for _, qualities := range []string{";", "@", ";@ST]^"} {
		out, stderr, err := runCLI(t, "@r\n"+strings.Repeat("A", len(qualities))+"\n+\n"+qualities+"\n", "stats", "-Ta", "-E", "solexa")
		if err != nil {
			t.Fatalf("valid Solexa rejected: %v %s", err, stderr)
		}
		rows := strings.Split(strings.TrimSpace(out), "\n")
		if len(rows) != 2 {
			t.Fatalf("expected one statistics row")
		}
		header, values := strings.Split(rows[0], "\t"), strings.Split(rows[1], "\t")
		fields := make(map[string]string)
		for i, name := range header {
			fields[name] = values[i]
		}
		probability := 0.0
		q20, q30 := 0, 0
		for _, q := range []byte(qualities) {
			score := int(q) - 64
			probability += 1 / (1 + math.Pow(10, float64(score)/10))
			phred := 10 * math.Log10(1+math.Pow(10, float64(score)/10))
			if phred >= 20 {
				q20++
			}
			if phred >= 30 {
				q30++
			}
		}
		want, err := strconv.ParseFloat(fmt.Sprintf("%.2f", -10*math.Log10(probability/float64(len(qualities)))), 64)
		got, parseErr := strconv.ParseFloat(fields["AvgQual"], 64)
		if err != nil || parseErr != nil || got != want {
			t.Fatalf("AvgQual=%s want=%g", fields["AvgQual"], want)
		}
		for field, count := range map[string]int{"Q20(%)": q20, "Q30(%)": q30} {
			got, err := strconv.ParseFloat(fields[field], 64)
			if err != nil || got != math.Round(10000*float64(count)/float64(len(qualities)))/100 {
				t.Fatalf("%s=%s", field, fields[field])
			}
		}
	}
	_, stderr, err := runCLI(t, "@r\nA\n+\n:\n", "stats", "-Ta", "-E", "solexa")
	if err == nil || !strings.Contains(stderr, "invalid Solexa quality") {
		t.Fatalf("invalid Solexa accepted: %v %s", err, stderr)
	}
}
