// Copyright © 2016-2026 Wei Shen <shenwei356@gmail.com>
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in
// all copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN

package cmd

import (
	"bytes"
	"fmt"
	"io"
	"runtime"
	"unicode"

	"github.com/shenwei356/bio/seq"
	"github.com/shenwei356/bio/seqio/fastx"
	"github.com/spf13/cobra"
)

// mergepeCmd represents the mergepe command.
var mergepeCmd = &cobra.Command{
	GroupID: "set",

	Use:   "mergepe",
	Short: "interleave paired-end reads from two FASTA/Q files",
	Long: `interleave paired-end reads from two FASTA/Q files

Each pair is written as read1 followed by read2. Both inputs must use the
same format and contain the same IDs in the same order. Use 'seqkit pair'
first if the inputs contain unpaired or out-of-order reads.

Use - for either input to read from stdin. Output goes to stdout by default.
If a mismatch occurs after output starts, earlier pairs remain in the output.

Use -s/--add-mate-suffix to append /1 and /2 to the output IDs before any
header description. IDs are matched before adding the suffixes.

For input IDs already ending in /1 and /2, extract the shared part with:
  --id-regexp '^(\S+)/[12](\s|$)'

`,
	Run: func(cmd *cobra.Command, args []string) {
		config := getConfigs(cmd)
		if len(args) > 0 || getFlagString(cmd, "infile-list") != "" {
			checkError(fmt.Errorf("specify inputs with -1/--read1 and -2/--read2"))
		}

		read1 := getFlagString(cmd, "read1")
		read2 := getFlagString(cmd, "read2")
		if read1 == "" || read2 == "" {
			checkError(fmt.Errorf("flags -1/--read1 and -2/--read2 are required"))
		}
		inputs := []string{read1, read2}
		checkError(validateStdinUsage(inputs, false))
		if read1 == read2 {
			checkError(fmt.Errorf("values of -1/--read1 and -2/--read2 cannot be the same"))
		}

		checkOutputFiles(inputs, []string{config.OutFile}, !config.SkipFileCheck)

		seq.AlphabetGuessSeqLengthThreshold = config.AlphabetGuessSeqLength
		seq.ValidateSeq = false
		fastx.ForcelyOutputFastq = false
		runtime.GOMAXPROCS(config.Threads)

		checkError(interleavePairedReads(config, read1, read2, getFlagBool(cmd, "add-mate-suffix")))
	},
}

func init() {
	RootCmd.AddCommand(mergepeCmd)

	mergepeCmd.Flags().StringP("read1", "1", "", "read1 file (compressed or plain, - for stdin)")
	mergepeCmd.Flags().StringP("read2", "2", "", "read2 file (compressed or plain, - for stdin)")
	mergepeCmd.Flags().BoolP("add-mate-suffix", "s", false, "append /1 to read1 IDs and /2 to read2 IDs")
}

// interleavePairedReads validates and writes one pair at a time.
func interleavePairedReads(config Config, read1, read2 string, addMateSuffix bool) (err error) {
	reader1, err := fastx.NewReader(config.Alphabet, read1, config.IDRegexp)
	if err != nil {
		return fmt.Errorf("%s: %w", read1, err)
	}
	defer reader1.Close()
	reader2, err := fastx.NewReader(config.Alphabet, read2, config.IDRegexp)
	if err != nil {
		return fmt.Errorf("%s: %w", read2, err)
	}
	defer reader2.Close()

	// EOF on both sides ends the stream. EOF on one side leaves an unmatched mate.
	readPair := func(pair int) (*fastx.Record, *fastx.Record, error) {
		record1, err1 := reader1.Read()
		if err1 != nil && err1 != io.EOF {
			return nil, nil, fmt.Errorf("%s: pair %d: %w", read1, pair, err1)
		}
		record2, err2 := reader2.Read()
		if err2 != nil && err2 != io.EOF {
			return nil, nil, fmt.Errorf("%s: pair %d: %w", read2, pair, err2)
		}
		if (err1 == io.EOF) != (err2 == io.EOF) {
			return nil, nil, fmt.Errorf("inputs have different numbers of records at pair %d", pair)
		}
		if err1 == io.EOF {
			return nil, nil, nil
		}
		if !bytes.Equal(record1.ID, record2.ID) {
			return nil, nil, fmt.Errorf("read IDs differ at pair %d", pair)
		}
		return record1, record2, nil
	}

	// Check the first pair before opening or truncating the output.
	record1, record2, err := readPair(1)
	if err != nil {
		return err
	}
	if record1 != nil && reader1.IsFastq != reader2.IsFastq {
		return fmt.Errorf("both inputs must use the same format (FASTA or FASTQ)")
	}
	out, err := config.openOutput(config.OutFile)
	if err != nil {
		return err
	}
	defer func() {
		if closeErr := out.Close(); err == nil {
			err = closeErr
		}
	}()

	lineWidth := config.LineWidth
	if !config.LineWidthChanged {
		lineWidth = 0
	}

	// Reuse the output header buffer across mates without modifying the input record.
	var header []byte
	writeMate := func(record *fastx.Record, fastq bool, suffix string) {
		if !addMateSuffix {
			writeFastxRecord(out, record, fastq, lineWidth)
			return
		}
		idEnd := bytes.IndexFunc(record.Name, unicode.IsSpace)
		if idEnd < 0 {
			idEnd = len(record.Name)
		}
		header = append(header[:0], record.Name[:idEnd]...)
		header = append(header, suffix...)
		header = append(header, record.Name[idEnd:]...)
		renamed := *record
		renamed.Name = header
		writeFastxRecord(out, &renamed, fastq, lineWidth)
	}
	for pair := 1; record1 != nil; pair++ {
		writeMate(record1, reader1.IsFastq, "/1")
		writeMate(record2, reader2.IsFastq, "/2")
		record1, record2, err = readPair(pair + 1)
		if err != nil {
			return err
		}
	}
	return nil
}
