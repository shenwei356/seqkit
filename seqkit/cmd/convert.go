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
// THE SOFTWARE.

package cmd

import (
	"fmt"
	"io"
	"math"
	"runtime"
	"strings"

	"github.com/shenwei356/bio/seq"
	"github.com/shenwei356/bio/seqio/fastx"
	"github.com/shenwei356/xopen"
	"github.com/spf13/cobra"
)

// convertCmd represents the convert command
var convertCmd = &cobra.Command{
	GroupID: "format",

	Use:   "convert",
	Short: "convert FASTQ quality encoding between Sanger, Solexa and Illumina",
	Long: `convert FASTQ quality encoding between Sanger, Solexa and Illumina

Quality conversion rejects invalid source scores and results outside printable
ASCII (33-126), returning a non-zero exit status without writing the invalid record.
Phred scores must be non-negative; Solexa scores must be at least -5.
The --force flag only clips scores > 40 for Illumina-1.8+ -> Sanger.
Encoding guesses must be compatible with the quality scores of every sampled record.

`,
	Run: func(cmd *cobra.Command, args []string) {
		config := getConfigs(cmd)
		alphabet := config.Alphabet
		idRegexp := config.IDRegexp
		outFile := config.OutFile
		seq.AlphabetGuessSeqLengthThreshold = config.AlphabetGuessSeqLength
		seq.ValidateSeq = true
		quiet := config.Quiet
		runtime.GOMAXPROCS(config.Threads)

		dryRun := getFlagBool(cmd, "dry-run")
		force := getFlagBool(cmd, "force")

		from := parseQualityEncoding(getFlagString(cmd, "from"))

		toEncoding := parseQualityEncoding(getFlagString(cmd, "to"))
		// Only the source encoding may be omitted for automatic detection.
		if toEncoding == seq.Unknown {
			checkError(fmt.Errorf("target quality encoding (--to) must not be empty"))
		}

		var fromEncoding seq.QualityEncoding

		nrecords := getFlagPositiveInt(cmd, "nrecords")

		seq.NMostCommonThreshold = getFlagPositiveInt(cmd, "thresh-B-in-n-most-common")
		threshIllumina1p5Frac := getFlagFloat64(cmd, "thresh-illumina1.5-frac")
		if math.IsNaN(threshIllumina1p5Frac) || threshIllumina1p5Frac < 0 || threshIllumina1p5Frac > 1 {
			checkError(fmt.Errorf("--thresh-illumina1.5-frac must be in [0, 1]"))
		}

		files := getFileListFromArgsAndFile(cmd, args, !config.SkipFileCheck, "infile-list", !config.SkipFileCheck)
		checkOutputFiles(files, []string{outFile}, !config.SkipFileCheck)
		// Dry runs only report encodings; opening output would truncate files.
		var outfh *xopen.Writer
		if !dryRun {
			var err error
			outfh, err = config.openOutput(outFile)
			checkError(err)
			defer closeOutput(outfh)
		}
		lineWidth := config.LineWidth
		if !config.LineWidthChanged {
			lineWidth = 0
		}
		fastx.ForcelyOutputFastq = true // This command accepts only FASTQ, including empty records.

		for _, file := range files {
			func() {
				fastxReader, err := fastx.NewReader(alphabet, file, idRegexp)
				checkError(err)
				defer fastxReader.Close()
				fileAlphabet := alphabet

				guessing := from <= 0
				fromEncoding = from
				var records []*fastx.Record // Only the current file's unconverted sample.
				reportEncoding := func() {
					if !quiet {
						log.Infof("converting %s -> %s", fromEncoding, toEncoding)
					}
					if encodingsMatch(fromEncoding, toEncoding, force) {
						log.Warningf("source and target quality encoding match.")
					}
				}
				finishGuessing := func() {
					fromEncoding, err = guessQualityEncoding(records, threshIllumina1p5Frac)
					checkError(err)
					if !quiet {
						log.Infof("guessed quality encoding: %s", fromEncoding)
					}
					reportEncoding()
					if !dryRun {
						for _, record := range records {
							record.Seq.Qual, err = convertQualityChecked(fromEncoding, toEncoding, record.Seq.Qual, force)
							checkError(err)
							record.FormatToWriter(outfh, lineWidth)
						}
					}
					records = nil
					guessing = false
				}
				if !guessing {
					reportEncoding()
				}
				for {
					record, err := fastxReader.Read()
					if err == io.EOF {
						if guessing && len(records) > 0 {
							finishGuessing()
						}
						break
					}
					checkError(err)
					fileAlphabet, err = inferAndValidateRecordAlphabet(record, fileAlphabet)
					checkError(err)
					if !fastxReader.IsFastq {
						checkError(fmt.Errorf("this command only works for FASTQ format"))
					}
					if guessing {
						records = append(records, record.Clone())
						if len(records) == nrecords {
							finishGuessing()
							if dryRun {
								break
							}
						}
						continue
					}
					if dryRun {
						break
					}
					record.Seq.Qual, err = convertQualityChecked(fromEncoding, toEncoding, record.Seq.Qual, force)
					checkError(err)
					record.FormatToWriter(outfh, lineWidth)
				}
			}()
		}
	},
}

// convertQualityChecked validates both encodings before a record can be written.
func convertQualityChecked(from, to seq.QualityEncoding, quality []byte, force bool) ([]byte, error) {
	if err := validateQualityEncoding(from, quality); err != nil {
		return nil, err
	}
	converted, err := seq.QualityConvert(from, to, quality, force)
	if err != nil {
		return nil, err
	}
	// Valid source bytes cannot wrap uint8 during conversion, but adding the
	// target offset can exceed printable ASCII. Reject the entire record.
	if err := validateQualityEncoding(to, converted); err != nil {
		return nil, fmt.Errorf("converted quality: %w", err)
	}
	return converted, nil
}

// validateQualityEncoding checks representable scores, not typical read ranges.
func validateQualityEncoding(encoding seq.QualityEncoding, quality []byte) error {
	min := encoding.Offset()
	if min == 0 {
		return seq.ErrUnknownQualityEncoding
	}
	invalid := seq.ErrInvalidPhredQuality
	if encoding.IsSolexa() {
		min -= 5 // Solexa permits scores down to -5; Phred permits scores down to 0.
		invalid = seq.ErrInvalidSolexaQuality
	}
	for i, q := range quality {
		if int(q) < min || q > 126 {
			return fmt.Errorf("%w: byte %d at position %d is outside [%d, 126] for %s", invalid, q, i+1, min, encoding)
		}
	}
	return nil
}

// guessQualityEncoding constrains heuristic guesses to the entire sample's byte
// range, then resolves encodings with equivalent offsets and score definitions.
func guessQualityEncoding(records []*fastx.Record, illuminaFraction float64) (seq.QualityEncoding, error) {
	minQuality, maxQuality := byte(126), byte(0)
	marks := make([]int, seq.NQualityEncoding)
	for _, record := range records {
		for _, q := range record.Seq.Qual {
			minQuality = min(minQuality, q)
			maxQuality = max(maxQuality, q)
		}
		for _, encoding := range seq.GuessQualityEncoding(record.Seq.Qual) {
			marks[encoding]++
		}
	}
	candidates := make([]seq.QualityEncoding, 0, seq.NQualityEncoding)
	consistent := make([]seq.QualityEncoding, 0, seq.NQualityEncoding)
	for e := seq.Sanger; int(e) < seq.NQualityEncoding; e++ {
		bounds := e.QualityRange()
		if int(minQuality) >= bounds[0] && int(maxQuality) <= bounds[1] {
			candidates = append(candidates, e)
			if marks[e] == len(records) {
				consistent = append(consistent, e)
			}
			// B-enrichment cannot override incompatible scores in another record.
			if e == seq.Illumina1p5 && float64(marks[e])/float64(len(records)) > illuminaFraction {
				return e, nil
			}
		}
	}
	// Keep unanimous heuristic guesses when compatible. If they conflict,
	// fall back to the encodings supported by the observed quality range.
	if len(consistent) > 0 {
		candidates = consistent
	}
	if len(candidates) == 0 {
		return seq.Unknown, fmt.Errorf("quality encoding not consistent")
	}
	first := candidates[0]
	for _, e := range candidates[1:] {
		if e.IsSolexa() != first.IsSolexa() || e.Offset() != first.Offset() {
			return seq.Unknown, fmt.Errorf("fail to guess the source quality encoding, please specify it")
		}
	}
	encoding := candidates[len(candidates)-1]
	if encoding == seq.Illumina1p8 {
		encoding = seq.Sanger
	}
	return encoding, nil
}

var qualityEncodingCode string

func init() {
	RootCmd.AddCommand(convertCmd)

	convertCmd.Flags().StringP("from", "", "", `source quality encoding. if not given, we'll guess it`)
	convertCmd.Flags().StringP("to", "", "Sanger", `target quality encoding`)
	convertCmd.Flags().BoolP("dry-run", "d", false, `report quality encodings without writing output files`)
	convertCmd.Flags().BoolP("force", "f", false, `for Illumina-1.8+ -> Sanger, truncate scores > 40 to 40`)
	convertCmd.Flags().IntP("nrecords", "n", 1000, "number of records for guessing quality encoding")

	convertCmd.Flags().IntP("thresh-B-in-n-most-common", "N", seq.NMostCommonThreshold, "threshold of 'B' in top N most common quality for guessing Illumina 1.5.")
	convertCmd.Flags().Float64P("thresh-illumina1.5-frac", "F", 0.1, "threshold of fraction of Illumina 1.5 in the leading N records, in [0, 1]")
}

func parseQualityEncoding(s string) seq.QualityEncoding {
	switch strings.ToLower(s) {
	case "sanger":
		return seq.Sanger
	case "solexa":
		return seq.Solexa
	case "illumina-1.3+":
		return seq.Illumina1p3
	case "illumina-1.5+":
		return seq.Illumina1p5
	case "illumina-1.8+":
		return seq.Illumina1p8
	case "":
		return seq.Unknown
	default:
		checkError(fmt.Errorf("unsupported quality encoding: %s. available values: 'sanger', 'solexa', 'illumina-1.3+', 'illumina-1.5+', 'illumina-1.8+'", s))
		return -1
	}
}

func encodingsMatch(source, target seq.QualityEncoding, force bool) bool {
	if source == target {
		return true
	}
	if !force {
		if source == seq.Sanger && target == seq.Illumina1p8 {
			return true
		}
		if source == seq.Illumina1p8 && target == seq.Sanger {
			return true
		}
	}
	return false
}
