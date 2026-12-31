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
	"math/bits"
	"os"
	"path/filepath"
	"runtime"
	"strconv"
	"strings"
	"sync"
	"time"

	"github.com/dustin/go-humanize"
	"github.com/shenwei356/bio/seq"
	"github.com/shenwei356/bio/seqio/fastx"
	"github.com/shenwei356/bio/util"
	"github.com/shenwei356/stable"
	"github.com/shenwei356/util/byteutil"
	mathutil "github.com/shenwei356/util/math"
	"github.com/spf13/cobra"
	"github.com/vbauerster/mpb/v5"
	"github.com/vbauerster/mpb/v5/decor"
)

// statCmd represents the stat command
var statCmd = &cobra.Command{
	GroupID: "basic",

	Use:     "stats",
	Aliases: []string{"stat"},
	Short:   "simple statistics of FASTA/Q files",
	Long: `simple statistics of FASTA/Q files

Sequence type is inferred from the first nonempty record unless --seq-type is set.

Columns:

  1.  file      input file, "-" for STDIN
  2.  format    FASTA or FASTQ
  3.  type      DNA, RNA, Protein or Unlimit
  4.  num_seqs  number of sequences
  5.  sum_len   number of bases or residues       , with gaps or spaces counted
  6.  min_len   minimal sequence length           , with gaps or spaces counted
  7.  avg_len   average sequence length rounded to the nearest integer
  8.  max_len   maximal sequence length           , with gaps or spaces counted
  9.  Q1        first quartile of sequence length , with gaps or spaces counted
  10. Q2        median of sequence length         , with gaps or spaces counted
  11. Q3        third quartile of sequence length , with gaps or spaces counted
  12. sum_gap   number of gaps (spaces/dashes/dots, not N's), configurable with -G/--gap-letters.
                To count N's, please add '-G Nn'.
  13. N50       N50. https://en.wikipedia.org/wiki/N50,_L50,_and_related_statistics#N50
  14. N50_num   N50_num or L50. https://en.wikipedia.org/wiki/N50,_L50,_and_related_statistics#L50
  15. Q20(%)    percentage of bases with the quality score greater than 20
  16. Q30(%)    percentage of bases with the quality score greater than 30
  17. AvgQual   average quality.
                Attention: It's not the arithmetic average of quartiles (some tools do that).
                How to compute: 1) take the qscore for each base, 2) convert it back to
                an error probability, 3) take the mean of those, 4) and then convert that
                mean error back into a qscore.
                Reference: https://github.com/shenwei356/seqkit/issues/448
  18. GC(%)     percentage of GC content
  19. sum_n     number of ambiguous letters (N, n, X, x)

Attention:
  1. Sequence length metrics (sum_len, min_len, avg_len, max_len, Q1, Q2, Q3)
     count the number of gaps or spaces. You can remove them with "seqkit seq -g":
         seqkit seq -g input.fasta | seqkit stats
  2. Quality statistics use Phred scores. With -E solexa, Solexa scores (including
     valid negative scores) are converted through their error probabilities.
  3. When the total sequence length is zero, N50, N50_num, and percentage metrics
     are reported as zero.

Tips:
  1. For lots of small files (especially on SSD), use a big value of '-j' to
     parallelize counting.
  2. Extract one metric with csvtk (https://github.com/shenwei356/csvtk):
         seqkit stats -Ta input.fastq.gz | csvtk cut -t -f "Q30(%)" | csvtk del-header

`,
	Run: func(cmd *cobra.Command, args []string) {
		config := getConfigs(cmd)
		alphabet := config.Alphabet
		idRegexp := config.IDRegexp
		outFile := config.OutFile
		seq.AlphabetGuessSeqLengthThreshold = config.AlphabetGuessSeqLength
		seq.ValidateSeq = false
		runtime.GOMAXPROCS(config.Threads)

		gapLetters := getFlagString(cmd, "gap-letters")
		if len(gapLetters) == 0 {
			checkError(fmt.Errorf("value of flag -G (--gap-letters) should not be empty"))
		}
		for _, c := range gapLetters {
			if c > 127 {
				checkError(fmt.Errorf("value of -G (--gap-letters) contains non-ASCII characters"))
			}
		}
		gapLettersBytes := []byte(gapLetters)
		gcLettersBytes := []byte{'g', 'c', 'G', 'C'}
		nLettersBytesNucl := []byte{'N', 'n'}
		nLettersBytesProt := []byte{'X', 'x'}

		skipFileCheck := getFlagBool(cmd, "skip-file-check")
		all := getFlagBool(cmd, "all")
		tabular := getFlagBool(cmd, "tabular")
		skipErr := getFlagBool(cmd, "skip-err")
		fqEncoding := parseQualityEncoding(getFlagString(cmd, "fq-encoding"))
		basename := getFlagBool(cmd, "basename")
		stdinLabel := getFlagString(cmd, "stdin-label")
		replaceStdinLabel := stdinLabel != "-"
		_NX := getFlagStringSlice(cmd, "N")
		hasNX := len(_NX) > 0

		NX := make([]float64, len(_NX))
		var err error
		for i, x := range _NX {
			NX[i], err = strconv.ParseFloat(x, 64)
			if err != nil {
				checkError(fmt.Errorf("the value of -N/--N should be a float: %s", x))
			}
			if math.IsNaN(NX[i]) || NX[i] < 0 || NX[i] > 100 {
				checkError(fmt.Errorf("the value of -N/--N should be in the range of [0, 100]: %s", x))
			}
		}

		files := getFileListFromArgsAndFile(cmd, args, !(skipFileCheck || config.SkipFileCheck), "infile-list", !(skipFileCheck || config.SkipFileCheck))
		checkOutputFiles(files, []string{outFile}, !(skipFileCheck || config.SkipFileCheck))

		style := &stable.TableStyle{
			Name: "plain",

			HeaderRow: stable.RowStyle{Begin: "", Sep: "  ", End: ""},
			DataRow:   stable.RowStyle{Begin: "", Sep: "  ", End: ""},
			Padding:   "",
		}

		// process bar
		var pbs *mpb.Progress
		var bar *mpb.Bar
		var chDuration chan time.Duration
		var doneDuration chan int

		if !config.Quiet && len(files) > 1 {
			pbs = mpb.New(mpb.WithWidth(40), mpb.WithOutput(os.Stderr))
			bar = pbs.AddBar(int64(len(files)),
				mpb.BarStyle("[=>-]<+"),
				mpb.PrependDecorators(
					decor.Name("processed files: ", decor.WC{W: len("processed files: "), C: decor.DidentRight}),
					decor.Name("", decor.WCSyncSpaceR),
					decor.CountersNoUnit("%d / %d", decor.WCSyncWidth),
				),
				mpb.AppendDecorators(
					decor.Name("ETA: ", decor.WC{W: len("ETA: ")}),
					decor.EwmaETA(decor.ET_STYLE_GO, 5),
					decor.OnComplete(decor.Name(""), ". done"),
				),
			)

			chDuration = make(chan time.Duration, config.Threads)
			doneDuration = make(chan int)
			go func() {
				for t := range chDuration {
					bar.Increment()
					bar.DecoratorEwmaUpdate(t)
				}
				doneDuration <- 1
			}()
		}
		// process bar

		var fileErrors []error // Collected in input order and reported after the progress bar stops.
		outfh, err := config.openOutput(outFile)
		checkError(err)
		defer func() {
			// Finish buffered and compressed output before setting the failure status.
			checkError(outfh.Close())
			if len(fileErrors) > 0 && !skipErr {
				os.Exit(-1)
			}
		}()

		// tabular output
		if tabular {
			colnames := []string{
				"file",
				"format",
				"type",
				"num_seqs",
				"sum_len",
				"min_len",
				"avg_len",
				"max_len",
			}
			if all {
				colnames = append(colnames, []string{"Q1", "Q2", "Q3", "sum_gap", "N50", "N50_num", "Q20(%)", "Q30(%)", "AvgQual", "GC(%)", "sum_n"}...)
			}

			if hasNX {
				for _, x := range _NX {
					colnames = append(colnames, "N"+x)
				}
			}
			outfh.WriteString(strings.Join(colnames, "\t"))
			outfh.WriteByte('\n')
		}

		ch := make(chan statInfo, config.Threads)
		statInfos := make([]statInfo, 0, 1024)

		done := make(chan int)
		go func() {
			var id uint64 = 1 // Next input result to emit, including failed inputs.
			buf := make(map[uint64]statInfo)

			for info := range ch {
				buf[info.id] = info
				for {
					info, ok := buf[id]
					if !ok {
						break
					}
					delete(buf, id)
					id++
					if info.err != nil {
						fileErrors = append(fileErrors, fmt.Errorf("%s: %w", info.file, info.err))
						continue
					}
					if !tabular {
						statInfos = append(statInfos, info)
					} else {
						fmt.Fprintf(outfh, "%s\t%s\t%s\t%d\t%d\t%d\t%d\t%d",
							info.file,
							info.format,
							info.t,
							info.num,
							info.lenSum,
							info.lenMin,
							info.lenAvg,
							info.lenMax)
						if all {
							fmt.Fprintf(outfh, "\t%s\t%s\t%s\t%d\t%d\t%d\t%g\t%g\t%g\t%g\t%d",
								strconv.FormatFloat(info.Q1, 'f', -1, 64),
								strconv.FormatFloat(info.Q2, 'f', -1, 64),
								strconv.FormatFloat(info.Q3, 'f', -1, 64),
								info.gapSum,
								info.N50,
								info.L50,
								info.q20,
								info.q30,
								info.avgQual,
								info.gc,
								info.nSum,
							)
						}
						if hasNX {
							for _, x := range info.nx {
								fmt.Fprintf(outfh, "\t%.0f", x)
							}
						}
						outfh.WriteString("\n")
						outfh.Flush()
					}
				}
			}

			done <- 1
		}()

		chFile := make(chan string, config.Threads)
		doneSendFile := make(chan int)
		go func() {
			for _, file := range files {
				chFile <- file
			}
			close(chFile)
			doneSendFile <- 1
		}()

		var wg sync.WaitGroup
		token := make(chan int, config.Threads)
		threadsFloat := float64(config.Threads) // just avoid repeated type conversion
		var id uint64
		for file := range chFile {
			token <- 1
			wg.Add(1)
			id++
			go func(file string, id uint64) {
				startTime := time.Now()
				defer func() {
					<-token

					if !config.Quiet && len(files) > 1 {
						chDuration <- time.Duration(float64(time.Since(startTime)) / threadsFloat)
					}
					// Wait for progress reporting before the main goroutine closes its channel.
					wg.Done()
				}()

				var gapSum uint64
				var gcSum uint64
				var nSum uint64

				lensStats := util.NewLengthStats()

				var errSum, avgQual float64
				qual_map := seq.QUAL_MAP
				var q20, q30 uint64
				var qual int
				var encodeOffset int = fqEncoding.Offset()
				minimumQuality := 0
				qualityError := seq.ErrInvalidPhredQuality
				if fqEncoding == seq.Solexa {
					minimumQuality, qualityError = -5, seq.ErrInvalidSolexaQuality
					// Solexa encodes odds; build its probability table once per file.
					for i := range qual_map {
						qual_map[i] = 1 / (1 + math.Pow(10, float64(i+minimumQuality)/10))
					}
				}
				var seqFormat, t string
				var record *fastx.Record
				var fastxReader *fastx.Reader
				var err error
				checkSeqType := true
				// Empty records cannot determine the alphabet used for base counts.
				statsAlphabet := alphabet
				isNucleotide := hasComplement(statsAlphabet)

				fastxReader, err = fastx.NewReader(alphabet, file, idRegexp)
				if err != nil {
					if replaceStdinLabel && isStdin(file) {
						file = stdinLabel
					}
					ch <- statInfo{file: file, err: err, id: id}
					return
				}

				defer fastxReader.Close()

				seqFormat = ""

				for {
					record, err = fastxReader.Read()
					if err != nil {
						if err == io.EOF {
							break
						}

						if replaceStdinLabel && isStdin(file) {
							file = stdinLabel
						}
						ch <- statInfo{file: file, err: err, id: id}
						return
					}

					if checkSeqType {
						checkSeqType = false

						if fastxReader.IsFastq {
							seqFormat = "FASTQ"
						} else {
							seqFormat = "FASTA"
						}
					}
					if statsAlphabet == nil && len(record.Seq.Seq) > 0 {
						statsAlphabet = seq.GuessAlphabetLessConservatively(record.Seq.Seq)
						isNucleotide = hasComplement(statsAlphabet)
					}

					lensStats.Add(uint64(len(record.Seq.Seq)))

					if all {
						if fastxReader.IsFastq {
							for i, q := range record.Seq.Qual {
								qual = int(q) - encodeOffset
								if qual < minimumQuality {
									err = fmt.Errorf("%s: %w: quality character %q (ASCII %d) at position %d is below score %d for ASCII base %d", record.ID, qualityError, q, q, i+1, minimumQuality, encodeOffset)
									if replaceStdinLabel && isStdin(file) {
										file = stdinLabel
									}
									ch <- statInfo{file: file, err: err, id: id}
									return
								}
								// Integer Solexa and Phred scores share the Q20/Q30 cutoffs.
								if qual >= 20 {
									q20++
									if qual >= 30 {
										q30++
									}
								}

								errSum += qual_map[qual-minimumQuality]
							}
						}

						gapSum += uint64(byteutil.CountBytes(record.Seq.Seq, gapLettersBytes))
						if isNucleotide {
							gcSum += uint64(byteutil.CountBytes(record.Seq.Seq, gcLettersBytes))
							nSum += uint64(byteutil.CountBytes(record.Seq.Seq, nLettersBytesNucl))
						} else {
							nSum += uint64(byteutil.CountBytes(record.Seq.Seq, nLettersBytesProt))
						}
					}
				}

				if statsAlphabet == nil {
					statsAlphabet = fastxReader.Alphabet()
				}
				if statsAlphabet == seq.DNAredundant {
					t = "DNA"
				} else if statsAlphabet == seq.RNAredundant {
					t = "RNA"
				} else if seqFormat == "" && statsAlphabet == seq.Unlimit {
					t = ""
				} else {
					t = statsAlphabet.String()
				}

				var n50 uint64
				var l50 int
				var q1, q2, q3 float64
				if all {
					n50 = lensStats.N50()
					l50 = lensStats.L50()
					q1, q2, q3 = lensStats.Q1(), lensStats.Q2(), lensStats.Q3()

					if errSum == 0 {
						avgQual = 0
					} else {
						avgQual = -10 * math.Log10(errSum/float64(lensStats.Sum()))
					}
				}
				var nx []float64
				if hasNX {
					nx = make([]float64, len(NX))
					for i, x := range NX {
						nx[i] = float64(lensStats.NX(x))
					}
				}

				var q20Percent, q30Percent, gcPercent float64
				if all {
					total := lensStats.Sum()
					q20Percent = float64(roundStatsRatio(q20, total, 10000)) / 100
					q30Percent = float64(roundStatsRatio(q30, total, 10000)) / 100
					gcPercent = float64(roundStatsRatio(gcSum, total, 10000)) / 100
				}

				if lensStats.Count() == 0 {
					if basename {
						file = filepath.Base(file)
					}
					if replaceStdinLabel && isStdin(file) {
						file = stdinLabel
					}
					ch <- statInfo{file, seqFormat, t,
						0, 0, 0, 0, 0,
						0, 0, 0, 0,
						0, 0, 0,
						0, 0, 0, 0,
						nx,
						nil, id}
				} else {
					if basename {
						file = filepath.Base(file)
					}
					if replaceStdinLabel && isStdin(file) {
						file = stdinLabel
					}
					ch <- statInfo{file, seqFormat, t,
						lensStats.Count(), lensStats.Sum(), gapSum, lensStats.Min(), nSum,
						roundStatsRatio(lensStats.Sum(), lensStats.Count(), 1), lensStats.Max(), n50, l50,
						q1, q2, q3,
						q20Percent,
						q30Percent,
						mathutil.Round(avgQual, 2),
						gcPercent,
						nx,
						nil, id}
				}
			}(file, id)
		}

		<-doneSendFile
		wg.Wait()

		close(ch)
		<-done

		if !config.Quiet && len(files) > 1 {
			close(chDuration)
			<-doneDuration
			pbs.Wait()
		}

		for _, err := range fileErrors {
			if skipErr {
				log.Warning(err)
			} else {
				log.Error(err)
			}
		}

		if tabular {
			return
		}

		// format output
		columns := []stable.Column{
			{Header: "file"},
			{Header: "format"},
			{Header: "type"},
			{Header: "num_seqs", Align: stable.AlignRight, HumanizeNumbers: true},
			{Header: "sum_len", Align: stable.AlignRight, HumanizeNumbers: true},
			{Header: "min_len", Align: stable.AlignRight, HumanizeNumbers: true},
			{Header: "avg_len", Align: stable.AlignRight, HumanizeNumbers: true},
			{Header: "max_len", Align: stable.AlignRight, HumanizeNumbers: true},
		}

		if all {
			columns = append(columns, []stable.Column{
				{Header: "Q1", Align: stable.AlignRight, HumanizeNumbers: true},
				{Header: "Q2", Align: stable.AlignRight, HumanizeNumbers: true},
				{Header: "Q3", Align: stable.AlignRight, HumanizeNumbers: true},
				{Header: "sum_gap", Align: stable.AlignRight, HumanizeNumbers: true},
				{Header: "N50", Align: stable.AlignRight, HumanizeNumbers: true},
				{Header: "N50_num", Align: stable.AlignRight, HumanizeNumbers: true},
				{Header: "Q20(%)", Align: stable.AlignRight, HumanizeNumbers: true},
				{Header: "Q30(%)", Align: stable.AlignRight, HumanizeNumbers: true},
				{Header: "AvgQual", Align: stable.AlignRight, HumanizeNumbers: true},
				{Header: "GC(%)", Align: stable.AlignRight, HumanizeNumbers: true},
				{Header: "sum_n", Align: stable.AlignRight, HumanizeNumbers: true},
				// {Header: "L50", AlignRight: true},
			}...)
		}
		if hasNX {
			for _, x := range _NX {
				columns = append(columns, stable.Column{Header: "N" + x, Align: stable.AlignRight, HumanizeNumbers: true})
			}
		}

		tbl := stable.New()
		tbl.HeaderWithFormat(columns)
		for _, info := range statInfos {
			row := make([]interface{}, 0, len(columns))
			row = append(row, info.file)
			row = append(row, info.format)
			row = append(row, info.t)
			row = append(row, humanize.Comma(int64(info.num)))
			row = append(row, info.lenSum)
			row = append(row, info.lenMin)
			row = append(row, info.lenAvg)
			row = append(row, info.lenMax)

			if all {
				row = append(row, info.Q1)
				row = append(row, info.Q2)
				row = append(row, info.Q3)
				row = append(row, info.gapSum)
				row = append(row, info.N50)
				row = append(row, info.L50)
				row = append(row, info.q20)
				row = append(row, info.q30)
				row = append(row, info.avgQual)
				row = append(row, info.gc)
				row = append(row, info.nSum)
			}
			if hasNX {
				for _, x := range info.nx {
					row = append(row, x)
				}
			}

			tbl.AddRow(row)
		}
		outfh.Write(tbl.Render(style))
	},
}

// roundStatsRatio rounds a scaled ratio to the nearest integer, with halves up.
func roundStatsRatio(numerator, denominator, scale uint64) uint64 {
	if denominator == 0 {
		return 0
	}
	// Multiplication can exceed 64 bits even when the quotient fits.
	hi, lo := bits.Mul64(numerator, scale)
	value, remainder := bits.Div64(hi, lo, denominator)
	if remainder >= denominator-remainder {
		value++
	}
	return value
}

type statInfo struct {
	file   string
	format string
	t      string

	num    uint64
	lenSum uint64
	gapSum uint64
	lenMin uint64
	nSum   uint64

	lenAvg uint64
	lenMax uint64
	N50    uint64
	L50    int

	Q1 float64
	Q2 float64
	Q3 float64

	q20     float64
	q30     float64
	avgQual float64

	gc float64

	nx []float64

	err error
	id  uint64
}

func init() {
	RootCmd.AddCommand(statCmd)

	statCmd.Flags().BoolP("tabular", "T", false, "output in machine-friendly tabular format")
	statCmd.Flags().StringP("gap-letters", "G", "- .", "gap letters")
	statCmd.Flags().BoolP("all", "a", false, "all statistics, including quartiles of seq length, sum_gap, N50")
	statCmd.Flags().BoolP("skip-err", "e", false, "skip error, only show warning message")
	statCmd.Flags().StringP("fq-encoding", "E", "sanger", `fastq quality encoding. available values: 'sanger', 'solexa', 'illumina-1.3+', 'illumina-1.5+', 'illumina-1.8+'.`)
	statCmd.Flags().BoolP("basename", "b", false, "only output basename of files")
	statCmd.Flags().StringP("stdin-label", "i", "-", `label for replacing default "-" for stdin`)
	statCmd.Flags().StringSliceP("N", "N", []string{}, `append other N50-like stats as new columns. value range [0, 100], multiple values supported, e.g., -N 50,90 or -N 50 -N 90`)
	statCmd.Flags().BoolP("skip-file-check", "S", false, `skip sequence input file checks; compare input/output path text only`)

}

func median(sorted []int64) int64 {
	l := len(sorted)
	if l == 0 {
		return 0
	}
	if l%2 == 0 {
		return (sorted[l/2-1] + sorted[l/2]) / 2
	}
	return sorted[l/2]
}

func quartile(sorted []int64) (q1, q2, q3 int64) {
	l := len(sorted)
	if l == 0 {
		return
	}

	var c1, c2 int
	if l%2 == 0 {
		c1 = l / 2
		c2 = l / 2
	} else {
		c1 = (l - 1) / 2
		c2 = c1 + 1
	}
	q1 = median(sorted[:c1])
	q2 = median(sorted)
	q3 = median(sorted[c2:])
	return
}

// l50FromLengths counts records, rather than distinct lengths, needed to reach
// half of the total sequence length. bio/util.LengthStats.L50 counts lengths.
func l50FromLengths(counts map[uint64]uint64, n50, total uint64) int {
	if n50 == 0 || total == 0 {
		return 0
	}

	target := total/2 + total%2
	var longerBases, longerRecords uint64
	for length, count := range counts {
		if length > n50 {
			longerBases += length * count
			longerRecords += count
		}
	}
	remaining := target - longerBases
	needed := remaining / n50
	if remaining%n50 != 0 {
		needed++
	}
	return int(longerRecords + needed)
}
