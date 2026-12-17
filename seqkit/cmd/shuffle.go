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
	"math/rand"
	"os"
	"runtime"
	"time"

	"github.com/shenwei356/bio/seq"
	"github.com/shenwei356/bio/seqio/fai"
	"github.com/shenwei356/bio/seqio/fastx"
	"github.com/spf13/cobra"
)

// shuffleCmd represents the shuffle command
var shuffleCmd = &cobra.Command{
	GroupID: "order",

	Use:   "shuffle",
	Short: "shuffle sequences",
	Long: `shuffle sequences.

` + twoPassHelp + `
  Default: cache.

Attention:
  1. Two-pass mode requires unique full headers. FASTQ sequences and qualities
     must be nonempty and wrapped alike. Use -U after changing the input.
  2. By default, the output is deterministic; that is, given the same input and random seed,
     seqkit shuffle will always generate identical results across different runs.
     For 'true randomness', please add '-r/--non-deterministic', which uses a time-based seed.

`,
	Run: func(cmd *cobra.Command, args []string) {
		config := getConfigs(cmd)
		alphabet := config.Alphabet
		idRegexp := config.IDRegexp
		outFile := config.OutFile
		quiet := config.Quiet
		seq.AlphabetGuessSeqLengthThreshold = config.AlphabetGuessSeqLength
		seq.ValidateSeq = false
		fai.MapWholeFile = false
		runtime.GOMAXPROCS(config.Threads)

		files := getFileListFromArgsAndFile(cmd, args, !config.SkipFileCheck, "infile-list", !config.SkipFileCheck)
		checkOutputFiles(files, []string{outFile}, !config.SkipFileCheck)

		seed := getFlagInt64(cmd, "rand-seed")
		nonDeterministic := getFlagBool(cmd, "non-deterministic")

		if nonDeterministic && cmd.Flags().Lookup("rand-seed").Changed {
			checkError(fmt.Errorf("the flags -s/--rand-seed and -r/--non-deterministic are incompatible"))
		}

		var r *rand.Rand
		if nonDeterministic {
			r = rand.New(rand.NewSource(time.Now().UnixNano()))
		} else {
			r = rand.New(rand.NewSource(seed))
		}

		twoPass := getFlagBool(cmd, "two-pass")
		mode := checkBGZFMode(cmd, twoPass, false)
		updateFaidx := getFlagBool(cmd, "update-faidx")
		tmpDir := getFlagString(cmd, "tmp-dir")
		if tmpDir == "" {
			tmpDir = os.TempDir()
		}
		keepTemp := getFlagBool(cmd, "keep-temp")
		if keepTemp && !twoPass {
			checkError(fmt.Errorf("flag -k (--keep-temp) must be used with flag -2 (--two-pass)"))
		}
		if updateFaidx && !twoPass {
			checkError(fmt.Errorf("flag -U (--update-faidx) must be used with flag -2 (--two-pass)"))
		}

		var record *fastx.Record
		var err error

		if !twoPass { // read all records into memory
			// shuffledRecord retains the source format, including zero-length FASTQ reads.
			type shuffledRecord struct {
				record  *fastx.Record
				isFastq bool
			}
			sequences := make([]shuffledRecord, 0, 1024)

			if !quiet {
				log.Infof("read sequences ...")
			}
			for _, file := range files {
				fastxReader, err := fastx.NewReader(alphabet, file, idRegexp)
				checkError(err)
				for {
					record, err = fastxReader.Read()
					if err != nil {
						if err == io.EOF {
							break
						}
						checkError(err)
						break
					}

					sequences = append(sequences, shuffledRecord{record.Clone(), fastxReader.IsFastq})
				}
				fastxReader.Close()
			}

			if !quiet {
				log.Infof("%d sequences loaded", len(sequences))
				log.Infof("shuffle ...")
			}
			r.Shuffle(len(sequences), func(i, j int) {
				sequences[i], sequences[j] = sequences[j], sequences[i]
			})

			if !quiet {
				log.Infof("output ...")
			}

			outfh, err := config.openOutput(outFile)
			checkError(err)
			defer closeOutput(outfh)

			for _, item := range sequences {
				fastx.ForcelyOutputFastq = item.isFastq
				width := config.LineWidth
				if item.isFastq && !config.LineWidthChanged {
					width = 0
				}
				item.record.FormatToWriter(outfh, width)
			}
			return
		}

		// two-pass
		if len(files) > 1 {
			checkError(fmt.Errorf("no more than one file should be given"))
		}

		file := files[0]

		idx := openTwoPass(cmd, &config, file, tmpDir, mode, updateFaidx, keepTemp)
		defer idx.close()
		ids := idx.ids
		if !quiet {
			log.Infof("shuffle ...")
		}
		r.Shuffle(len(ids), func(i, j int) {
			ids[i], ids[j] = ids[j], ids[i]
		})

		if !quiet {
			log.Infof("output ...")
		}
		outfh, err := config.openOutput(outFile)
		checkError(err)
		defer closeOutput(outfh)

		for _, name := range ids {
			idx.write(outfh, name, config.LineWidth)
		}
	},
}

func init() {
	RootCmd.AddCommand(shuffleCmd)
	shuffleCmd.Flags().Int64P("rand-seed", "s", 23, "rand seed for shuffle")
	shuffleCmd.Flags().BoolP("non-deterministic", "r", false, "use a time-based seed to generate non-deterministic (truly random) results")
	shuffleCmd.Flags().String("bgzf-mode", "cache", bgzfModeUsage)
	shuffleCmd.Flags().BoolP("two-pass", "2", false, "use a full-header FASTA or FASTQ index to reduce memory use")
	shuffleCmd.Flags().StringP("tmp-dir", "", "", "directory for temporary files with -2 (default: system temp directory)")
	shuffleCmd.Flags().BoolP("keep-temp", "k", false, "keep temporary sequence and index files with -2")
	shuffleCmd.Flags().BoolP("update-faidx", "U", false, "rebuild the index after editing or recompressing the input")
}
