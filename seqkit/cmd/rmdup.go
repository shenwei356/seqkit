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
	"bytes"
	"cmp"
	"encoding/binary"
	"fmt"
	"io"
	"runtime"
	"slices"

	"github.com/cespare/xxhash/v2"
	"github.com/shenwei356/bio/seq"
	"github.com/shenwei356/bio/seqio/fastx"
	"github.com/shenwei356/xopen"
	"github.com/spf13/cobra"
)

// rmdupCmd represents the rmdup command
var rmdupCmd = &cobra.Command{
	GroupID: "set",

	Use:   "rmdup",
	Short: "remove duplicated sequences by ID/name/sequence",
	Long: `remove duplicated sequences by ID/name/sequence

Attention:
  1. When comparing by sequences, both positive and negative strands are
     compared. Switch on -P/--only-positive-strand for considering the
     positive strand only. Protein sequences are compared without reversal.
     Identical sequences match even when input files have different sequence types.
  2. Only the first record is saved for duplicates.
  3. Memory usage grows with the number of distinct IDs, names, or sequences.
     The duplicate count report (-D) also keeps record IDs in memory.
     
`,
	Run: func(cmd *cobra.Command, args []string) {
		config := getConfigs(cmd)
		alphabet := config.Alphabet
		idRegexp := config.IDRegexp
		lineWidth := config.LineWidth
		outFile := config.OutFile
		quiet := config.Quiet
		seq.AlphabetGuessSeqLengthThreshold = config.AlphabetGuessSeqLength
		seq.ValidateSeq = false
		runtime.GOMAXPROCS(config.Threads)

		bySeq := getFlagBool(cmd, "by-seq")
		byName := getFlagBool(cmd, "by-name")
		ignoreCase := getFlagBool(cmd, "ignore-case")
		dupFile := getFlagString(cmd, "dup-seqs-file")
		numFile := getFlagString(cmd, "dup-num-file")

		saveDupFile := dupFile != ""
		saveNumFile := numFile != ""

		// revcom := getFlagBool(cmd, "consider-revcom")
		revcom := !getFlagBool(cmd, "only-positive-strand")

		if bySeq && byName {
			checkError(fmt.Errorf("only one/none of the flags -s (--by-seq) and -n (--by-name) is allowed"))
		}

		if !revcom && !bySeq {
			checkError(fmt.Errorf("flag -s (--by-seq) needed when using -P (--only-positive-strand)"))
		}

		files := getFileListFromArgsAndFile(cmd, args, !config.SkipFileCheck, "infile-list", !config.SkipFileCheck)
		outputs := []string{outFile}
		if saveDupFile {
			outputs = append(outputs, dupFile)
		}
		if saveNumFile {
			outputs = append(outputs, numFile)
		}
		checkOutputFiles(files, outputs, !config.SkipFileCheck)
		if infileList := getFlagString(cmd, "infile-list"); infileList != "" {
			checkOutputFiles([]string{infileList}, outputs, true)
		}
		outfh, err := xopen.Wopen(outFile)
		checkError(err)
		defer closeOutput(outfh)

		var outfhDup *xopen.Writer
		if saveDupFile {
			outfhDup, err = xopen.Wopen(dupFile)
			checkError(err)
			defer closeOutput(outfhDup)
		}

		// Only comparisons across independently inferred alphabets may need a
		// retained record's reverse hash later. Otherwise its forward hash suffices.
		var orientations map[uint64]uint64
		if bySeq && revcom && alphabet == nil && len(files) > 1 {
			orientations = make(map[uint64]uint64)
		}
		var comparisonAlphabet *seq.Alphabet
		var reverseIndex map[uint64]uint64 // Reverse hash -> first retained identity, for mixed types.

		// A report needs the first ID of every group, but only duplicates need
		// an ID list. Use the first-ID map for membership when it is available.
		var firstIDs map[uint64]string
		var groups map[uint64][]string
		var seen map[[8]byte]struct{}
		if saveNumFile {
			firstIDs = make(map[uint64]string)
			groups = make(map[uint64][]string)
		} else if orientations == nil {
			seen = make(map[[8]byte]struct{})
		}
		contains := func(hash uint64) bool {
			var ok bool
			switch {
			case seen != nil:
				_, ok = seen[rmdupHashKey(hash)]
			case orientations != nil:
				_, ok = orientations[hash]
			default:
				_, ok = firstIDs[hash]
			}
			return ok
		}

		var removed int
		var record *fastx.Record
		// Reuse scratch space for short reads without retaining a long contig's buffer.
		var rcScratch [4096]byte
		for _, file := range files {
			fastxReader, err := fastx.NewReader(alphabet, file, idRegexp)
			checkError(err)
			fileAlphabet := alphabet

			checkAlphabet := true
			for {
				record, err = fastxReader.Read()
				if err != nil {
					if err == io.EOF {
						break
					}
					checkError(err)
					break
				}
				fileAlphabet = inferRecordAlphabet(record, fileAlphabet)
				if orientations != nil && len(record.Seq.Seq) > 0 {
					if comparisonAlphabet == nil {
						comparisonAlphabet = fileAlphabet
					} else if fileAlphabet != comparisonAlphabet && reverseIndex == nil {
						// Same-type comparisons can look up the query's reverse hash
						// directly. Mixed alphabets also need the retained orientation.
						reverseIndex = make(map[uint64]uint64, len(orientations))
						for forward, reverse := range orientations {
							reverseIndex[reverse] = forward
						}
					}
				}

				if checkAlphabet {
					fastx.ForcelyOutputFastq = fastxReader.IsFastq
					if fastxReader.IsFastq {
						if !config.LineWidthChanged {
							config.LineWidth = 0
						}
					}
					checkAlphabet = false
				}

				key := record.ID
				if bySeq {
					key = record.Seq.Seq
				} else if byName {
					key = record.Name
				}
				if ignoreCase {
					key = bytes.ToLower(key)
				}
				subject := xxhash.Sum64(key)
				matched := subject
				duplicated := contains(subject)
				subjectRC := subject
				if !duplicated && bySeq && revcom && hasComplement(record.Seq.Alphabet) {
					rc := seq.Seq{Alphabet: record.Seq.Alphabet, Seq: append(rcScratch[:0], record.Seq.Seq...)}
					bases := rc.RevComInplace().Seq
					if ignoreCase {
						bases = bytes.ToLower(bases)
					}
					subjectRC = xxhash.Sum64(bases)
					matched = subjectRC
					duplicated = contains(subjectRC)
				}
				if !duplicated && reverseIndex != nil {
					matched, duplicated = reverseIndex[subject]
					if !duplicated {
						matched, duplicated = reverseIndex[subjectRC]
					}
				}
				if duplicated {
					removed++
					if saveDupFile {
						record.FormatToWriter(outfhDup, config.LineWidth)
					}
					if saveNumFile {
						ids := groups[matched]
						if len(ids) == 0 {
							ids = []string{firstIDs[matched]}
						}
						groups[matched] = append(ids, string(record.ID))
					}
					continue
				}

				record.FormatToWriter(outfh, config.LineWidth)
				if seen != nil {
					seen[rmdupHashKey(subject)] = struct{}{}
				}
				if orientations != nil {
					orientations[subject] = subjectRC
				}
				if reverseIndex != nil {
					reverseIndex[subjectRC] = subject
				}

				if saveNumFile {
					firstIDs[subject] = string(record.ID)
				}
			}
			fastxReader.Close()

			config.LineWidth = lineWidth
		}

		if saveNumFile {
			outfhNum, err := xopen.Wopen(numFile)
			checkError(err)
			defer closeOutput(outfhNum)
			sorted := make([][]string, 0, len(groups))
			for _, ids := range groups {
				sorted = append(sorted, ids)
			}
			slices.SortFunc(sorted, func(a, b []string) int {
				return cmp.Compare(len(b), len(a))
			})
			for _, ids := range sorted {
				fmt.Fprintf(outfhNum, "%d\t%s", len(ids), ids[0])
				for _, id := range ids[1:] {
					outfhNum.WriteString(", ")
					outfhNum.WriteString(id)
				}
				outfhNum.WriteByte('\n')
			}
		}

		if !quiet {
			log.Infof("%d duplicated records removed", removed)
		}
	},
}

func init() {
	RootCmd.AddCommand(rmdupCmd)

	rmdupCmd.Flags().BoolP("by-name", "n", false, "by full name instead of just id")
	rmdupCmd.Flags().BoolP("by-seq", "s", false, "by seq")
	rmdupCmd.Flags().BoolP("ignore-case", "i", false, "ignore case")
	rmdupCmd.Flags().StringP("dup-seqs-file", "d", "", "file to save duplicated seqs")
	rmdupCmd.Flags().StringP("dup-num-file", "D", "", "file to save numbers and ID lists of duplicated seqs")
	// rmdupCmd.Flags().BoolP("consider-revcom", "r", false, "considering the reverse compelment sequence")
	rmdupCmd.Flags().BoolP("only-positive-strand", "P", false, "only considering positive strand when comparing by sequence")
}

// rmdupHashKey preserves all 64 bits with byte alignment so empty map values
// do not pad each slot to the next uint64 boundary in interleaved Go maps.
func rmdupHashKey(hash uint64) (key [8]byte) {
	binary.LittleEndian.PutUint64(key[:], hash)
	return key
}
