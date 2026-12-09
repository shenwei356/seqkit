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
	"math"
	"runtime"
	"slices"

	"github.com/cespare/xxhash/v2"
	"github.com/dustin/go-humanize"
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
  3. By default, memory usage grows with the number of distinct IDs, names, or sequences.
     The duplicate count report (-D) also keeps record IDs in memory.
  4. Flag -b/--use-bf uses fixed-size Bloom filters. False positives can remove unique
     records. As more distinct keys are inserted, more bits are set and false positives
     become more likely. The log shows projections for 1 million and 100 million
     distinct keys, then estimates the final probability from the bits set.
     Use -d to save all records classified as duplicates. -D requires the default mode.
     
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

		useBF := getFlagBool(cmd, "use-bf")
		if useBF && saveNumFile {
			checkError(fmt.Errorf("--use-bf cannot produce a duplicate ID report (-D): Bloom filter hits do not identify the original record"))
		}
		if !useBF && (cmd.Flags().Changed("bf-size") || cmd.Flags().Changed("bf-num")) {
			checkError(fmt.Errorf("setting --bf-size or --bf-num requires --use-bf"))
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
		trackOrientations := bySeq && revcom && alphabet == nil && len(files) > 1
		var bloom, reverseBloom *rmdupBloom
		if useBF {
			size, err := ParseByteSize(getFlagString(cmd, "bf-size"))
			checkError(err)
			if size < 8 || size > math.MaxInt || size > math.MaxInt64/8 {
				checkError(fmt.Errorf("--bf-size must be at least 8 bytes and fit in the addressable bit range"))
			}
			count := getFlagPositiveInt(cmd, "bf-num")
			indexes := 1
			if trackOrientations {
				indexes = 2
			}
			width := int(size) / indexes / count
			if width == 0 {
				checkError(fmt.Errorf("--bf-size must allow at least one byte per Bloom filter; increase --bf-size or reduce --bf-num"))
			}
			bloom = newRmdupBloom(count, width)
			if trackOrientations {
				// Reserve both indexes up front: the last file may change alphabets.
				reverseBloom = newRmdupBloom(count, width)
			}
			if !quiet {
				detail := ""
				if trackOrientations {
					detail = fmt.Sprintf(", %d forward and %d reverse", count, count)
				}
				log.Infof("Bloom filters: %d × %s (%s total%s)", count*indexes, humanize.IBytes(uint64(width)), humanize.IBytes(uint64(len(bloom.data)*indexes)), detail)
				log.Infof("projected false-positive probability per lookup (distinct keys per filter): 1M=%.2e, 100M=%.2e", bloom.projectedRate(1_000_000), bloom.projectedRate(100_000_000))
			}
		}
		outfh, err := config.openOutput(outFile)
		checkError(err)
		defer closeOutput(outfh)

		var outfhDup *xopen.Writer
		if saveDupFile {
			outfhDup, err = config.openOutput(dupFile)
			checkError(err)
			defer closeOutput(outfhDup)
		}

		// Only comparisons across independently inferred alphabets may need a
		// retained record's reverse hash later. Otherwise its forward hash suffices.
		var orientations map[uint64]uint64
		if trackOrientations && !useBF {
			orientations = make(map[uint64]uint64)
		}
		var comparisonAlphabet *seq.Alphabet
		mixedAlphabets := false
		var reverseIndex map[uint64]uint64 // Reverse hash -> first retained identity, for mixed types.

		// A report needs the first ID of every group, but only duplicates need
		// an ID list. The report index also supports membership checks.
		var report rmdupReport
		var seen map[[8]byte]struct{}
		if saveNumFile {
			report.entries = make(map[uint64]int64)
		} else if orientations == nil && !useBF {
			seen = make(map[[8]byte]struct{})
		}
		contains := func(hash uint64) bool {
			var ok bool
			switch {
			case bloom != nil:
				return bloom.contains(hash)
			case seen != nil:
				_, ok = seen[rmdupHashKey(hash)]
			case orientations != nil:
				_, ok = orientations[hash]
			default:
				_, ok = report.entries[hash]
			}
			return ok
		}

		var removed int
		var record *fastx.Record
		// Reuse scratch space for short reads without retaining a long contig's buffer.
		var foldScratch, rcScratch [4096]byte
		var rc seq.Seq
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
				if trackOrientations && !mixedAlphabets && len(record.Seq.Seq) > 0 {
					if comparisonAlphabet == nil {
						comparisonAlphabet = fileAlphabet
					} else if fileAlphabet != comparisonAlphabet {
						mixedAlphabets = true
						if orientations != nil {
							// Same-type comparisons can look up the query's reverse hash
							// directly. Mixed alphabets also need the retained orientation.
							reverseIndex = make(map[uint64]uint64, len(orientations))
							for forward, reverse := range orientations {
								reverseIndex[reverse] = forward
							}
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
				subject := rmdupHash(key, ignoreCase, foldScratch[:])
				matched := subject
				duplicated := contains(subject)
				subjectRC := subject
				if !duplicated && bySeq && revcom && hasComplement(record.Seq.Alphabet) {
					rc.Alphabet = record.Seq.Alphabet
					rc.Seq = append(rcScratch[:0], record.Seq.Seq...)
					bases := rc.RevComInplace().Seq
					rc.Seq = nil
					subjectRC = rmdupHash(bases, ignoreCase, foldScratch[:])
					matched = subjectRC
					duplicated = contains(subjectRC)
				}
				if !duplicated && reverseIndex != nil {
					matched, duplicated = reverseIndex[subject]
					if !duplicated {
						matched, duplicated = reverseIndex[subjectRC]
					}
				}
				if !duplicated && mixedAlphabets && reverseBloom != nil {
					duplicated = reverseBloom.contains(subject) || (subjectRC != subject && reverseBloom.contains(subjectRC))
				}
				if duplicated {
					removed++
					if saveDupFile {
						record.FormatToWriter(outfhDup, config.LineWidth)
					}
					if saveNumFile {
						report.addDuplicate(matched, record.ID)
					}
					continue
				}

				record.FormatToWriter(outfh, config.LineWidth)
				if bloom != nil {
					bloom.add(subject)
					if reverseBloom != nil && subjectRC != subject {
						reverseBloom.add(subjectRC)
					}
				}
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
					report.entries[subject] = report.saveID(record.ID)
				}
			}
			fastxReader.Close()

			config.LineWidth = lineWidth
		}

		if saveNumFile {
			outfhNum, err := config.openOutput(numFile)
			checkError(err)
			defer closeOutput(outfhNum)
			report.write(outfhNum)
		}

		if !quiet {
			if bloom == nil {
				log.Infof("%d duplicated records removed", removed)
			} else {
				if mixedAlphabets {
					log.Infof("%d records classified as duplicates (estimated final false-positive probability per lookup: %.2e forward, %.2e reverse)", removed, bloom.falsePositiveRate(), reverseBloom.falsePositiveRate())
				} else {
					log.Infof("%d records classified as duplicates (estimated final false-positive probability per lookup: %.2e)", removed, bloom.falsePositiveRate())
				}
			}
		}
	},
}

func init() {
	RootCmd.AddCommand(rmdupCmd)

	rmdupCmd.Flags().BoolP("use-bf", "b", false, "use Bloom filters for approximate deduplication (may remove unique records)")
	rmdupCmd.Flags().String("bf-size", "1G", "total size of all Bloom filters (K/M/G in powers of 1024)")
	rmdupCmd.Flags().Int("bf-num", 4, "number of Bloom filters checked per lookup (all must match)")
	rmdupCmd.Flags().BoolP("by-name", "n", false, "by full name instead of just id")
	rmdupCmd.Flags().BoolP("by-seq", "s", false, "by seq")
	rmdupCmd.Flags().BoolP("ignore-case", "i", false, "ignore case")
	rmdupCmd.Flags().StringP("dup-seqs-file", "d", "", "file to save duplicated seqs")
	rmdupCmd.Flags().StringP("dup-num-file", "D", "", "file to save numbers and ID lists of duplicated seqs")
	// rmdupCmd.Flags().BoolP("consider-revcom", "r", false, "considering the reverse compelment sequence")
	rmdupCmd.Flags().BoolP("only-positive-strand", "P", false, "only considering positive strand when comparing by sequence")
}

// rmdupHash folds short ASCII keys into scratch; other keys use Unicode case conversion.
func rmdupHash(key []byte, fold bool, scratch []byte) uint64 {
	if !fold {
		return xxhash.Sum64(key)
	}
	if len(key) <= len(scratch) {
		for i, c := range key {
			if c >= 0x80 {
				return xxhash.Sum64(bytes.ToLower(key))
			}
			if c >= 'A' && c <= 'Z' {
				c += 'a' - 'A'
			}
			scratch[i] = c
		}
		return xxhash.Sum64(scratch[:len(key)])
	}
	return xxhash.Sum64(bytes.ToLower(key))
}

// rmdupHashKey preserves all 64 bits with byte alignment so empty map values
// do not pad each slot to the next uint64 boundary in interleaved Go maps.
func rmdupHashKey(hash uint64) (key [8]byte) {
	binary.LittleEndian.PutUint64(key[:], hash)
	return key
}

// rmdupIDBlockSize is the block size for packing ordinary record IDs.
const rmdupIDBlockSize = 64 << 10

// rmdupReport stores the first ID's offset for a singleton, or the bitwise
// complement of a group index once that key has duplicates.
type rmdupReport struct {
	entries map[uint64]int64
	blocks  [][]byte  // Length-prefixed IDs, copied out of the reusable reader buffer.
	active  int       // Block accepting short IDs, even across intervening long IDs.
	groups  [][]int64 // ID offsets in encounter order, only for repeated keys.
}

// saveID keeps each ID in one block so reporting never has to reassemble it.
func (r *rmdupReport) saveID(id []byte) int64 {
	var header [binary.MaxVarintLen64]byte
	prefix := binary.AppendUvarint(header[:0], uint64(len(id)))
	size := len(prefix) + len(id)
	i := r.active
	if size > rmdupIDBlockSize/2 {
		// Give long IDs an exact-sized block and keep filling the active one.
		i = len(r.blocks)
		r.blocks = append(r.blocks, make([]byte, 0, size))
	} else if len(r.blocks) == 0 || size > cap(r.blocks[i])-len(r.blocks[i]) {
		i = len(r.blocks)
		r.active = i
		r.blocks = append(r.blocks, make([]byte, 0, rmdupIDBlockSize))
	}
	block := r.blocks[i]
	offset := int64(i)*rmdupIDBlockSize + int64(len(block))
	block = append(block, prefix...)
	r.blocks[i] = append(block, id...)
	return offset
}

// addDuplicate promotes a singleton on its first match and appends later matches.
func (r *rmdupReport) addDuplicate(hash uint64, id []byte) {
	entry := r.entries[hash]
	offset := r.saveID(id)
	if entry >= 0 {
		r.entries[hash] = ^int64(len(r.groups))
		r.groups = append(r.groups, []int64{entry, offset})
		return
	}
	r.groups[^entry] = append(r.groups[^entry], offset)
}

// write emits the largest duplicate groups first. All lookups are complete.
func (r *rmdupReport) write(out *xopen.Writer) {
	slices.SortFunc(r.groups, func(a, b []int64) int { return cmp.Compare(len(b), len(a)) })
	for _, group := range r.groups {
		fmt.Fprintf(out, "%d\t", len(group))
		for i, at := range group {
			if i != 0 {
				out.WriteString(", ")
			}
			id := r.blocks[at/rmdupIDBlockSize][at%rmdupIDBlockSize:]
			size, n := binary.Uvarint(id)
			out.Write(id[n:][:size])
		}
		out.WriteByte('\n')
	}
}
