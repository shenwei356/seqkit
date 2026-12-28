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
	"os"
	"runtime"
	"sort"
	"strconv"

	"github.com/shenwei356/bio/seq"
	"github.com/shenwei356/bio/seqio/fastx"
	"github.com/shenwei356/util/byteutil"
	"github.com/spf13/cobra"
)

// translateCmd represents the head command
var translateCmd = &cobra.Command{
	GroupID: "basic",

	Use:   "translate",
	Short: "translate DNA/RNA to protein sequence (supporting ambiguous bases)",
	Long: `translate DNA/RNA to protein sequence (supporting ambiguous bases)

Note:

  1. This command supports codons containing any ambiguous base.
     Please switch on flag -L INT for details. e.g., for standard table:

        ACN -> T
        CCN -> P
        CGN -> R
        CTN -> L
        GCN -> A
        GGN -> G
        GTN -> V
        TCN -> S
        
        MGR -> R
        YTR -> L

  2. With -e, records that cannot be translated produce empty sequences.
     Empty records do not determine the guessed sequence type.

Translate Tables/Genetic Codes:

    # https://www.ncbi.nlm.nih.gov/Taxonomy/taxonomyhome.html/index.cgi?chapter=tgencodes

     1: The Standard Code
     2: The Vertebrate Mitochondrial Code
     3: The Yeast Mitochondrial Code
     4: The Mold, Protozoan, and Coelenterate Mitochondrial Code and the Mycoplasma/Spiroplasma Code
     5: The Invertebrate Mitochondrial Code
     6: The Ciliate, Dasycladacean and Hexamita Nuclear Code
     9: The Echinoderm and Flatworm Mitochondrial Code
    10: The Euplotid Nuclear Code
    11: The Bacterial, Archaeal and Plant Plastid Code
    12: The Alternative Yeast Nuclear Code
    13: The Ascidian Mitochondrial Code
    14: The Alternative Flatworm Mitochondrial Code
    16: Chlorophycean Mitochondrial Code
    21: Trematode Mitochondrial Code
    22: Scenedesmus obliquus Mitochondrial Code
    23: Thraustochytrium Mitochondrial Code
    24: Pterobranchia Mitochondrial Code
    25: Candidate Division SR1 and Gracilibacteria Code
    26: Pachysolen tannophilus Nuclear Code
    27: Karyorelict Nuclear
    28: Condylostoma Nuclear
    29: Mesodinium Nuclear
    30: Peritrich Nuclear
    31: Blastocrithidia Nuclear

`,
	Run: func(cmd *cobra.Command, args []string) {
		config := getConfigs(cmd)
		alphabet := config.Alphabet
		idRegexp := config.IDRegexp
		outFile := config.OutFile
		seq.AlphabetGuessSeqLengthThreshold = config.AlphabetGuessSeqLength
		seq.ValidateSeq = false
		runtime.GOMAXPROCS(config.Threads)

		translTable := getFlagPositiveInt(cmd, "transl-table")
		if _, ok := seq.CodonTables[translTable]; !ok {
			checkError(fmt.Errorf("invalid translate table: %d", translTable))
		}
		_frames := getFlagStringSlice(cmd, "frame")
		frames := make([]int, 0, len(_frames))
		for _, _frame := range _frames {
			frame, err := strconv.Atoi(_frame)
			if err != nil {
				checkError(fmt.Errorf("invalid frame(s): %s. available: 1, 2, 3, -1, -2, -3, and 6 for all. multiple frames should be separated by comma", _frame))
			}
			if !(frame == 1 || frame == 2 || frame == 3 || frame == -1 || frame == -2 || frame == -3 || frame == 6) {
				checkError(fmt.Errorf("invalid frame: %d. available: 1, 2, 3, -1, -2, -3, and 6 for all", frame))
			}
			if frame == 6 {
				frames = []int{1, 2, 3, -1, -2, -3}
				break
			}
			frames = append(frames, frame)
		}
		if len(frames) == 0 {
			checkError(fmt.Errorf("empty frame list"))
		}
		trim := getFlagBool(cmd, "trim")
		clean := getFlagBool(cmd, "clean")
		allowUnknownCodon := getFlagBool(cmd, "allow-unknown-codon")
		markInitCodonAsM := getFlagBool(cmd, "init-codon-as-M")
		listTable := getFlagInt(cmd, "list-transl-table")
		listTableAmb := getFlagInt(cmd, "list-transl-table-with-amb-codons")
		for _, table := range []int{listTable, listTableAmb} {
			if table > 0 {
				if _, ok := seq.CodonTables[table]; !ok {
					checkError(fmt.Errorf("invalid translate table: %d", table))
				}
			}
		}
		appendFrame := getFlagBool(cmd, "append-frame")
		skipTranslateErrors := getFlagBool(cmd, "skip-translate-errors")

		outSubseqs := getFlagBool(cmd, "out-subseqs")
		minLen := getFlagNonNegativeInt(cmd, "min-len")
		if outSubseqs && !appendFrame {
			appendFrame = true
		}

		// Table listings must protect supplied inputs before opening their output too.
		files := getFileListFromArgsAndFile(cmd, args, !config.SkipFileCheck, "infile-list", !config.SkipFileCheck)
		checkOutputFiles(files, []string{outFile}, !config.SkipFileCheck)
		outfh, err := config.openOutput(outFile)
		checkError(err)
		defer closeOutput(outfh)

		if listTableAmb == 0 || listTable == 0 {
			ks := make([]int, len(seq.CodonTables))
			i := 0
			for k := range seq.CodonTables {
				ks[i] = k
				i++
			}
			sort.Ints(ks)
			for _, i = range ks {
				outfh.WriteString(fmt.Sprintf("%d\t%s\n", seq.CodonTables[i].ID, seq.CodonTables[i].Name))
			}
			return
		} else if listTableAmb > 0 {
			if table, ok := seq.CodonTables[listTableAmb]; ok {
				outfh.WriteString(table.StringWithAmbiguousCodons())
			}
			return
		} else if listTable > 0 {
			if table, ok := seq.CodonTables[listTable]; ok {
				outfh.WriteString(table.String())
			}
			return
		}

		var record *fastx.Record
		var _seq *seq.Seq
		var frame int
		var i, start, _start, _end, _len int
		var a byte
		for _, file := range files {
			fastxReader, err := fastx.NewReader(alphabet, file, idRegexp)
			checkError(err)
			// Empty leading records cannot determine this file's nucleotide alphabet.
			translationAlphabet := alphabet

			for {
				record, err = fastxReader.Read()
				if err != nil {
					if err == io.EOF {
						break
					}
					checkError(err)
					break
				}

				if translationAlphabet == nil && len(record.Seq.Seq) > 0 {
					translationAlphabet = seq.GuessAlphabetLessConservatively(record.Seq.Seq)
				}
				if translationAlphabet != nil {
					record.Seq.Alphabet = translationAlphabet
				}
				if !skipTranslateErrors && !hasComplement(record.Seq.Alphabet) {
					checkError(fmt.Errorf(`command 'seqkit translate' only apply to DNA/RNA sequences`))
				}

				// Reuse one alphabet-aware reverse complement across negative frames.
				// Qualities are not needed for translation.
				var reverse *seq.Seq
				for _, frame = range frames {
					template, translateFrame := record.Seq, frame
					if frame < 0 {
						if reverse == nil {
							reverse = &seq.Seq{Alphabet: record.Seq.Alphabet, Seq: reverseComplementBases(record.Seq)}
						}
						template, translateFrame = reverse, -frame
					}
					_seq, err = template.Translate(translTable, translateFrame, trim, clean, allowUnknownCodon, markInitCodonAsM)

					if err != nil {
						if skipTranslateErrors {
							name := string(record.Name)
							if appendFrame {
								name = fmt.Sprintf("%s_frame=%d", record.ID, frame)
								if len(record.Desc) > 0 {
									name += " " + string(record.Desc)
								}
							}
							// outfh.WriteString(">" + name + "\n\n")
							outfh.Write(_mark_fasta)
							outfh.WriteString(name)
							outfh.Write(_mark_double_newlines)
							continue
						}
						if err == seq.ErrUnknownCodon {
							log.Error("unknown codon detected, you can use flag -x/--allow-unknown-codon to translate it to 'X'.")
							os.Exit(-1)
						}
						checkError(err)
					}
					checkError(err)

					if outSubseqs {
						start = -1
						_len = len(record.Seq.Seq)
						for i, a = range _seq.Seq {
							if a == '*' {
								if start >= 0 && i-start >= minLen {
									if appendFrame {
										switch frame {
										case 1, 2, 3:
											_start, _end = start*3+frame, i*3+frame-1

											outfh.WriteString(fmt.Sprintf(">%s_frame=%d_begin=%d_end=%d %s\n",
												record.ID, frame, _start, _end, record.Desc))
										case -1, -2, -3:
											_start, _end = _len-start*3+frame+1, _len-i*3+frame+2

											outfh.WriteString(fmt.Sprintf(">%s_frame=%d_begin=%d_end=%d %s\n",
												record.ID, frame, _end, _start, record.Desc))
										}
									} else {
										outfh.WriteString(">")
										outfh.Write(record.Name)
										outfh.WriteByte('\n')
									}
									outfh.Write(byteutil.WrapByteSlice(_seq.Seq[start:i], config.LineWidth))
									outfh.WriteString("\n")
								}
								start = -1
							} else if start < 0 {
								start = i
							}
						}
						if start >= 0 && i+1-start >= minLen {
							if appendFrame {
								switch frame {
								case 1, 2, 3:
									_start, _end = start*3+frame, i*3+frame+2

									outfh.WriteString(fmt.Sprintf(">%s_frame=%d_begin=%d_end=%d %s\n",
										record.ID, frame, _start, _end, record.Desc))
								case -1, -2, -3:
									_start = _len - start*3 + frame + 1
									_end = _start - (len(_seq.Seq)-start)*3 + 1

									outfh.WriteString(fmt.Sprintf(">%s_frame=%d_begin=%d_end=%d %s\n",
										record.ID, frame, _end, _start, record.Desc))
								}
							} else {
								outfh.WriteString(">")
								outfh.Write(record.Name)
								outfh.WriteByte('\n')
							}
							outfh.Write(byteutil.WrapByteSlice(_seq.Seq[start:], config.LineWidth))
							outfh.WriteString("\n")
						}

						continue
					}

					if appendFrame {
						outfh.WriteString(fmt.Sprintf(">%s_frame=%d %s\n", record.ID, frame, record.Desc))
					} else {
						outfh.WriteString(">")
						outfh.Write(record.Name)
						outfh.WriteByte('\n')
					}
					outfh.Write(byteutil.WrapByteSlice(_seq.Seq, config.LineWidth))
					outfh.WriteString("\n")
				}
			}
			fastxReader.Close()

		}
	},
}

func init() {
	RootCmd.AddCommand(translateCmd)
	translateCmd.Flags().IntP("transl-table", "T", 1, `translate table/genetic code, type 'seqkit translate --help' for more details`)
	translateCmd.Flags().StringSliceP("frame", "f", []string{"1"}, "frame(s) to translate, available value: 1, 2, 3, -1, -2, -3, and 6 for all six frames")
	translateCmd.Flags().BoolP("trim", "", false, "truncate translation at the first 'X' or '*' character")
	translateCmd.Flags().BoolP("clean", "", false, "change all STOP codon positions from the '*' character to 'X' (an unknown residue)")
	translateCmd.Flags().BoolP("allow-unknown-codon", "x", false, "translate unknown code to 'X'. And you may not use flag --trim which removes 'X'")
	translateCmd.Flags().BoolP("init-codon-as-M", "M", false, "translate initial codon at beginning to 'M'")
	translateCmd.Flags().IntP("list-transl-table", "l", -1, "show details of translate table N, 0 for all")
	translateCmd.Flags().IntP("list-transl-table-with-amb-codons", "L", -1, "show details of translate table N (including ambigugous codons), 0 for all. ")
	translateCmd.Flags().BoolP("append-frame", "F", false, "append frame information to sequence ID")
	translateCmd.Flags().BoolP("out-subseqs", "s", false, `output individual amino acid subsequences separated by the stop symbol "*"`)
	translateCmd.Flags().IntP("min-len", "m", 0, `minimum amino acid length of subsequences (only with -s/--out-subseqs)`)
	translateCmd.Flags().BoolP("skip-translate-errors", "e", false, `skip errors during translate and output blank sequence`)
}
