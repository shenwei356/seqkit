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
	"fmt"
	"io"
	"regexp"
	"regexp/syntax"
	"runtime"
	"sync"
	"unicode/utf8"

	"github.com/shenwei356/bio/seq"
	"github.com/shenwei356/bio/seqio/fastx"
	"github.com/shenwei356/bwt"
	"github.com/shenwei356/bwt/fmi"
	"github.com/spf13/cobra"
)

// locateCmd represents the locate command
var locateCmd = &cobra.Command{
	GroupID: "search",

	Use:   "locate",
	Short: "locate subsequences/motifs, mismatch allowed",
	Long: `locate subsequences/motifs, mismatch allowed

Attention:

  1. Motifs could be EITHER plain sequence containing "ACTGN" OR regular
     expression like "A[TU]G(?:.{3})+?[TU](?:AG|AA|GA)" for ORFs.     
  2. Degenerate bases/residues like "RYMM.." are also supported by flag -d.
     But do not use degenerate bases/residues in regular expression, you need
     convert them to regular expression, e.g., change "N" or "X"  to ".".
  3. When providing search patterns (motifs) via flag '-p',
     please use double quotation marks for patterns containing comma, 
     e.g., -p '"A{2,}"' or -p "\"A{2,}\"". Because the command line argument
     parser accepts comma-separated-values (CSV) for multiple values (motifs).
     Patterns in file do not follow this rule.
     Patterns from -p and -f are combined. Every pattern-file record is searched,
     including duplicate names and sequences. Duplicate IDs in the pattern file
     trigger warnings unless --quiet is set; all their patterns are retained.
     Empty patterns are warned about and skipped; having no valid patterns is an error.
  4. Mismatch is allowed using flag "-m/--max-mismatch",
     you can increase the value of "-j/--threads" to accelerate processing.
  5. When using flag --circular, end position of matched subsequence that 
     crossing genome sequence end would be greater than sequence length.
  6. Automatic sequence-type detection determines the strand policy separately
     for each input file. Protein sequences are searched on the positive strand only.
  7. Regular-expression anchors and word boundaries refer to the full searched
     strand, including when reporting overlapping matches.

`,
	Run: func(cmd *cobra.Command, args []string) {
		config := getConfigs(cmd)
		alphabet := config.Alphabet
		idRegexp := config.IDRegexp
		outFile := config.OutFile
		seq.AlphabetGuessSeqLengthThreshold = config.AlphabetGuessSeqLength
		seq.ValidateSeq = true
		seq.ValidSeqThreads = config.Threads
		seq.ComplementThreads = config.Threads
		quiet := config.Quiet
		runtime.GOMAXPROCS(config.Threads)

		bwt.CheckEndSymbol = false

		files := getFileListFromArgsAndFile(cmd, args, !config.SkipFileCheck, "infile-list", !config.SkipFileCheck, getFlagString(cmd, "pattern-file"))
		checkOutputFiles(files, []string{outFile}, !config.SkipFileCheck)

		pattern := getFlagStringSlice(cmd, "pattern")
		patternFile := getFlagString(cmd, "pattern-file")
		degenerate := getFlagBool(cmd, "degenerate")
		useRegexp := getFlagBool(cmd, "use-regexp")
		useFMI := getFlagBool(cmd, "use-fmi")
		ignoreCase := getFlagBool(cmd, "ignore-case")
		onlyPositiveStrand := getFlagBool(cmd, "only-positive-strand")
		nonGreedy := getFlagBool(cmd, "non-greedy")
		outFmtGTF := getFlagBool(cmd, "gtf")
		outFmtBED := getFlagBool(cmd, "bed")
		mismatches := getFlagNonNegativeInt(cmd, "max-mismatch")
		hideMatched := getFlagBool(cmd, "hide-matched")
		circular := getFlagBool(cmd, "circular")
		len2show := getFlagNonNegativeInt(cmd, "max-len-to-show")

		immediateOutput := getFlagBool(cmd, "immediate-output")

		if config.Alphabet == seq.Protein {
			onlyPositiveStrand = true
		}

		if len(pattern) == 0 && patternFile == "" && !cmd.Flags().Changed("pattern") {
			checkError(fmt.Errorf("one of flags -p (--pattern) and -f (--pattern-file) needed"))
		}

		// check pattern with unquoted comma
		hasUnquotedComma := false
		for _, _pattern := range pattern {
			if reUnquotedComma.MatchString(_pattern) {
				hasUnquotedComma = true
				break
			}
		}
		if hasUnquotedComma {
			if outFile == "-" {
				defer log.Warningf(helpUnquotedComma)
			} else {
				log.Warningf(helpUnquotedComma)
			}
		}

		if mismatches > 0 {
			if degenerate {
				checkError(fmt.Errorf("flag -d (--degenerate) not allowed when giving flag -m (--max-mismatch)"))
			}
			if useRegexp {
				checkError(fmt.Errorf("flag -r (--use-regexp) not allowed when giving flag -m (--max-mismatch)"))
			}
			if nonGreedy && !quiet {
				log.Infof("flag -G (--non-greedy) ignored when giving flag -m (--max-mismatch)")
			}

		}
		if useFMI {
			if degenerate {
				checkError(fmt.Errorf("flag -d (--degenerate) ignored when giving flag -F (--use-fmi)"))
			}
			if useRegexp {
				checkError(fmt.Errorf("flag -r (--use-regexp) ignored when giving flag -F (--use-fmi)"))
			}
		}

		// prepare pattern
		if len(pattern) == 0 && cmd.Flags().Changed("pattern") {
			log.Warningf("empty pattern skipped")
		}
		regexps := make(map[string]*locateRegexp)
		patterns := make(map[string][]byte)
		patternNames := make(map[string]string) // Internal keys preserve duplicate display names.
		var s string
		if patternFile != "" {
			checkOutputFiles([]string{patternFile}, []string{outFile}, true)
			records, err := readRecordsChecked(patternFile, seq.Unlimit, "")
			checkError(err)
			if len(records) == 0 {
				checkError(fmt.Errorf("no FASTA sequences found in pattern file: %s", patternFile))
			}
			// Track display IDs for warnings without removing any searchable patterns.
			seenIDs := make(map[string]struct{})
			for _, record := range records {
				if len(record.Seq.Seq) == 0 {
					log.Warningf("empty pattern skipped: %s", record.ID)
					continue
				}
				name := fmt.Sprint(len(patterns))
				id := string(record.ID)
				if !quiet {
					if _, seen := seenIDs[id]; seen {
						log.Warningf("duplicate pattern ID %q in %s; all patterns with this ID will be searched", id, patternFile)
					}
					seenIDs[id] = struct{}{}
				}
				patternNames[name] = id
				patterns[name] = record.Seq.Seq
				if !quiet && bytes.Contains(record.Seq.Seq, []byte("\t ")) {
					log.Warningf("space found in sequence: %s", name)
				}

				if degenerate {
					// Residue codes depend on the sequence type, as for -p.
					record.Seq.Alphabet = alphabet
					s = record.Seq.Degenerate2Regexp()
				} else if useRegexp {
					s = string(record.Seq.Seq)
				} else {
					if ignoreCase {
						patterns[name] = bytes.ToLower(record.Seq.Seq)
					}
				}

				// check pattern
				if mismatches > 0 {
					if mismatches > len(record.Seq.Seq) {
						checkError(fmt.Errorf("mismatch should be <= length of sequence: %s", record.Seq.Seq))
					}
					if seq.DNAredundant.IsValid(record.Seq.Seq) == nil ||
						seq.RNAredundant.IsValid(record.Seq.Seq) == nil ||
						seq.Protein.IsValid(record.Seq.Seq) == nil { // legal sequence
					} else {
						checkError(fmt.Errorf("illegal DNA/RNA/Protein sequence: %s", record.Name))
					}
				} else {
					if degenerate || useRegexp {
						if ignoreCase {
							s = "(?i)" + s
						}
						re, err := newLocateRegexp(s)
						checkError(err)
						regexps[name] = re
					} else if bytes.Contains(record.Seq.Seq, []byte(".")) ||
						!(seq.DNAredundant.IsValid(record.Seq.Seq) == nil ||
							seq.RNAredundant.IsValid(record.Seq.Seq) == nil ||
							seq.Protein.IsValid(record.Seq.Seq) == nil) {
						checkError(fmt.Errorf("illegal DNA/RNA/Protein sequence: %s, you may switch on -d/--degenerate or -r/--use-regexp", record.Name))
					}
				}
			}
		}
		{
			for _, raw := range pattern {
				if raw == "" {
					log.Warningf("empty pattern skipped")
					continue
				}
				p := fmt.Sprint(len(patterns))
				patternNames[p] = raw
				patterns[p] = []byte(raw)

				if !quiet && bytes.Contains(patterns[p], []byte(" \t")) {
					log.Warningf("space found in sequence: '%s'", p)
				}

				if degenerate {
					pattern2seq, err := seq.NewSeq(alphabet, []byte(raw))
					if err != nil {
						checkError(fmt.Errorf("it seems that flag -d is given, but you provide regular expression instead of available %s sequence", alphabet.String()))
					}
					s = pattern2seq.Degenerate2Regexp()
				} else if useRegexp {
					s = raw
				} else {
					if ignoreCase {
						patterns[p] = bytes.ToLower(patterns[p])
					}
				}

				// check pattern
				if mismatches > 0 {
					if mismatches > len(patterns[p]) {
						checkError(fmt.Errorf("mismatch should be <= length of sequence: %s", p))
					}
					if seq.DNAredundant.IsValid(patterns[p]) == nil ||
						seq.RNAredundant.IsValid(patterns[p]) == nil ||
						seq.Protein.IsValid(patterns[p]) == nil { // legal sequence
					} else {
						checkError(fmt.Errorf("illegal DNA/RNA/Protein sequence: %s", p))
					}
				} else {
					if degenerate || useRegexp {
						if ignoreCase {
							s = "(?i)" + s
						}
						re, err := newLocateRegexp(s)
						checkError(err)
						regexps[p] = re
					} else if bytes.Contains(patterns[p], []byte(".")) ||
						!(seq.DNAredundant.IsValid(patterns[p]) == nil ||
							seq.RNAredundant.IsValid(patterns[p]) == nil ||
							seq.Protein.IsValid(patterns[p]) == nil) {
						checkError(fmt.Errorf("illegal DNA/RNA/Protein sequence: %s, you may switch on -d/--degenerate or -r/--use-regexp", p))
					}
				}
			}
		}

		if len(patterns) == 0 {
			checkError(fmt.Errorf("no valid patterns"))
		}

		outfh, err := config.openOutput(outFile)
		checkError(err)
		defer closeOutput(outfh)

		if !(outFmtGTF || outFmtBED) {
			if hideMatched {
				outfh.WriteString("seqID\tpatternName\tpattern\tstrand\tstart\tend\n")
			} else {
				outfh.WriteString("seqID\tpatternName\tpattern\tstrand\tstart\tend\tmatched\n")
			}
		}

		// -------------------------------------------------------------------
		// only for m > 0, where FMI is slow

		var record *fastx.Record

		if mismatches > 0 || useFMI {
			type Arecord struct {
				id     uint64
				ok     bool
				record []string
			}

			var wg sync.WaitGroup
			ch := make(chan *Arecord, config.Threads)
			tokens := make(chan int, config.Threads)
			// Bound admitted work separately from the number of active workers.
			pending := make(chan int, orderedOutputBatches*config.Threads)

			done := make(chan int)
			go func() {
				consumeOrdered(ch, func(r *Arecord) uint64 { return r.id }, func(r *Arecord) {
					if r.ok {
						for _, row := range r.record {
							outfh.WriteString(row)
						}
						if immediateOutput {
							outfh.Flush()
						}
					}
					<-pending
				})
				done <- 1
			}()

			var id uint64
			for _, file := range files {
				fastxReader, err := fastx.NewReader(alphabet, file, idRegexp)
				checkError(err)
				fileAlphabet := alphabet

				// Alphabet detection must not change the next file's strand policy.
				_onlyPositiveStrand := onlyPositiveStrand
				for {
					record, err = fastxReader.Read()
					if err != nil {
						if err == io.EOF {
							break
						}
						checkError(err)
						break
					}
					fileAlphabet, err = inferAndValidateRecordAlphabet(record, fileAlphabet)
					checkError(err)

					if len(record.Seq.Seq) == 0 {
						continue
					}

					_onlyPositiveStrand = onlyPositiveStrand || !hasComplement(record.Seq.Alphabet)

					pending <- 1
					tokens <- 1
					wg.Add(1)
					id++
					go func(record *fastx.Record, id uint64, positiveOnly bool) {
						// Index construction errors and strand policy belong to this worker.
						var err error
						defer func() {
							<-tokens
							wg.Done()
						}()

						var seqRP []byte
						var l int
						var sfmi *fmi.FMIndex
						sfmi = fmi.NewFMIndex()
						results := make([]string, 0, 2)

						var _wg sync.WaitGroup
						_done := make(chan int)
						_tokens := make(chan int, config.Threads)
						_ch := make(chan string, config.Threads)

						go func() {
							for r := range _ch {
								results = append(results, r)
							}
							_done <- 1
						}()

						if !(degenerate || useRegexp) && ignoreCase {
							record.Seq.Seq = bytes.ToLower(record.Seq.Seq)
						}

						l = len(record.Seq.Seq)

						if circular { // concat two copies of sequence
							record.Seq.Seq = append(record.Seq.Seq, record.Seq.Seq...)
						}

						_, err = sfmi.Transform(record.Seq.Seq)
						if err != nil {
							checkError(fmt.Errorf("fail to build FMIndex for sequence: %s", record.Name))
						}

						for pName, pSeq := range patterns {
							_tokens <- 1
							_wg.Add(1)

							go func(pName string, pSeq []byte) {
								loc, err := sfmi.Locate(pSeq, mismatches)
								if err != nil {
									checkError(fmt.Errorf("fail to search pattern '%s' on seq '%s': %s", pName, record.Name, err))
								}
								var begin, end int
								for _, i := range loc {
									if circular && i+1 > l { // 2nd clone of original part
										continue
									}

									begin = i + 1

									end = i + len(pSeq)
									if i+len(pSeq) > len(record.Seq.Seq) {
										continue
									}
									if outFmtGTF {
										_ch <- fmt.Sprintf("%s\t%s\t%s\t%d\t%d\t%d\t%s\t%s\tgene_id \"%s\"; \n",
											record.ID,
											"SeqKit",
											"location",
											begin,
											end,
											0,
											"+",
											".",
											patternNames[pName])
									} else if outFmtBED {
										_ch <- fmt.Sprintf("%s\t%d\t%d\t%s\t%d\t%s\n",
											record.ID,
											begin-1,
											end,
											patternNames[pName],
											0,
											"+")
									} else {
										if hideMatched {
											_ch <- fmt.Sprintf("%s\t%s\t%s\t%s\t%d\t%d\n",
												record.ID,
												patternNames[pName],
												prune(patterns[pName], len2show), // patterns[pName],
												"+",
												begin,
												end)
										} else {
											_ch <- fmt.Sprintf("%s\t%s\t%s\t%s\t%d\t%d\t%s\n",
												record.ID,
												patternNames[pName],
												prune(patterns[pName], len2show), // patterns[pName],
												"+",
												begin,
												end,
												prune(record.Seq.Seq[i:i+len(pSeq)], len2show)) // record.Seq.Seq[i:i+len(pSeq)])
										}
									}
								}

								_wg.Done()
								<-_tokens
							}(pName, pSeq)
						}

						_wg.Wait()

						if positiveOnly {
							close(_ch)
							<-_done

							ch <- &Arecord{record: results, id: id, ok: len(results) > 0}
							return
						}

						var _wg2 sync.WaitGroup

						seqRP = reverseComplementBases(record.Seq)

						_, err = sfmi.Transform(seqRP)
						if err != nil {
							checkError(fmt.Errorf("fail to build FMIndex for reverse complement sequence: %s", record.Name))
						}

						for pName, pSeq := range patterns {
							_tokens <- 1
							_wg2.Add(1)

							go func(pName string, pSeq []byte) {
								loc, err := sfmi.Locate(pSeq, mismatches)
								if err != nil {
									checkError(fmt.Errorf("fail to search pattern '%s' on seq '%s': %s", pName, record.Name, err))
								}
								var begin, end int
								for _, i := range loc {
									if circular && i+1 > l { // 2nd clone of original part
										continue
									}

									begin = l - i - len(pSeq) + 1
									end = l - i
									if circular && begin < 1 {
										begin += l
										end += l
									}
									if i+len(pSeq) > len(record.Seq.Seq) {
										continue
									}
									if outFmtGTF {
										_ch <- fmt.Sprintf("%s\t%s\t%s\t%d\t%d\t%d\t%s\t%s\tgene_id \"%s\"; \n",
											record.ID,
											"SeqKit",
											"location",
											begin,
											end,
											0,
											"-",
											".",
											patternNames[pName])
									} else if outFmtBED {
										_ch <- fmt.Sprintf("%s\t%d\t%d\t%s\t%d\t%s\n",
											record.ID,
											begin-1,
											end,
											patternNames[pName],
											0,
											"-")
									} else {
										if hideMatched {
											_ch <- fmt.Sprintf("%s\t%s\t%s\t%s\t%d\t%d\n",
												record.ID,
												patternNames[pName],
												prune(patterns[pName], len2show), // patterns[pName],
												"-",
												begin,
												end)
										} else {
											_ch <- fmt.Sprintf("%s\t%s\t%s\t%s\t%d\t%d\t%s\n",
												record.ID,
												patternNames[pName],
												prune(patterns[pName], len2show), // patterns[pName],
												"-",
												begin,
												end,
												prune(seqRP[i:i+len(pSeq)], len2show)) // seqRP[i:i+len(pSeq)])
										}
									}
								}

								_wg2.Done()
								<-_tokens
							}(pName, pSeq)
						}

						_wg2.Wait()
						close(_ch)
						<-_done

						ch <- &Arecord{record: results, id: id, ok: len(results) > 0}
					}(record.Clone(), id, _onlyPositiveStrand)
				}
				fastxReader.Close()
			}

			wg.Wait()
			close(ch)
			<-done

			return
		}

		// -------------------------------------------------------------------

		var seqRP []byte
		var offset, l, lpatten int
		var loc []int
		// var locs, locsNeg [][2]int
		// locs = make([][2]int, 0, 1024)
		// locsNeg = make([][2]int, 0, 1024)
		var i, begin, end int
		// var flag bool
		var pSeq, p []byte
		var pName string
		var re *locateRegexp
		var sfmi *fmi.FMIndex
		if mismatches > 0 || useFMI {
			sfmi = fmi.NewFMIndex()
		}

		for _, file := range files {
			fastxReader, err := fastx.NewReader(alphabet, file, idRegexp)
			checkError(err)
			fileAlphabet := alphabet

			_onlyPositiveStrand := onlyPositiveStrand
			for {
				record, err = fastxReader.Read()
				if err != nil {
					if err == io.EOF {
						break
					}
					checkError(err)
					break
				}
				fileAlphabet, err = inferAndValidateRecordAlphabet(record, fileAlphabet)
				checkError(err)

				if len(record.Seq.Seq) == 0 {
					continue
				}

				_onlyPositiveStrand = onlyPositiveStrand || !hasComplement(record.Seq.Alphabet)

				if !(degenerate || useRegexp) && ignoreCase {
					record.Seq.Seq = bytes.ToLower(record.Seq.Seq)
				}

				l = len(record.Seq.Seq)

				if circular { // concat two copies of sequence
					record.Seq.Seq = append(record.Seq.Seq, record.Seq.Seq...)
				}

				if mismatches > 0 || useFMI {
					_, err = sfmi.Transform(record.Seq.Seq)
					if err != nil {
						checkError(fmt.Errorf("fail to build FMIndex for sequence: %s", record.Name))
					}

					for pName, pSeq = range patterns {
						loc, err = sfmi.Locate(pSeq, mismatches)
						if err != nil {
							checkError(fmt.Errorf("fail to search pattern '%s' on seq '%s': %s", pName, record.Name, err))
						}
						for _, i = range loc {
							if circular && i+1 > l { // 2nd clone of original part
								continue
							}

							begin = i + 1

							end = i + len(pSeq)
							if i+len(pSeq) > len(record.Seq.Seq) {
								continue
							}
							if outFmtGTF {
								outfh.WriteString(fmt.Sprintf("%s\t%s\t%s\t%d\t%d\t%d\t%s\t%s\tgene_id \"%s\"; \n",
									record.ID,
									"SeqKit",
									"location",
									begin,
									end,
									0,
									"+",
									".",
									patternNames[pName]))
							} else if outFmtBED {
								outfh.WriteString(fmt.Sprintf("%s\t%d\t%d\t%s\t%d\t%s\n",
									record.ID,
									begin-1,
									end,
									patternNames[pName],
									0,
									"+"))
							} else {
								if hideMatched {
									outfh.WriteString(fmt.Sprintf("%s\t%s\t%s\t%s\t%d\t%d\n",
										record.ID,
										patternNames[pName],
										prune(patterns[pName], len2show), // patterns[pName],
										"+",
										begin,
										end))
								} else {
									outfh.WriteString(fmt.Sprintf("%s\t%s\t%s\t%s\t%d\t%d\t%s\n",
										record.ID,
										patternNames[pName],
										prune(patterns[pName], len2show), // patterns[pName],
										"+",
										begin,
										end,
										prune(record.Seq.Seq[i:i+len(pSeq)], len2show))) // record.Seq.Seq[i:i+len(pSeq)]))
								}
							}
						}
					}

					if _onlyPositiveStrand {
						continue
					}

					seqRP = reverseComplementBases(record.Seq)

					_, err = sfmi.Transform(seqRP)
					if err != nil {
						checkError(fmt.Errorf("fail to build FMIndex for reverse complement sequence: %s", record.Name))
					}
					for pName, pSeq = range patterns {
						loc, err = sfmi.Locate(pSeq, mismatches)
						if err != nil {
							checkError(fmt.Errorf("fail to search pattern '%s' on seq '%s': %s", pName, record.Name, err))
						}
						for _, i = range loc {
							if circular && i+1 > l { // 2nd clone of original part
								continue
							}

							begin = l - i - len(pSeq) + 1
							end = l - i
							if circular && begin < 1 {
								begin += l
								end += l
							}
							if i+len(pSeq) > len(record.Seq.Seq) {
								continue
							}
							if outFmtGTF {
								outfh.WriteString(fmt.Sprintf("%s\t%s\t%s\t%d\t%d\t%d\t%s\t%s\tgene_id \"%s\"; \n",
									record.ID,
									"SeqKit",
									"location",
									begin,
									end,
									0,
									"-",
									".",
									patternNames[pName]))
							} else if outFmtBED {
								outfh.WriteString(fmt.Sprintf("%s\t%d\t%d\t%s\t%d\t%s\n",
									record.ID,
									begin-1,
									end,
									patternNames[pName],
									0,
									"-"))
							} else {
								if hideMatched {
									outfh.WriteString(fmt.Sprintf("%s\t%s\t%s\t%s\t%d\t%d\n",
										record.ID,
										patternNames[pName],
										prune(patterns[pName], len2show), // patterns[pName],
										"-",
										begin,
										end))
								} else {
									outfh.WriteString(fmt.Sprintf("%s\t%s\t%s\t%s\t%d\t%d\t%s\n",
										record.ID,
										patternNames[pName],
										prune(patterns[pName], len2show), // patterns[pName],
										"-",
										begin,
										end,
										prune(seqRP[i:i+len(pSeq)], len2show))) // seqRP[i:i+len(pSeq)]))
								}
							}
						}
					}

					if immediateOutput {
						outfh.Flush()
					}

					continue
				}

				// Reuse one reverse complement across patterns, but never across records.
				seqRP = nil
				for pName = range patterns {
					// locs = locs[:0]

					offset = 0
					if !(useRegexp || degenerate) {
						p = patterns[pName]
						lpatten = len(p)
					}
					for {
						if useRegexp || degenerate {
							re = regexps[pName]
							loc = re.findFrom(record.Seq.Seq, offset)
							if loc == nil {
								break
							}

						} else {
							i = bytes.Index(record.Seq.Seq[offset:], p)
							if i < 0 {
								break
							}
							loc = []int{i, i + lpatten}
						}
						if loc[0] == loc[1] { // Empty hits have no valid sequence coordinates.
							offset += loc[1] + 1
							if offset >= len(record.Seq.Seq) {
								break
							}
							continue
						}
						begin = offset + loc[0] + 1

						if circular && begin > l { // 2nd clone of original part
							break
						}

						end = offset + loc[1]

						// flag = true // check "embedded" region
						// if useRegexp || degenerate {
						// 	for i = len(locs) - 1; i >= 0; i-- {
						// 		if locs[i][0] <= begin && locs[i][1] >= end {
						// 			flag = false
						// 			break
						// 		}
						// 	}
						// }

						// if flag {
						if outFmtGTF {
							outfh.WriteString(fmt.Sprintf("%s\t%s\t%s\t%d\t%d\t%d\t%s\t%s\tgene_id \"%s\"; \n",
								record.ID,
								"SeqKit",
								"location",
								begin,
								end,
								0,
								"+",
								".",
								patternNames[pName]))
						} else if outFmtBED {
							outfh.WriteString(fmt.Sprintf("%s\t%d\t%d\t%s\t%d\t%s\n",
								record.ID,
								begin-1,
								end,
								patternNames[pName],
								0,
								"+"))
						} else {
							if hideMatched {
								outfh.WriteString(fmt.Sprintf("%s\t%s\t%s\t%s\t%d\t%d\n",
									record.ID,
									patternNames[pName],
									prune(patterns[pName], len2show), // patterns[pName],
									"+",
									begin,
									end))
							} else {
								outfh.WriteString(fmt.Sprintf("%s\t%s\t%s\t%s\t%d\t%d\t%s\n",
									record.ID,
									patternNames[pName],
									prune(patterns[pName], len2show), // patterns[pName],
									"+",
									begin,
									end,
									prune(record.Seq.Seq[begin-1:end], len2show))) // record.Seq.Seq[begin-1:end]))
							}
						}
						// locs = append(locs, [2]int{begin, end})
						// }

						if nonGreedy {
							offset = offset + loc[1]
						} else {
							offset = offset + loc[0] + 1
						}
						if offset >= len(record.Seq.Seq) {
							break
						}
					}

					if _onlyPositiveStrand {
						continue
					}

					if seqRP == nil {
						seqRP = reverseComplementBases(record.Seq)
					}

					// locsNeg = locsNeg[:0]

					offset = 0

					for {
						if useRegexp || degenerate {
							re = regexps[pName]
							loc = re.findFrom(seqRP, offset)
							if loc == nil {
								break
							}
						} else {
							i = bytes.Index(seqRP[offset:], p)
							if i < 0 {
								break
							}
							loc = []int{i, i + lpatten}
						}

						if loc[0] == loc[1] {
							offset += loc[1] + 1
							if offset >= len(seqRP) {
								break
							}
							continue
						}
						if circular && offset+loc[0]+1 > l { // 2nd clone of original part
							break
						}

						begin = l - offset - loc[1] + 1
						end = l - offset - loc[0]
						if offset+loc[1] > l {
							begin += l
							end += l
						}

						// flag = true
						// if useRegexp || degenerate {
						// 	for i = len(locsNeg) - 1; i >= 0; i-- {
						// 		if locsNeg[i][0] <= begin && locsNeg[i][1] >= end {
						// 			flag = false
						// 			break
						// 		}
						// 	}
						// }

						// if flag {
						if outFmtGTF {
							outfh.WriteString(fmt.Sprintf("%s\t%s\t%s\t%d\t%d\t%d\t%s\t%s\tgene_id \"%s\"; \n",
								record.ID,
								"SeqKit",
								"location",
								begin,
								end,
								0,
								"-",
								".",
								patternNames[pName]))
						} else if outFmtBED {
							outfh.WriteString(fmt.Sprintf("%s\t%d\t%d\t%s\t%d\t%s\n",
								record.ID,
								begin-1,
								end,
								patternNames[pName],
								0,
								"-"))
						} else {
							if hideMatched {
								outfh.WriteString(fmt.Sprintf("%s\t%s\t%s\t%s\t%d\t%d\n",
									record.ID,
									patternNames[pName],
									prune(patterns[pName], len2show), // patterns[pName],
									"-",
									begin,
									end))
							} else {
								outfh.WriteString(fmt.Sprintf("%s\t%s\t%s\t%s\t%d\t%d\t%s\n",
									record.ID,
									patternNames[pName],
									prune(patterns[pName], len2show), // patterns[pName],
									"-",
									begin,
									end,
									prune(seqRP[offset+loc[0]:offset+loc[1]], len2show))) // seqRP[offset+loc[0]:offset+loc[1]]))
							}
						}
						// locsNeg = append(locsNeg, [2]int{begin, end})
						// }

						if nonGreedy {
							offset = offset + loc[1]
						} else {
							offset = offset + loc[0] + 1
						}
						if offset >= len(record.Seq.Seq) {
							break
						}
					}
				}

				if immediateOutput {
					outfh.Flush()
				}
			}
			fastxReader.Close()
		}

	},
}

func init() {
	RootCmd.AddCommand(locateCmd)

	locateCmd.Flags().StringSliceP("pattern", "p", []string{""}, `pattern/motif. `+helpMultipleValues)
	locateCmd.Flags().StringP("pattern-file", "f", "", "pattern/motif file (FASTA format)")
	locateCmd.Flags().BoolP("degenerate", "d", false, "pattern/motif contains degenerate base")
	locateCmd.Flags().BoolP("use-regexp", "r", false, "patterns/motifs are regular expression")
	locateCmd.Flags().BoolP("use-fmi", "F", false, "use FM-index for much faster search of lots of sequence patterns")
	locateCmd.Flags().BoolP("ignore-case", "i", false, "ignore case")
	locateCmd.Flags().BoolP("only-positive-strand", "P", false, "only search on positive strand")
	locateCmd.Flags().BoolP("non-greedy", "G", false, "non-greedy mode, faster but may miss motifs overlapping with others")
	locateCmd.Flags().BoolP("gtf", "", false, "output in GTF format")
	locateCmd.Flags().BoolP("bed", "", false, "output in BED6 format")
	locateCmd.Flags().IntP("max-mismatch", "m", 0, "max mismatch when matching by seq. For large genomes like human genome, using mapping/alignment tools would be faster")
	locateCmd.Flags().BoolP("hide-matched", "M", false, "do not show matched sequences")
	locateCmd.Flags().IntP("max-len-to-show", "s", 0, "show at most X characters for the search pattern or matched sequences")
	locateCmd.Flags().BoolP("circular", "c", false, `circular genome. type "seqkit locate -h" for details`)
	locateCmd.Flags().BoolP("immediate-output", "I", false, "print output immediately, do not use write buffer")
}

// prune adds an ellipsis only when the display limit omits sequence characters.
func prune(s []byte, n int) []byte {
	if n == 0 {
		return s
	}

	n0 := len(s)
	if n0 <= n {
		return s
	}

	return []byte(string(s[:n]) + "...")
}

// locateRegexp preserves left-boundary assertions when searching overlapping hits.
type locateRegexp struct {
	re      *regexp.Regexp // Ordinary motifs use the direct suffix-search fast path.
	context *regexp.Regexp // Consumes the preceding rune before searching the motif.
}

// newLocateRegexp compiles a contextual search only for patterns that need it.
func newLocateRegexp(pattern string) (*locateRegexp, error) {
	re, err := regexp.Compile(pattern)
	if err != nil {
		return nil, err
	}
	r := &locateRegexp{re: re}
	tree, err := syntax.Parse(pattern, syntax.Perl)
	if err != nil {
		return nil, err
	}
	if regexpNeedsLeftContext(tree) {
		// The non-greedy prefix starts the original pattern at or after the
		// requested offset. Its enclosing capture supplies the actual hit.
		r.context, err = regexp.Compile(`(?s:\A..*?)(` + pattern + `)`)
	}
	return r, err
}

// regexpNeedsLeftContext detects assertions affected by dropping the prior rune.
func regexpNeedsLeftContext(r *syntax.Regexp) bool {
	switch r.Op {
	case syntax.OpBeginLine, syntax.OpBeginText, syntax.OpWordBoundary, syntax.OpNoWordBoundary:
		return true
	}
	for _, sub := range r.Sub {
		if regexpNeedsLeftContext(sub) {
			return true
		}
	}
	return false
}

// findFrom returns byte offsets relative to offset, retaining the original
// beginning-of-text, beginning-of-line and word-boundary semantics.
func (r *locateRegexp) findFrom(text []byte, offset int) []int {
	if offset == 0 || r.context == nil {
		return r.re.FindIndex(text[offset:])
	}
	_, width := utf8.DecodeLastRune(text[:offset])
	loc := r.context.FindSubmatchIndex(text[offset-width:])
	if loc == nil {
		return nil
	}
	loc[2] -= width
	loc[3] -= width
	return loc[2:4]
}
