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
	"path/filepath"
	"regexp"
	"runtime"
	"strconv"
	"strings"

	"github.com/shenwei356/bio/featio/gtf"
	"github.com/shenwei356/bio/seq"
	"github.com/shenwei356/bio/seqio/fai"
	"github.com/shenwei356/bio/seqio/fastx"
	"github.com/shenwei356/xopen"
	"github.com/spf13/cobra"
)

// subseqCmd represents the subseq command
var subseqCmd = &cobra.Command{
	GroupID: "basic",

	Use:   "subseq",
	Short: "get subsequences by region/gtf/bed, including flanking sequences",
	Long: fmt.Sprintf(`get subsequences by region/gtf/bed, including flanking sequences.

Attention:
  1. When extracting with BED/GTF from plain text FASTA files, the order of output sequences
     are random. To keep the order, just compress the FASTA file (input.fasta) and use the
     compressed one (input.fasta.gz) as the input.
  2. Use "seqkit grep" for extracting subsets of sequences.
     "seqtk subseq seqs.fasta id.txt" equals to
     "seqkit grep -f id.txt seqs.fasta"
  3. With -r and no --chr, sequences are read in input order without loading or
     creating an index, unless -U/--update-faidx is given.
   4. BED coordinates must be non-negative; GTF coordinates must be positive.
      Flanking regions are clipped to sequence boundaries. A missing flank
      produces an empty sequence.
   5. With -r, coordinate suffixes are added only with -R, including with --chr.
      Rebuild older ID-only .seqkit.fai indexes with -U to retain full headers.
   6. --seq-type applies to both indexed and streamed input, including reverse
      complements.

Recommendation:
  1. Use plain FASTA file, so seqkit could utilize FASTA index.
  2. The flag -U/--update-faidx is recommended to ensure the .fai file matches the FASTA file.

The definition of region is 1-based and with some custom design.

Examples:
%s
`, regionExample),
	Run: func(cmd *cobra.Command, args []string) {
		config := getConfigs(cmd)
		alphabet := config.Alphabet
		idRegexp := config.IDRegexp
		lineWidth := config.LineWidth
		outFile := config.OutFile
		quiet := config.Quiet
		seq.AlphabetGuessSeqLengthThreshold = config.AlphabetGuessSeqLength
		seq.ValidateSeq = false
		gtf.Threads = config.Threads
		fai.MapWholeFile = false
		Threads = config.Threads
		runtime.GOMAXPROCS(config.Threads)

		files := getFileListFromArgsAndFile(cmd, args, !config.SkipFileCheck, "infile-list", !config.SkipFileCheck)
		checkOutputFiles(files, []string{outFile}, !config.SkipFileCheck)

		chrs := getFlagStringSlice(cmd, "chr")
		chrsMap := make(map[string]struct{}, len(chrs))
		for _, chr := range chrs {
			chrsMap[chr] = struct{}{}
		}
		region := getFlagString(cmd, "region")
		appendRegionCoord := getFlagBool(cmd, "region-coord")

		gtfFile := getFlagString(cmd, "gtf")
		bedFile := getFlagString(cmd, "bed")
		gtfTag := getFlagString(cmd, "gtf-tag")
		choosedFeatures := getFlagStringSlice(cmd, "feature")

		upStream := getFlagNonNegativeInt(cmd, "up-stream")
		downStream := getFlagNonNegativeInt(cmd, "down-stream")
		onlyFlank := getFlagBool(cmd, "only-flank")
		if onlyFlank {
			if upStream > 0 && downStream > 0 {
				checkError(fmt.Errorf("when flag -f (--only-flank) given," +
					" only one of flags -u (--up-stream) and -d (--down-stream) is allowed"))
			} else if upStream == 0 && downStream == 0 {
				checkError(fmt.Errorf("when flag -f (--only-flank) given," +
					" one of flags -u (--up-stream) and -d (--down-stream) should be given"))
			}
		}
		if region != "" {
			if upStream > 0 || downStream > 0 || onlyFlank {
				checkError(fmt.Errorf("when flag -r (--region) given," +
					" any of flags -u (--up-stream), -d (--down-stream) and -f (--only-flank) is not allowed"))
			}
		}

		updateFaidx := getFlagBool(cmd, "update-faidx")
		for _, auxiliary := range []string{bedFile, gtfFile} {
			if auxiliary != "" {
				checkOutputFiles([]string{auxiliary}, []string{outFile}, true)
			}
		}

		idRe, err := regexp.Compile(idRegexp)
		if err != nil {
			checkError(fmt.Errorf("fail to compile regexp: %s", idRegexp))
		}

		var start, end int

		var gtfFeaturesMap map[string]type2gtfFeatures
		var bedFeatureMap map[string][]BedFeature

		if region != "" {
			if !reRegion.MatchString(region) {
				checkError(fmt.Errorf(`invalid region: %s. type "seqkit subseq -h" for more examples`, region))
			}
			r := strings.Split(region, ":")
			start, err = strconv.Atoi(r[0])
			checkError(err)
			end, err = strconv.Atoi(r[1])
			checkError(err)
			if start == 0 || end == 0 {
				checkError(fmt.Errorf("both start and end should not be 0"))
			}
			if start < 0 && end > 0 {
				checkError(fmt.Errorf("when start < 0, end should not > 0"))
			}
		} else if gtfFile != "" {
			if !quiet {
				log.Info("read GTF file ...")
			}
			gtfFeaturesMap = make(map[string]type2gtfFeatures)

			gtf.Threads = config.Threads // threads of gtf.ReadFeatures
			var features []gtf.Feature
			if len(chrs) > 0 || len(choosedFeatures) > 0 {
				features, err = gtf.ReadFilteredFeatures(gtfFile, chrs, choosedFeatures, []string{gtfTag})
			} else {
				features, err = gtf.ReadFilteredFeatures(gtfFile, []string{}, []string{}, []string{gtfTag})
			}
			checkError(err)

			var chr, feat string
			for _, feature := range features {
				if feature.Start < 1 || feature.End < 1 {
					checkError(fmt.Errorf("%s: GTF coordinates must be positive: %d, %d", feature.SeqName, feature.Start, feature.End))
				}
				chr = feature.SeqName
				if _, ok := gtfFeaturesMap[chr]; !ok {
					gtfFeaturesMap[chr] = make(map[string][]gtf.Feature)
				}
				feat = strings.ToLower(feature.Feature)
				if _, ok := gtfFeaturesMap[chr][feat]; !ok {
					gtfFeaturesMap[chr][feat] = []gtf.Feature{}
				}
				gtfFeaturesMap[chr][feat] = append(gtfFeaturesMap[chr][feat], feature)
			}
			if !quiet {
				log.Infof("%d GTF features loaded", len(features))
			}
		} else if bedFile != "" {
			if !quiet {
				log.Info("read BED file ...")
			}
			if len(choosedFeatures) > 0 {
				checkError(fmt.Errorf("when given flag -b (--bed), flag -f (--feature) is not allowed"))
			}
			bedFeatureMap = make(map[string][]BedFeature)
			Threads = config.Threads // threads of ReadBedFeatures

			var features []BedFeature
			if len(chrs) > 0 {
				features, err = ReadBedFilteredFeatures(bedFile, chrs)
			} else {
				features, err = ReadBedFeatures(bedFile)
			}
			checkError(err)

			var chr string
			for _, feature := range features {
				chr = feature.Chr
				if _, ok := bedFeatureMap[chr]; !ok {
					bedFeatureMap[chr] = []BedFeature{}
				}
				bedFeatureMap[chr] = append(bedFeatureMap[chr], feature)
			}
			if !quiet {
				log.Infof("%d BED features loaded", len(features))
			}
		} else {
			checkError(fmt.Errorf("one of the options needed: -r/--region, --bed, --gtf"))
		}

		// Streaming region extraction needs no index unless -U explicitly requests one.
		useIndex := region == "" || len(chrs) > 0 || updateFaidx
		// Detect indexed inputs before opening output, including indexes of later files.
		type inputFormat struct {
			alphabet *seq.Alphabet
			fastq    bool
		}
		plainInputs := make(map[string]inputFormat)
		var indexOutputs []string
		// Repeated inputs may reuse one index, but different inputs must not share a writer.
		seenIndexOutputs := make(map[[2]string]bool)
		for _, file := range files {
			if isStdin(file) || !isPlainFile(file) {
				continue
			}
			alphabet2, isFastq, err := guessAlphabet(file)
			if err != io.EOF {
				checkError(err)
			}
			// Indexed records must use the same explicit alphabet as streamed records.
			if alphabet != nil {
				alphabet2 = alphabet
			}
			if useIndex {
				plainInputs[file] = inputFormat{alphabet2, isFastq}
			}
			if !isFastq {
				fileFai := file + ".seqkit.fai"
				checkError(checkFASTAIndexFile(fileFai))
				checkOutputFiles([]string{fileFai}, []string{outFile}, true)
				if useIndex && (updateFaidx || fileNotExists(fileFai)) {
					indexPath, err := resolvedPath(fileFai)
					checkError(err)
					inputPath, err := filepath.Abs(file)
					if !config.SkipFileCheck {
						inputPath, err = resolvedPath(file)
					}
					checkError(err)
					key := [2]string{inputPath, indexPath}
					if !seenIndexOutputs[key] {
						indexOutputs = append(indexOutputs, fileFai)
						seenIndexOutputs[key] = true
					}
					checkOutputFiles(files, []string{fileFai}, !config.SkipFileCheck)
					for _, input := range []string{bedFile, gtfFile, getFlagString(cmd, "infile-list")} {
						if input != "" {
							checkOutputFiles([]string{input}, []string{fileFai}, true)
						}
					}
				}
			}
		}

		checkOutputFiles(nil, indexOutputs, true)

		outfh, err := config.openOutput(outFile)
		checkError(err)
		defer closeOutput(outfh)

		for _, file := range files {
			// plain fasta, using Faidx
			if format, ok := plainInputs[file]; ok {
				alphabet2, isFastq := format.alphabet, format.fastq

				id2name := make(map[string][]byte)

				if !isFastq { // ok, it's fasta!
					// Indexed extraction bypasses the streaming format reset below.
					fastx.ForcelyOutputFastq = false
					fileFai := file + ".seqkit.fai"

					if FileExists(fileFai) && updateFaidx {
						checkError(removeFASTAIndex(fileFai))
						if !quiet {
							log.Infof("delete the old FASTA index file: %s", fileFai)
						}
					}

					if !quiet {
						log.Infof("create or read FASTA index ...")
					}

					// faidx, err := fai.New(file)
					// checkError(err)
					// Shared indexes retain complete headers so custom IDs are parsed only once.
					faidx := getFaidx(file, `^(.+)$`, quiet)

					if len(faidx.Index) == 0 {
						checkError(faidx.Close())
						log.Warningf("  0 records loaded from %s, please check if it matches the fasta file, or switch on the flag -U/--update-faidx", fileFai)
						continue
					} else if !quiet {
						log.Infof("  %d records loaded from %s", len(faidx.Index), fileFai)
					}

					var id string
					for head := range faidx.Index {
						id = string(fastx.ParseHeadID(idRe, []byte(head)))
						// Match ID-only indexes by keeping the first record for repeated IDs.
						if previous, ok := id2name[id]; ok && faidx.Index[string(previous)].Start < faidx.Index[head].Start {
							continue
						}
						id2name[id] = []byte(head)
					}

					var chr2 string
					if region != "" {
						if len(chrs) > 0 {
							for _, chr := range chrs {
								head, found := id2name[chr]
								chr2 = string(head)
								r, ok := faidx.Index[chr2]
								if !found || !ok {
									log.Warningf(`sequence (%s) not found in file: %s`, chr, file)
									continue
								}

								subseq := subseqByFaix(faidx, chr2, r, start, end)
								record, err := fastx.NewRecordWithoutValidation(alphabet2, []byte(chr), []byte(chr2), nil, subseq)
								checkError(err)
								if idRegexp == fastx.DefaultIDRegexp {
									restoreDescription(record)
								}
								writeSubseqRegion(outfh, record, config.LineWidth, start, end, appendRegionCoord)
							}
							checkError(faidx.Close())
							continue
						} else {
							// read all sequence
						}

					} else if gtfFile != "" {
						for chr := range gtfFeaturesMap {
							// Annotation readers already applied the case-insensitive --chr filter.

							head, found := id2name[chr]
							chr2 = string(head)
							r, ok := faidx.Index[chr2]
							if !found || !ok {
								log.Warningf(`sequence (%s) not found in file: %s`, chr, file)
								continue
							}

							subseq := subseqByFaix(faidx, chr2, r, 1, -1)
							record, err := fastx.NewRecord(alphabet2, []byte(chr), head, []byte{}, subseq)
							checkError(err)

							subseqByGTFFile(outfh, record, config.LineWidth,
								gtfFeaturesMap, choosedFeatures,
								onlyFlank, upStream, downStream, gtfTag)
						}

						checkError(faidx.Close())
						continue
					} else if bedFile != "" {
						for chr := range bedFeatureMap {
							// Annotation readers already applied the case-insensitive --chr filter.

							head, found := id2name[chr]
							chr2 = string(head)
							r, ok := faidx.Index[chr2]
							if !found || !ok {
								log.Warningf(`sequence (%s) not found in file: %s`, chr, file)
								continue
							}

							subseq := subseqByFaix(faidx, chr2, r, 1, -1)
							record, err := fastx.NewRecord(alphabet2, []byte(chr), head, []byte{}, subseq)
							checkError(err)

							subSeqByBEDFile(outfh, record, config.LineWidth,
								bedFeatureMap,
								onlyFlank, upStream, downStream)
						}

						checkError(faidx.Close())
						continue
					}

					checkError(faidx.Close())
				}

			}

			var record *fastx.Record
			var fastxReader *fastx.Reader
			// Parse all sequences
			fastxReader, err := fastx.NewReader(alphabet, file, idRegexp)
			checkError(err)
			fileAlphabet := alphabet
			checkAlphabet := true

			var seqname string
			var ok bool
			noChrs := len(chrs) == 0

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
				if checkAlphabet {
					fastx.ForcelyOutputFastq = fastxReader.IsFastq
					if fastxReader.IsFastq {
						if !config.LineWidthChanged {
							config.LineWidth = 0
						}
					}
					checkAlphabet = false
				}

				if region != "" {
					if appendRegionCoord && idRegexp == fastx.DefaultIDRegexp {
						restoreDescription(record)
					}
					if noChrs {
						subseqByRegion(outfh, record, config.LineWidth, start, end, appendRegionCoord)
					} else {
						if _, ok = chrsMap[string(record.ID)]; ok {
							subseqByRegion(outfh, record, config.LineWidth, start, end, appendRegionCoord)
						}
					}
				} else if gtfFile != "" {
					seqname = string(record.ID)
					if _, ok = gtfFeaturesMap[seqname]; !ok {
						continue
					}

					subseqByGTFFile(outfh, record, config.LineWidth,
						gtfFeaturesMap, choosedFeatures,
						onlyFlank, upStream, downStream, gtfTag)

				} else if bedFile != "" {
					seqname = string(record.ID)
					if _, ok = bedFeatureMap[seqname]; !ok {
						continue
					}

					subSeqByBEDFile(outfh, record, config.LineWidth,
						bedFeatureMap,
						onlyFlank, upStream, downStream)
				}
			}
			fastxReader.Close()

			config.LineWidth = lineWidth
		}
	},
}

type type2gtfFeatures map[string][]gtf.Feature

func subseqByRegion(outfh *xopen.Writer, record *fastx.Record, lineWidth int, start, end int, appendRegionCoord bool) {
	if s, e, ok := nonemptySubLocation(len(record.Seq.Seq), start, end); ok {
		record.Seq = record.Seq.SubSeq(s, e)
	} else {
		record.Seq = &seq.Seq{Alphabet: record.Seq.Alphabet}
	}
	writeSubseqRegion(outfh, record, lineWidth, start, end, appendRegionCoord)
}

// writeSubseqRegion keeps indexed and streamed region headers consistent.
func writeSubseqRegion(outfh *xopen.Writer, record *fastx.Record, lineWidth, start, end int, appendRegionCoord bool) {
	if appendRegionCoord {
		record.Name = fmt.Appendf(nil, "%s:%d-%d %s", record.ID, start, end, record.Desc)
	}
	record.FormatToWriter(outfh, lineWidth)
}

// annotationSubseq clips absolute annotation coordinates without interpreting zero
// as the sequence end. Length-limited additions also avoid flank-length overflow.
func annotationSubseq(sequence *seq.Seq, start, end int, negative, onlyFlank bool, upStream, downStream int) *seq.Seq {
	if negative {
		upStream, downStream = downStream, upStream
	}
	// Convert to a half-open interval before calculating the flanking region.
	start--
	if onlyFlank {
		if upStream > 0 {
			end = start
			downStream = 0
		} else {
			start = end
		}
	}
	length := len(sequence.Seq)
	start = max(0, min(length, start-upStream))
	end = max(0, min(length, end))
	end += min(downStream, length-end)
	if start >= end {
		return &seq.Seq{Alphabet: sequence.Alphabet}
	}
	subsequence := sequence.SubSeq(start+1, end)
	if negative {
		subsequence.RevComInplace()
	}
	return subsequence
}

func subseqByGTFFile(outfh *xopen.Writer, record *fastx.Record, lineWidth int,
	gtfFeaturesMap map[string]type2gtfFeatures, choosedFeatures []string,
	onlyFlank bool, upStream int, downStream int, gtfTag string) {

	seqname := string(record.ID)

	var strand, tag, outname, flankInfo string
	var subseq *seq.Seq

	featsMap := make(map[string]struct{}, len(choosedFeatures))
	for _, feat := range choosedFeatures {
		featsMap[strings.ToLower(feat)] = struct{}{}
	}

	for featureType := range gtfFeaturesMap[seqname] {
		featureType = strings.ToLower(featureType)
		if len(choosedFeatures) > 0 {
			if _, ok := featsMap[featureType]; !ok {
				continue
			}
		}
		for _, feature := range gtfFeaturesMap[seqname][featureType] {
			subseq = annotationSubseq(record.Seq, feature.Start, feature.End,
				feature.Strand != nil && *feature.Strand == "-", onlyFlank, upStream, downStream)

			if feature.Strand == nil {
				strand = "."
			} else {
				strand = *feature.Strand
			}
			tag = ""
			for _, arrtribute := range feature.Attributes {
				if arrtribute.Tag == gtfTag {
					tag = arrtribute.Value
					break
				}
			}
			if upStream > 0 {
				if onlyFlank {
					flankInfo = fmt.Sprintf("_usf:%d", upStream)
				} else if downStream > 0 {
					flankInfo = fmt.Sprintf("_us:%d_ds:%d", upStream, downStream)
				} else {
					flankInfo = fmt.Sprintf("_us:%d", upStream)
				}
			} else if downStream > 0 {
				if onlyFlank {
					flankInfo = fmt.Sprintf("_dsf:%d", downStream)
				} else if upStream > 0 {
					flankInfo = fmt.Sprintf("_us:%d_ds:%d", upStream, downStream)
				} else {
					flankInfo = fmt.Sprintf("_ds:%d", downStream)
				}
			} else {
				flankInfo = ""
			}
			outname = fmt.Sprintf("%s_%d-%d:%s%s %s", record.ID, feature.Start, feature.End, strand, flankInfo, tag)
			var newRecord *fastx.Record
			var err error
			if len(subseq.Qual) > 0 {
				newRecord, err = fastx.NewRecordWithQualWithoutValidation(record.Seq.Alphabet, []byte(outname), []byte(outname), []byte{}, subseq.Seq, subseq.Qual)
			} else {
				newRecord, err = fastx.NewRecordWithoutValidation(record.Seq.Alphabet, []byte(outname), []byte(outname), []byte{}, subseq.Seq)
			}
			checkError(err)
			newRecord.FormatToWriter(outfh, lineWidth)
		}
	}
}

func subSeqByBEDFile(outfh *xopen.Writer, record *fastx.Record, lineWidth int,
	bedFeatureMap map[string][]BedFeature,
	onlyFlank bool, upStream, downStream int) {
	seqname := string(record.ID)

	var strand, geneID, outname, flankInfo string
	var subseq *seq.Seq
	for _, feature := range bedFeatureMap[seqname] {
		subseq = annotationSubseq(record.Seq, feature.Start, feature.End,
			feature.Strand != nil && *feature.Strand == "-", onlyFlank, upStream, downStream)

		if feature.Strand == nil {
			strand = "."
		} else {
			strand = *feature.Strand
		}
		geneID = ""
		if feature.Name != nil {
			geneID = *feature.Name
		}
		if upStream > 0 {
			if onlyFlank {
				flankInfo = fmt.Sprintf("_usf:%d", upStream)
			} else if downStream > 0 {
				flankInfo = fmt.Sprintf("_us:%d_ds:%d", upStream, downStream)
			} else {
				flankInfo = fmt.Sprintf("_us:%d", upStream)
			}
		} else if downStream > 0 {
			if onlyFlank {
				flankInfo = fmt.Sprintf("_dsf:%d", downStream)
			} else if upStream > 0 {
				flankInfo = fmt.Sprintf("_us:%d_ds:%d", upStream, downStream)
			} else {
				flankInfo = fmt.Sprintf("_ds:%d", downStream)
			}
		} else {
			flankInfo = ""
		}
		outname = fmt.Sprintf("%s_%d-%d:%s%s %s", record.ID, feature.Start, feature.End, strand, flankInfo, geneID)
		var newRecord *fastx.Record
		var err error
		if len(subseq.Qual) > 0 {
			newRecord, err = fastx.NewRecordWithQualWithoutValidation(record.Seq.Alphabet, []byte(outname), []byte(outname), []byte{}, subseq.Seq, subseq.Qual)
		} else {
			newRecord, err = fastx.NewRecordWithoutValidation(record.Seq.Alphabet, []byte(outname), []byte(outname), []byte{}, subseq.Seq)
		}
		checkError(err)
		newRecord.FormatToWriter(outfh, lineWidth)
	}
}

func init() {
	RootCmd.AddCommand(subseqCmd)

	subseqCmd.Flags().StringSliceP("chr", "", []string{}, "select limited sequence with sequence IDs when using --gtf or --bed (multiple value supported, case ignored)")
	subseqCmd.Flags().StringP("region", "r", "", "by region. "+
		"e.g 1:12 for first 12 bases, -12:-1 for last 12 bases,"+
		` 13:-1 for cutting first 12 bases. type "seqkit subseq -h" for more examples`)
	subseqCmd.Flags().BoolP("region-coord", "R", false, "append coordinates to sequence ID for -r/--region")

	subseqCmd.Flags().StringP("gtf", "", "", "by GTF (version 2.2) file")
	subseqCmd.Flags().StringSliceP("feature", "", []string{}, `select limited feature types (multiple value supported, case ignored, only works with GTF)`)
	subseqCmd.Flags().IntP("up-stream", "u", 0, "up stream length")
	subseqCmd.Flags().IntP("down-stream", "d", 0, "down stream length")
	subseqCmd.Flags().BoolP("only-flank", "f", false, "only return up/down stream sequence")
	subseqCmd.Flags().StringP("bed", "", "", "by tab-delimited BED file")
	subseqCmd.Flags().StringP("gtf-tag", "", "gene_id", `output this tag as sequence comment`)

	subseqCmd.Flags().BoolP("update-faidx", "U", false, "update the fasta index file if it exists. Use this if you are not sure whether the fasta file changed")
}
