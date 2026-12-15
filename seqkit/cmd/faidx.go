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
	"os"
	"regexp"
	"runtime"
	"strconv"
	"strings"

	"github.com/shenwei356/bio/seq"
	"github.com/shenwei356/bio/seqio/fai"
	"github.com/shenwei356/bio/seqio/fastx"
	"github.com/spf13/cobra"
)

// faidxCmd represents the faidx command
var faidxCmd = &cobra.Command{
	GroupID: "basic",

	Use:   "faidx",
	Short: "create the FASTA index file and extract subsequences",
	Long: fmt.Sprintf(`create the FASTA index file and extract subsequences

This command is similar with "samtools faidx" but has some extra features:

  1. output full header line with the flag -f
  2. support regular expression as sequence ID with the flag -r
  3. if you have large number of IDs, you can use:
        seqkit faidx seqs.fasta -l IDs.txt

Attention:
  1. The flag -U/--update-faidx is recommended to ensure the .fai file matches the FASTA file.
  2. Missing IDs in ordinary queries are warned about; valid queries are still
     written, and the command finishes with a nonzero exit status.
  3. Out-of-range regions are clipped to sequence boundaries on either strand.
  4. Only uncompressed FASTA files are supported.
  5. If multiple records share an ID, the first record is used. For ordinary
     queries, -i also treats IDs differing only in case as the same ID.

The definition of region is 1-based and with some custom design.

Examples:
%s

`, regionExample),
	Run: func(cmd *cobra.Command, args []string) {
		config := getConfigs(cmd)
		runtime.GOMAXPROCS(config.Threads)
		fai.MapWholeFile = false
		quiet := config.Quiet

		// Validate before opening output or replacing an index, including full-head mode.
		idRe, err := regexp.Compile(config.IDRegexp)
		if err != nil {
			checkError(fmt.Errorf("fail to compile ID regexp %q: %w", config.IDRegexp, err))
		}
		if idRe.NumSubexp() == 0 {
			checkError(fmt.Errorf("regular expression must contain a capturing group for the ID; default: %s", fastx.DefaultIDRegexp))
		}

		fullHead := getFlagBool(cmd, "full-head")
		ignoreCase := getFlagBool(cmd, "ignore-case")
		useRegexp := getFlagBool(cmd, "use-regexp")
		regionFile := getFlagString(cmd, "region-file")

		immediateOutput := getFlagBool(cmd, "immediate-output")

		updateFaidx := getFlagBool(cmd, "update-faidx")

		files := getFileListFromArgsAndFile(cmd, args, false, "infile-list", false, getFlagString(cmd, "region-file"))

		file := files[0]
		checkOutputFiles([]string{file}, []string{config.OutFile}, !config.SkipFileCheck)

		if file == "-" {
			checkError(fmt.Errorf("stdin not supported"))
		}

		// Reject every supported compression suffix before opening output or updating indexes.
		if !isPlainFile(file) {
			checkError(fmt.Errorf("compressed file not supported; use an uncompressed FASTA file"))
		}

		// create and read .fai
		var idx fai.Index
		var fileFai string
		var idRegexp string
		if fullHead {
			fileFai = file + ".seqkit.fai"
			idRegexp = "^(.+)$"
		} else {
			fileFai = file + ".fai"
			idRegexp = config.IDRegexp
		}

		// Protect the index before opening an output that could truncate it.
		checkError(checkFASTAIndexFile(fileFai))
		checkOutputFiles([]string{fileFai}, []string{config.OutFile}, true)
		if updateFaidx || fileNotExists(fileFai) {
			checkOutputFiles([]string{file}, []string{fileFai}, !config.SkipFileCheck)
			for _, input := range []string{regionFile, getFlagString(cmd, "infile-list")} {
				if input != "" {
					checkOutputFiles([]string{input}, []string{fileFai}, true)
				}
			}
		}

		if regionFile != "" {
			checkOutputFiles([]string{regionFile}, []string{config.OutFile}, true)
		}
		faidxQueries, queriesRe := readIndexQueries(cmd, files[1:], quiet)

		outfh, err := config.openOutput(config.OutFile)
		checkError(err)
		defer closeOutput(outfh)

		if !quiet {
			log.Infof("create or read FASTA index ...")
		}

		if FileExists(fileFai) && updateFaidx {
			checkError(removeFASTAIndex(fileFai))
			if !quiet {
				log.Infof("delete the old FASTA index file: %s", fileFai)
			}
		}

		if fileNotExists(fileFai) {
			if !quiet {
				log.Infof("create FASTA index for %s", file)
			}
			idx, err = fai.CreateWithIDRegexp(file, fileFai, idRegexp)
			checkError(err)
		} else {
			if !quiet {
				log.Infof("read FASTA index from %s", fileFai)
			}
			idx, err = fai.Read(fileFai)
			checkError(err)

			if len(idx) == 0 {
				log.Warningf("0 records loaded from %s, please check if it matches the FASTA file, or switch on the flag -U/--update-faidx", fileFai)
			} else if !quiet {
				log.Infof("  %d records loaded from %s", len(idx), fileFai)
			}
		}

		if len(faidxQueries) == 0 && len(queriesRe) == 0 {
			return
		}

		var faidx *fai.Faidx
		faidx, err = fai.NewWithIndex(file, idx)
		checkError(err)
		defer faidx.Close()

		// save id and header in a map(id:head)
		id2head := make(map[string]string)
		var id string
		for head := range idx {
			if fullHead {
				id = string(fastx.ParseHeadID(idRe, []byte(head)))
			} else {
				id = head
			}
			// Regex matching must retain case-distinct IDs and the original text.
			if ignoreCase && !useRegexp {
				id = strings.ToLower(id)
			}
			// Match ID-only index creation by retaining the first physical record.
			if previous, exists := id2head[id]; exists && idx[previous].Start < idx[head].Start {
				continue
			}
			id2head[id] = head
		}

		// Resolve parsed queries only after the index is available. Missing IDs
		// still allow valid queries to be written before the final failure status.
		missing := false
		if !useRegexp {
			matched := faidxQueries[:0]
			for _, query := range faidxQueries {
				if _, ok := id2head[query.ID]; !ok {
					missing = true
					log.Warningf("sequence not found: %s", query.ID)
					continue
				}
				matched = append(matched, query)
			}
			faidxQueries = matched
		} else {
			for id = range id2head {
				for _, re := range queriesRe {
					if re.MatchString(id) {
						faidxQueries = append(faidxQueries, indexQuery{ID: id, Region: [2]int{1, -1}})
						break
					}
				}
			}
		}

		var head string
		var subseq []byte
		var text []byte
		var buffer *bytes.Buffer
		var _s *seq.Seq
		for _, faidxQ := range faidxQueries {
			head = id2head[faidxQ.ID]
			start, end, reverse := faidxQ.bounds()
			if start < -idx[head].Length {
				start = 1
			}
			subseq, err = faidx.SubSeq(head, start, end)
			checkError(err)
			if reverse {
				alphabet := indexAlphabet(config.Alphabet, subseq)
				_s, err = seq.NewSeqWithoutValidation(alphabet, subseq)
				if err != nil {
					checkError(fmt.Errorf("failed to reverse complement region: %s:%d-%d", head, faidxQ.Region[0], faidxQ.Region[1]))
				}
				subseq = _s.RevComInplace().Seq
			}

			outfh.WriteString(">" + faidxQ.header(head, start, reverse) + "\n")
			text, buffer = wrapByteSlice(subseq, config.LineWidth, buffer)
			outfh.Write(text)

			if immediateOutput {
				outfh.Flush()
			}

			outfh.WriteString("\n")
		}
		if missing {
			closeOutput(outfh)
			os.Exit(255)
		}
	},
}

// indexQuery represents a literal ID or a 1-based inclusive region.
type indexQuery struct {
	ID     string // Lookup key, folded for ordinary case-insensitive queries.
	Region [2]int // Original endpoints, before clipping or strand conversion.
	Suffix string // Original coordinate suffix, including the colon.
}

// readIndexQueries validates file and command-line queries before any writes.
func readIndexQueries(cmd *cobra.Command, args []string, quiet bool) ([]indexQuery, []*regexp.Regexp) {
	file := getFlagString(cmd, "region-file")
	useRegexp := getFlagBool(cmd, "use-regexp")
	ignoreCase := getFlagBool(cmd, "ignore-case")
	fastq := cmd.Name() == "fqidx"
	var queries []indexQuery
	var patterns []*regexp.Regexp
	add := func(query string) {
		if useRegexp {
			pattern := query
			if ignoreCase {
				pattern = "(?i)" + pattern
			}
			re, err := regexp.Compile(pattern)
			if err != nil {
				checkError(fmt.Errorf("invalid regular expression: %s", query))
			}
			patterns = append(patterns, re)
			return
		}
		if ignoreCase {
			query = strings.ToLower(query)
		}
		// A numeric FASTQ ID component need not fit in an int. Defer single
		// positions until lookup fails, but validate explicit ranges now.
		if fastq && !strings.Contains(query[strings.LastIndexByte(query, ':')+1:], "-") {
			queries = append(queries, indexQuery{ID: query, Region: [2]int{1, -1}})
			return
		}
		id, begin, end, err := parseRegion(query)
		checkError(err)
		queries = append(queries, indexQuery{ID: id, Region: [2]int{begin, end}, Suffix: query[len(id):]})
	}
	if file != "" {
		for line, err := range readTextLines(file) {
			checkError(err)
			if line != "" {
				add(line)
			}
		}
		if !quiet {
			if n := len(queries) + len(patterns); n == 0 {
				log.Warningf("%d patterns loaded from file", n)
			} else {
				log.Infof("%d patterns loaded from file", n)
			}
		}
	}
	for _, arg := range args {
		add(arg)
	}
	return queries, patterns
}

// bounds determines orientation before clipping either endpoint.
func (q indexQuery) bounds() (start, end int, reverse bool) {
	start, end = q.Region[0], q.Region[1]
	if start > end && !(start > 0 && end < 0) {
		return end, start, true
	}
	return start, end, false
}

// header preserves open and mixed ranges and expands single-base coordinates.
func (q indexQuery) header(name string, start int, reverse bool) string {
	if !reverse && start > 0 && q.Region[1] < 0 {
		return name + q.Suffix
	}
	return fmt.Sprintf("%s:%d-%d", name, q.Region[0], q.Region[1])
}

// indexAlphabet uses RNA complements when the requested span contains uracil.
func indexAlphabet(alphabet *seq.Alphabet, bases []byte) *seq.Alphabet {
	if alphabet != nil {
		return alphabet
	}
	if bytes.ContainsAny(bases, "uU") {
		return seq.RNAredundant
	}
	return seq.DNAredundant
}

func init() {
	RootCmd.AddCommand(faidxCmd)

	faidxCmd.Flags().BoolP("use-regexp", "r", false, "IDs are regular expression. But subseq region is not supported here.")
	faidxCmd.Flags().BoolP("ignore-case", "i", false, "ignore case")
	faidxCmd.Flags().BoolP("full-head", "f", false, "print full header line instead of just ID. New fasta index file ending with .seqkit.fai will be created")
	faidxCmd.Flags().StringP("region-file", "l", "", "file containing a list of regions")

	faidxCmd.Flags().BoolP("immediate-output", "I", false, "print output immediately, do not use write buffer")
	faidxCmd.Flags().BoolP("update-faidx", "U", false, "update the fasta index file if it exists. Use this if you are not sure whether the fasta file changed")

	faidxCmd.SetUsageTemplate(`Usage:{{if .Runnable}}
  {{if .HasAvailableFlags}}{{appendIfNotPresent .UseLine "[flags]"}}{{else}}{{.UseLine}}{{end}}{{end}}{{if .HasAvailableSubCommands}}
  {{ .CommandPath}} [command]{{end}} <fasta-file> [regions...]{{if gt .Aliases 0}}

Aliases:
  {{.NameAndAliases}}
{{end}}{{if .HasExample}}

Examples:
{{ .Example }}{{end}}{{ if .HasAvailableSubCommands}}
Available Commands:{{range .Commands}}{{if .IsAvailableCommand}}
  {{rpad .Name .NamePadding }} {{.Short}}{{end}}{{end}}{{end}}{{ if .HasAvailableLocalFlags}}

Flags:
{{.LocalFlags.FlagUsagesWrapped 110 | trimTrailingWhitespaces}}{{end}}{{if .HasAvailableInheritedFlags}}

Global Flags:
{{.InheritedFlags.FlagUsagesWrapped 110 | trimTrailingWhitespaces}}{{end}}{{if .HasHelpSubCommands}}

Additional help topics:{{range .Commands}}{{if .IsHelpCommand}}
  {{rpad .CommandPath .CommandPathPadding}} {{.Short}}{{end}}{{end}}{{end}}{{ if .HasAvailableSubCommands }}

Use "{{.CommandPath}} [command] --help" for more information about a command.{{end}}
`)

}

var reRegionFull = regexp.MustCompile(`^(.+?):(\-?\d+)\-(\-?\d+)$`)
var reRegionOneBase = regexp.MustCompile(`^(.+?):(\d+)$`)
var reRegionOnlyBegin = regexp.MustCompile(`^(.+?):(\-?\d+)\-$`)
var reRegionOnlyEnd = regexp.MustCompile(`^(.+?):\-(\-?\d+)$`)

func parseRegion(region string) (id string, begin int, end int, err error) {
	if !strings.Contains(region, ":") {
		return region, 1, -1, nil
	}
	var found []string
	if reRegionFull.MatchString(region) {
		found = reRegionFull.FindStringSubmatch(region)
		id = found[1]
		begin, err = strconv.Atoi(found[2])
		if err != nil {
			return id, 0, 0, fmt.Errorf("invalid region start coordinate %q: %w", found[2], err)
		}
		end, err = strconv.Atoi(found[3])
		if err != nil {
			return id, 0, 0, fmt.Errorf("invalid region end coordinate %q: %w", found[3], err)
		}
	} else if reRegionOneBase.MatchString(region) {
		found = reRegionOneBase.FindStringSubmatch(region)
		id = found[1]
		begin, err = strconv.Atoi(found[2])
		if err != nil {
			return id, 0, 0, fmt.Errorf("invalid region coordinate %q: %w", found[2], err)
		}
		end = begin
	} else if reRegionOnlyBegin.MatchString(region) {
		found = reRegionOnlyBegin.FindStringSubmatch(region)
		id = found[1]
		begin, err = strconv.Atoi(found[2])
		if err != nil {
			return id, 0, 0, fmt.Errorf("invalid region start coordinate %q: %w", found[2], err)
		}
		end = -1
	} else if reRegionOnlyEnd.MatchString(region) {
		found = reRegionOnlyEnd.FindStringSubmatch(region)
		id = found[1]
		begin = 1
		end, err = strconv.Atoi(found[2])
		if err != nil {
			return id, 0, 0, fmt.Errorf("invalid region end coordinate %q: %w", found[2], err)
		}
	} else {
		id = region
		begin, end = 1, -1
	}
	return id, begin, end, nil
}
