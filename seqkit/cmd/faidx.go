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
	"errors"
	"fmt"
	"io"
	"math"
	"os"
	"regexp"
	"runtime"
	"sort"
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
	Short: "index FASTA/Q files and extract sequences or regions",
	Long: fmt.Sprintf(`index FASTA/Q files and extract sequences or regions

Supply one plain or BGZF-compressed file on disk. The first record determines
the input and output format.
Without queries, the command builds or opens the selected index.

%s

Index selection:
  1. FASTA defaults to .fai. FASTQ defaults to .fai.bin, even if .fai exists.
     Use --fai or --compact for the same selection on creation and lookup.
  2. Text indexes have five columns for FASTA and six for FASTQ. BGZF also
     uses .gzi. These indexes support direct reads of short intervals.
     -i and -r automatically select .fai because they need the original IDs.
     -f and custom FASTQ IDs use .seqkit.fai instead.
  3. Compact indexes store byte or BGZF virtual offsets without a .gzi.
     Use literal, case-sensitive IDs and default ID parsing. Each matching
     record is read in full and must be smaller than 4 GiB when decoded.
  4. After editing or recompressing the input, use -U with the same flags.
     A change in input size invalidates .fai.bin. If only the modification
     time differs, faidx warns and continues.

Queries:
  1. Use -l for a file of IDs or regions. Use -r for regular expressions.
     Missing literal IDs produce warnings and a nonzero status after all
     matches have been written.
  2. For each query, .fai.bin returns all matching records in input order.
     Text indexes keep the first record per key and report skipped duplicates
     when built. Use --fai to return only the first FASTQ match.
  3. Coordinates are 1-based, inclusive and clipped at sequence boundaries.
     Descending ranges reverse-complement bases and reverse FASTQ qualities.
  4. FASTQ IDs may contain colons. An exact ID takes precedence over a
     numeric suffix. Use ID:3-3 for base 3 if ID:3 is also a read ID.
  5. FASTA records may be empty. FASTQ reads must be nonempty. Multiline
     FASTQ requires matching sequence and quality line widths within each
     read. The last line may be shorter.

Examples:
  seqkit faidx genome.fa.gz chr1:100001-100100
  seqkit faidx --compact contigs.fa -l ids.txt
  seqkit faidx reads.fq.gz run:7:42 run:7:42:5-3
  seqkit faidx --fai reads.fq.gz -l regions.txt

%s
`, bgzfConversionHelp, regionExample),
	Run: func(cmd *cobra.Command, args []string) {
		config := getConfigs(cmd)
		runtime.GOMAXPROCS(config.Threads)
		regionFile := getFlagString(cmd, "region-file")
		files := getFileListFromArgsAndFile(cmd, args, false, "infile-list", false, regionFile)
		file := files[0]
		if isStdin(file) {
			checkError(fmt.Errorf("stdin not supported"))
		}
		idRe, err := regexp.Compile(config.IDRegexp)
		checkError(err)
		if idRe.NumSubexp() == 0 {
			checkError(fmt.Errorf("regular expression must contain a capturing group for the ID; default: %s", fastx.DefaultIDRegexp))
		}
		fullHead := getFlagBool(cmd, "full-head")
		ignoreCase := getFlagBool(cmd, "ignore-case")
		useRegexp := getFlagBool(cmd, "use-regexp")
		immediate := getFlagBool(cmd, "immediate-output")
		compact := getFlagBool(cmd, "compact")
		standard := getFlagBool(cmd, "fai")
		update := getFlagBool(cmd, "update-faidx")
		custom := config.IDRegexp != fastx.DefaultIDRegexp
		if compact && (standard || fullHead || custom || useRegexp || ignoreCase) {
			checkError(fmt.Errorf("--compact requires literal, case-sensitive IDs and default ID parsing; omit --compact for --fai, -f, -i, -r or custom IDs"))
		}
		format, err := fai.DetectFormat(file)
		if err != nil {
			// Probe only on failure so valid inputs need no extra file open.
			if bgzf, gzip, probeErr := fai.ProbeCompression(file); probeErr == nil && gzip && !bgzf {
				err = ordinaryGzipError(file)
			}
			checkError(err)
		}
		fastq := format == fai.FASTQ
		fullIndex := fullHead || fastq && custom
		// The input format selects the default, independently of existing sidecars.
		index := file + ".fai"
		pattern := config.IDRegexp
		if fullIndex {
			index = file + ".seqkit.fai"
			pattern = `^(.+)$`
		} else if compact || fastq && !standard && !ignoreCase && !useRegexp {
			index = file + fai.CompactExt
		}
		checkIndexPaths(file, index, config, regionFile, getFlagString(cmd, "infile-list"))
		queries, patterns, ambiguous := readIndexQueries(cmd, files[1:], config.Quiet, fastq)
		build := update || fileNotExists(index)
		if build && len(ambiguous) > 0 {
			checkError(validateFastqIDs(file, idRe, ignoreCase, ambiguous))
		}
		if !config.Quiet {
			if build {
				log.Infof("create %s index: %s", format, index)
			} else {
				log.Infof("read %s index: %s", format, index)
			}
		}
		reader, err := fai.Open(file, fai.Options{Format: format, IndexFile: index, Rebuild: update, IDRegexp: pattern, NoMmap: !fastq})
		checkError(err)
		defer closeOutput(reader)
		var names indexNames
		if len(queries)+len(patterns) > 0 && (fullIndex || ignoreCase || useRegexp) {
			names = selectIndexNames(reader, idRe, fullHead, fullIndex && (!fastq || custom), ignoreCase && !useRegexp, patterns)
		}
		if useRegexp {
			for id := range names {
				queries = append(queries, indexQuery{ID: id, Region: [2]int{1, -1}})
			}
			sort.Slice(queries, func(i, j int) bool { return names[queries[i].ID].start < names[queries[j].ID].start })
		}
		// For an existing index, check ambiguous IDs by lookup before opening
		// the output. A rebuild already resolved them against the input.
		for id, invalid := range ambiguous {
			name, ok := names.lookup(id)
			if !ok {
				checkError(invalid)
			}
			_, err := reader.SubSeq(name.key, 1, 1)
			if errors.Is(err, fai.ErrSeqNotExists) {
				checkError(invalid)
			}
			checkError(err)
		}
		out, err := config.openOutput(config.OutFile)
		checkError(err)
		missing := false
		// Text indexes can stream forward queries directly, including named regions.
		width := config.LineWidth
		if fastq {
			width = 0
		}
		stream := func(key, head string, start, end int) error {
			if err := reader.WriteSubSeqAs(out.Writer, key, head, start, end, width); err != nil {
				return err
			}
			if immediate {
				return out.Flush()
			}
			return nil
		}
		// Emit each match immediately so repeated IDs never require a result list.
		emit := func(head string, m fai.Match) error {
			bases, qual := m.Seq, m.Qual
			if fastq {
				// Retain all four lines even for an empty clipped interval.
				out.WriteString("@" + head + "\n")
				out.Write(bases)
				out.WriteString("\n+\n")
				out.Write(qual)
			} else {
				out.WriteString(">" + head + "\n")
				if err := fastx.WriteWrapped(out, bases, config.LineWidth); err != nil {
					return err
				}
			}
			out.WriteByte('\n')
			if immediate {
				return out.Flush()
			}
			return nil
		}
		for _, query := range queries {
			err := query.fetch(reader, names, config.Alphabet, stream, emit)
			if errors.Is(err, fai.ErrSeqNotExists) {
				log.Warningf("sequence not found: %s%s", query.ID, query.Suffix)
				missing = true
				continue
			}
			if err != nil {
				closeOutput(out)
				checkError(err)
			}
		}
		closeOutput(out)
		if missing {
			os.Exit(255)
		}
	},
}

// checkIndexPaths protects the input, sidecars and query lists before any writes.
func checkIndexPaths(file, index string, config Config, auxiliary ...string) {
	checkIndexOutput(config.OutFile)
	checkOutputFiles([]string{file}, []string{config.OutFile}, !config.SkipFileCheck)
	checkOutputFiles(indexSidecars(file), []string{config.OutFile}, true)
	paths := []string{index}
	if !strings.HasSuffix(index, fai.CompactExt) {
		bgzf, _, err := fai.ProbeCompression(file)
		checkError(err)
		if bgzf {
			paths = append(paths, file+".gzi")
		}
	}
	for _, path := range paths {
		checkError(checkFASTAIndexFile(path))
	}
	checkOutputFiles([]string{file}, paths, true)
	for _, input := range auxiliary {
		if input != "" {
			checkOutputFiles([]string{input}, append(paths, config.OutFile), true)
		}
	}
}

// indexName separates the stored index key from the requested output header.
type indexName struct {
	start int64  // Physical input order for matches.
	key   string // Exact key in the text index.
	head  string // Original case, with the description only for -f.
}

// indexNames maps selected or case-folded IDs to their first physical record.
type indexNames map[string]indexName

// selectIndexNames filters regular expressions before folding IDs or resolving duplicates.
func selectIndexNames(idx *fai.Faidx, idRe *regexp.Regexp, fullHead, parseID, fold bool, patterns []*regexp.Regexp) indexNames {
	names := make(indexNames)
	for key, record := range idx.Entries() {
		id := key
		if parseID {
			id = string(fastx.ParseHeadID(idRe, []byte(key)))
		} else if fullHead {
			id = firstIndexWord(key)
		}
		if len(patterns) > 0 {
			match := false
			for _, re := range patterns {
				if re.MatchString(id) {
					match = true
					break
				}
			}
			if !match {
				continue
			}
		}
		head := id
		if fullHead {
			head = key
		}
		if fold {
			id = strings.ToLower(id)
		}
		if previous, ok := names[id]; !ok || record.Start < previous.start {
			names[id] = indexName{record.Start, key, head}
		}
	}
	return names
}

// lookup bypasses the map for ordinary queries, including all compact lookups.
func (names indexNames) lookup(id string) (indexName, bool) {
	if names == nil {
		return indexName{key: id, head: id}, true
	}
	name, found := names[id]
	return name, found
}

// fetch handles literal FASTQ IDs before interpreting numeric suffixes.
// FASTA retains its historical coordinate-first interpretation.
func (q indexQuery) fetch(idx *fai.Faidx, names indexNames, alphabet *seq.Alphabet,
	stream func(string, string, int, int) error, emit func(string, fai.Match) error) error {
	if idx.IsFastq() {
		if literal, found := names.lookup(q.ID + q.Suffix); found {
			if !idx.IsCompact() {
				if err := stream(literal.key, literal.head, 1, -1); err != fai.ErrSeqNotExists {
					return err
				}
			} else {
				matched := false
				for m, err := range idx.Matches(literal.key, 1, -1) {
					if err != nil {
						return err
					}
					if err = emit(literal.head, m); err != nil {
						return err
					}
					matched = true
				}
				if matched {
					return nil
				}
			}
		}
		if q.Suffix == "" {
			id, begin, end, parseErr := parseRegion(q.ID)
			if parseErr != nil || id == q.ID {
				return fai.ErrSeqNotExists
			}
			q = indexQuery{ID: id, Region: [2]int{begin, end}, Suffix: q.ID[len(id):]}
		}
	}
	name, found := names.lookup(q.ID)
	if !found {
		return fai.ErrSeqNotExists
	}
	start, end, reverse := q.bounds()
	// Each compact match can have a different length. Clip negative starts
	// after lookup while keeping direct interval reads for text indexes.
	left, right := start, end
	if start < 0 {
		if idx.IsCompact() {
			left, right = 1, -1
		} else if r, ok := idx.Entry(name.key); ok && start < -r.Length {
			left, start = 1, 1
		}
	}
	if !idx.IsCompact() && !reverse {
		return stream(name.key, q.header(name.head, start, false), left, right)
	}
	matched := false
	for m, err := range idx.Matches(name.key, left, right) {
		if err != nil {
			return err
		}
		first := start
		if start < 0 && idx.IsCompact() {
			if first < -len(m.Seq) {
				first = 1
			}
			if l, r, ok := nonemptySubLocation(len(m.Seq), first, end); ok {
				m.Seq = m.Seq[l-1 : r]
				if m.Qual != nil {
					m.Qual = m.Qual[l-1 : r]
				}
			} else {
				m.Seq, m.Qual = nil, nil
			}
		}
		if reverse {
			s := seq.Seq{Alphabet: indexAlphabet(alphabet, m.Seq), Seq: m.Seq, Qual: m.Qual}
			s.RevComInplace()
		}
		if err = emit(q.header(name.head, first, reverse), m); err != nil {
			return err
		}
		matched = true
	}
	if !matched {
		return fai.ErrSeqNotExists
	}
	return nil
}

// indexQuery represents a literal ID or a 1-based inclusive region.
type indexQuery struct {
	ID     string // Lookup key, folded for ordinary case-insensitive queries.
	Region [2]int // Original endpoints, before clipping or strand conversion.
	Suffix string // Original coordinate suffix, including the colon.
}

// readIndexQueries validates file and command-line queries before any writes.
func readIndexQueries(cmd *cobra.Command, args []string, quiet, fastq bool) ([]indexQuery, []*regexp.Regexp, map[string]error) {
	file := getFlagString(cmd, "region-file")
	useRegexp := getFlagBool(cmd, "use-regexp")
	ignoreCase := getFlagBool(cmd, "ignore-case")
	maxCoordinateDigits := len(strconv.Itoa(math.MaxInt))

	var ambiguous map[string]error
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
		if fastq {
			colon := strings.LastIndexByte(query, ':')
			suffix := query[colon+1:]
			// Defer ordinary IDs and short single positions. A position
			// with enough digits to overflow needs preflight validation.
			if colon < 0 || len(suffix) < maxCoordinateDigits && !strings.Contains(suffix, "-") {
				queries = append(queries, indexQuery{ID: query, Region: [2]int{1, -1}})
				return
			}
		}
		id, begin, end, err := parseRegion(query)
		if fastq && err != nil {
			// An overflowing coordinate can still be part of a literal FASTQ ID.
			if ambiguous == nil {
				ambiguous = make(map[string]error)
			}
			ambiguous[query] = err
			queries = append(queries, indexQuery{ID: query, Region: [2]int{1, -1}})
			return
		}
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
	return queries, patterns, ambiguous
}

// firstIndexWord matches the default FASTQ key used by both index formats.
func firstIndexWord(head string) string {
	id := strings.TrimLeft(head, " \t\v\f\r")
	if i := strings.IndexAny(id, " \t\v\f\r"); i >= 0 {
		id = id[:i]
	}
	return id
}

// validateFastqIDs checks only overflowing coordinates, in one pass before -U or
// -o can replace files. Ordinary queries require no additional input scan.
func validateFastqIDs(file string, idRe *regexp.Regexp, fold bool, pending map[string]error) error {
	custom := idRe.String() != fastx.DefaultIDRegexp
	reader, err := fastx.NewReader(seq.Unlimit, file, fastx.DefaultIDRegexp)
	if err != nil {
		return err
	}
	defer reader.Close()
	for len(pending) > 0 {
		record, err := reader.Read()
		if err == io.EOF {
			for _, invalid := range pending {
				return invalid
			}
		}
		if err != nil {
			return err
		}
		id := firstIndexWord(string(record.Name))
		if custom {
			head := bytes.ReplaceAll(record.Name, []byte{'\t'}, []byte{' '})
			id = string(fastx.ParseHeadID(idRe, head))
		}
		if fold {
			id = strings.ToLower(id)
		}
		delete(pending, id)
	}
	return nil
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
	faidxCmd.SetUsageTemplate(usageTemplate("<fasta/q-file> [regions...]"))
	flags := faidxCmd.Flags()
	flags.Bool("fai", false, "use a text .fai (default for FASTA)")
	flags.Bool("compact", false, "use .fai.bin for literal IDs (default for FASTQ, reads whole records)")
	flags.BoolP("full-head", "f", false, "print full headers using a separate .seqkit.fai index")
	flags.BoolP("ignore-case", "i", false, "ignore case when matching IDs")
	flags.BoolP("use-regexp", "r", false, "match IDs using regular expressions (text index only, no regions)")
	flags.StringP("region-file", "l", "", "file of IDs or regions, one per line (use - for stdin)")
	flags.BoolP("immediate-output", "I", false, "flush output after each record")
	flags.BoolP("update-faidx", "U", false, "rebuild the selected index after editing or recompressing the input")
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
