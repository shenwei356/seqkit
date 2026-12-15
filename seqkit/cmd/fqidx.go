package cmd

import (
	"errors"
	"fmt"
	"os"
	"regexp"
	"runtime"
	"sort"
	"strings"

	"github.com/shenwei356/bio/seq"
	"github.com/shenwei356/bio/seqio/fastx"
	"github.com/shenwei356/bio/seqio/fqi"
	"github.com/spf13/cobra"
)

// fqidxCmd indexes FASTQ reads and retrieves bases with their quality scores.
var fqidxCmd = &cobra.Command{
	GroupID: "basic",
	Use:     "fqidx",
	Short:   "index FASTQ files and extract reads or regions with quality scores",
	Long: `index FASTQ files and extract reads or regions with quality scores

Supply a plain or BGZF-compressed FASTQ file. Random access requires a
file on disk. Recompress ordinary gzip files with bgzip. Without queries,
the command only builds or opens the index.

Index selection:
  1. Use an existing .fqi first, then .fai. Create a compact binary .fqi
     if neither exists. Use -U to rebuild the selected index after changes.
  2. --fai selects a standard six-column .fai, plus .gzi for BGZF.
     -i and -r also use .fai because they need the original IDs in memory.
  3. -f and custom ID parsing select a separate full-header .seqkit.fai,
     even with --fai. Rebuild each index you use after changing the input.

Queries:
  1. IDs may contain colons. A complete ID takes precedence over a final
     :position or :start-end suffix. Duplicate IDs select the first read.
     Use ID:3-3 for base 3 if ID:3 is also a read ID.
  2. Coordinates are 1-based and inclusive, as in faidx. Negative positions
     count from the end. Ranges are clipped to the read. Descending ranges
     reverse-complement the bases and reverse the quality scores.
  3. Missing IDs produce warnings and a nonzero exit status after all
     matching reads have been written. With -r, matching IDs return
     complete reads in input order.

Examples:
  seqkit fqidx reads.fq.gz
  seqkit fqidx reads.fq.gz run:7:42 run:7:42:2-5 run:7:42:-4--1
  seqkit fqidx --fai reads.fq -l regions.txt
`,
	Run: func(cmd *cobra.Command, args []string) {
		config := getConfigs(cmd)
		runtime.GOMAXPROCS(config.Threads)
		regionFile := getFlagString(cmd, "region-file")
		files := getFileListFromArgsAndFile(cmd, args, false, "infile-list", false, regionFile)
		file := files[0]
		if isStdin(file) {
			checkError(fmt.Errorf("stdin not supported for FASTQ input"))
		}

		fullHead := getFlagBool(cmd, "full-head")
		ignoreCase := getFlagBool(cmd, "ignore-case")
		useRegexp := getFlagBool(cmd, "use-regexp")
		immediate := getFlagBool(cmd, "immediate-output")
		update := getFlagBool(cmd, "update-fqidx")
		customID := config.IDRegexp != "" && config.IDRegexp != fastx.DefaultIDRegexp
		fullIndex := fullHead || customID
		standard := getFlagBool(cmd, "fai") || ignoreCase || useRegexp
		index := fastqIndexPath(file, fullIndex, standard)
		create := update || fileNotExists(index)
		checkFastqPaths(file, index, create, config, regionFile, getFlagString(cmd, "infile-list"))
		queries, patterns := readIndexQueries(cmd, files[1:], config.Quiet)

		if !config.Quiet {
			if create {
				log.Infof("create FASTQ index: %s", index)
			} else {
				log.Infof("read FASTQ index: %s", index)
			}
		}
		fq, err := openFastqIndex(file, index, create)
		if err != nil {
			checkError(fmt.Errorf("FASTQ index %s: %w", index, err))
		}
		defer fq.Close()
		if len(queries) == 0 && len(patterns) == 0 {
			return
		}

		// Compact lookups and ordinary .fai queries need no additional ID map.
		var names fqidxNames
		if fullIndex || ignoreCase || useRegexp {
			names = fastqNames(fq.Index, config.IDRegexp, fullHead, ignoreCase && !useRegexp, patterns)
		}
		if useRegexp {
			for id := range names {
				queries = append(queries, indexQuery{ID: id, Region: [2]int{1, -1}})
			}
			// Emit each matching read once in input order.
			sort.Slice(queries, func(i, j int) bool {
				return fq.Index[names[queries[i].ID].key].Start < fq.Index[names[queries[j].ID].key].Start
			})
		}

		out, err := config.openOutput(config.OutFile)
		checkError(err)
		missing := false
		for _, query := range queries {
			head, bases, qual, err := query.fastq(fq, names, config.Alphabet)
			if errors.Is(err, fqi.ErrSeqNotExists) {
				log.Warningf("sequence not found: %s%s", query.ID, query.Suffix)
				missing = true
				continue
			}
			if err != nil {
				closeOutput(out)
				checkError(err)
			}
			// Keep the four FASTQ lines even for an empty clipped interval.
			out.WriteString("@" + head + "\n")
			out.Write(bases)
			out.WriteString("\n+\n")
			out.Write(qual)
			out.WriteByte('\n')
			if immediate {
				checkError(out.Flush())
			}
		}
		closeOutput(out)
		if missing {
			os.Exit(255)
		}
	},
}

func init() {
	RootCmd.AddCommand(fqidxCmd)
	fqidxCmd.SetUsageTemplate(usageTemplate("<fastq-file> [regions...]"))
	flags := fqidxCmd.Flags()
	flags.Bool("fai", false, "create or use the standard FASTQ .fai index")
	flags.BoolP("full-head", "f", false, "print full headers using a separate .seqkit.fai index")
	flags.BoolP("ignore-case", "i", false, "ignore case when matching IDs")
	flags.BoolP("use-regexp", "r", false, "match IDs with regular expressions (no regions)")
	flags.StringP("region-file", "l", "", "file of IDs or regions, one per line (use - for stdin)")
	flags.BoolP("immediate-output", "I", false, "flush output after each record")
	flags.BoolP("update-fqidx", "U", false, "rebuild the selected FASTQ index")
}

// fastqIndexPath keeps full headers separate from the standard ID-only index.
func fastqIndexPath(file string, full, standard bool) string {
	if full {
		return file + ".seqkit.fai"
	}
	if standard {
		return file + ".fai"
	}
	// A dangling or inaccessible preferred index must not trigger fallback.
	if _, err := os.Lstat(file + ".fqi"); os.IsNotExist(err) && !fileNotExists(file+".fai") {
		return file + ".fai"
	}
	return file + ".fqi"
}

// checkFastqPaths protects sidecars and auxiliary inputs before consuming stdin.
// Opening a BGZF text index may also create a missing .gzi.
func checkFastqPaths(file, index string, create bool, config Config, auxiliary ...string) {
	output := []string{config.OutFile}
	if !isStdin(config.OutFile) {
		if info, err := os.Stat(config.OutFile); err == nil && info.IsDir() {
			checkError(fmt.Errorf("output is a directory: %s", config.OutFile))
		}
	}
	checkOutputFiles([]string{file}, output, !config.SkipFileCheck)
	checkOutputFiles([]string{file + ".fqi", file + ".fai", file + ".seqkit.fai", file + ".gzi"}, output, true)
	paths := []string{index}
	if strings.HasSuffix(index, ".fai") {
		paths = append(paths, file+".gzi")
	}
	for _, path := range paths {
		info, err := os.Stat(path)
		if os.IsNotExist(err) {
			continue
		}
		checkError(err)
		if !info.Mode().IsRegular() {
			checkError(fmt.Errorf("FASTQ index must be a regular file: %s", path))
		}
	}
	if create {
		checkOutputFiles([]string{file}, paths, !config.SkipFileCheck)
		output = append(output, paths...)
	}
	for _, path := range auxiliary {
		if path != "" {
			checkOutputFiles([]string{path}, output, true)
		}
	}
}

// openFastqIndex uses the library's staged writes to preserve an old index on failure.
func openFastqIndex(file, index string, create bool) (*fqi.Fqidx, error) {
	if !create {
		return fqi.NewWithCustomExt(file, index)
	}
	if index == file+".fqi" {
		if err := fqi.CreateCompact(file, index); err != nil {
			return nil, err
		}
		return fqi.NewWithCustomExt(file, index)
	}
	build := fqi.Create
	if index == file+".seqkit.fai" {
		build = fqi.CreateWithFullHead
	}
	idx, err := build(file, index)
	if err != nil {
		return nil, err
	}
	return fqi.NewWithIndex(file, idx)
}

// fqidxName separates the stored index key from the requested output header.
type fqidxName struct {
	key  string // Exact key in the text index.
	head string // Original case, with the description only for -f.
}

// fqidxNames maps selected or case-folded IDs to their first physical record.
type fqidxNames map[string]fqidxName

// fastqNames filters regular expressions before folding IDs or resolving duplicates.
func fastqNames(idx fqi.Index, idRegexp string, fullHead, fold bool, patterns []*regexp.Regexp) fqidxNames {
	var idRe *regexp.Regexp
	if idRegexp != "" && idRegexp != fastx.DefaultIDRegexp {
		idRe = regexp.MustCompile(idRegexp) // Validated by getConfigs.
	}
	names := make(fqidxNames)
	for key, record := range idx {
		id := key
		if idRe != nil {
			id = string(fastx.ParseHeadID(idRe, []byte(key)))
		} else if fullHead {
			// Use the same first word as the compact and standard indexes.
			id = strings.TrimLeft(key, " \t\v\f\r")
			if i := strings.IndexAny(id, " \t\v\f\r"); i >= 0 {
				id = id[:i]
			}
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
		if previous, ok := names[id]; !ok || record.Start < idx[previous.key].Start {
			names[id] = fqidxName{key, head}
		}
	}
	return names
}

// lookup bypasses the map for ordinary queries, including all compact lookups.
func (names fqidxNames) lookup(id string) fqidxName {
	if names == nil {
		return fqidxName{id, id}
	}
	return names[id]
}

// fastq tries the literal ID before treating a numeric suffix as coordinates.
func (q indexQuery) fastq(fq *fqi.Fqidx, names fqidxNames, alphabet *seq.Alphabet) (string, []byte, []byte, error) {
	literal := names.lookup(q.ID + q.Suffix)
	bases, qual, err := fq.Seq(literal.key)
	if !errors.Is(err, fqi.ErrSeqNotExists) {
		return literal.head, bases, qual, err
	}
	if q.Suffix == "" {
		// Only a final :position can still be a query rather than an ID.
		id, begin, end, parseErr := parseRegion(q.ID)
		// An overflowing numeric ID component cannot denote a position.
		if parseErr != nil || id == q.ID {
			return "", nil, nil, err
		}
		q = indexQuery{ID: id, Region: [2]int{begin, end}, Suffix: q.ID[len(id):]}
	}
	name := names.lookup(q.ID)
	start, end, reverse := q.bounds()
	if start < 0 && fq.IsCompact() {
		// Compact lookup already reads the whole record. Its length is needed
		// to clip a negative start that extends past the first base.
		bases, qual, err = fq.Seq(name.key)
		if err == nil {
			if start < -len(bases) {
				start = 1
			}
			s := (&seq.Seq{Seq: bases, Qual: qual}).SubSeqInplace(start, end)
			bases, qual = s.Seq, s.Qual
		}
	} else {
		if start < 0 && start < -fq.Index[name.key].Length {
			start = 1
		}
		bases, qual, err = fq.SubSeq(name.key, start, end)
	}
	if err != nil {
		return "", nil, nil, err
	}
	if reverse {
		s := seq.Seq{Alphabet: indexAlphabet(alphabet, bases), Seq: bases, Qual: qual}
		s.RevComInplace()
	}
	return q.header(name.head, start, reverse), bases, qual, nil
}
