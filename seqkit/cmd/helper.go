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
	"bufio"
	"fmt"
	"io"
	"math"
	"math/big"
	"os"
	"path/filepath"
	"regexp"
	"sort"
	"strconv"
	"strings"

	"github.com/cznic/sortutil"
	"github.com/shenwei356/bio/seq"
	"github.com/shenwei356/bio/seqio/fai"
	"github.com/shenwei356/bio/seqio/fastx"
	"github.com/shenwei356/xopen"
	"github.com/spf13/cobra"
)

func checkError(err error) {
	if err != nil {
		log.Error(err)
		os.Exit(-1)
	}
}

func getFileList(args []string, checkFile bool) []string {
	files := make([]string, 0, 1000)
	if len(args) == 0 {
		files = append(files, "-")
	} else {
		for _, file := range args {
			if isStdin(file) {
				continue
			}
			if !checkFile {
				continue
			}
			if _, err := os.Stat(file); os.IsNotExist(err) {
				checkError(err)
			}
		}
		files = args
	}
	return files
}

func getFileListFromFile(file string, checkFile bool) ([]string, error) {
	var fh *os.File
	var err error
	if file == "-" {
		fh = os.Stdin
	} else {
		fh, err = os.Open(file)
		if err != nil {
			return nil, fmt.Errorf("read file list from '%s': %s", file, err)
		}
	}

	var _file string
	lists := make([]string, 0, 1000)
	scanner := bufio.NewScanner(fh)
	for scanner.Scan() {
		_file = scanner.Text()
		if strings.TrimSpace(_file) == "" {
			continue
		}
		if checkFile && !isStdin(_file) {
			if _, err = os.Stat(_file); os.IsNotExist(err) {
				return lists, fmt.Errorf("check file '%s': %s", _file, err)
			}
		}
		lists = append(lists, _file)
	}
	if err = scanner.Err(); err != nil {
		return nil, fmt.Errorf("read file list from '%s': %s", file, err)
	}

	// Keep caller-owned stdin available for output identity checks.
	if file == "-" {
		return lists, nil
	}
	return lists, fh.Close()
}

// getFileListFromArgsAndFile merges input sources and rejects repeated stdin use.
// auxiliaryInputs includes only active auxiliary paths whose readers accept stdin.
// Call before reading auxiliaries so validation cannot consume another input's data.
func getFileListFromArgsAndFile(cmd *cobra.Command, args []string, checkFileFromArgs bool, flag string, checkFileFromFile bool, auxiliaryInputs ...string) []string {
	infileList := getFlagString(cmd, flag)
	stdinUsed := isStdin(infileList)
	checkError(validateStdinUsage(auxiliaryInputs, stdinUsed))
	for _, input := range auxiliaryInputs {
		stdinUsed = stdinUsed || isStdin(input)
	}
	files := getFileList(args, checkFileFromArgs)
	if infileList != "" {
		_files, err := getFileListFromFile(infileList, checkFileFromFile)
		checkError(err)
		if len(_files) == 0 {
			log.Warningf("no files found in file list: %s", infileList)
		} else if len(args) == 0 {
			// A supplied list replaces only the implicit stdin default.
			files = _files
		} else {
			files = append(files, _files...)
		}
	}
	inputFiles := files
	if cmd.Name() == "faidx" || cmd.Name() == "fqidx" {
		// Both commands take one input file followed by query IDs, which may be "-".
		inputFiles = files[:1]
	}
	checkError(validateStdinUsage(inputFiles, stdinUsed))
	if infileList != "" {
		checkOutputFiles([]string{infileList}, []string{getFlagString(cmd, "out-file")}, true)
	}
	return files
}

// validateStdinUsage allows one stdin consumer, including a list read from stdin.
// stdinUsed is true when --infile-list has already consumed the stream.
func validateStdinUsage(files []string, stdinUsed bool) error {
	for _, file := range files {
		if isStdin(file) {
			if stdinUsed {
				return fmt.Errorf("stdin may only be specified once, including --infile-list")
			}
			stdinUsed = true
		}
	}
	return nil
}

func isTheSameFile(path1, path2 string) (bool, error) {
	var notfound bool
	info1, err := os.Stat(path1)
	if err != nil {
		if os.IsNotExist(err) {
			notfound = true
		} else {
			return false, err
		}
	}
	info2, err := os.Stat(path2)
	if err != nil {
		if os.IsNotExist(err) {
			notfound = true
		} else {
			return false, err
		}
	}
	if notfound {
		path1, err = resolvedPath(path1)
		if err != nil {
			return false, err
		}
		path2, err = resolvedPath(path2)
		return path1 == path2, err
	}
	return os.SameFile(info1, info2), nil
}

func checkIfFilesAreTheSame(path1, path2, name1, name2 string) {
	if path1 == "-" || path2 == "-" {
		return
	}

	same, err := isTheSameFile(path1, path2)
	if err != nil {
		checkError(fmt.Errorf("checking %s and %s files: %s", name1, name2, err))
	}
	if same {
		checkError(fmt.Errorf("%s and %s files cannot be the same", name1, name2))
	}
}

func getFlagInt(cmd *cobra.Command, flag string) int {
	value, err := cmd.Flags().GetInt(flag)
	checkError(err)
	return value
}

func getFlagPositiveInt(cmd *cobra.Command, flag string) int {
	value, err := cmd.Flags().GetInt(flag)
	checkError(err)
	if value <= 0 {
		checkError(fmt.Errorf("value of flag --%s should be greater than 0", flag))
	}
	return value
}

func getFlagNonNegativeInt(cmd *cobra.Command, flag string) int {
	value, err := cmd.Flags().GetInt(flag)
	checkError(err)
	if value < 0 {
		checkError(fmt.Errorf("value of flag --%s should be greater than 0", flag))
	}
	return value
}

func getFlagBool(cmd *cobra.Command, flag string) bool {
	value, err := cmd.Flags().GetBool(flag)
	checkError(err)
	return value
}

func getFlagString(cmd *cobra.Command, flag string) string {
	value, err := cmd.Flags().GetString(flag)
	checkError(err)
	return value
}

func getFlagFloat64(cmd *cobra.Command, flag string) float64 {
	value, err := cmd.Flags().GetFloat64(flag)
	checkError(err)
	return value
}

func getFlagInt64(cmd *cobra.Command, flag string) int64 {
	value, err := cmd.Flags().GetInt64(flag)
	checkError(err)
	return value
}

func getFlagStringSlice(cmd *cobra.Command, flag string) []string {
	value, err := cmd.Flags().GetStringSlice(flag)
	checkError(err)
	return value
}

func getFlagFloat64Slice(cmd *cobra.Command, flag string) []float64 {
	value, err := cmd.Flags().GetFloat64Slice(flag)
	checkError(err)
	return value
}

func getIDRegexp(cmd *cobra.Command, flag string) string {
	var idRegexp string
	f := getFlagBool(cmd, "id-ncbi")
	if f {
		// e.g. >gi|110645304|ref|NC_002516.2| Pseudomonas aeruginosa PAO1 chromosome, complete genome
		// NC_002516.2 is ID
		idRegexp = `\|([^\|]+)\| `
	} else {
		idRegexp = getFlagString(cmd, "id-regexp")
	}
	// Validate the effective parser before callers create outputs or indexes.
	// Empty and default expressions use the FASTX reader's built-in ID parser.
	if idRegexp != "" && idRegexp != fastx.DefaultIDRegexp {
		r, err := regexp.Compile(idRegexp)
		if err != nil {
			checkError(fmt.Errorf("fail to compile ID regexp %q: %w", idRegexp, err))
		}
		if r.NumSubexp() == 0 {
			checkError(fmt.Errorf("regular expression must contain a capturing group for the ID; default: %s", fastx.DefaultIDRegexp))
		}
	}
	return idRegexp
}

func getAlphabet(cmd *cobra.Command, flag string) *seq.Alphabet {
	value, err := cmd.Flags().GetString(flag)
	checkError(err)

	switch strings.ToLower(value) {
	case "dna":
		return seq.DNAredundant
	case "rna":
		return seq.RNAredundant
	case "protein":
		return seq.Protein
	case "unlimit":
		return seq.Unlimit
	case "auto":
		return nil
	default:
		checkError(fmt.Errorf("invalid sequence type: %s, available value: dna|rna|protein|unlimit|auto", value))
		return nil
	}
}

func getFlagAlphabetGuessSeqLength(cmd *cobra.Command, flag string) int {
	alphabetGuessSeqLength := getFlagNonNegativeInt(cmd, flag)
	if alphabetGuessSeqLength > 0 && alphabetGuessSeqLength < 1000 {
		checkError(fmt.Errorf("value of flag --%s too small, should >= 1000", flag))
	}
	return alphabetGuessSeqLength
}

func getFlagValidateSeqLength(cmd *cobra.Command, flag string) int {
	validateSeqLength := getFlagNonNegativeInt(cmd, flag)
	if validateSeqLength > 0 && validateSeqLength < 1000 {
		checkError(fmt.Errorf("value of flag --%s too small, should >= 1000", flag))
	}
	return validateSeqLength
}

// Config holds the global flags.
type Config struct {
	Alphabet               *seq.Alphabet
	ChunkSize              int
	BufferSize             int
	Threads                int
	LineWidth              int
	LineWidthChanged       bool
	IDRegexp               string
	IDNCBI                 bool
	OutFile                string
	Quiet                  bool
	AlphabetGuessSeqLength int
	ValidateSeqLength      int
	BGZip                  bool // Use BGZF for files with a .gz suffix.
	CompressionLevel       int
	SkipFileCheck          bool
}

func getConfigs(cmd *cobra.Command) Config {
	threads := getFlagPositiveInt(cmd, "threads")
	if threads >= 1000 {
		checkError(fmt.Errorf("are your seriously? %d threads? It will exhaust your RAM", threads))
	}
	outfile := getFlagString(cmd, "out-file")

	level := getFlagInt(cmd, "compress-level")
	// bgzip := getFlagBool(cmd, "out-bgzip")
	bgzip := true

	f := strings.ToLower(outfile)
	var ranges [2]int
	var format string
	if useBGZF(outfile, bgzip) {
		format = "BGZF"
		ranges = [2]int{0, 9}
	} else if strings.HasSuffix(f, ".gz") {
		format = "gzip"
		ranges = [2]int{1, 9}
	} else if strings.HasSuffix(f, ".zst") {
		format = "zstd"
		ranges = [2]int{1, 4}
	} else if strings.HasSuffix(f, ".bz2") {
		format = "bzip2"
		ranges = [2]int{1, 9}
	}
	if format != "" && level != -1 && (level < ranges[0] || level > ranges[1]) {
		checkError(fmt.Errorf("compression level out of range for %s format (%d-%d): %d", format, ranges[0], ranges[1], level))
	}

	return Config{
		Alphabet:               getAlphabet(cmd, "seq-type"),
		Threads:                threads,
		LineWidth:              getFlagNonNegativeInt(cmd, "line-width"),
		LineWidthChanged:       cmd.Flags().Lookup("line-width").Changed,
		IDRegexp:               getIDRegexp(cmd, "id-regexp"),
		IDNCBI:                 getFlagBool(cmd, "id-ncbi"),
		OutFile:                outfile,
		Quiet:                  getFlagBool(cmd, "quiet"),
		AlphabetGuessSeqLength: getFlagAlphabetGuessSeqLength(cmd, "alphabet-guess-seq-length"),
		BGZip:                  bgzip,
		CompressionLevel:       level,
		SkipFileCheck:          getFlagBool(cmd, "skip-file-check"),
	}

}

// useBGZF selects BGZF by file suffix, including generated files. Stdout stays plain.
func useBGZF(path string, bgzip bool) bool {
	switch strings.ToLower(filepath.Ext(path)) {
	case ".bgz", ".bgzf":
		return true
	case ".gz":
		return bgzip
	}
	return false
}

// openOutput applies per-writer settings to primary, auxiliary, and split outputs.
func (config *Config) openOutput(path string) (*xopen.Writer, error) {
	opts := xopen.WriterOptions{Level: &config.CompressionLevel, Threads: config.Threads}
	if useBGZF(path, config.BGZip) {
		opts.Format = xopen.FormatBGZF
	}
	return xopen.WopenWithOptions(path, opts)
}

func sortRecordChunkMapID(chunks map[uint64]fastx.RecordChunk) sortutil.Uint64Slice {
	ids := make(sortutil.Uint64Slice, len(chunks))
	i := 0
	for id := range chunks {
		ids[i] = id
		i++
	}
	sort.Sort(ids)
	return ids
}

// filepathTrimExtension retains the sequence extension and optional compression suffix.
func filepathTrimExtension(file string) (string, string) {
	name, extension, compression := filepathTrimExtension2(file, nil)
	return name, extension + compression
}

// filepathTrimExtension2 separates sequence and compression extensions for output naming.
func filepathTrimExtension2(file string, suffixes []string) (string, string, string) {
	if suffixes == nil {
		suffixes = []string{".gz", ".bgz", ".bgzf", ".xz", ".zst", ".bz2", ".lz4"}
	}

	var e, e1, e2 string
	f := strings.ToLower(file)
	for _, s := range suffixes {
		e = strings.ToLower(s)
		if strings.HasSuffix(f, e) {
			e2 = e
			file = file[0 : len(file)-len(e)]
			break
		}
	}

	e1 = filepath.Ext(file)
	name := file[0 : len(file)-len(e1)]

	return name, e1, e2
}

// isPlainFile excludes every compression suffix supported by xopen.
func isPlainFile(file string) bool {
	if isStdin(file) {
		return false
	}
	switch strings.ToLower(filepath.Ext(file)) {
	case ".gz", ".bgz", ".bgzf", ".xz", ".zst", ".bz2", ".lz4":
		return false
	default:
		return true
	}
}

func fileNotExists(file string) bool {
	_, err := os.Stat(file)
	return os.IsNotExist(err)
}

func copySeqs(file, newFile string) (n int, err error) {
	outfh, err := xopen.Wopen(newFile)
	if err != nil {
		return 0, err
	}
	defer func() {
		if closeErr := outfh.Close(); err == nil {
			err = closeErr
		}
	}()

	lineWidth := 60
	fastxReader, err := fastx.NewDefaultReader(file)
	if err != nil {
		return 0, err
	}
	defer fastxReader.Close()
	var record *fastx.Record
	for {
		record, err = fastxReader.Read()
		if err != nil {
			if err == io.EOF {
				break
			}
			return 0, err
		}
		if fastxReader.IsFastq {
			lineWidth = 0
			fastx.ForcelyOutputFastq = true
		}
		n++
		record.FormatToWriter(outfh, lineWidth)
	}
	return n, nil
}

func getFaidx(file string, idRegexp string, quiet bool) *fai.Faidx {
	var idx fai.Index
	var err error
	fileFai := file + ".seqkit.fai"
	checkError(checkFASTAIndexFile(fileFai))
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
	}
	if idRegexp == `^(.+)$` {
		checkError(validateFASTAIndex(file, idx))
	}
	faidx, err := fai.NewWithIndex(file, idx)
	checkError(err)
	return faidx
}

func subseqByFaix(faidx *fai.Faidx, chrs string, r fai.Record, start, end int) []byte {
	start, end, ok := nonemptySubLocation(r.Length, start, end)
	if !ok {
		return []byte("")
	}
	subseq, err := faidx.SubSeq(chrs, start, end)
	checkError(err)
	return subseq
}

func subseqByFaixNotCleaned(faidx *fai.Faidx, chrs string, r fai.Record, start, end int) []byte {
	start, end, ok := seq.SubLocation(r.Length, start, end)
	if !ok {
		return []byte("")
	}
	subseq, err := faidx.SubSeqNotCleaned(chrs, start, end)
	checkError(err)
	return subseq
}

func getSeqIDAndLengthFromFaidxFile(file string) ([]string, []int, error) {
	ids := []string{}
	lengths := []int{}
	type idAndLength struct {
		id     string
		length int
	}
	fn := func(line string) (interface{}, bool, error) {
		line = strings.TrimRight(line, "\r\n")
		if line == "" {
			return nil, false, nil
		}
		items := strings.Split(line, "\t")
		if len(items) != 5 {
			return nil, false, nil
		}

		length, err := strconv.Atoi(items[1])
		if err != nil {
			return nil, false, fmt.Errorf("seq length should be integer: %s", items[1])
		}
		return idAndLength{id: items[0], length: length}, true, nil
	}
	for line, err := range readTextLines(file) {
		if err != nil {
			return ids, lengths, err
		}
		data, ok, err := fn(line)
		if err != nil {
			return ids, lengths, err
		}
		if ok {
			info := data.(idAndLength)
			ids = append(ids, info.id)
			lengths = append(lengths, info.length)
		}
	}

	return ids, lengths, nil
}

// reRegion requires exactly two coordinates so callers cannot ignore extra fields.
var reRegion = regexp.MustCompile(`^\-?\d+:\-?\d+$`)

var regionExample = `
 1-based index    1 2 3 4 5 6 7 8 9 10
negative index    0-9-8-7-6-5-4-3-2-1
           seq    A C G T N a c g t n
           1:1    A
           2:4      C G T
         -4:-2                c g t
         -4:-1                c g t n
         -1:-1                      n
          2:-2      C G T N a c g t
          1:-1    A C G T N a c g t n
          1:12    A C G T N a c g t n
        -12:-1    A C G T N a c g t n
`

func writeSeqs(records []*fastx.Record, file string, lineWidth int, quiet bool, dryRun bool) error {
	if !quiet {
		log.Infof("write %d sequences to file: %s\n", len(records), file)
	}
	if dryRun {
		return nil
	}

	outfh, err := xopen.Wopen(file)
	checkError(err)
	defer closeOutput(outfh)

	for _, record := range records {
		record.FormatToWriter(outfh, lineWidth)
	}

	return nil
}

func isStdin(file string) bool {
	return file == "-"
}

func readKVs(file string, ignoreCase bool) (map[string]string, error) {
	type KV [2]string
	fn := func(line string) (interface{}, bool, error) {
		if len(line) == 0 {
			return nil, false, nil
		}
		items := strings.Split(strings.TrimRight(line, "\r\n"), "\t")
		if len(items) < 2 {
			return nil, false, nil
		}
		if ignoreCase {
			return KV([2]string{strings.ToLower(items[0]), items[1]}), true, nil
		}
		return KV([2]string{items[0], items[1]}), true, nil
	}
	kvs := make(map[string]string)
	for line, err := range readTextLines(file) {
		if err != nil {
			return kvs, err
		}
		data, ok, err := fn(line)
		if err != nil {
			return kvs, err
		}
		if ok {
			items := data.(KV)
			kvs[items[0]] = items[1]
		}
	}
	return kvs, nil
}

// ParseByteSize parses byte size from string
func ParseByteSize(val string) (int64, error) {
	val = strings.Trim(val, " \t\r\n")
	if val == "" {
		return 0, nil
	}
	var u int64
	var noUnit bool
	switch val[len(val)-1] {
	case 'B', 'b':
		u = 1
	case 'K', 'k':
		u = 1 << 10
	case 'M', 'm':
		u = 1 << 20
	case 'G', 'g':
		u = 1 << 30
	case 'T', 't':
		u = 1 << 40
	default:
		noUnit = true
		u = 1
	}
	if !noUnit {
		val = strings.TrimSpace(val[:len(val)-1])
	}
	size, err := strconv.ParseFloat(val, 64)
	if err != nil || math.IsNaN(size) || math.IsInf(size, 0) {
		return 0, fmt.Errorf("invalid byte size: %s", val)
	}
	if size <= 0 {
		return 0, nil
	}
	// Check the exact scaled integer, including values near MaxInt64.
	amount, ok := new(big.Rat).SetString(val)
	if !ok {
		return 0, fmt.Errorf("invalid byte size: %s", val)
	}
	amount.Mul(amount, new(big.Rat).SetInt64(u))
	integer := new(big.Int).Quo(amount.Num(), amount.Denom())
	if !integer.IsInt64() {
		return 0, fmt.Errorf("byte size out of range: %s", val)
	}
	return integer.Int64(), nil
}
