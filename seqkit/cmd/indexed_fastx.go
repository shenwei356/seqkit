package cmd

import (
	"errors"
	"fmt"
	"os"
	"sync"

	"github.com/shenwei356/bio/seq"
	"github.com/shenwei356/bio/seqio/fai"
	"github.com/shenwei356/bio/seqio/fastx"
	"github.com/shenwei356/xopen"
	"github.com/spf13/cobra"
)

// twoPassHelp describes input handling shared by sort, shuffle and split.
// Each command appends its own BGZF defaults.
const twoPassHelp = `Use -2/--two-pass to reduce memory use. Plain and BGZF FASTA/Q files use
.seqkit.fai, plus .gzi for BGZF. Standard input, ordinary gzip and other
compressed inputs use a temporary uncompressed file.

BGZF access modes with -2 (--bgzf-mode):
  direct  Decompress blocks on demand without caching. Best for sequential reads.
  cache   Keep up to 32 MiB of decompressed blocks in memory for repeated reads.
  temp    Decompress the entire input to disk and index the temporary file.
          This avoids repeated decompression during random access.`

// bgzfModeUsage keeps the flag list short. See twoPassHelp for details.
const bgzfModeUsage = "BGZF access with -2: direct, cache, or temp"

// bgzfConversionHelp uses distinct input and output names for both alternatives.
const bgzfConversionHelp = `Recompress ordinary gzip as BGZF using either command.
  gzip -dc input.gz | bgzip -c > output.gz
  seqkit seq input.gz -o output.gz`

// ordinaryGzipError provides SeqKit-specific advice for inputs that require random access.
func ordinaryGzipError(file string) error {
	return fmt.Errorf("%s: ordinary gzip is not supported for random access.\n%s", file, bgzfConversionHelp)
}

// indexedFastx owns one full-header text index. ids retains physical input order.
type indexedFastx struct {
	*fai.Faidx
	ids       []string
	temporary bool // this reader owns the CLI temporary copy
}

// indexSidecars protects all known indexes, including those owned by other tools.
func indexSidecars(file string) []string {
	return []string{file + ".seqkit.fai", file + ".gzi", file + ".fai", file + fai.CompactExt, file + ".fqi"}
}

// fullIndexPaths lists every file the index builder may replace.
func fullIndexPaths(file string, bgzf bool) []string {
	paths := []string{file + ".seqkit.fai"}
	if bgzf {
		paths = append(paths, file+".gzi")
	}
	return paths
}

// indexableInput avoids consuming stdin and named pipes during format detection.
func indexableInput(file string) (direct, bgzf bool) {
	if isStdin(file) {
		return false, false
	}
	info, err := os.Stat(file)
	checkError(err)
	if !info.Mode().IsRegular() {
		return false, false
	}
	bgzf, gzip, err := fai.ProbeCompression(file)
	checkError(err)
	return bgzf || (!gzip && isPlainFile(file)), bgzf
}

// openFullIndex retains full headers and validates physical record order.
func openFullIndex(file string, format fai.Format, update bool, cache int) (*indexedFastx, error) {
	reader, err := fai.Open(file, fai.Options{Format: format, IndexFile: file + ".seqkit.fai", IDRegexp: `^(.+)$`, Rebuild: update, NoMmap: true})
	if err != nil {
		return nil, err
	}
	idx := &indexedFastx{Faidx: reader}
	if cache > 0 {
		err = reader.SetCacheSize(cache)
	}
	if err == nil {
		err = idx.readNames(file, reader.Stream())
	}
	if err != nil {
		idx.close()
		return nil, err
	}
	return idx, nil
}

// length looks up a name already verified by readNames.
func (idx *indexedFastx) length(name string) int {
	r, _ := idx.Entry(name)
	return r.Length
}

// span avoids fetching quality bytes when computing sort or partition keys.
func (idx *indexedFastx) span(name string, start, end int) *seq.Seq {
	b, err := idx.SubSeq(name, start, end)
	checkError(err)
	return &seq.Seq{Seq: b}
}

// write uses positional reads so concurrent split outputs share no cursor.
func (idx *indexedFastx) write(w *xopen.Writer, name string, width int) {
	// A failing split worker may need to close the temporary reader while
	// other workers are still writing. Release the lock before reporting errors.
	if idx.temporary {
		twoPassTemp.RLock()
		if twoPassTemp.reader != idx {
			twoPassTemp.RUnlock()
			checkError(os.ErrClosed)
		}
	}
	err := idx.WriteRecord(w.Writer, name, width)
	if idx.temporary {
		twoPassTemp.RUnlock()
	}
	checkError(err)
}

// close releases the reader before unlinking temporary files.
func (idx *indexedFastx) close() {
	if idx.temporary {
		checkError(releaseTwoPassTemp())
		return
	}
	closeOutput(idx.Faidx)
}

// The CLI runs one two-pass command with one input. Register only its owned
// temporary copy so checkError can clean up before os.Exit skips defers.
var twoPassTemp struct {
	sync.RWMutex
	path   string
	reader *indexedFastx
}

// releaseTwoPassTemp serializes fatal exits from concurrent split workers.
// Close before unlinking on platforms that prohibit deleting open files.
func releaseTwoPassTemp() error {
	twoPassTemp.Lock()
	defer twoPassTemp.Unlock()
	if twoPassTemp.path == "" {
		return nil
	}
	var err error
	if twoPassTemp.reader != nil {
		err = twoPassTemp.reader.Close()
		twoPassTemp.reader = nil
	}
	path := twoPassTemp.path
	twoPassTemp.path = ""
	return errors.Join(err, cleanupTempSeqs(path))
}

// checkBGZFMode checks the strategy before any output is opened.
func checkBGZFMode(cmd *cobra.Command, twoPass, sequential bool) string {
	// Sequential partitions rarely revisit decoded blocks.
	if !cmd.Flags().Changed("bgzf-mode") {
		if sequential {
			return "direct"
		}
		return "cache"
	}
	mode := getFlagString(cmd, "bgzf-mode")
	if !twoPass {
		checkError(fmt.Errorf("--bgzf-mode requires --two-pass"))
	}
	if mode != "direct" && mode != "cache" && mode != "temp" {
		checkError(fmt.Errorf("--bgzf-mode must be direct, cache or temp"))
	}
	return mode
}

// openTwoPass materializes streams once. BGZF inputs use logical offsets unless
// a temporary copy is requested. Protect sidecars even when a copy is used.
func openTwoPass(cmd *cobra.Command, config *Config, file, dir, mode string, update, keep bool) *indexedFastx {
	checkIndexOutput(config.OutFile)
	direct, bgzf := indexableInput(file)
	temporary := !direct || bgzf && mode == "temp"
	paths := fullIndexPaths(file, bgzf)
	if !isStdin(file) {
		checkOutputFiles(indexSidecars(file), []string{config.OutFile}, true)
	}
	if temporary {
		if isWorkingDir(dir) {
			if cmd.Flags().Changed("tmp-dir") {
				checkError(fmt.Errorf("temporary directory cannot be the working directory: %s", dir))
			}
			dir = os.TempDir()
		}
		info, err := os.Stat(dir)
		checkError(err)
		if !info.IsDir() || isWorkingDir(dir) {
			checkError(fmt.Errorf("invalid temporary directory: %s", dir))
		}
		path, _, err := copySeqsToTemp(file, dir)
		checkError(err)
		file = path
		if !keep {
			twoPassTemp.Lock()
			twoPassTemp.path = path
			twoPassTemp.Unlock()
		}
		if !config.Quiet {
			log.Infof("temporary sequence file: %s", file)
		}
		paths = fullIndexPaths(file, false)
	}
	for _, path := range paths {
		checkError(checkFASTAIndexFile(path))
	}
	checkOutputFiles([]string{file}, paths, true)
	if list := getFlagString(cmd, "infile-list"); list != "" {
		checkOutputFiles([]string{list}, paths, true)
	}
	cache := 0
	if bgzf && mode == "cache" {
		cache = 32 << 20
	}
	// A temporary copy starts with an empty, private index reservation.
	idx, err := openFullIndex(file, fai.Auto, update || temporary, cache)
	checkError(err)
	if temporary && !keep {
		idx.temporary = true
		twoPassTemp.Lock()
		twoPassTemp.reader = idx
		twoPassTemp.Unlock()
	}
	fastq := idx.IsFastq()
	fastx.ForcelyOutputFastq = fastq
	if fastq && !config.LineWidthChanged {
		config.LineWidth = 0
	}
	if !config.Quiet {
		log.Infof("%d records loaded from %s.seqkit.fai", len(idx.ids), file)
	}
	return idx
}
