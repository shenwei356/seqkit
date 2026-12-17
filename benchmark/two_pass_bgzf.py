"""Compare two-pass BGZF modes on generated FASTA and FASTQ inputs."""

import argparse
import gzip
import hashlib
from pathlib import Path
import random
import statistics
import subprocess
import tempfile
import time

import chromosomes
from bgzf_writer import bgzf_writer


DATASETS = ("genome", "short", "long")


def fastq(out, count, long_reads):
    """Write shuffled, unique IDs and independent base and quality strings."""
    rng = random.Random(42)
    lengths = random.Random(43)
    dna = b"ACGT" * 64
    scores = bytes(33 + i % 41 for i in range(256))
    ids = list(range(count))
    rng.shuffle(ids)
    size = 0
    for i in ids:
        length = lengths.randint(1000, 50000) if long_reads else 150
        size += out.write(b"@r%09d\n" % i)
        size += out.write(rng.randbytes(length).translate(dna) + b"\n+\n")
        size += out.write(rng.randbytes(length).translate(scores) + b"\n")
    return size


def fixture(directory, dataset, quick):
    """Pipe input to bgzip and return the expected unwrapped output size."""
    genome = dataset == "genome"
    path = directory / (dataset + (".fa.gz" if genome else ".fq.gz"))
    with bgzf_writer(path) as out:
        if genome:
            sizes = chromosomes.LENGTHS
            if quick:
                sizes = [n // 1000 for n in sizes]
            chromosomes.generate(out, sizes)
            count = len(sizes)
            size = sum(sizes) + sum(len(b">r%02d\n\n" % i) for i in range(1, count + 1))
        else:
            count = 1_000_000 if dataset == "short" else 100_000
            if quick:
                count //= 1000
            size = fastq(out, count, dataset == "long")
    print(path.name, count, "records,", path.stat().st_size, "BGZF bytes", flush=True)
    return path, size


def measure(exe, source, task, mode, expected_size):
    """Include index creation in timing and check each output after timing."""
    with tempfile.TemporaryDirectory(dir=source.parent) as work:
        wd = Path(work)
        args = [exe, *task, "-j", "2", "-w", "0", "--quiet"]
        if mode:
            args.extend(["-2", "-U", "-k", "--bgzf-mode", mode])
        if task[0] == "shuffle":
            args.extend(["--tmp-dir", source.parent])
        reads = source.name.endswith(".fq.gz")
        output = wd / ("out.fq.gz" if reads else "out.fa")
        if task[0] == "split":
            args.extend(["-O", "parts"])
        else:
            args.extend(["-o", output])
        start = time.perf_counter()
        subprocess.run(["/usr/bin/time", "-f", "%M", "-o", "rss", *args, source],
                       cwd=wd, stdout=subprocess.DEVNULL, check=True)
        seconds = time.perf_counter() - start
        paths = sorted((wd / "parts").iterdir()) if task[0] == "split" else [output]
        if reads and any(p.suffix != ".gz" for p in paths):
            raise ValueError("expected compressed FASTQ output")
        if len(paths) != (4 if task[0] == "split" else 1):
            raise ValueError("unexpected output count")
        digests = []
        size = 0
        for path in paths:
            with (gzip.open(path, "rb") if path.suffix == ".gz" else path.open("rb")) as f:
                digests.append((path.name, hashlib.file_digest(f, "sha256").digest()))
                size += f.tell()
        if size != expected_size:
            raise ValueError(f"expected {expected_size} uncompressed bytes, got {size}")
        copies = list(source.parent.glob("seqkit-*.fastx*"))
        if reads and (copies or any(wd.glob("seqkit-*.fastx*"))):
            raise ValueError("unexpected temporary FASTQ copy")
        indexes = list(source.parent.glob(source.name + ".*"))
        scratch = sum(p.stat().st_size for p in copies)
        index_size = sum(p.stat().st_size for p in indexes)
        for path in indexes + copies:
            path.unlink()
        return digests, (seconds, int((wd / "rss").read_text()) / 1024, index_size, scratch)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seqkit", type=Path)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--dataset", choices=DATASETS, help="run one full dataset")
    group.add_argument("--quick", action="store_true", help="check all datasets at 1/1000 scale")
    parser.add_argument("--runs", type=int, help="measured rounds (default 5, or 1 with --quick)")
    opts = parser.parse_args()
    runs = opts.runs if opts.runs is not None else (1 if opts.quick else 5)
    if runs < 1:
        parser.error("--runs must be positive")
    exe = opts.seqkit.resolve()
    for dataset in DATASETS if opts.quick else [opts.dataset]:
        # Only the genome benchmark may materialize a plain temporary input.
        modes = ["direct", "cache", "temp"] if dataset == "genome" else ["direct", "cache"]
        with tempfile.TemporaryDirectory() as root:
            source, size = fixture(Path(root).resolve(), dataset, opts.quick)
            sort = ["sort", "-l"] if dataset == "genome" else ["sort"]
            for task in [sort, ["shuffle", "-s", "23"], ["split", "-p", "4"]]:
                # A single-pass sort or shuffle can hold the entire long-read input.
                expected = measure(exe, source, task, None, size)[0] if opts.quick else None
                results = {mode: [] for mode in modes}
                for i in range(runs + 1):
                    shift = i % len(modes)
                    for mode in modes[shift:] + modes[:shift]:
                        observed, stats = measure(exe, source, task, mode, size)
                        if expected is None:
                            expected = observed
                        elif observed != expected:
                            raise ValueError((source.name, task, mode, "output mismatch"))
                        if i:
                            results[mode].append(stats)
                for mode, rows in results.items():
                    print(" ".join(task), mode, "seconds / MiB RSS / index B / temporary B", *(
                        f"{statistics.median(col):.3f} [{min(col):.3f},{max(col):.3f}]"
                        for col in zip(*rows)), flush=True)


if __name__ == "__main__":
    main()
