"""Compare text and compact faidx indexes on generated FASTA and FASTQ."""

import argparse
import hashlib
import json
from pathlib import Path
import random
import subprocess
import tempfile
import time

from bgzf_writer import bgzf_writer


def dataset(folder, name, fastq, count, length, queries):
    """Generate deterministic sequences and compute the expected output independently."""
    path = folder / name
    rng = random.Random(42)
    scores = random.Random(43)
    targets = random.Random(44).sample(range(count), queries)
    wanted = set(targets)
    expected = {}
    with bgzf_writer(path) as out:
        for i in range(count):
            name = f"r{i:06d}".encode()
            seq = bytes(rng.choices(b"ACGT", k=length))
            qual = bytes(scores.choices(range(33, 74), k=length)) if fastq else b""
            marker = b"@" if fastq else b">"
            out.write(marker + name + b"\n" + seq + b"\n")
            if fastq:
                out.write(b"+\n" + qual + b"\n")
            if i in wanted:
                result = marker + name + b":21-100\n" + seq[20:100] + b"\n"
                if fastq:
                    result += b"+\n" + qual[20:100] + b"\n"
                expected[i] = result
    (folder / "ids").write_text("".join(f"r{i:06d}:21-100\n" for i in targets))
    return path, b"".join(expected[i] for i in targets)


def timed(folder, cmd, expected):
    """Time one fresh process and verify its output in memory."""
    rss = folder / "rss"
    start = time.perf_counter()
    result = subprocess.run(["/usr/bin/time", "-f", "%M", "-o", rss, *cmd],
                            stdout=subprocess.PIPE, check=True)
    elapsed = time.perf_counter() - start
    if result.stdout != expected:
        raise RuntimeError(f"incorrect output from {cmd}")
    return {"ms": elapsed * 1000, "rss_KiB": int(rss.read_text())}


def compare(folder, args, src, expected):
    """Warm up both layouts, then alternate their order on the same input."""
    refs = {}
    paths = [Path(str(src) + ext) for ext in (".fai", ".fai.bin", ".gzi")]
    for trial in range(args.runs + 1):
        for compact in ((False, True) if trial % 2 == 0 else (True, False)):
            for p in paths:
                p.unlink(missing_ok=True)
            required = [paths[int(compact)]]
            if not compact:
                required.append(paths[2])
            flag = "--compact" if compact else "--fai"
            cmd = [args.seqkit, "faidx", "-j", "2", "-w", "0", "--quiet", flag]
            build = timed(folder, [*cmd, "-U", src], b"")
            if [p for p in paths if p.exists()] != required:
                raise RuntimeError("unexpected index selection")
            digests = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in required}
            if refs.setdefault(compact, digests) != digests:
                raise RuntimeError("index bytes differ")
            mtimes = [p.stat().st_mtime_ns for p in required]
            query = timed(folder, [*cmd, "-l", folder / "ids", src], expected)
            if mtimes != [p.stat().st_mtime_ns for p in required]:
                raise RuntimeError("index changed during lookup")
            if trial:
                print(json.dumps(dict(file=src.name, size=src.stat().st_size, trial=trial,
                                      compact=compact, build=build, query=query,
                                      output=len(expected), sha256=refs,
                                      index_bytes=[p.stat().st_size for p in required])), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seqkit", type=Path, help="SeqKit executable")
    parser.add_argument("--runs", type=int, default=7)
    args = parser.parse_args()
    if args.runs < 1:
        parser.error("--runs must be positive")
    args.seqkit = args.seqkit.resolve()
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, fastq, count, length, queries in [
            ("ref.fa.gz", False, 100000, 150, 1000),
            ("reads.fq.gz", True, 100000, 150, 1000),
            ("long.fa.gz", False, 128, 131072, 100),
        ]:
            path, expected = dataset(folder, name, fastq, count, length, queries)
            compare(folder, args, path, expected)


if __name__ == "__main__":
    main()
