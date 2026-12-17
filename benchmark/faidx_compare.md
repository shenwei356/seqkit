# SeqKit faidx benchmarks

For 150 bp records, `.fai.bin` used more memory to build, but queries ran
faster and used less memory. For 80 bp intervals in long FASTA records,
`.fai` was faster (29.3 vs 48.4 ms per batch).
It reads the requested span while a compact lookup decodes the entire record.

| Input | Index | Index bytes | Build (ms) | Build RSS (MiB) | Query (ms) | Query RSS (MiB) |
|---|---|---:|---:|---:|---:|---:|
| ref.fa.gz | `.fai` | 2,834,481 | 56.8 [54.5–59.1] | 35.8 | 146.1 [139.6–152.2] | 33.0 |
| ref.fa.gz | `.fai.bin` | 2,005,928 | 57.6 [56.2–59.7] | 54.8 | 120.5 [118.9–123.5] | 24.8 |
| reads.fq.gz | `.fai` | 3,736,688 | 95.3 [90.6–102.5] | 37.3 | 182.6 [175.7–210.9] | 33.7 |
| reads.fq.gz | `.fai.bin` | 2,005,928 | 91.2 [89.7–94.7] | 54.6 | 150.3 [147.8–154.2] | 24.6 |
| long.fa.gz | `.fai` | 10,926 | 38.0 [36.1–38.5] | 24.6 | 29.3 [28.5–30.6] | 24.0 |
| long.fa.gz | `.fai.bin` | 2,608 | 37.4 [36.2–39.0] | 24.1 | 48.4 [47.4–51.6] | 25.5 |

All inputs are generated directly in BGZF format.
`ref.fa.gz` and `reads.fq.gz` contain 100,000 records of 150 bp each. Each query
batch requests bases 21–100 from 1,000 random IDs. `long.fa.gz` contains
128 records of 131,072 bp and uses 100 queries.
Text index sizes include `.gzi`. Compact indexes need no `.gzi`.

Values are medians of seven runs after warm-up, with time ranges in brackets.
RSS is peak process memory. Each query starts a new process and opens the
existing index. The script checks output order, sequences and FASTQ qualities.

## Reproduction

SeqKit v2.15.0 development build with bio v0.18.0, Go 1.27.5, Linux amd64,
Ryzen 7 PRO 6850U, tmpfs, `-j 2 -w 0`. The [script](faidx_compare.py)
generates the data and reports each run as JSON.

```sh
python3 benchmark/faidx_compare.py "$(command -v seqkit)"
```
