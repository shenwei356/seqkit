# Two-pass BGZF benchmarks

Compare `sort -2`, `shuffle -2 -s 23` and `split -2 -p 4` on BGZF inputs.
`--bgzf-mode direct` reads BGZF blocks on demand and `cache` adds a 32 MiB
decoded-block cache. Only the genome test includes `temp`, which indexes
a temporary uncompressed copy.

| Input | Records | Length | BGZF (MiB) | Index (MiB) |
|---|---:|---:|---:|---:|
| Genome FASTA | 25 | 3.12 Gb total | 851.00 | 0.74 |
| Short FASTQ | 1,000,000 | 150 bp | 163.00 | 40.41 |
| Long FASTQ | 100,000 | 1–50 kb, uniform | 2,349.14 | 6.39 |

The [script](two_pass_bgzf.py) generates BGZF inputs with fixed seeds.
The [genome](chromosomes.py) uses T2T-CHM13v2.0 chromosome lengths and
random bases wrapped at 60 bp. Reads have shuffled IDs and random qualities.
Index sizes include `.seqkit.fai` and `.gzi` for `direct` and `cache`.
The genome's `temp` copy and its index took 2.95 GiB.

## Results

Times are medians in seconds [min–max]. RSS is median peak memory in MiB.
Genome sorting used length (`-l`) and read sorting used ID.

| Input | Mode | Sort (s) | RSS | Shuffle (s) | RSS | Split (s) | RSS |
|---|---|---:|---:|---:|---:|---:|---:|
| Genome | `direct` | 13.66 [13.55–13.77] | 27.0 | 13.62 [13.54–13.70] | 27.7 | 23.48 [23.28–23.87] | 30.9 |
| Genome | `cache` | 13.70 [13.59–13.83] | 31.0 | 13.65 [13.63–13.78] | 31.5 | 23.51 [23.31–23.62] | 36.7 |
| Genome | `temp` | 12.37 [12.23–12.61] | 657.9 | 12.00 [11.94–12.27] | 657.9 | 20.82 [20.73–20.96] | 658.5 |
| Short | `direct` | 140.63 [138.64–142.12] | 660.7 | 131.50 [129.36–133.97] | 383.6 | 4.22 [4.20–4.25] | 391.5 |
| Short | `cache` | 132.15 [130.25–135.81] | 710.2 | 121.57 [121.38–128.79] | 450.5 | 4.29 [4.26–4.34] | 450.3 |
| Long | `direct` | 49.16 [48.66–49.22] | 90.2 | 48.31 [48.22–48.35] | 61.9 | 43.39 [43.32–43.53] | 61.9 |
| Long | `cache` | 50.02 [49.68–50.33] | 154.4 | 49.00 [48.96–49.03] | 124.3 | 44.03 [44.00–44.19] | 124.4 |

The 32 MiB cache holds 512 of the 4,844 short-read BGZF blocks.
Caching reduced median short-read sort and shuffle times by 6.0% and 7.5%,
respectively. For long reads, `direct`
was slightly faster and used less memory in all three tests.

## Reproduce

SeqKit v2.15.0 development build with bio v0.18.0, Go 1.27.5, Linux amd64,
Ryzen 7 PRO 6850U, NVMe SSD (ext4). Run one dataset at a time. For `long`,
allow about 7 GiB free on the filesystem selected by `TMPDIR`.

```sh
exe=$(command -v seqkit)
export TMPDIR="$PWD"
python3 benchmark/two_pass_bgzf.py "$exe" --dataset genome
python3 benchmark/two_pass_bgzf.py "$exe" --dataset short
python3 benchmark/two_pass_bgzf.py "$exe" --dataset long
```

Each mode runs once for warm-up and five times for measurement in rotating
order. Timing includes index construction and output (`-j 2 -w 0`). All FASTQ
outputs and genome split files use BGZF. Genome sort and shuffle write plain
FASTA. The script checks decoded sizes and SHA-256 across modes after timing.
Use `--quick` in place of `--dataset …` to check all three datasets at
1/1,000 scale against single-pass output.
