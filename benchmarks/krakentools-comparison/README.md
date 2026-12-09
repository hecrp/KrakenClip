# KrakenClip vs KrakenTools: end-to-end benchmarks

Whole-command timings of KrakenClip and the KrakenTools Python scripts on the
same synthetic data, built on the real NCBI taxonomy. Every run records wall
time, CPU time and peak resident memory, so the results can be charted
directly. The Criterion benches in `benches/` measure library functions; this
folder measures what a user waits for.

## Results

`results/<date>-<machine>/` holds one run of the suite:

| file | contents |
| --- | --- |
| `runs.csv` | one row per timed run: `case, impl, rep, ok, wall_s, cpu_s, rss_mb, load` |
| `summary.csv` | per case and implementation: `n, median_s, min_s, max_s, cpu_s, peak_rss_mb`, and `krakentools_speedup` / `krakentools_rss_ratio` (KrakenTools value ÷ this one) where KrakenTools has an equivalent |
| `summary.json`, `summary.md` | the same summary as written by `bench.py` |
| `meta.json` | machine, versions, method and dataset |
| `parity.txt` | output comparison against KrakenTools on the same inputs |
| `bench.log` | console log of the run |

`impl` is `krakentools` or `kc-<commit>`. Cases without a `krakentools` row
have no KrakenTools equivalent (gzip/BGZF input, `reclassify`, abundance
matrices); they compare KrakenClip commits.

### 2026-12-09, Apple M4 Pro (14 cores, 48 GB)

Median wall time; peak RSS in MB. KrakenTools 3 runs, KrakenClip 7.

| case | KrakenTools | KrakenClip 8de4b5c | KrakenClip 4fa2517 | speedup vs KrakenTools |
| --- | ---: | ---: | ---: | ---: |
| make-ktaxonomy | 7.26 s / 1144 MB | 1.07 s / 589 MB | 0.35 s / 702 MB | 20.5× |
| make-kreport (10 M reads) | 3.76 s / 64 MB | 0.41 s / 45 MB | 0.12 s / 176 MB | 30.2× |
| make-kreport `--use-read-len` | 5.35 s / 65 MB | 0.50 s / 45 MB | 0.13 s / 164 MB | 42.0× |
| make-kreport, gzip input | — | 1.97 s | 1.97 s | |
| make-kreport, BGZF input | — | 2.04 s | 0.36 s | |
| extract, paired gzip FASTQ | 5.57 s / 53 MB | 0.26 s / 22 MB | 0.26 s / 20 MB | 21.0× |
| extract, paired FASTQ | 4.75 s / 52 MB | 0.19 s / 14 MB | 0.18 s / 14 MB | 25.8× |
| combine-kreports (200) | 4.87 s / 261 MB | 0.62 s / 757 MB | 0.17 s / 213 MB | 27.8× |
| kreport2mpa + combine_mpa (200) | 10.73 s / 118 MB | 0.76 s / 1014 MB | 0.24 s / 232 MB | 45.0× |
| kreport2mpa | 0.045 s | 0.007 s | 0.006 s | 7.3× |
| kreport2krona | 0.053 s | 0.009 s | 0.008 s | 6.4× |
| alpha diversity (Shannon) | 0.017 s | 0.003 s | 0.003 s | 5.9× |
| filter_bracken.out | 0.022 s | 0.004 s | 0.003 s | 6.3× |
| beta diversity (200 Bracken) | 3.31 s / 96 MB | 0.049 s / 65 MB | 0.046 s / 65 MB | 72.7× |
| abundance matrix TSV (200) | — | 0.51 s / 809 MB | 0.18 s / 248 MB | |
| abundance matrix BIOM (200) | — | 0.31 s / 809 MB | 0.15 s / 309 MB | |
| reclassify | — | 2.86 s | 2.98 s | |
| reclassify, gzip (BGZF) output | — | 5.59 s | 1.31 s | |
| reclassify, BGZF input | — | 3.52 s | 3.07 s | |

Notes:

- The sub-0.1 s cases are dominated by process start-up: the Python
  interpreter alone takes most of KrakenTools' time there.
- KrakenClip 4fa2517 trades memory for threads in `make-kreport` (per-thread
  count maps and 4 MB read ranges); its peak stays below 200 MB.
- Plain `reclassify` writes a Kraken output as large as its input and is
  bound by the disk: its runs spread from 1.2 s to 3.4 s for both commits, so
  the medians are noise.
- A single-member gzip file can only be inflated on one thread; BGZF input
  (`bgzip`, or KrakenClip's own `.gz` output) is inflated on all cores.

Parity on these inputs (`parity.txt`): `make_kreport`, `kreport2mpa`,
`kreport2krona`, `filter_bracken.out`, `extract_kraken_reads` and the body of
`combine_mpa` are byte-identical; `make_ktaxonomy` is byte-identical with
`--raw-ranks` (by default the 2025 NCBI `domain` rank is coded `D`, recoding 124
of 98,656 lines); Shannon diversity agrees to the 6 printed decimals; the
`combine_mpa` header names samples by file instead of `#1`, `#2`, …

## Reproducing

Everything lives under one folder, `BENCH_DIR` (by default the parent of
`scripts/`, so copying this folder somewhere with enough disk is enough):

```
BENCH_DIR/
  scripts/        this folder's scripts
  data/taxdump/   nodes.dmp and names.dmp from NCBI's taxdump.tar.gz
  krakentools/    a KrakenTools checkout
  venv/           Python with biopython and numpy (for KrakenTools)
  repo/           a KrakenClip clone (for build.sh)
  bin/            krakenclip-<rev> binaries
```

```bash
python3 -m venv venv && venv/bin/pip install biopython numpy
```

```bash
git clone https://github.com/jenniferlu717/KrakenTools krakentools
```

```bash
scripts/build.sh 8de4b5c 4fa2517
```

```bash
KC=bin/krakenclip-4fa2517 scripts/data.sh
```

```bash
BENCH_VERSIONS=8de4b5c,4fa2517 python3 -I scripts/bench.py
```

```bash
python3 -I scripts/export.py results
```

```bash
scripts/parity.sh bin/krakenclip-4fa2517
```

`data.sh` needs about 4.5 GB of disk and a few minutes; `bench.py` takes about
10 minutes with two KrakenClip versions. `bench.py CASE ...` runs only the
named cases and merges them into `summary.json`. On Linux `ru_maxrss` is read
as kilobytes, on macOS as bytes.
