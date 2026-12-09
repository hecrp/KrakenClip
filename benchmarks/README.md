# End-to-end benchmarks

Whole-command timings of KrakenClip and the KrakenTools Python scripts on the
same synthetic data, built on the real NCBI taxonomy. Every run records wall
time, CPU time and peak resident memory. The Criterion benches in `../benches`
measure library functions; this suite measures what a user waits for.

**Results: [`results/`](results/README.md)**, an index of the runs with the
latest charts and tables. Each run has its own folder,
`results/<date>-<machine>/`:

| file | contents |
| --- | --- |
| `README.md` | tables (vs KrakenTools, between KrakenClip versions, CPU use), charts, parity, notes, method and dataset |
| `charts/*.svg` | speedup over KrakenTools, wall time, peak memory, KrakenClip versions (light and dark) |
| `runs.csv` | one row per timed run: `case, impl, rep, ok, wall_s, cpu_s, rss_mb, load` |
| `summary.csv` | per case and implementation: `n, median_s, min_s, max_s, cpu_s, peak_rss_mb`, and `krakentools_speedup` / `krakentools_rss_ratio` (KrakenTools value ÷ this one) where KrakenTools has an equivalent |
| `summary.json`, `summary.md` | the same summary as written by `bench.py` |
| `meta.json` | machine, versions, method, dataset and notes |
| `parity.txt` | output comparison against KrakenTools on the same inputs |
| `bench.log` | console log of the run |

`impl` is `krakentools` or `kc-<commit>`. Cases without a `krakentools` row
have no KrakenTools equivalent (gzip/BGZF input, `reclassify`, abundance
matrices); they compare KrakenClip commits.

## Scripts

| script | does |
| --- | --- |
| `scripts/gen.py` | generates the synthetic database, reads and samples (stdlib only, fixed seed) |
| `scripts/data.sh` | runs `gen.py`, builds the taxonomy and the per-sample reports, makes the gzip/BGZF copies |
| `scripts/build.sh` | builds `bin/krakenclip-<rev>` for each KrakenClip revision |
| `scripts/bench.py` | times every case; appends to `results/runs.jsonl`, writes `results/summary.{json,md}` |
| `scripts/export.py` | turns those into `runs.csv` and `summary.csv` |
| `scripts/parity.sh` | compares the outputs of KrakenTools and KrakenClip |
| `scripts/report.py` | writes each run's `README.md` and `charts/`, and the index `results/README.md` |
| `scripts/mkbgzf.py` | BGZF compression with Biopython, as `bgzip` |

## Reproducing a run

Everything lives under one folder, `BENCH_DIR` (by default this one, the parent
of `scripts/`; `data/`, `bin/` and the working files in `results/` are not
tracked):

```
BENCH_DIR/
  scripts/        the scripts above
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
scripts/parity.sh bin/krakenclip-4fa2517 > results/parity.txt
```

Then move `runs.csv`, `summary.*`, `parity.txt` and the console log into a new
`results/<date>-<machine>/` folder, write its `meta.json` (copy the previous
one and update the machine, versions and notes), and run:

```bash
python3 -I scripts/report.py
```

`data.sh` needs about 4.5 GB of disk and a few minutes; `bench.py` takes about
10 minutes with two KrakenClip versions. `bench.py CASE ...` runs only the
named cases and merges them into `summary.json`. On Linux `ru_maxrss` is read
as kilobytes, on macOS as bytes.
