# KrakenClip

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Rust](https://img.shields.io/badge/rust-1.86%2B-blue.svg)](https://www.rust-lang.org/)
[![Docker Pulls](https://img.shields.io/docker/pulls/hecrp/krakenclip.svg)](https://hub.docker.com/r/hecrp/krakenclip)
[![Docker Image Size](https://img.shields.io/docker/image-size/hecrp/krakenclip.svg)](https://hub.docker.com/r/hecrp/krakenclip)
[![CI](https://github.com/hecrp/KrakenClip/actions/workflows/ci.yml/badge.svg)](https://github.com/hecrp/KrakenClip/actions/workflows/ci.yml)
[![Maintenance](https://img.shields.io/badge/Maintained%3F-yes-green.svg)](https://github.com/hecrp/krakenclip/graphs/commit-activity)

KrakenClip is a high-performance command-line toolkit written in [Rust](https://www.rust-lang.org/) for processing [Kraken2](https://ccb.jhu.edu/software/kraken2/) reports, classification logs, Bracken tables, and sequence files. It is designed as a fast, dependency-free alternative for common post-processing workflows used in metagenomic pipelines.

KrakenClip implements functionality inspired by [KrakenTools](https://github.com/jenniferlu717/KrakenTools). Credit for the original ideas and workflows belongs to KrakenTools; if you use KrakenClip in your research, please also cite:

> Lu J, Rincon N, Wood DE, Breitwieser FP, Pockrandt C, Langmead B, Salzberg SL, Steinegger M. Metagenome analysis using the Kraken software suite. Nature Protocols, doi: 10.1038/s41596-022-00738-y (2022)

## Features

- **Standalone binary** with no runtime Python/Biopython/NumPy dependencies
- **Fast report parsing** with indexed taxonomy and flat streaming iterators; Kraken2 (6/8 columns) and KrakenUniq reports
- **Sequence extraction** from FASTA/FASTQ, including gzip, paired-end, and `--max`
- **Hierarchical MPA/Krona exports** with lineage paths compatible with KrakenTools semantics
- **Multi-sample abundance matrices** in TSV and BIOM (sparse/dense), long (tidy) tables for R/pandas, and **CAMI profiles** for OPAL benchmarking
- **Parallel report combination** (`combine-kreports`) with per-sample columns or aggregated output
- **Bracken filtering** and **alpha/beta diversity** (Shannon, Berger–Parker, Simpson, Fisher, richness, Pielou, Chao1; Bray–Curtis, Jaccard, Aitchison)
- **`make-kreport`** from classification logs + condensed taxonomy, and **`make-ktaxonomy`** to build that taxonomy
- **`filter-kreport`**: drop false-positive taxa by distinct minimizers (Kraken2 `--report-minimizer-data`) or unique k-mers (KrakenUniq), and contaminants seen in negative controls
- **`reclassify`**: re-call Kraken2 output at any `--confidence` offline, identical to re-running Kraken2
- **Rank-code repair**: domains that Kraken2 ≤ 2.1.6 reports as `R2` with NCBI's 2025 taxonomy are read as `D`, and the letterless codes of Kraken2 2.1.3 builds are fixed
- **Criterion benches** and synthetic generators for reports, Bracken tables, and logs
- **Docker multi-arch image** for x86_64 and ARM64

## Getting Started

### Prebuilt binaries

Each [release](https://github.com/hecrp/KrakenClip/releases) has binaries for Linux (x86_64 and aarch64, static: no glibc requirement), macOS (Apple silicon and Intel) and Windows (x86_64), with SHA-256 checksums:

```bash
curl -LO https://github.com/hecrp/KrakenClip/releases/download/v0.3.0/krakenclip-v0.3.0-x86_64-unknown-linux-musl.tar.gz
tar -xzf krakenclip-v0.3.0-x86_64-unknown-linux-musl.tar.gz
./krakenclip-v0.3.0-x86_64-unknown-linux-musl/krakenclip --version
```

On macOS, a binary downloaded with a browser is quarantined; `xattr -d com.apple.quarantine krakenclip` clears it (`curl` downloads are not quarantined).

### Bioconda

A recipe for [Bioconda](https://bioconda.github.io/) is in [`packaging/bioconda`](packaging/bioconda/README.md); once it is accepted:

```bash
conda install -c conda-forge -c bioconda krakenclip
```

### With Cargo

Building needs Rust 1.86 or newer and a C compiler (for the bundled mimalloc allocator; `--no-default-features` drops it).

```bash
cargo install --locked --git https://github.com/hecrp/KrakenClip --tag v0.3.0 krakenclip
```

### Install from source

```bash
git clone https://github.com/hecrp/KrakenClip.git
cd KrakenClip
cargo build --release --locked
./target/release/krakenclip --help
```

### Docker

```bash
docker build -t krakenclip .
docker run --rm -v /path/to/local/data:/data krakenclip analyze /data/report.txt
docker pull hecrp/krakenclip:latest
```

## Quick examples

```bash
# Inspect a Kraken2 report
krakenclip analyze sample.kreport --tax-id 562 --json sample.json

# Extract reads (optionally hierarchical / paired / gzip)
krakenclip extract reads.fastq.gz kraken.log \
  --output selected.fastq.gz \
  --taxids 2 \
  --include-children \
  --report sample.kreport

# Hierarchical MPA / Krona
krakenclip abundance-matrix sample.kreport --output sample.mpa --format mpa
krakenclip abundance-matrix sample.kreport --output sample.krona --format krona

# CAMI profile for OPAL (one section per report)
krakenclip abundance-matrix a.kreport b.kreport --output profiles.cami --format cami

# Combine reports with per-sample columns
krakenclip combine-kreports a.kreport b.kreport \
  --output combined.txt \
  --display-headers

# Bracken filter + diversity
krakenclip filter-bracken --input sample.bracken --output no_host.bracken --exclude 9606
krakenclip alpha-diversity --input no_host.bracken --type shannon
krakenclip beta-diversity --input s1.bracken s2.bracken --output beta.tsv --type bracken

# Rebuild a kreport from a classification log
krakenclip make-kreport \
  --log sample.kraken \
  --taxonomy taxonomy.txt \
  --output rebuilt.kreport
```

## Usage

```text
Commands:
  analyze             Analyzes a Kraken2 report
  extract             Extracts sequences based on Kraken2 results
  abundance-matrix    Abundance matrices / BIOM / MPA / Krona / CAMI / long tables
  combine-kreports    Combines multiple Kraken2 reports into one
  filter-bracken      Filters Bracken abundance tables
  filter-kreport      Drops taxa with weak k-mer evidence or found in controls
  alpha-diversity     Computes alpha diversity from Bracken output
  beta-diversity      Computes Bray–Curtis beta diversity
  make-kreport        Builds a Kraken report from a log + taxonomy
  make-ktaxonomy      Builds a make-kreport taxonomy from nodes.dmp/names.dmp
  reclassify          Re-calls Kraken2 output at a new confidence threshold
  generate-test-data  Generates synthetic reports/logs/Bracken tables
```

### Pipes: `-` for stdin and stdout

Any input or output path can be `-`, so commands compose with pipes:

```bash
kraken2 --db db reads.fq | krakenclip make-kreport -k - -t db.ktaxonomy -o - | head
zcat reads.fq.gz | krakenclip extract - sample.kraken --taxids 562 -o - | gzip > ecoli.fq.gz
krakenclip analyze sample.kreport --json - | jq .root.clade_reads
```

- Gzip input on stdin is detected from its magic bytes; output to `-` is never compressed (pipe it through `gzip`/`pigz`).
- Only one input and one output of a command may be `-`.
- Status messages ("written to …") go to stderr, so stdout carries only the data. `analyze` prints its summary to stdout, or to stderr with `--json -`; `alpha-diversity` prints the value to stdout.

### `analyze`

```bash
krakenclip analyze sample.kreport --tax-id 562 --json sample.json
```

### `extract`

Supports gzip inputs/outputs, paired-end (`--sequence2/--output2`), hierarchy (`--include-children/--include-parents` with `--report`), exclusion, statistics, and `--max`.

- Read IDs are matched the way Kraken2 writes them: the header up to the first whitespace, also trying it without a trailing `/1` or `/2`.
- Gzip output (`.gz` paths, for every command) is [BGZF](https://samtools.github.io/hts-specs/SAMv1.pdf), compressed in parallel: blocks of at most 64 KiB that record their size, and BGZF's EOF block at the end. `gzip -d`, zlib and Python's `gzip` read it as one stream, and htslib tools can index it, e.g. `samtools faidx reads.fa.gz` for random access to extracted reads.
- Logs written with `kraken2 --use-names` (`Name (taxid N)`) are accepted.
- `--max N` writes the first N selected records in input order (also with `--exclude`) and stops reading there.
- Paired files are read in lockstep; mismatched mate IDs abort with an error.

### `abundance-matrix`

| Format | Behavior |
|--------|----------|
| `tsv` | Taxon × sample matrix at a selected rank (`--level`, default `S`) |
| `biom` | BIOM 1.0.0 JSON; sparse by default (`--biom-matrix-type`) |
| `mpa` | `kreport2mpa.py` output (`d__Bacteria\|p__Proteobacteria\|...`); several reports are merged like `combine_mpa.py` |
| `krona` | `kreport2krona.py` output (`k__Bacteria\tp__...`, direct reads; single report) |
| `long` | Long (tidy) table: one row per sample and taxon, with parent taxid, rank, name, clade/direct reads and percentage of all reads (all ranks, or one with `--level`) |
| `cami` | [CAMI Bioboxes profile](https://github.com/bioboxes/rfc/tree/master/data-format) 0.10.0, the input of [OPAL](https://github.com/CAMI-challenge/OPAL); one section per report |

MPA/Krona options: `--intermediate-ranks`, `--percentages`, `--keep-spaces`, `--display-header`.

CAMI profiles list every taxon at a CAMI rank with its lineage (`TAXPATH`, `TAXPATHSN`) and the percentage of reads in its clade:

```text
@SampleID:sample
@Version:0.10.0
@Ranks:superkingdom|phylum|class|order|family|genus|species

@@TAXID	RANK	TAXPATH	TAXPATHSN	PERCENTAGE
10699	family	10239|||28883|10699	Viruses|||Caudovirales|Siphoviridae	16.100179
```

- Rank codes `D`, `P`, `C`, `O`, `F`, `G`, `S` become superkingdom … species. Other taxa (`K`, `R1`, `S1`, …) are not written, and ranks missing from a lineage are left empty (`||`), as the format requires.
- Percentages are of classified reads, so reads that stop above a rank leave that rank's sum below 100. With `--include-unclassified` they are of all reads; `--min-abundance` drops taxa below a percentage.
- SampleIDs are the sample names (see [Sample names](#sample-names)) reduced to `[A-Za-z0-9._]` (`sample_<n>` for stdin). `|` and tabs in taxon names become `_`.
- Profiles load in OPAL 1.0.14, and OPAL scores a profile against itself with zero L1 and UniFrac error.

MPA and Krona output is byte-identical to KrakenTools (see [Testing](#testing)). A single-report MPA gets the `#Classification` header only with `--display-header`; a merged table always has it, with each sample named after its report file (what `combine_mpa.py` shows for tables written with `--display-header`). Non-traditional ranks (`R1`, `S1`, ...) become `x__` levels and are only written with `--intermediate-ranks`; in Krona their direct reads go to the nearest traditional ancestor.

Reports with the 8-column `--report-minimizer-data` layout are accepted everywhere, and so are KrakenUniq reports (`%`, `reads`, `taxReads`, `kmers`, `dup`, `cov`, `taxID`, `rank`, `taxName`): the column layout is detected per line, `#` comment and `%` header lines are skipped, and rank names are converted to Kraken codes (`species` → `S`, `kingdom` → `K`, `superkingdom`/`domain` → `D`, unranked taxa → `R1`, `G1`, … from their parent, taxid 1 → `R`, taxid 0 → `U`). KrakenUniq MPA output is byte-identical to `kreport2mpa.py`; with `--intermediate-ranks` KrakenClip does not list root as `x__root`, and Krona output keeps the unclassified reads, which KrakenTools drops for KrakenUniq input. `combine-kreports` mixes KrakenUniq and Kraken2 reports (`combine_kreports.py` fails on KrakenUniq reports).

#### Sample names

`abundance-matrix` (TSV, BIOM, long and CAMI), `beta-diversity` and the Python bindings name samples with one rule: the file name without its extension, `sample_<n>` for stdin (`-`) or a path without a usable stem (`n` is the 1-based position of the input), and `_<n>` added to a name an earlier input already has, repeated until the name is free. So `a/r.kreport b/r.kreport c/r_2.kreport` give `r`, `r_2` and `r_2_3`, and no two inputs share a label. (MPA and Krona keep KrakenTools' naming by report file.)

### `combine-kreports`

Output is byte-identical to `combine_kreports.py`:

- `#` header lines (sample count, total reads, one `#S1<TAB>file` line per report, column names); `--no-headers` drops them (`--display-headers` is the default)
- `tot_all`/`tot_lvl` plus one `_all`/`_lvl` pair per sample; `--only-combined` keeps only the totals
- `--sample-names a,b,...` replaces the default `S1`, `S2`, ...
- Reports are parsed in parallel; the merged tree is emitted depth-first with children sorted by total clade reads

### `filter-bracken`

```bash
krakenclip filter-bracken --input sample.bracken --output filtered.bracken --include 562,1280
krakenclip filter-bracken --input sample.bracken --output filtered.bracken --exclude 9606
```

Recalculates `fraction_total_reads` over retained `new_est_reads` and sorts by abundance (ties keep the input order), like `filter_bracken.out.py`.

### `alpha-diversity`

Metrics: `shannon`, `berger-parker`, `simpson`, `inverse-simpson`, `fisher` (or the KrakenTools codes `Sh`, `BP`, `Si`, `ISi`, `F`; `--alpha`/`-a` and `--filename`/`-f` are accepted as in `alpha_diversity.py`), plus `observed` (richness), `pielou` (evenness, Shannon / ln richness) and `chao1` (bias-corrected: S + F1(F1 − 1) / (2(F2 + 1))). The new metrics are checked against scikit-bio.

```bash
krakenclip alpha-diversity --input sample.bracken --type shannon
```

### `beta-diversity`

```bash
krakenclip beta-diversity --input a.bracken b.bracken --output beta.tsv --type bracken
krakenclip beta-diversity --input a.kreport b.kreport --output beta.tsv --type kreport --level S
krakenclip beta-diversity --input table.tsv --output beta.tsv --type tsv --cols 0,1
```

`--metric` selects the distance: `braycurtis` (default, as KrakenTools, three decimals), `jaccard` (presence/absence) or `aitchison`, the Euclidean distance between centred log-ratio (CLR) transforms, which treats profiles as compositions and is not driven by sequencing depth. For Aitchison, `--pseudocount` (default 1) is added to every count of the taxa seen in any sample before the CLR; results are checked against scikit-bio's `clr`. Jaccard and Aitchison are written with six decimals.

```bash
krakenclip beta-diversity --input *.bracken --output aitchison.tsv --metric aitchison --pseudocount 0.5
```

Samples are named as in `abundance-matrix` (see [Sample names](#sample-names)).

Samples are loaded in parallel; pairs are computed on the upper triangle.

Values match `beta_diversity.py`: kreports are compared on direct reads, and `--level` (`S`, `G`, `F`, `O`, ... or `all`, the default) keeps the rows whose rank code starts with it (`S` also keeps `S1`), for kreports and Bracken tables. The matrix is written as a labelled TSV instead of KrakenTools' stdout layout. With `--type tsv`, categories are matched across files by their exact text.

### `make-kreport`

Requires a condensed taxonomy file in `make_ktaxonomy.py` format (`taxid\t|\tparent\t|\trank\t|\tlevel\t|\tname`).

```bash
krakenclip make-kreport --log sample.kraken --taxonomy taxonomy.txt -o sample.kreport
krakenclip make-kreport --log sample.kraken --taxonomy taxonomy.txt -o sample.kreport --use-read-len
```

Counts are aggregated from the log without storing read IDs. The report is byte-identical to `make_kreport.py`: only taxa with reads, children sorted by clade reads, `%6.2f` percentages. Differences: taxids missing from the taxonomy are reported under root with rank `-` and a warning (KrakenTools aborts), and with `--use-read-len` percentages are relative to the total length (KrakenTools divides by the number of reads).

### `filter-kreport`

Drops report taxa with too little k-mer evidence, the usual false positives of k-mer classifiers (many reads, few distinct minimizers):

```bash
kraken2 --db db --report-minimizer-data --report sample.kreport reads.fq > /dev/null
krakenclip filter-kreport sample.kreport -o sample.filtered.kreport \
  --min-distinct-minimizers 1000 --ranks S
```

- Thresholds: `--min-distinct-minimizers` (column 5 of a `--report-minimizer-data` report, or KrakenUniq's unique k-mers), `--min-reads` (clade reads) and `--min-distinct-per-read`. `--ranks S,G` restricts filtering to those rank codes (`S` also covers `S1`, …); unclassified and root are always kept.
- A taxon is dropped when it fails and no descendant is kept; its direct reads move to its nearest kept ancestor, so clade counts, percentages and the total are unchanged. Kept lines are copied byte for byte except for the direct-read column.
- Thresholds depend on the database, read length and sequencing depth: calibrate them with negative controls rather than reusing published values.

Negative controls (extraction blanks, no-template controls) remove contamination from reagents and the lab:

```bash
krakenclip filter-kreport sample.kreport -o sample.clean.kreport \
  --control blank1.kreport --control blank2.kreport --control-fold 10 --ranks S
```

- A taxon is kept only if its share of the sample's reads (clade reads over all reads, unclassified included) is at least `--control-fold` (default 1) times its highest share in any control: the reads-per-million ratio used in clinical metagenomics. Taxa absent from the controls pass.
- Controls may be Kraken2 or KrakenUniq reports and combine with the thresholds above; dropped taxa move their reads to kept ancestors in the same way.

### `reclassify`

Re-calls Kraken2 per-read output at a new `--confidence` without classifying again: the k-mer hit list Kraken2 writes for each read holds everything its `ResolveTree` uses, so with the database taxonomy the call can be recomputed for any threshold (the approach of StringMeUP and Conifer). Classify once at a low confidence, then explore thresholds in seconds:

```bash
kraken2 --db db --confidence 0 reads.fq --output sample.c0.kraken
krakenclip make-ktaxonomy --nodes db/taxonomy/nodes.dmp --names db/taxonomy/names.dmp \
  --seqid2taxid db/seqid2taxid.map -o db.ktaxonomy
krakenclip reclassify -k sample.c0.kraken -t db.ktaxonomy -c 0.1 -o sample.c0.1.kraken \
  --report sample.c0.1.kreport --scores sample.scores.tsv
```

- The output is Kraken2's per-read format (`--use-names` columns are kept), byte-identical to running Kraken2 with that `--confidence`: the tests compare it with real Kraken2 2.1.3 runs, single and paired, at thresholds from 0.1 to 1.
- The algorithm follows Kraken2's `classify.cc`: the total counts every k-mer, ambiguous (`A`) ones included; the call is the hit taxon with the highest root-to-taxon score (the LCA on ties), which then climbs its lineage until its clade holds `ceil(confidence × total)` k-mers.
- `--report` writes a `make-kreport`-style report of the new calls; `--scores` writes a TSV with each read's original and new taxon and their confidence (k-mers in the clade / total), for choosing a threshold.
- Reads Kraken2 left unclassified stay unclassified: `--minimum-hit-groups` counts distinct minimizers, which the output does not record. So thresholds can be raised, but not lowered below the one Kraken2 ran with.
- Kraken2 2.18's `*` marks in hit lists are accepted.

### `make-ktaxonomy`

Builds the condensed taxonomy for `make-kreport` from a Kraken database's taxonomy and sequence map, like `make_ktaxonomy.py`:

```bash
krakenclip make-ktaxonomy --nodes db/taxonomy/nodes.dmp --names db/taxonomy/names.dmp \
  --seqid2taxid db/seqid2taxid.map -o db.ktaxonomy
```

Output is byte-identical to `make_ktaxonomy.py`, except that NCBI's 2025 `domain` rank is coded `D` like `superkingdom` (see below); `--raw-ranks` restores the KrakenTools output exactly.

### Rank codes: NCBI 2025 domains and Kraken2 2.1.3

In 2025 NCBI renamed the `superkingdom` rank to `domain` (Bacteria, Archaea, Eukaryota); Viruses became `acellular root` and *cellular organisms* `cellular root`. Kraken2 up to 2.1.6, the prebuilt indexes built with it and `make_ktaxonomy.py` only know `superkingdom`, so they code the domains as unranked `R2` and the unranked levels below them as `R3`, `R4`, …. Domain-level filters then return nothing and MPA/Krona lineages lose their `d__` level (Kraken2 2.17 fixed this by mapping both ranks to `D`; [DerrickWood/kraken2#991](https://github.com/DerrickWood/kraken2/issues/991)).

KrakenClip recodes such reports and taxonomies as it reads them: a domain coded `R<n>` (taxid 2, 2157 or 2759, or named Bacteria/Archaea/Eukaryota) becomes `D`, and the `R<m>` levels in its subtree become `D<m-n>`, which is what Kraken2 ≥ 2.17 writes. Reports that already use `D` are unchanged. As in Kraken2 2.17, Viruses stay unranked (`R1`), so with a 2025 taxonomy there is no `d__Viruses` level. The global `--raw-ranks` flag turns the recoding off (`krakenclip --raw-ranks ...`).

Separately, Kraken2 2.1.3 builds rank codes with undefined behaviour (`string rank_str(&rank_code, 0, 1)`, fixed in 2.1.5), and some builds, among them the Ubuntu 24.04 package, write `1` instead of `R1` and an empty code for Bacteria/Archaea/Eukaryota/Viruses. KrakenClip always repairs those codes (`--raw-ranks` does not turn this off): a digits-only code takes its parent's letter and an empty one on those taxa becomes `D`.

### `generate-test-data`

```bash
krakenclip generate-test-data -o report.txt -l 100000 -t dense
krakenclip generate-test-data -o sample.bracken -l 100000 -t bracken
krakenclip generate-test-data -o sample.log -l 1000000 -t log --seed 42
```

`--seed` makes the output reproducible (same seed, same file); the benchmarks use a fixed seed.

## Performance

Design invariants:

- streaming I/O with large buffers and optional gzip
- gzip off the main thread: decompression runs in a reader thread, compression in parallel blocks; the zlib backend is zlib-rs
- `extract` keeps selected read IDs as raw bytes in one arena with a foldhash table, and reuses its record buffers (no allocation per read)
- mimalloc as the global allocator (default `mimalloc` feature; build with `--no-default-features` to use the system allocator)
- numeric taxids and early filtering
- flat kreport iteration when a full tree is unnecessary
- Rayon for multi-file workloads (abundance, combine, beta, MPA merge), for taxonomy dumps and
  uncompressed Kraken output (read in parallel ranges), and for BGZF input (blocks inflated on all cores)
- no heavy numeric dependencies

```bash
cargo bench --bench parsing_benchmark -- --quick
cargo bench --bench pipeline_benchmark -- --quick
```

Benchmarks cover report parsing, extract, abundance/BIOM, MPA/Krona lineage export, Bracken filter/alpha, beta diversity, combine-kreports, make-kreport, and reclassify.

End-to-end timings and peak memory against the KrakenTools scripts, with the scripts that produce them and CSV files for charts, are in [`benchmarks/`](benchmarks/README.md), with tables and charts per run in [`benchmarks/results/`](benchmarks/results/README.md). On an Apple M4 Pro, KrakenClip is 20–45× faster on the large inputs (`make_ktaxonomy`, `make_kreport`, `extract_kraken_reads`, `combine_kreports`, `combine_mpa`) and 73× on beta diversity of 200 samples.

## Library usage

```bash
cargo run --example basic_usage -- tests/fixtures/report_a.txt
```

Public modules include `krk_parser`, `lineage`, `long_table`, `cami`, `bracken`, `diversity`, `combine`, `confidence`, `ktaxonomy`, `ktaxonomy_builder`, `ranks`, `kreport_builder`, `logkrk_parser`, `report_filter`, `sequence_processor`, `abundance_matrix`, and `biom`.

## Python

The `python/` directory holds the `krakenclip` Python package: the same Rust code, called in-process (PyO3, one abi3 wheel per platform for Python 3.11+). It is not published to PyPI yet; build it from source:

```bash
pip install maturin
maturin develop --profile dev --manifest-path python/Cargo.toml    # fast debug build, into the active virtualenv
pip install ./python                                               # optimized install
maturin build --profile release-python --manifest-path python/Cargo.toml   # an optimized wheel, in target/wheels
```

Optimized builds use the `release-python` profile (the default in `python/pyproject.toml`): it unwinds on panic, so a Rust panic raises an exception instead of aborting the interpreter, whereas `[profile.release]` (the CLI) aborts. Do not pass `--release`: the build refuses to compile with an aborting profile.

```python
import krakenclip as kc

# Reports as tables (pandas is optional: pip install krakenclip[pandas])
df = kc.long_table_df(["a.kreport", "b.kreport"], level="S")   # tidy rows per sample and taxon
matrix = kc.abundance_matrix_df(["a.kreport", "b.kreport"])    # taxa x samples, percentages

# Diversity
kc.alpha_diversity_bracken("a.bracken", metric="shannon")
samples, distances = kc.beta_diversity(["a.bracken", "b.bracken"], metric="aitchison")

# Re-call Kraken2 output at a new confidence, offline
kc.reclassify("sample.kraken", "db.ktaxonomy", "sample_c0.5.kraken", confidence=0.5)
```

Without pandas, `long_table`, `abundance_matrix`, `cami_profile`, `read_report`, `alpha_diversity` and `beta_diversity` return plain Python objects (column-oriented dicts, lists, `str`); `pandas.DataFrame(kc.long_table(paths))` also works. Paths may be `str` or `pathlib.Path`; calls release the GIL while Rust works, so they can run from several threads. Missing files raise `FileNotFoundError`, bad arguments `ValueError`, and malformed input `krakenclip.KrakenClipError` (a `ValueError`).

`kc.set_raw_ranks(True)` is the Python equivalent of `--raw-ranks` (see [Rank codes](#rank-codes-ncbi-2025-domains-and-kraken2-213)). It is process-wide, so do not toggle it while other threads are calling the module.

Run the Python tests (they use the repository fixtures and, for the parity checks, the CLI built with `cargo build`):

```bash
pip install maturin pytest pandas
maturin develop --profile dev --manifest-path python/Cargo.toml
pytest python/tests
```

## Compatibility with KrakenTools

Implemented from public behavior of KrakenTools (not by copying GPL code) and checked against real KrakenTools outputs: `tests/krakentools_parity.rs` compares KrakenClip with reference files produced by KrakenTools on the fixtures in `tests/fixtures/krakentools/`.

| KrakenTools | KrakenClip | Parity |
|-------------|------------|-------|
| `extract_kraken_reads.py` | `extract` | Identical records (single, paired, children/parents, exclude, `--max`). Input format is preserved instead of FASTA by default, i.e. like `--fastq-output` for FASTQ input; FASTA records are not re-wrapped at 60 columns |
| `kreport2mpa.py` / `combine_mpa.py` | `abundance-matrix --format mpa` | Byte-identical |
| `kreport2krona.py` | `abundance-matrix --format krona` | Byte-identical (single report) |
| `combine_kreports.py` | `combine-kreports` | Byte-identical (`--sample-names` is comma-separated) |
| `filter_bracken.out.py` | `filter-bracken` | Byte-identical (`--include`/`--exclude` are comma-separated) |
| `alpha_diversity.py` | `alpha-diversity` | Same values (prints only the number); Fisher's alpha counts only taxa with reads |
| `beta_diversity.py` | `beta-diversity` | Same values for bracken/kreport; also reads 8-column kreports, which KrakenTools misreads |
| `make_kreport.py` | `make-kreport` | Byte-identical (see `make-kreport` for the two deliberate differences) |
| `make_ktaxonomy.py` | `make-ktaxonomy` | Byte-identical; `domain` is also coded `D` unless `--raw-ranks` |
| `fix_unmapped.py` | — | Not implemented |

## Testing

```bash
cargo test --locked
cargo clippy --locked --all-targets --all-features -- -D warnings
cargo bench --locked --no-run
```

The Python bindings are tested separately (see [Python](#python)).

Fixtures under `tests/fixtures/` cover reports, logs, FASTA/FASTQ, Bracken, and condensed taxonomy.

`tests/krakentools_parity.rs` runs every KrakenTools-equivalent command on `tests/fixtures/krakentools/` and compares the result with the output of the real KrakenTools scripts stored in `tests/fixtures/krakentools/expected/` (the KrakenTools commit is in `expected/KRAKENTOOLS_VERSION`). The fixtures include 6- and 8-column Kraken2 reports, a KrakenUniq report, pre-2025 and 2025 NCBI taxonomy dumps, intermediate ranks (`R1`, `D1`, `S1`, `K`) and sibling ties. To regenerate the references (needs Python with biopython, numpy and scipy):

```bash
KRAKENTOOLS_DIR=/path/to/KrakenTools PYTHON=python3 tests/krakentools/generate_expected.sh
```

`tests/fixtures/kraken2/` holds real Kraken2 output (version in `KRAKEN2_VERSION`) for the same simulated reads at several `--confidence` thresholds, single and paired, used to check `reclassify` against Kraken2 itself. `tests/kraken2/generate_expected.sh` rebuilds the tiny database from simulated genomes on the NCBI fixture taxonomy and regenerates them (needs `kraken2` and `python3`).

## License

MIT
