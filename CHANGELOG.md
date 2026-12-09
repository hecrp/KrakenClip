# Changelog

All notable changes to KrakenClip are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and versions follow
[Semantic Versioning](https://semver.org/) (before 1.0, a minor version may
change the command line or the library API).

## [0.3.0] - 2026-12-09

The first tagged release, with prebuilt binaries. It covers every KrakenTools
script except `fix_unmapped.py`, with outputs checked byte for byte against
KrakenTools, and is 20–73× faster than KrakenTools on large inputs
([benchmarks](https://github.com/hecrp/KrakenClip/blob/main/benchmarks/results/README.md)).

### Added

- `combine-kreports` (`combine_kreports.py`), `make-kreport`
  (`make_kreport.py`) and `make-ktaxonomy` (`make_ktaxonomy.py`).
- `reclassify`: re-calls Kraken2 output at a new `--confidence` offline,
  identical to re-running Kraken2, with optional report and per-read scores.
- `filter-kreport`: drops taxa with too few distinct minimizers
  (`--report-minimizer-data`) or unique k-mers (KrakenUniq), and taxa explained
  by negative controls.
- `abundance-matrix` outputs: MPA (`kreport2mpa.py`, `combine_mpa.py`), Krona
  (`kreport2krona.py`), long (tidy) tables and CAMI profiles for OPAL.
- Diversity: richness, Pielou and Chao1 (alpha); Jaccard and Aitchison (beta).
- KrakenUniq reports and 8-column Kraken2 reports are accepted everywhere.
- NCBI's 2025 `domain` rank is coded `D` (as Kraken2 2.17 does) and the
  letterless rank codes of Kraken2 2.1.3 builds are repaired; `--raw-ranks`
  keeps the codes as written.
- `-` reads standard input or writes standard output on every path.
- `.gz` outputs are written as BGZF (readable by `gzip`, `bgzip` and htslib).
- Python bindings (`python/`, PyO3), built as wheels in CI (not yet on PyPI).
- KrakenTools parity tests against reference outputs, Kraken2 reference
  outputs for `reclassify`, and an end-to-end benchmark suite against
  KrakenTools with saved results and charts (`benchmarks/`).
- Prebuilt binaries for Linux (x86_64, aarch64; static), macOS (arm64,
  x86_64) and Windows (x86_64) on every release, and a Bioconda recipe.
- Every subcommand has a one-line description in `--help`.

### Changed

- BGZF input (`bgzip`, or KrakenClip's own `.gz` output) is inflated on all
  cores: `make-kreport` on a 10 M-read BGZF file takes 0.36 s instead of 2.0 s.
- `make-kreport` and the taxonomy dumps of `make-ktaxonomy` are read on all
  threads.
- Gzip input is inflated, and gzip output compressed, off the main thread.
- MPA merging, abundance matrices and `combine-kreports` stream report by
  report in bounded memory (200 reports: 210–310 MB instead of 760 MB–1 GB).
- `extract` keeps read IDs in one arena and reuses its buffers; mimalloc is
  the global allocator (default `mimalloc` feature).
- Ties in `filter-bracken` keep their input order, as `filter_bracken.out.py`.
- Repeated sample names get distinct labels everywhere.

### Fixed

- Correctness bugs found in a code audit, and outputs aligned with KrakenTools
  where they differed.
- `analyze` exits quietly when its standard output is closed.

### Security

- `serde_json` 1.0.157 (RUSTSEC-2026-0649, RUSTSEC-2026-0650,
  RUSTSEC-2026-0659); the vulnerable float parser was removed earlier.

## [0.2.0] - 2025-03-12

Extraction hierarchy options, abundance matrices and BIOM output, Docker image.
Not tagged.

[0.3.0]: https://github.com/hecrp/KrakenClip/releases/tag/v0.3.0
