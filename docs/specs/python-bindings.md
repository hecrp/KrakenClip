# Spec: Python bindings for KrakenClip

Status: ready to start · Scope: first release (v0.1 of the bindings) · Owner: unassigned

## 1. Goal

Make KrakenClip usable as a Python library (`import krakenclip`), calling the
Rust code in-process instead of shelling out to the CLI and re-parsing its
files. Target users write Jupyter notebooks, pandas/scikit-bio analyses and
Snakemake scripts, and today import KrakenTools' Python modules for the same
jobs.

Done means: `pip install` of a locally built wheel gives a `krakenclip`
module whose functions return the same numbers and rows as the CLI on the
repository fixtures, with tests proving it, built and tested in CI.

## 2. Non-goals (this round)

- Publishing to PyPI or creating any release/publishing workflow, tokens or
  accounts. CI only builds wheels and runs tests.
- Arrow/Parquet output, a hard NumPy or pandas dependency (pandas is an
  optional extra, see 5.4).
- Bindings for every CLI command (see the phase list in 6).
- Changing CLI behaviour or output. Every existing test must stay green
  byte for byte, notably `tests/krakentools_parity.rs`.
- Timing benchmarks: do not run benchmarks or report timings unless the
  maintainer asks.

## 3. Repository context the implementer must know

- Single crate `krakenclip` (lib + `src/main.rs` binary), Rust edition 2021,
  MSRV **1.86**. CI (`.github/workflows/ci.yml`) runs, with toolchain 1.86:
  `cargo fmt --all -- --check`,
  `cargo clippy --locked --all-targets --all-features -- -D warnings`,
  `cargo test --locked`, `cargo bench --locked --no-run`, a release build,
  a Docker build, and `rustsec/audit-check`. Run clippy with the 1.86
  toolchain locally (`cargo +1.86 clippy ...`): newer clippy versions accept
  code that CI's rejects.
- `[lints.rust] unsafe_code = "forbid"` in the root crate. Keep it there.
- `[profile.release]` sets `panic = 'abort'`. In a Python extension a panic
  would then kill the interpreter instead of raising an exception (see 4.2).
- `mimalloc` is the global allocator only in `src/main.rs` (feature
  `mimalloc`). The library sets no allocator; the extension must not set one
  either (Python owns the process).
- Process-wide state: `ranks::set_domain_recoding(bool)` (an `AtomicBool`,
  default on; the CLI's `--raw-ranks` turns it off) controls whether
  NCBI-2025 domains coded `R2` are recoded to `D`. See 5.5.
- The library is mostly path-based (`&str` paths, `-` = stdin/stdout,
  `.gz` input detected by magic bytes, `.gz` output written as BGZF). Many
  functions only write files; 4.3 lists the small core refactors needed to
  get rows in memory.
- Error types are mixed: `Box<dyn Error>`, `std::io::Error`,
  `KrakenParseError`, `BrackenError`, `AbundanceMatrixError`, `BiomError`.
- Fixtures: `tests/fixtures/` (Kraken2 2.1.3 output and reports in
  `tests/fixtures/kraken2/`, KrakenTools inputs/expected outputs in
  `tests/fixtures/krakentools/`, a CAMI profile in `tests/fixtures/cami/`).

## 4. Architecture

### 4.1 Layout

Turn the repository into a Cargo workspace whose root package stays the
current crate, and add one member:

```
Cargo.toml                 # add [workspace] members = [".", "python"] + profile (4.2)
python/
  Cargo.toml               # crate `krakenclip-python`, lib crate-type ["cdylib"]
  pyproject.toml           # build-backend = "maturin"
  src/lib.rs               # PyO3 module `krakenclip._krakenclip`
  krakenclip/              # pure-Python package (maturin "python-source")
    __init__.py            # re-exports, docstrings, optional pandas helpers
    __init__.pyi           # type stubs for the native module
    py.typed
  tests/                   # pytest, reading ../tests/fixtures
```

- With a root package, plain `cargo build/test/clippy` at the root keeps
  building only `krakenclip`, so the existing CI jobs are unaffected. The
  shared `Cargo.lock` gains the PyO3 dependencies and must be committed
  (`--locked`).
- `krakenclip-python` depends on `krakenclip = { path = "..",
  default-features = false }` (no mimalloc).
- Use the latest stable PyO3 and maturin. Read PyO3's migration guide for
  the current names of the GIL APIs (`allow_threads`/`with_gil` were renamed
  in recent releases) and use whatever the chosen version provides.
- Build abi3 wheels (one wheel per platform for all supported Pythons).
  Minimum Python: 3.11 unless the maintainer says otherwise (3.10 reached end
  of life in October 2026).

### 4.2 Panics and unsafe code

- Add a dedicated profile in the root `Cargo.toml`, used only for wheels:

  ```toml
  [profile.release-python]
  inherits = "release"
  panic = "unwind"
  ```

  and build with `maturin build --profile release-python`. Do not change
  `[profile.release]` (the CLI keeps `panic = 'abort'`). Profiles are
  workspace-wide, so this must live in the root manifest.
- `krakenclip-python` must not use `forbid(unsafe_code)` (PyO3's macros
  expand to code the lint rejects, and `forbid` cannot be relaxed). Write no
  `unsafe` by hand; if `deny(unsafe_code)` works with the PyO3 version used,
  set it, otherwise leave a comment explaining why the lint is off.

### 4.3 Core refactors (in `krakenclip`, behaviour-preserving)

Keep logic in the core crate; the bindings only convert types. Needed for
phase 1:

1. `long_table`: split `write_long_table` into
   `pub fn long_table_rows(samples: &[(String, Vec<FlatTaxon>)], rank: Option<&str>) -> Vec<LongRow>`
   (`LongRow { sample, taxid, parent_taxid: Option<u32>, rank, name, clade_reads, direct_reads, percentage: f64 }`)
   and a writer that formats those rows. The TSV output must stay identical
   (`abundance_matrix_writes_long_tables` covers it).
2. Sample naming: `cli::sample_jobs` (file stem, `sample_<n>` for stdin,
   `_<n>` suffix for duplicates) is private to the CLI; move it to a public
   library function so Python names samples exactly like the CLI.

Anything else that would duplicate core logic in the bindings should become
a small public core function instead, with a Rust unit test.

Optional, not required: put the CLI module and its CLI-only dependencies
(`clap`, `colored`, `memory-stats`) behind a default `cli` feature so the
extension does not compile them. Only do it if it does not complicate the
existing build and CI.

### 4.4 Conversions and threading

- Paths: accept `str | os.PathLike` (`pathlib.Path`); non-UTF-8 paths raise
  `ValueError`. `-` keeps its stdin/stdout meaning only where the core
  supports it; document it.
- Return plain Python objects from the native module: ints, floats, str,
  lists, dicts, and `#[pyclass]` row types with read-only attributes and a
  useful `__repr__`. Tables are returned column-oriented
  (`dict[str, list]`), which `pandas.DataFrame(...)` and
  `polars.DataFrame(...)` accept without copying logic in Python.
- Every call that reads files or computes over many rows releases the GIL
  while the Rust code runs, so rayon parallelism and other Python threads
  keep working. Convert inputs to owned Rust values before releasing it and
  build Python objects after re-acquiring it.

### 4.5 Errors

Map errors to exceptions in one place (a `fn to_py_err(...)`):

| Rust error | Python exception |
|------------|------------------|
| `io::Error` with `NotFound` | `FileNotFoundError` |
| `io::Error` with `PermissionDenied` | `PermissionError` |
| other `io::Error` | `OSError` |
| invalid arguments (bad metric, confidence outside 0..=1, unknown rank) | `ValueError` |
| malformed input files (`KrakenParseError::MalformedLine`, `BrackenError` parse errors, report parse failures) | `krakenclip.KrakenClipError` (subclass of `ValueError`) |

For `Box<dyn Error>`, downcast to `io::Error` first; otherwise use
`KrakenClipError` with the error's message. Validate arguments in the
bindings before calling the core, so bad input never reaches a `panic!`.

## 5. Python API (phase 1)

Names and signatures below are the contract; keep them unless there is a
concrete reason, and then record the change in this file. All functions
have docstrings and entries in `__init__.pyi`.

### 5.1 Reports

```python
krakenclip.read_report(path) -> list[ReportRow]
```

`ReportRow` (`#[pyclass(frozen)]`): `taxid: int`, `parent_taxid: int | None`,
`rank: str` (normalized Kraken code, as every CLI command sees it), `name`,
`depth: int`, `clade_reads: int`, `direct_reads: int`, `percentage: float`
(the report's column). Built from `krk_parser::collect_flat_taxons`; Kraken2
6/8-column and KrakenUniq reports are all accepted, like in the CLI.

### 5.2 Tables

```python
krakenclip.long_table(paths, sample_names=None, level=None) -> dict[str, list]
krakenclip.abundance_matrix(paths, level="S", proportions=True,
                            min_abundance=0.0, include_unclassified=False)
    -> dict  # {"taxid": [...], "name": [...], "rank": [...], "samples": [...], "values": [[...]]}
krakenclip.cami_profile(paths, sample_names=None, include_unclassified=False,
                        min_percentage=0.0) -> str
```

- `long_table` columns and values equal the CLI's
  `abundance-matrix --format long` (`sample, taxid, parent_taxid, rank, name,
  clade_reads, direct_reads, percentage`; `parent_taxid` is `None` for
  top-level rows; percentages unrounded floats).
- `abundance_matrix` mirrors `--format tsv` (`AbundanceMatrix` with
  `add_sample`; `values[i][j]` is taxon `i` in sample `j`; same sample and
  row order as the TSV).
- `cami_profile` returns the text `--format cami` writes (via
  `cami::cami_rows`/`write_cami`; write to a buffer, not a temp file).
- `sample_names` defaults to the CLI's naming (4.3 item 2); if given, its
  length must equal `len(paths)` (`ValueError` otherwise).

### 5.3 Diversity

```python
krakenclip.alpha_diversity(counts, metric="shannon") -> float
    # counts: Mapping[int, int] or Iterable[int]
krakenclip.alpha_diversity_bracken(path, metric="shannon") -> float
krakenclip.beta_diversity(paths, input_type="bracken", metric="braycurtis",
                          pseudocount=1.0, level=None, sample_names=None)
    -> tuple[list[str], list[list[float]]]
```

- Metric names are parsed with `AlphaMetric::parse` / `BetaMetric::parse`,
  so the CLI's aliases work (`sh`, `bp`, `si`, `isi`, `f`, `obs`, `j`,
  `chao1`; `braycurtis`/`bc`, `jaccard`, `aitchison`/`clr`). Unknown names raise
  `ValueError` listing the valid ones.
- `input_type` (`"bracken"`, `"kreport"`) and `level` have the defaults and
  meaning of `beta-diversity --type` / `--level` (`level` only applies to
  kreports). The CLI's `tsv` input (`--cols`) is phase 2.

### 5.4 Optional pandas helpers (pure Python)

In `krakenclip/__init__.py`, importing pandas lazily:

```python
krakenclip.long_table_df(paths, **kwargs) -> pandas.DataFrame
krakenclip.abundance_matrix_df(paths, **kwargs) -> pandas.DataFrame  # taxa × samples
krakenclip.beta_diversity_df(paths, **kwargs) -> pandas.DataFrame    # samples × samples
```

`pandas` is an optional extra (`pip install krakenclip[pandas]`); without
it these raise `ImportError` with an install hint. `parent_taxid` uses the
nullable `Int64` dtype.

### 5.5 Rank recoding

```python
krakenclip.set_raw_ranks(raw: bool) -> None   # process-wide, like the CLI's --raw-ranks
```

Document in the docstring that it is process-wide and not meant to be
toggled while other threads are calling the module. Do not add per-call
`raw_ranks=` arguments in phase 1 (they would race on the global); a
refactor that threads the setting through as an option is a phase-2
candidate.

### 5.6 File-to-file commands

Thin wrappers that run the same code as the CLI and return the summary as
a dict; they release the GIL for the whole call:

```python
krakenclip.reclassify(log, taxonomy, output, confidence,
                      report=None, scores=None) -> dict   # ReclassifySummary fields
krakenclip.make_kreport(log, taxonomy, output, use_read_len=False) -> None
krakenclip.filter_report(input, output, min_distinct_minimizers=None,
                         min_reads=None, min_distinct_per_read=None,
                         ranks=None, controls=None, control_fold=1.0) -> dict
```

Apply the CLI's argument checks (e.g. `filter_report` needs at least one
threshold or a control; `control_fold > 0`; confidence in `[0, 1]`) and
raise `ValueError` for violations.

## 6. Phases

1. **Phase 1 (this spec):** workspace + build (4.1, 4.2), core refactors
   (4.3), 5.1–5.5, `reclassify` and `make_kreport` from 5.6, tests (7),
   CI job (8), README section.
2. **Phase 2 (separate spec):** `filter_report`, `make_ktaxonomy`,
   `combine_kreports`, `extract`; a `Taxonomy` class over
   `confidence::TaxonTree` (`lca`, `is_ancestor_of`, `resolve(hitlist,
   confidence)`); per-call rank options; returning NumPy arrays when NumPy is
   installed.

## 7. Tests

pytest under `python/tests/`, using the repository fixtures through paths
relative to the test file. Required cases:

- **Parity with the CLI:** for `tests/fixtures/kraken2/report.kreport`,
  `tests/fixtures/krakentools/sample1.krakenuniq` and
  `tests/fixtures/krakentools/sample2_minimizer.kreport`, `long_table`,
  `abundance_matrix` and `cami_profile` equal what the built CLI binary
  writes for the same inputs (run it with `subprocess` from
  `target/debug/krakenclip` or a path given by an environment variable;
  skip with a clear message if it is missing). `cami_profile` for the first
  two reports equals `tests/fixtures/cami/report_sample1.cami` byte for byte.
- **Known values (scikit-bio 0.7.4, also asserted in
  `tests/integration_tests.rs::diversity_metrics_match_scikit_bio`):**
  on `tests/fixtures/krakentools/sample1.bracken`: observed = 5,
  Pielou = 0.9208461759659322; on `sample2.bracken`: Pielou =
  0.745378049869148, Chao1 = 6; between the two: Aitchison (pseudocount 1) =
  3.3563728784785196, Jaccard = 0.16666666666666666. Chao1 on plain counts:
  `[1,1,1,2,5,10]` → 7.5, `[1,1,1,5,10]` → 8, `[1,3,3,2,2,1,1,7]` → 9.
  Compare with a tolerance of 1e-9.
- **reclassify:** `reclassify(tests/fixtures/kraken2/single_c0.kraken,
  <taxonomy>, out, 0.35)` writes exactly
  `tests/fixtures/kraken2/single_c0.35.kraken` (build the taxonomy as
  `tests/integration_tests.rs::kraken2_taxonomy` does, with the CLI's
  `make-ktaxonomy` on `tests/fixtures/krakentools/ncbi/` and
  `tests/fixtures/kraken2/seqid2taxid.map`).
- **Errors:** missing file → `FileNotFoundError`; bad metric, confidence 1.5,
  mismatched `sample_names` → `ValueError`; a malformed report or Bracken
  file → `KrakenClipError`.
- **Threads:** run `long_table` from several Python threads at once on the
  fixtures; results are equal to the single-threaded call.
- **pathlib:** every path argument also accepts `pathlib.Path`.
- **pandas helpers:** when pandas is installed, frame shapes, dtypes
  (`parent_taxid` is `Int64`) and values match the dict results; skipped
  otherwise.
- Rust unit tests for every new core function from 4.3.

## 8. CI

Add a job (do not modify the existing ones) that, on ubuntu-latest:

1. sets up Python (the minimum supported version and the newest stable);
2. builds the CLI (`cargo build --locked`, for the parity tests);
3. `pip install maturin pytest pandas`, then
   `maturin develop --manifest-path python/Cargo.toml`;
4. runs `pytest python/tests`;
5. runs `cargo +1.86 clippy --locked -p krakenclip-python --all-targets -- -D warnings`
   and `cargo fmt --all -- --check` (covers the new crate).

Building wheels for macOS/Windows/manylinux with maturin's GitHub Action is
welcome as a build-only job (artifacts uploaded to the workflow run, never
published). Keep `rustsec/audit-check` green with the new dependencies.

## 9. Documentation

- README: a "Python" section with install-from-source steps
  (`pip install maturin && maturin develop --release --manifest-path
  python/Cargo.toml`, or `maturin build --profile release-python`), a short
  example (`long_table_df`, `beta_diversity`), and the rank-recoding note.
- Docstrings on every public function and class; `__init__.pyi` matching the
  native module (checked by importing the module in a test and comparing
  `dir()` against the stub's names).

## 10. Acceptance checklist

- [ ] Existing CI jobs unchanged and green; CLI outputs byte-identical.
- [ ] `[profile.release]` unchanged; wheels built with `release-python`.
- [ ] Phase-1 API of section 5 implemented with docstrings and stubs.
- [ ] Core refactors from 4.3 with Rust tests; no duplicated logic in the
      bindings.
- [ ] pytest suite of section 7 passing locally and in the new CI job.
- [ ] GIL released in every file-reading or row-heavy call.
- [ ] No `unsafe` written by hand; no global allocator in the extension.
- [ ] README section added; nothing published anywhere.

## 11. Open questions for the maintainer

1. PyPI distribution name (`krakenclip` if available) — needed only when
   publishing, which is out of scope here.
2. Minimum Python version (proposed: 3.11).
3. Whether phase 2 should return NumPy arrays or stay with lists.

## 12. Implementation notes (phase 1)

Status: phase 1 implemented; CI jobs added but not yet run on GitHub.

Core changes in `krakenclip` (all behaviour-preserving, each with a Rust
unit test):

- `long_table::{LongRow, long_table_rows}`; `write_long_table` formats them.
- `cami::write_cami_to` (any `Write`, so the profile can go to a buffer);
  `write_cami` calls it.
- `abundance_matrix::sample_jobs` (moved from the CLI, now public),
  `load_sample_rows` (parallel report loading, I/O error kinds preserved) and
  `build_matrix`; the CLI uses all three.
- `diversity::load_samples` (parallel Bracken/kreport loading for beta
  diversity); the sample loaders now return `Box<dyn Error + Send + Sync>`.
- `krk_parser::parent_taxids` (parent of each report row from the depths),
  shared by `read_report` and `long_table_rows`.

Deviations and decisions:

- `filter_report` is not bound: section 6 puts it in phase 2 (it is only
  listed in 5.6).
- `beta_diversity` takes the arguments of 5.3 as written; `tsv` input raises
  `ValueError` ("not available yet", phase 2).
- Error mapping (4.5), by `io::ErrorKind` (the core keeps the kind when it
  adds context, but loses the OS code): `NotFound` -> `FileNotFoundError`,
  `PermissionDenied` -> `PermissionError`, `IsADirectory` ->
  `IsADirectoryError`, `InvalidData`/`InvalidInput`/`UnexpectedEof` (corrupt or
  truncated gzip, invalid data) -> `KrakenClipError`, anything else ->
  `OSError`. `read_report` prefixes the path to I/O errors; the table
  functions name the failing file.
- `-` reads stdin / writes stdout through the process file descriptors where
  the core supports it, not through `sys.stdin`/`sys.stdout`. Unlike the CLI,
  the bindings do not reject several `-` arguments in one call.
- The wheel profile is the default in `pyproject.toml`
  (`profile = "release-python"`), so `pip install ./python` and `maturin
  build` unwind on panic. A `compile_error!` in `python/src/lib.rs` rejects
  any build with `panic = "abort"` (for example `--release`). A fast debug
  build is `maturin develop --profile dev` (a command-line `--profile`
  overrides `pyproject.toml` in maturin 1.16); the CI `python` job uses it.
- `deny(unsafe_code)` works with PyO3 0.30 and is set in `python/src/lib.rs`.
- The `Dockerfile` dependency-fetch layer now copies `python/Cargo.toml` and a
  stub source, because the workspace member must exist for `cargo fetch`. The
  image itself still builds only the root package. (Checked by emulating the
  layer with `cargo fetch --locked`; no Docker daemon was available.)
- The optional `cli` feature split (4.3) was not done.
- Not run here: the CI jobs on GitHub, `rustsec/audit-check` and macOS/Windows
  wheel builds. The Linux wheel built with `release-python` was installed in
  a clean virtualenv and passed the whole pytest suite.
- Open questions in section 11 remain open (nothing is published).

### Review round (see `python-bindings-review.md`)

- R1: default profile and compile-time guard, as above. `pip install ./python`
  and `maturin build --profile release-python` succeed and `maturin build
  --release` fails with the guard's message. (An sdist would need the root
  crate next to `python/`; only local installs are supported.)
- R2: the kind table above replaces the old "no OS code" rule. Flate2 reports
  a corrupt and a truncated gzip stream with kinds in the malformed-input
  group; tests cover both, and directories for every path-reading function.
- S1: `beta_diversity(level=...)` accepts `None`, `"all"` (any case) or one of
  `D K P C O F G S` (case-sensitive), else `ValueError`. For kreports `K` is
  passed on as `D` (the rank code kreports use); Bracken tables get the level
  unchanged. The CLI's `--level` was not changed.
- S2: duplicate user `sample_names` raise `ValueError` in `long_table`,
  `cami_profile` and `beta_diversity`; `cami_profile` also rejects names that
  collide as SampleIDs, naming both. Default beta names are now unique
  through `diversity::default_sample_names` (`_<n>` for a repeated stem),
  which the CLI's `beta-diversity` uses too (own commit, with a CLI test).
- S3: `AbundanceMatrix::into_parts` (Rust test) replaces the two `to_vec()`
  calls in `abundance_matrix`. Other borrowed-then-copied results: `read_report`,
  `cami_profile`, `beta_diversity` and `alpha_diversity` already move their
  data. `long_table_rows` clones the strings of each row from the borrowed
  samples; left as is, because the CLI writer shares it and the copy is of the
  same order as building the Python strings that follow.
- S4: stdout (`"-"`) and forking notes in `python/README.md`.
- O1: `alpha_diversity` accepts finite, integral, non-negative floats and
  rejects `str`/`bytes`/`bytearray` as the whole argument (`TypeError`);
  other bad values raise `ValueError`.
- O2: `min_abundance` and `min_percentage` must be finite and non-negative.
- Not run (no timings, as asked): no benchmarks.

### Review round 2 (see `python-bindings-review-2.md`)

- R3: `abundance_matrix::sample_names` is the only naming rule: file stem,
  `sample_<n>` for `-` or a path without a UTF-8 stem, and `_<n>` repeated
  until the name is free. `sample_jobs` and the CLI's `beta-diversity` use it
  (beta used to label stdin `-`), and the bindings use it for every default
  name. `diversity::default_sample_name` and `default_sample_names` were
  removed. `load_sample_rows` and `build_matrix` now return an
  `InvalidInput` error for repeated names, so no caller depends on
  `add_sample` overwriting; that method is unchanged and its unit test still
  documents the overwrite. MPA and Krona keep KrakenTools' own naming.
  Tests: Rust unit tests for the rule, CLI tests for `a/r b/r c/r_2` (TSV,
  long, CAMI, beta) and stdin, and pytest for the four Python functions
  (stdin cases in subprocesses).
- N1: `counts_arg` checks `PyFloat` first (`numpy.float64` is a float) and
  only extracts integers otherwise, so no exception is built per float
  element. Checked by reading the code; no benchmark was run.

