# Review: Python bindings, phase 1

Reviewed commit: `2e460b1` ("Add Python bindings (PyO3/maturin) for the
phase 1 API") on branch `claude/blissful-davinci-ug12um`. Base: `2b48984`.
Reads together with [`python-bindings.md`](python-bindings.md).

## Verdict

Good work. The core refactors keep CLI behaviour, the API matches the spec,
the GIL is released around all heavy work, and the test suite is thorough.
Do the **required** items (R1–R2) before merging. The **should** items
(S1–S4) are small and worth doing in the same round. The **optional** items
(O1–O2) can wait.

What was checked, on the reviewed commit:

| Check | Result |
| --- | --- |
| `cargo +1.86 fmt --all -- --check` | pass |
| `cargo +1.86 clippy --locked --all-targets --all-features -- -D warnings` | pass |
| `cargo +1.86 clippy --locked -p krakenclip-python --all-targets -- -D warnings` | pass |
| `cargo +1.86 test --locked` | pass (69 + 48 + 16) |
| `cargo +1.86 bench --no-run --locked` | pass |
| `maturin develop` + `pytest python/tests` (Python 3.13) | 79 passed |
| Hand probes of edge cases (below) | 2 bugs, 3 gaps |

No hand-written `unsafe`. No global allocator in the extension. The core
crate has no Unix-only code, so the Windows wheel job should build (it was
not run here).

The project's priority is performance. Do not add benchmarks or timing runs
for this round: other jobs share the machine, so numbers would not be
reliable. Reason from the code.

---

## R1 (required) [done]: release builds outside CI still abort the interpreter on panic

`[profile.release]` sets `panic = 'abort'`. The wheel job passes
`--profile release-python`. Two other ways to build still use the plain
`release` profile, and a Rust panic would then kill the Python process
instead of raising `PanicException`:

- `python/README.md` tells users to run `maturin develop --release`.
- `pip install ./python` (PEP 517) runs maturin in release mode. Nothing in
  `pyproject.toml` selects `release-python`.

`implementation notes` in `python-bindings.md` gives the reason for leaving
the profile out of `pyproject.toml`: to keep `maturin develop` a fast debug
build. That is a fair goal, but correctness has to come first.

**Fix**

1. In `python/pyproject.toml`, set `[tool.maturin] profile = "release-python"`
   so that `pip install` and `maturin build` are safe by default.
2. Where a fast debug build is wanted (CI's `python` job, local dev), pass
   `--profile dev` explicitly. Check that a command-line `--profile`
   overrides the `pyproject.toml` value with the maturin version you use. If
   it does not, keep `pyproject.toml` as is and rely on item 3.
3. Add a compile-time guard to `python/src/lib.rs` so that an aborting build
   cannot happen silently:

   ```rust
   #[cfg(panic = "abort")]
   compile_error!(
       "the Python extension must unwind on panic: build with \
        `--profile release-python` (wheels) or the dev profile"
   );
   ```

   `cfg(panic = ...)` has been stable since Rust 1.60.
4. Fix `python/README.md` (and the root README section, if it says the
   same): it should say `maturin develop` for development and
   `maturin build --profile release-python` (or `pip install ./python`) for
   an optimized install. Do not tell users to pass `--release`.

**Accept when**
- `maturin build --release --manifest-path python/Cargo.toml` fails with the
  guard's message.
- `maturin build --profile release-python` and `pip install ./python` both
  succeed.
- The CI `python` job still builds in debug.
- §12 of `python-bindings.md` is updated to match.

## R2 (required) [done]: OS errors are reported as `KrakenClipError` when the core re-wraps them

`io_error` (`python/src/lib.rs:53`) decides "malformed file" from
`error.raw_os_error().is_none()`. But `read_report` (`lib.rs:234`),
`load_sample_rows` and `build_matrix` (`src/abundance_matrix.rs:270`, `:294`)
re-wrap errors with `io::Error::new(kind, message)`. That drops the OS code,
so real OS errors become `KrakenClipError` (a `ValueError`).

Observed:

```text
read_report(<a directory>)       -> KrakenClipError: ...: Is a directory (os error 21)
long_table([<a directory>])      -> KrakenClipError
abundance_matrix([<a directory>])-> KrakenClipError
alpha_diversity_bracken(<dir>)   -> OSError            (not re-wrapped, so correct)
```

A caller who writes `except OSError` would miss these. The table in §4.5 of
the spec says OS failures raise `OSError`.

**Fix**

Map by `ErrorKind`, which the re-wrapping keeps, not by whether there is an
OS code:

| `ErrorKind` | Python |
| --- | --- |
| `NotFound` | `FileNotFoundError` |
| `PermissionDenied` | `PermissionError` |
| `IsADirectory` | `IsADirectoryError` (the kind is stable since 1.83) |
| `InvalidData`, `InvalidInput`, `UnexpectedEof` | `KrakenClipError` |
| anything else | `OSError` |

Before you rely on this table, confirm which kind flate2 gives for a corrupt
stream and for a truncated stream. The existing corrupt-gzip test must stay
green. If some core parse path reports malformed input with a different kind
(for example `Other`), change the core to use `InvalidData`. Do not widen
the Python mapping to cover it.

**Accept when**
- New tests check that a directory passed to `read_report`, `long_table`,
  `abundance_matrix` and `alpha_diversity_bracken` raises `IsADirectoryError`.
- The existing malformed-input tests (bad Bracken number, corrupt gzip)
  still raise `KrakenClipError`.

---

## S1 [done] (should): `beta_diversity` accepts any `level` and silently returns zeros

`beta_diversity(..., input_type="kreport", level="X")` and `level="s"` (lower
case) both return an all-zero distance matrix, because no row's rank starts
with the level. The CLI has the same gap (it predates the bindings), but in
Python a wrong argument should raise.

**Fix**: in the bindings, accept `None`, `"all"` (any case) or one of
`D K P C O F G S`. Anything else raises `ValueError` with the same wording as
`check_level`. Optional: make the CLI's `--level` reject the same values
through clap. The CLI change belongs in its own commit, and its help text
must say so.

**Accept when**: tests show `level="X"` and `level="s"` raise `ValueError`,
and `level="all"` and `level=None` give identical results.

## S2 [done] (should): duplicate sample names are accepted silently

- `long_table(paths, sample_names=["a", "a"])` mixes two samples under one
  label.
- `cami_profile(paths, sample_names=["a b", "a?b"])` writes two sections with
  the same `@SampleID:a_b`, because `cami::sample_id` maps both names to it.
  OPAL keys profiles by SampleID.
- `beta_diversity([x/r.kreport, y/r.kreport])` labels both samples `r`. The
  CLI does the same, because it uses `default_sample_name` rather than
  `sample_jobs`.

**Fix**

1. In `jobs_arg` and in `beta_diversity`, raise `ValueError` if user-given
   `sample_names` contain duplicates.
2. In `cami_profile`, also raise when two names become the same SampleID
   after `cami::sample_id`. Name both originals in the message.
3. Make the default names in `beta_diversity` unique. Use `sample_jobs`, or
   the same `_<n>` suffix rule. Doing the same in the CLI's `beta-diversity`
   is a behaviour change, but only for repeated stems. Do it in a separate
   core commit with a CLI test.

**Accept when**: tests cover all three cases.

## S3 [done] (should, performance): `abundance_matrix` clones the whole matrix

`python/src/lib.rs:355` does `matrix.sample_names().to_vec()` and
`matrix.rows().to_vec()`. That copies every row, its name string and its
values vector, inside `detach`, only to drop the original right after.

**Fix**: add
`AbundanceMatrix::into_parts(self) -> (Vec<String>, Vec<MatrixRow>)` to the
core. It should take the `OnceLock` caches with `OnceLock::into_inner` and
fill them first if they are empty. Use it in the bindings. Add a Rust unit
test that `into_parts` equals `(sample_names().to_vec(), rows().to_vec())`.

The same pattern applies anywhere else the bindings get a borrowed result and
then copy it. Look for any other case while you are there.

## S4 [done] (should): documentation gaps

Add to `python/README.md`, briefly:

- **`"-"` writes to file descriptor 1**, not to `sys.stdout`. In Jupyter or
  in a process that has redirected `sys.stdout`, the output goes to the
  terminal or log of the process, not to the notebook. It can also interleave
  with buffered Python output. Recommend passing a path.
- **Forking**: the core uses a rayon thread pool. As with other Rust/OpenMP
  extensions, calling into the module and then forking (the default
  `multiprocessing` start method on Linux before Python 3.14) can deadlock in
  the child. Recommend the `spawn` or `forkserver` start method.

---

## O1 [done] (optional): `alpha_diversity` rejects integral floats

`alpha_diversity([1.0, 2.0, 3.0])` raises `TypeError` ("'float' object
cannot be interpreted as an integer"). Pandas columns often become `float64`
after a merge or a `fillna`. A common call such as
`alpha_diversity(df["clade_reads"])` would then fail.

**Suggestion**: accept a float when it is finite and integral (`x == x.trunc()`).
Raise `ValueError` for a non-integral or negative value, saying the metric
needs counts. Keep rejecting `str` and `bytes` passed as the whole `counts`
argument: today `alpha_diversity(b"abc")` returns a value, because iterating
`bytes` yields ints.

## O2 [done] (optional): non-finite thresholds

`min_abundance=float("inf")` and `min_percentage=float("inf")` are accepted
and return empty results. Rejecting them with `is_finite()` next to the NaN
check would be consistent with the `pseudocount` validation.

---

## Not issues (checked, no action)

- Core refactors (`parent_taxids`, `long_table_rows`, `write_cami_to`,
  `sample_jobs`, `load_sample_rows`, `build_matrix`, `load_samples`) keep CLI
  output identical. Each has a unit test. The only visible CLI change is that
  "Processing sample" is printed before parsing, which is fine.
- The `Dockerfile` stub for the workspace member is correct. The image still
  builds only the root package.
- `set_raw_ranks` being process-wide is documented. That is enough for now.
- `deny(unsafe_code)` with PyO3 0.30 is fine.
- `filter_report` and `tsv` input are deferred to phase 2 as recorded in §12.

## Workflow

- Work on your branch (`claude/blissful-davinci-ug12um`). Use one commit per
  item, or group by area (core vs bindings vs docs).
- Run the same checks as above before you push: fmt, both clippy commands,
  `cargo test`, `cargo bench --no-run`, `maturin develop` + `pytest`. Do not
  add timing measurements.
- Update §12 of `python-bindings.md` to record what changed. Tick the items
  in this file, or note why one was skipped.

## Resolution

All items done on `claude/blissful-davinci-ug12um`; details and the few
decisions (`K` as `D` for kreport levels, `long_table_rows` left borrowed) are
in the "Review round" part of §12 of `python-bindings.md`. Checks run after
the changes: `cargo fmt`, both clippy commands (1.86), `cargo test --locked`,
`cargo bench --no-run`, `pytest python/tests` (112 passed) in a debug build
and, for the optimized wheel, in a clean virtualenv. No timings were taken.

