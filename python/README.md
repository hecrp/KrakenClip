# krakenclip (Python)

Python bindings for [KrakenClip](https://github.com/hecrp/krakenclip): read
Kraken2 reports, build abundance matrices, long tables and CAMI profiles,
compute alpha and beta diversity, and re-call Kraken2 output at a new
confidence, all in-process.

```python
import krakenclip as kc

df = kc.long_table_df(["a.kreport", "b.kreport"], level="S")
samples, distances = kc.beta_diversity(["a.bracken", "b.bracken"])
```

## Install from source

```bash
pip install maturin
maturin develop --profile dev --manifest-path python/Cargo.toml   # fast debug build
pip install ./python                                              # optimized install
maturin build --profile release-python --manifest-path python/Cargo.toml   # optimized wheel
```

Optimized builds use the `release-python` profile, which unwinds on panic so a
Rust panic raises an exception instead of killing the interpreter. Do not pass
`--release`: it selects an aborting profile and the build fails on purpose.

## Things to know

- **`"-"` writes to file descriptor 1**, not to `sys.stdout`. In Jupyter, or in
  a process that has redirected `sys.stdout`, the output goes to the
  terminal or log of the process rather than the notebook, and it can
  interleave with buffered Python output. Pass a path instead. (`"-"` as an
  input reads file descriptor 0 in the same way.)
- **Forking.** The library uses a rayon thread pool. As with other
  Rust/OpenMP extensions, calling into the module and then forking (the
  default `multiprocessing` start method on Linux before Python 3.14) can
  deadlock in the child. Use the `spawn` or `forkserver` start method:
  `multiprocessing.set_start_method("spawn")`.
- **`set_raw_ranks` is process-wide**: do not toggle it while other threads
  are calling the module.
- **Errors.** Missing files raise `FileNotFoundError`, a directory
  `IsADirectoryError`, other OS failures `OSError`, bad arguments
  `ValueError`, and malformed input (a bad report, a corrupt or truncated
  gzip stream) `krakenclip.KrakenClipError`, a subclass of `ValueError`.
- **Sample names** must be unique. The defaults follow the CLI's single rule:
  the file stem, `sample_<n>` for `"-"`, and `_<n>` added until the name is
  free (`a/r b/r c/r_2` give `r`, `r_2`, `r_2_3`).
