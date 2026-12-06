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

Build from source with `pip install maturin && maturin develop --release
--manifest-path python/Cargo.toml`. See the repository README for details.
