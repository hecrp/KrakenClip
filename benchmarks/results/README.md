# Benchmark results

End-to-end timings of KrakenClip and the KrakenTools scripts on the same synthetic data (see [`../README.md`](../README.md) for the method and how to reproduce a run). One folder per run, newest first; each has its tables, charts and raw data.

| run | machine | KrakenClip | KrakenTools | speedup over KrakenTools |
| --- | --- | --- | --- | --- |
| [2026-12-09-m4-pro](2026-12-09-m4-pro/README.md) | MacBook Pro, Apple M4 Pro, 14 cores, 48 GB | 8de4b5c, 4fa2517 | 3199bea | 5.9× – 72.7× |

## Latest run: 2026-12-09-m4-pro

![KrakenClip speedup over KrakenTools](2026-12-09-m4-pro/charts/speedup.svg)

![Wall time](2026-12-09-m4-pro/charts/time.svg)

![Peak memory](2026-12-09-m4-pro/charts/memory.svg)

| case | KrakenTools | KrakenClip 4fa2517 | speedup | KrakenTools memory | KrakenClip memory |
| --- | ---: | ---: | ---: | ---: | ---: |
| make-ktaxonomy | 7.26 s | 353 ms | **20.5×** | 1144 MB | 702 MB |
| make-kreport | 3.76 s | 125 ms | **30.2×** | 64 MB | 176 MB |
| make-kreport --use-read-len | 5.35 s | 127 ms | **42.0×** | 65 MB | 164 MB |
| extract, paired gzip FASTQ | 5.57 s | 265 ms | **21.0×** | 53 MB | 20 MB |
| extract, paired FASTQ | 4.75 s | 184 ms | **25.8×** | 52 MB | 14 MB |
| combine-kreports, 200 reports | 4.87 s | 175 ms | **27.8×** | 261 MB | 213 MB |
| MPA merge, 200 reports | 10.7 s | 238 ms | **45.0×** | 118 MB | 232 MB |
| beta diversity, 200 samples | 3.31 s | 45.5 ms | **72.7×** | 96 MB | 65 MB |
| MPA export | 44.9 ms | 6.1 ms | **7.4×** | 18 MB | 7.8 MB |
| Krona export | 52.8 ms | 8.2 ms | **6.4×** | 21 MB | 12 MB |
| filter Bracken | 21.7 ms | 3.5 ms | **6.2×** | 19 MB | 5.0 MB |
| alpha diversity (Shannon) | 17.2 ms | 2.9 ms | **5.9×** | 18 MB | 4.1 MB |

All tables, including the cases without a KrakenTools equivalent, are in [2026-12-09-m4-pro](2026-12-09-m4-pro/README.md).
