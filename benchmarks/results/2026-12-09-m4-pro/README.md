# Benchmark run 2026-12-09-m4-pro

MacBook Pro, Apple M4 Pro, 14 cores, 48 GB, macOS 27.2.1. KrakenClip 8de4b5c, 4fa2517 (current: 4fa2517); KrakenTools 3199bea on Python 3.12.12. Medians of 7 KrakenClip and 3 KrakenTools runs.

Raw data: [`runs.csv`](runs.csv) (every run), [`summary.csv`](summary.csv) (per case), [`meta.json`](meta.json) (machine, versions, method, dataset), [`parity.txt`](parity.txt), [`bench.log`](bench.log).

## Charts

![KrakenClip speedup over KrakenTools](charts/speedup.svg)

![Wall time: KrakenTools vs KrakenClip](charts/time.svg)

![Peak memory: KrakenTools vs KrakenClip](charts/memory.svg)

![KrakenClip versions](charts/versions.svg)

## KrakenClip vs KrakenTools

KrakenClip 4fa2517. *Speedup* is KrakenTools time ÷ KrakenClip time; *memory ratio* is KrakenTools peak memory ÷ KrakenClip peak memory (above 1: KrakenClip uses less).

| case | KrakenTools script | KrakenTools | KrakenClip | speedup | KrakenTools memory | KrakenClip memory | memory ratio |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| make-ktaxonomy | `make_ktaxonomy.py` | 7.26 s | 353 ms | **20.5×** | 1144 MB | 702 MB | 1.63 |
| make-kreport | `make_kreport.py` | 3.76 s | 125 ms | **30.2×** | 64 MB | 176 MB | 0.36 |
| make-kreport --use-read-len | `make_kreport.py --use-read-len` | 5.35 s | 127 ms | **42.0×** | 65 MB | 164 MB | 0.39 |
| extract, paired gzip FASTQ | `extract_kraken_reads.py` | 5.57 s | 265 ms | **21.0×** | 53 MB | 20 MB | 2.64 |
| extract, paired FASTQ | `extract_kraken_reads.py` | 4.75 s | 184 ms | **25.8×** | 52 MB | 14 MB | 3.73 |
| combine-kreports, 200 reports | `combine_kreports.py` | 4.87 s | 175 ms | **27.8×** | 261 MB | 213 MB | 1.23 |
| MPA merge, 200 reports | `kreport2mpa.py + combine_mpa.py` | 10.7 s | 238 ms | **45.0×** | 118 MB | 232 MB | 0.51 |
| beta diversity, 200 samples | `beta_diversity.py` | 3.31 s | 45.5 ms | **72.7×** | 96 MB | 65 MB | 1.47 |
| MPA export | `kreport2mpa.py` | 44.9 ms | 6.1 ms | **7.4×** | 18 MB | 7.8 MB | 2.27 |
| Krona export | `kreport2krona.py` | 52.8 ms | 8.2 ms | **6.4×** | 21 MB | 12 MB | 1.71 |
| filter Bracken | `filter_bracken.out.py` | 21.7 ms | 3.5 ms | **6.2×** | 19 MB | 5.0 MB | 3.74 |
| alpha diversity (Shannon) | `alpha_diversity.py` | 17.2 ms | 2.9 ms | **5.9×** | 18 MB | 4.1 MB | 4.39 |

## KrakenClip versions

*Change* is 8de4b5c time ÷ 4fa2517 time (above 1: faster now).

| case | 8de4b5c | 4fa2517 | change | 8de4b5c memory | 4fa2517 memory |
| --- | ---: | ---: | ---: | ---: | ---: |
| make-ktaxonomy | 1.07 s | 353 ms | 3.0× | 589 MB | 702 MB |
| make-kreport | 407 ms | 125 ms | 3.3× | 45 MB | 176 MB |
| make-kreport --use-read-len | 496 ms | 127 ms | 3.9× | 45 MB | 164 MB |
| make-kreport, gzip input | 1.97 s | 1.97 s | 1.0× | 45 MB | 45 MB |
| make-kreport, BGZF input | 2.04 s | 361 ms | 5.7× | 45 MB | 63 MB |
| reclassify | 2.86 s | 2.98 s | 1.0× | 343 MB | 350 MB |
| reclassify + report + scores | 4.16 s | 4.35 s | 1.0× | 401 MB | 389 MB |
| reclassify, BGZF output | 5.59 s | 1.31 s | 4.3× | 345 MB | 532 MB |
| reclassify, BGZF input | 3.52 s | 3.07 s | 1.1× | 357 MB | 415 MB |
| extract, paired gzip FASTQ | 262 ms | 265 ms | 1.0× | 22 MB | 20 MB |
| extract, paired FASTQ | 186 ms | 184 ms | 1.0× | 14 MB | 14 MB |
| combine-kreports, 200 reports | 619 ms | 175 ms | 3.5× | 757 MB | 213 MB |
| MPA merge, 200 reports | 757 ms | 238 ms | 3.2× | 1014 MB | 232 MB |
| abundance matrix TSV, 200 | 510 ms | 181 ms | 2.8× | 809 MB | 248 MB |
| abundance matrix BIOM, 200 | 308 ms | 145 ms | 2.1× | 809 MB | 309 MB |
| beta diversity, 200 samples | 48.8 ms | 45.5 ms | 1.1× | 65 MB | 65 MB |
| MPA export | 6.6 ms | 6.1 ms | 1.1× | 8.8 MB | 7.8 MB |
| Krona export | 8.7 ms | 8.2 ms | 1.1× | 14 MB | 12 MB |
| filter Bracken | 3.7 ms | 3.5 ms | 1.1× | 5.0 MB | 5.0 MB |
| alpha diversity (Shannon) | 3.0 ms | 2.9 ms | 1.0× | 4.1 MB | 4.1 MB |

## KrakenClip time and CPU use

KrakenClip 4fa2517. *Cores busy* is CPU time ÷ wall time: about 1 for a single-threaded command.

| case | input | median | range | CPU | cores busy |
| --- | --- | ---: | ---: | ---: | ---: |
| make-ktaxonomy | NCBI taxdump + 80,000 seqid2taxid lines | 353 ms | 340 ms – 370 ms | 1.39 s | 3.9 |
| make-kreport | 10 M paired reads, 1.6 GB | 125 ms | 121 ms – 137 ms | 1.17 s | 9.4 |
| make-kreport --use-read-len | 10 M paired reads | 127 ms | 123 ms – 152 ms | 1.22 s | 9.6 |
| make-kreport, gzip input | single-member gzip, 582 MB | 1.97 s | 1.96 s – 1.98 s | 2.27 s | 1.2 |
| make-kreport, BGZF input | BGZF, 492 MB | 361 ms | 351 ms – 383 ms | 3.80 s | 10.5 |
| reclassify | 10 M reads, confidence 0.1 | 2.98 s | 1.25 s – 3.44 s | 9.80 s | 3.3 |
| reclassify + report + scores | 10 M reads | 4.35 s | 3.75 s – 5.29 s | 11.8 s | 2.7 |
| reclassify, BGZF output | 10 M reads to .gz | 1.31 s | 1.26 s – 1.33 s | 15.1 s | 11.5 |
| reclassify, BGZF input | BGZF, 492 MB | 3.07 s | 2.58 s – 3.64 s | 13.4 s | 4.3 |
| extract, paired gzip FASTQ | 1 M read pairs, genus with children | 265 ms | 263 ms – 266 ms | 592 ms | 2.2 |
| extract, paired FASTQ | 1 M read pairs, genus with children | 184 ms | 182 ms – 188 ms | 182 ms | 1.0 |
| combine-kreports, 200 reports | 200 reports | 175 ms | 168 ms – 186 ms | 481 ms | 2.7 |
| MPA merge, 200 reports | 200 reports | 238 ms | 233 ms – 255 ms | 766 ms | 3.2 |
| abundance matrix TSV, 200 | 200 reports, species | 181 ms | 177 ms – 192 ms | 698 ms | 3.9 |
| abundance matrix BIOM, 200 | 200 reports, species | 145 ms | 142 ms – 150 ms | 675 ms | 4.7 |
| beta diversity, 200 samples | 200 Bracken tables | 45.5 ms | 44.7 ms – 50.6 ms | 502 ms | 11.0 |
| MPA export | 1 report | 6.1 ms | 6.0 ms – 6.7 ms | 4.9 ms | 0.8 |
| Krona export | 1 report | 8.2 ms | 7.7 ms – 9.2 ms | 6.9 ms | 0.8 |
| filter Bracken | 1 Bracken table | 3.5 ms | 3.4 ms – 3.7 ms | 2.4 ms | 0.7 |
| alpha diversity (Shannon) | 1 Bracken table | 2.9 ms | 2.8 ms – 3.1 ms | 1.9 ms | 0.7 |

## Output parity

KrakenTools and KrakenClip run once on the same inputs ([`scripts/parity.sh`](../../scripts/parity.sh)):

```
make_ktaxonomy (--raw-ranks): identical
make_ktaxonomy (default): 124 of    98656 lines recoded
make_kreport: identical
make-kreport plain vs BGZF input: identical
kreport2mpa: identical
kreport2krona: identical
combine_mpa body (10 reports): identical
alpha: KT Shannon's diversity: 5.801415041527421  | KC 5.801415 
filter_bracken: identical
extract gz R1: identical
extract gz R2: identical
reclassify plain vs BGZF input: identical
```

## Notes

- Below about 0.1 s the KrakenTools time is mostly Python start-up, so those speedups (6-7x) understate the per-record difference.
- make-kreport uses more memory than make_kreport.py (164-176 MB vs 64 MB): each thread counts its own 4 MB ranges of the file before the counts are merged.
- The MPA merge runs one kreport2mpa.py process per report, so its KrakenTools peak memory is that of one process, not of the 200 reports together.
- Plain reclassify writes a Kraken output as large as its input and is bound by the disk: its runs spread from 1.2 s to 3.4 s for both commits, so its medians are noise.
- A single-member gzip file can only be inflated on one thread (1.97 s); BGZF input, from bgzip or KrakenClip's own .gz output, is inflated on all cores (0.36 s).

## Method and dataset

- **warmup**: one untimed run of each KrakenClip binary per case (page cache)
- **order**: implementations interleaved within each repetition
- **wall_s**: time.perf_counter around the child process
- **cpu_s**: ru_utime + ru_stime from os.wait4
- **rss_mb**: ru_maxrss from os.wait4 (peak resident memory of the child)
- **summary**: median wall, min/max wall, median CPU, max peak RSS over the repetitions
- **outputs**: written to the local disk and deleted after every run
- **generator**: scripts/gen.py, seed 20261209, on the NCBI taxdump downloaded 2026-12-09
- **taxonomy**: 98,656 taxa in db.ktaxonomy (60,000 database species, 80,000 seqid2taxid lines)
- **reads.kraken**: 10,000,000 paired reads (150+150 bp), 3,000-species log-normal community, 1.59 GB
- **reads.kraken.gz**: single-member gzip -1, 582 MB
- **reads.kraken.bgz.gz**: BGZF (Biopython bgzf), 492 MB
- **reads1M.kraken**: first 1,000,000 reads, the extract input
- **reads_R1.fq / reads_R2.fq**: 1,000,000 reads each, 319 MB (gzip copies 52 MB)
- **samples**: 200 reports (50,000 reads each, 1,500-species false-positive tail) and 200 Bracken tables
- **extract target**: the largest genus of reads.kreport (taxid 79887) with --include-children
