"""Time KrakenClip versions and KrakenTools on the generated data.

Wall time, CPU time (user + sys) and peak RSS of each run come from
os.wait4. Implementations are interleaved within every repetition so slow
drift in background load spreads over all of them. Results are appended to
results/runs.jsonl and summarised in results/summary.json and summary.md.

Layout under BENCH_DIR (default: the parent of this scripts folder):
  data/          made by data.sh
  bin/           krakenclip-<version> binaries (build.sh)
  krakentools/   a KrakenTools checkout
  venv/          Python with Biopython and NumPy for KrakenTools
  results/       written here

Usage: BENCH_VERSIONS=old,new python3 -I bench.py [case ...]   (no case: all)
"""

from __future__ import annotations

import json
import os
import shutil
import statistics
import subprocess
import sys
import time

BENCH = os.environ.get("BENCH_DIR") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = f"{BENCH}/data"
RESULTS = f"{BENCH}/results"
OUT = f"{RESULTS}/out"
BIN = f"{BENCH}/bin"
KT = os.environ.get("KRAKENTOOLS_DIR", f"{BENCH}/krakentools")
PY = os.environ.get("BENCH_PYTHON", f"{BENCH}/venv/bin/python")
# Oldest first; the last is the reference ("current").
VERSIONS = os.environ.get("BENCH_VERSIONS", "current").split(",")
RUST_REPS, PY_REPS = 7, 3
# ru_maxrss is in bytes on macOS and in kilobytes on Linux.
RSS_UNIT = 2**20 if sys.platform == "darwin" else 2**10


def kc(version):
    return f"{BIN}/krakenclip-{version}"


def setup():
    """Inputs derived from the generated data, made once."""
    os.makedirs(OUT, exist_ok=True)
    report = f"{DATA}/reads.kreport"
    if not os.path.exists(report):
        subprocess.run([kc(VERSIONS[-1]), "make-kreport", "-k", f"{DATA}/reads.kraken",
                        "-t", f"{DATA}/db.ktaxonomy", "-o", report], check=True)
    small = f"{DATA}/reads1M.kraken"
    if not os.path.exists(small):
        with open(f"{DATA}/reads.kraken") as source, open(small, "w") as target:
            for index, line in enumerate(source):
                if index == 1_000_000:
                    break
                target.write(line)
    # The largest genus: a typical extract target.
    with open(report) as handle:
        rows = [line.rstrip("\n").split("\t") for line in handle]
    genus = max((row for row in rows if row[3] == "G"), key=lambda row: int(row[1]))[4]
    samples = sorted(f"{DATA}/samples/{name}" for name in os.listdir(f"{DATA}/samples"))
    kreports = [path for path in samples if path.endswith(".kreport")]
    brackens = [path for path in samples if path.endswith(".bracken")]
    # Every tenth species of the first Bracken file: a filter list.
    with open(brackens[0]) as handle:
        taxa = [line.split("\t")[1] for line in list(handle)[1:]][::10]
    return {"report": report, "small": small, "genus": genus,
            "kreports": kreports, "brackens": brackens, "bracken_taxa": taxa}


def cases(ctx):
    d, o = DATA, OUT
    tax = f"{d}/db.ktaxonomy"
    every = {v: kc(v) for v in VERSIONS}

    def per(versions, args):
        return {f"kc-{v}": [path, *args] for v, path in versions.items()}

    yield "make-ktaxonomy", {
        "krakentools": [PY, f"{KT}/make_ktaxonomy.py", "--nodes", f"{d}/taxdump/nodes.dmp",
                        "--names", f"{d}/taxdump/names.dmp", "--seqid2taxid",
                        f"{d}/seqid2taxid.map", "-o", f"{o}/tax.out"],
        **per(every, ["make-ktaxonomy", "--nodes", f"{d}/taxdump/nodes.dmp", "--names",
                      f"{d}/taxdump/names.dmp", "--seqid2taxid", f"{d}/seqid2taxid.map",
                      "-o", f"{o}/tax.out"]),
    }
    yield "make-kreport", {
        "krakentools": [PY, f"{KT}/make_kreport.py", "-i", f"{d}/reads.kraken", "-t", tax,
                        "-o", f"{o}/report.out"],
        **per(every, ["make-kreport", "-k", f"{d}/reads.kraken", "-t", tax,
                      "-o", f"{o}/report.out"]),
    }
    yield "make-kreport-gz-input", per(every, [
        "make-kreport", "-k", f"{d}/reads.kraken.gz", "-t", tax, "-o", f"{o}/report.out"])
    yield "make-kreport-bgzf-input", per(every, [
        "make-kreport", "-k", f"{d}/reads.kraken.bgz.gz", "-t", tax, "-o", f"{o}/report.out"])
    yield "make-kreport-read-len", {
        "krakentools": [PY, f"{KT}/make_kreport.py", "-i", f"{d}/reads.kraken", "-t", tax,
                        "-o", f"{o}/report.out", "--use-read-len"],
        **per(every, ["make-kreport", "-k", f"{d}/reads.kraken", "-t", tax,
                      "-o", f"{o}/report.out", "--use-read-len"]),
    }
    yield "reclassify", per(every, [
        "reclassify", "-k", f"{d}/reads.kraken", "-t", tax, "-c", "0.1",
        "-o", f"{o}/reclass.out"])
    yield "reclassify-report-scores", per(every, [
        "reclassify", "-k", f"{d}/reads.kraken", "-t", tax, "-c", "0.1",
        "-o", f"{o}/reclass.out", "--report", f"{o}/reclass.kreport",
        "--scores", f"{o}/reclass.scores"])
    yield "reclassify-gz-output", per(every, [
        "reclassify", "-k", f"{d}/reads.kraken", "-t", tax, "-c", "0.1",
        "-o", f"{o}/reclass.out.gz"])
    yield "reclassify-bgzf-input", per(every, [
        "reclassify", "-k", f"{d}/reads.kraken.bgz.gz", "-t", tax, "-c", "0.1",
        "-o", f"{o}/reclass.out"])
    yield "extract-paired-children-gz-fastq", {
        "krakentools": [PY, f"{KT}/extract_kraken_reads.py", "-k", ctx["small"],
                        "-s", f"{d}/reads_R1.fq.gz", "-s2", f"{d}/reads_R2.fq.gz",
                        "-o", f"{o}/x1.fq", "-o2", f"{o}/x2.fq", "-t", ctx["genus"],
                        "--include-children", "-r", ctx["report"], "--fastq-output"],
        **per(every, ["extract", f"{d}/reads_R1.fq.gz", ctx["small"], "--sequence2",
                      f"{d}/reads_R2.fq.gz", "-o", f"{o}/x1.fq", "--output2", f"{o}/x2.fq",
                      "--taxids", ctx["genus"], "--include-children",
                      "--report", ctx["report"]]),
    }
    yield "extract-paired-children", {
        "krakentools": [PY, f"{KT}/extract_kraken_reads.py", "-k", ctx["small"],
                        "-s", f"{d}/reads_R1.fq", "-s2", f"{d}/reads_R2.fq",
                        "-o", f"{o}/x1.fq", "-o2", f"{o}/x2.fq", "-t", ctx["genus"],
                        "--include-children", "-r", ctx["report"], "--fastq-output"],
        **per(every, ["extract", f"{d}/reads_R1.fq", ctx["small"], "--sequence2",
                      f"{d}/reads_R2.fq", "-o", f"{o}/x1.fq", "--output2", f"{o}/x2.fq",
                      "--taxids", ctx["genus"], "--include-children",
                      "--report", ctx["report"]]),
    }
    yield "combine-kreports-200", {
        "krakentools": [PY, f"{KT}/combine_kreports.py", "-r", *ctx["kreports"],
                        "-o", f"{o}/combined.out"],
        **per(every, ["combine-kreports", *ctx["kreports"], "-o", f"{o}/combined.out"]),
    }
    yield "abundance-matrix-200-tsv", per(every, [
        "abundance-matrix", *ctx["kreports"], "--level", "S", "-o", f"{o}/matrix.tsv"])
    yield "abundance-matrix-200-biom", per(every, [
        "abundance-matrix", *ctx["kreports"], "--level", "S", "--format", "biom",
        "-o", f"{o}/matrix.biom"])
    yield "kreport2mpa", {
        "krakentools": [PY, f"{KT}/kreport2mpa.py", "-r", ctx["report"], "-o", f"{o}/r.mpa"],
        **per(every, ["abundance-matrix", ctx["report"], "--format", "mpa",
                      "-o", f"{o}/r.mpa"]),
    }
    yield "kreport2krona", {
        "krakentools": [PY, f"{KT}/kreport2krona.py", "-r", ctx["report"], "-o", f"{o}/r.krona"],
        **per(every, ["abundance-matrix", ctx["report"], "--format", "krona",
                      "-o", f"{o}/r.krona"]),
    }
    # KrakenTools: kreport2mpa per sample, then combine_mpa.
    mpa_loop = (f'for r in "$@"; do {PY} {KT}/kreport2mpa.py -r "$r" '
                f'-o {o}/$(basename "$r").mpa || exit 1; done; '
                f'{PY} {KT}/combine_mpa.py -i {o}/*.mpa -o {o}/combined.mpa')
    yield "mpa-200-combined", {
        "krakentools": ["bash", "-c", mpa_loop, "mpa", *ctx["kreports"]],
        **per(every, ["abundance-matrix", *ctx["kreports"], "--format", "mpa",
                      "-o", f"{o}/combined.mpa"]),
    }
    one_bracken = ctx["brackens"][0]
    yield "alpha-diversity-shannon", {
        "krakentools": [PY, f"{KT}/DiversityTools/alpha_diversity.py", "-f", one_bracken,
                        "-a", "Sh"],
        **per(every, ["alpha-diversity", "-i", one_bracken, "--type", "shannon"]),
    }
    yield "filter-bracken-exclude", {
        "krakentools": [PY, f"{KT}/filter_bracken.out.py", "-i", one_bracken,
                        "-o", f"{o}/filtered.bracken", "--exclude", *ctx["bracken_taxa"]],
        **per(every, ["filter-bracken", "-i", one_bracken, "-o", f"{o}/filtered.bracken",
                      "--exclude", ",".join(ctx["bracken_taxa"])]),
    }
    yield "beta-diversity-200-bracken", {
        "krakentools": [PY, f"{KT}/DiversityTools/beta_diversity.py", "-i", *ctx["brackens"],
                        "--type", "bracken"],
        **per(every, ["beta-diversity", "-i", *ctx["brackens"], "--type", "bracken",
                      "-o", f"{o}/beta.out"]),
    }


def run_once(argv):
    # stderr goes to a file: a pipe read only after the exit would fill up
    # (KrakenTools prints progress there) and block the child.
    with open(f"{RESULTS}/stderr.tmp", "w+b") as stderr:
        started = time.perf_counter()
        process = subprocess.Popen(argv, stdout=subprocess.DEVNULL, stderr=stderr)
        _, status, usage = os.wait4(process.pid, 0)
        wall = time.perf_counter() - started
        stderr.seek(0, os.SEEK_END)
        stderr.seek(max(0, stderr.tell() - 400))
        error = stderr.read().decode(errors="replace")
    code = os.waitstatus_to_exitcode(status)
    return {
        "ok": code == 0,
        "wall": wall,
        "cpu": usage.ru_utime + usage.ru_stime,
        "rss_mb": usage.ru_maxrss / RSS_UNIT,
        "error": error if code else "",
    }


def clean_outputs():
    shutil.rmtree(OUT, ignore_errors=True)
    os.makedirs(OUT, exist_ok=True)


def reps_for(impl):
    return RUST_REPS if impl.startswith("kc-") else PY_REPS


def bench(name, impls, log):
    print(f"\n## {name}", flush=True)
    results = {impl: [] for impl in impls}
    # Warm the page cache and skip anything that fails.
    for impl, argv in list(impls.items()):
        if impl.startswith("kc-"):
            first = run_once(argv)
            clean_outputs()
            if not first["ok"]:
                print(f"  {impl}: FAILED {first['error']}", flush=True)
                del impls[impl]
    for rep in range(max(map(reps_for, impls), default=0)):
        for impl, argv in impls.items():
            if len(results[impl]) >= reps_for(impl):
                continue
            run = run_once(argv)
            clean_outputs()
            run.update(case=name, impl=impl, rep=rep, load=os.getloadavg()[0])
            log.write(json.dumps(run) + "\n")
            log.flush()
            if not run["ok"]:
                print(f"  {impl}: FAILED {run['error']}", flush=True)
                break
            results[impl].append(run)
    summary = {}
    for impl, runs in results.items():
        if not runs:
            continue
        walls = [run["wall"] for run in runs]
        summary[impl] = {
            "median": statistics.median(walls), "min": min(walls), "max": max(walls),
            "cpu": statistics.median(run["cpu"] for run in runs),
            "rss": max(run["rss_mb"] for run in runs), "n": len(runs),
        }
        s = summary[impl]
        print(f"  {impl:12s} median {s['median']:8.3f}s  min {s['min']:8.3f}s  "
              f"cpu {s['cpu']:8.3f}s  rss {s['rss']:8.1f} MB  n={s['n']}", flush=True)
    return summary


def write_summary(all_results):
    current = f"kc-{VERSIONS[-1]}"
    lines = ["| case | impl | median s | min s | max s | CPU s | peak RSS MB | vs current |",
             "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for name, summary in all_results.items():
        base = summary.get(current, {}).get("median")
        for impl, s in summary.items():
            ratio = f"{s['median'] / base:.2f}x" if base else ""
            lines.append(f"| {name} | {impl} | {s['median']:.3f} | {s['min']:.3f} | "
                         f"{s['max']:.3f} | {s['cpu']:.3f} | {s['rss']:.1f} | {ratio} |")
    with open(f"{RESULTS}/summary.md", "w") as handle:
        handle.write("\n".join(lines) + "\n")


def main():
    ctx = setup()
    print(f"genus for extract: {ctx['genus']}; {len(ctx['kreports'])} kreports, "
          f"{len(ctx['brackens'])} bracken files", flush=True)
    wanted = set(sys.argv[1:])
    path = f"{RESULTS}/summary.json"
    all_results = json.load(open(path)) if os.path.exists(path) else {}
    with open(f"{RESULTS}/runs.jsonl", "a") as log:
        for name, impls in cases(ctx):
            if wanted and name not in wanted:
                continue
            all_results[name] = bench(name, dict(impls), log)
            with open(path, "w") as handle:
                json.dump(all_results, handle, indent=1)
            write_summary(all_results)
    print("BENCH_DONE", flush=True)


if __name__ == "__main__":
    main()
