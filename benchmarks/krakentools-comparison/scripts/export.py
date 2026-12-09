"""Turn a bench.py results folder into CSV files for charts.

  runs.csv     one row per timed run: case, impl, rep, wall_s, cpu_s, rss_mb, load
  summary.csv  one row per case and implementation: median/min/max wall, median
               CPU, peak RSS, and the speedup and memory ratio of KrakenTools
               over that implementation (empty where KrakenTools has no
               equivalent command)

Usage: python3 -I export.py RESULTS_DIR
"""

from __future__ import annotations

import csv
import json
import os
import sys


def main():
    folder = sys.argv[1]
    with open(os.path.join(folder, "runs.jsonl")) as handle:
        runs = [json.loads(line) for line in handle if line.strip()]
    with open(os.path.join(folder, "runs.csv"), "w", newline="") as handle:
        out = csv.writer(handle, lineterminator="\n")
        out.writerow(["case", "impl", "rep", "ok", "wall_s", "cpu_s", "rss_mb", "load"])
        for run in runs:
            out.writerow([run["case"], run["impl"], run["rep"], int(run["ok"]),
                          f"{run['wall']:.4f}", f"{run['cpu']:.4f}",
                          f"{run['rss_mb']:.1f}", f"{run.get('load', 0):.2f}"])
    with open(os.path.join(folder, "summary.json")) as handle:
        summary = json.load(handle)
    with open(os.path.join(folder, "summary.csv"), "w", newline="") as handle:
        out = csv.writer(handle, lineterminator="\n")
        out.writerow(["case", "impl", "n", "median_s", "min_s", "max_s", "cpu_s",
                      "peak_rss_mb", "krakentools_speedup", "krakentools_rss_ratio"])
        for case, impls in summary.items():
            reference = impls.get("krakentools")
            for impl, s in impls.items():
                speedup = rss_ratio = ""
                if reference and impl != "krakentools":
                    speedup = f"{reference['median'] / s['median']:.2f}"
                    rss_ratio = f"{reference['rss'] / s['rss']:.2f}"
                out.writerow([case, impl, s["n"], f"{s['median']:.4f}", f"{s['min']:.4f}",
                              f"{s['max']:.4f}", f"{s['cpu']:.4f}", f"{s['rss']:.1f}",
                              speedup, rss_ratio])
    print(f"{len(runs)} runs, {len(summary)} cases")


if __name__ == "__main__":
    main()
