"""Write the tables and charts of the benchmark results (stdlib only).

For every run folder results/<date>-<machine>/ that has summary.csv and
meta.json (see bench.py and export.py), writes:
  README.md      tables: KrakenClip vs KrakenTools, KrakenClip versions,
                 CPU use, parity, method and dataset
  charts/*.svg   speedup, wall time, peak memory and version charts
and results/README.md, the index of all runs.

Implementations are `krakentools` and `kc-<commit>`; the KrakenClip
commits are taken oldest first in the order of summary.csv, so the last one
is the current version.

Usage: python3 -I report.py [RESULTS_DIR]   (default: ../results)
"""

from __future__ import annotations

import csv
import html
import json
import math
import os
import sys

# Case id -> (label, KrakenTools equivalent or None, what it runs on).
CASES = {
    "make-ktaxonomy": ("make-ktaxonomy", "make_ktaxonomy.py",
                       "NCBI taxdump + 80,000 seqid2taxid lines"),
    "make-kreport": ("make-kreport", "make_kreport.py", "10 M paired reads, 1.6 GB"),
    "make-kreport-read-len": ("make-kreport --use-read-len",
                              "make_kreport.py --use-read-len", "10 M paired reads"),
    "make-kreport-gz-input": ("make-kreport, gzip input", None, "single-member gzip, 582 MB"),
    "make-kreport-bgzf-input": ("make-kreport, BGZF input", None, "BGZF, 492 MB"),
    "reclassify": ("reclassify", None, "10 M reads, confidence 0.1"),
    "reclassify-report-scores": ("reclassify + report + scores", None, "10 M reads"),
    "reclassify-gz-output": ("reclassify, BGZF output", None, "10 M reads to .gz"),
    "reclassify-bgzf-input": ("reclassify, BGZF input", None, "BGZF, 492 MB"),
    "extract-paired-children-gz-fastq": ("extract, paired gzip FASTQ",
                                         "extract_kraken_reads.py",
                                         "1 M read pairs, genus with children"),
    "extract-paired-children": ("extract, paired FASTQ", "extract_kraken_reads.py",
                                "1 M read pairs, genus with children"),
    "combine-kreports-200": ("combine-kreports, 200 reports", "combine_kreports.py",
                             "200 reports"),
    "mpa-200-combined": ("MPA merge, 200 reports", "kreport2mpa.py + combine_mpa.py",
                         "200 reports"),
    "abundance-matrix-200-tsv": ("abundance matrix TSV, 200", None, "200 reports, species"),
    "abundance-matrix-200-biom": ("abundance matrix BIOM, 200", None, "200 reports, species"),
    "beta-diversity-200-bracken": ("beta diversity, 200 samples", "beta_diversity.py",
                                   "200 Bracken tables"),
    "kreport2mpa": ("MPA export", "kreport2mpa.py", "1 report"),
    "kreport2krona": ("Krona export", "kreport2krona.py", "1 report"),
    "filter-bracken-exclude": ("filter Bracken", "filter_bracken.out.py", "1 Bracken table"),
    "alpha-diversity-shannon": ("alpha diversity (Shannon)", "alpha_diversity.py",
                                "1 Bracken table"),
}

# Validated categorical slots (light, dark): one per implementation, fixed.
SERIES = {"current": ("#257de0", "#338ced"),      # KrakenClip, current version
          "krakentools": ("#f47230", "#e76624"),
          "previous": ("#00b894", "#00a888")}     # KrakenClip, previous version
STYLE = """
.surface{fill:#ffffff}.t1{fill:#191919}.t2{fill:#666666}
.grid{stroke:#e7e7e7}.base{stroke:#c2c2c2}.ring{stroke:#ffffff}
.link{stroke:#c2c2c2}
.current{fill:#257de0}.krakentools{fill:#f47230}.previous{fill:#00b894}
@media (prefers-color-scheme: dark){
.surface{fill:#191919}.t1{fill:#efefef}.t2{fill:#9c9c9c}
.grid{stroke:#303030}.base{stroke:#474747}.ring{stroke:#191919}
.link{stroke:#474747}
.current{fill:#338ced}.krakentools{fill:#e76624}.previous{fill:#00a888}}
text{font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Helvetica,Arial,sans-serif}
"""

WIDTH = 820
LEFT = 250          # case labels end here
PLOT = (LEFT + 70, WIDTH - 70)
ROW = 30
TOP = 92            # title, subtitle and legend


def fmt_time(seconds):
    if seconds >= 10:
        return f"{seconds:.1f} s"
    if seconds >= 1:
        return f"{seconds:.2f} s"
    if seconds >= 0.1:
        return f"{seconds * 1000:.0f} ms"
    return f"{seconds * 1000:.1f} ms"


def fmt_mb(mb):
    return f"{mb:.0f} MB" if mb >= 10 else f"{mb:.1f} MB"


def tick_time(seconds):
    return f"{seconds:g} s" if seconds >= 1 else f"{seconds * 1000:g} ms"


def tick_mb(mb):
    return f"{mb:g} MB" if mb < 1000 else f"{mb / 1000:g} GB"


def fmt_x(ratio):
    return f"{ratio:.1f}×" if ratio < 100 else f"{ratio:.0f}×"


def esc(text):
    return html.escape(str(text), quote=True)


class Chart:
    """A horizontal chart with one row per case and a log x axis."""

    def __init__(self, title, subtitle, rows, lo, hi, legend):
        self.rows, self.lo, self.hi = rows, lo, hi
        self.height = TOP + ROW * rows + 46
        self.parts = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" height="{self.height}" '
            f'viewBox="0 0 {WIDTH} {self.height}" role="img" aria-labelledby="title desc">',
            f"<title id=\"title\">{esc(title)}</title><desc id=\"desc\">{esc(subtitle)}</desc>",
            f"<style>{STYLE}</style>",
            f'<rect class="surface" width="{WIDTH}" height="{self.height}" rx="8"/>',
            f'<text class="t1" x="20" y="30" font-size="16" font-weight="600">{esc(title)}</text>',
            f'<text class="t2" x="20" y="50" font-size="12">{esc(subtitle)}</text>',
        ]
        x = 20
        for name, label in legend:
            self.parts.append(f'<circle class="{name}" cx="{x + 5}" cy="70" r="5"/>')
            self.parts.append(f'<text class="t2" x="{x + 15}" y="74" font-size="12">'
                              f'{esc(label)}</text>')
            x += 30 + 7 * len(label)

    def x(self, value):
        span = math.log10(self.hi) - math.log10(self.lo)
        share = (math.log10(value) - math.log10(self.lo)) / span
        return PLOT[0] + share * (PLOT[1] - PLOT[0])

    def y(self, row):
        return TOP + ROW * row + ROW / 2

    def axis(self, ticks):
        bottom = TOP + ROW * self.rows
        for value, label in ticks:
            x = self.x(value)
            self.parts.append(f'<line class="grid" x1="{x:.1f}" x2="{x:.1f}" y1="{TOP - 6}" '
                              f'y2="{bottom}" stroke-width="1"/>')
            self.parts.append(f'<text class="t2" x="{x:.1f}" y="{bottom + 18}" font-size="11" '
                              f'text-anchor="middle">{esc(label)}</text>')
        self.parts.append(f'<line class="base" x1="{PLOT[0]}" x2="{PLOT[1]}" y1="{bottom}" '
                          f'y2="{bottom}" stroke-width="1"/>')

    def label(self, row, text, note=""):
        y = self.y(row)
        self.parts.append(f'<text class="t1" x="{LEFT}" y="{y + 4:.1f}" font-size="12" '
                          f'text-anchor="end">{esc(text)}</text>')
        if note:
            self.parts.append(f'<text class="t2" x="{LEFT + 8}" y="{y + 4:.1f}" font-size="11">'
                              f'{esc(note)}</text>')

    def value(self, x, row, text, anchor):
        self.parts.append(f'<text class="t1" x="{x:.1f}" y="{self.y(row) + 4:.1f}" '
                          f'font-size="11" text-anchor="{anchor}">{esc(text)}</text>')

    def dumbbell(self, row, points, fmt):
        """points: [(series, value, tooltip)]; the larger value is labelled on the right."""
        y = self.y(row)
        xs = sorted((self.x(value), series, value, tip) for series, value, tip in points)
        self.parts.append(f'<line class="link" x1="{xs[0][0]:.1f}" x2="{xs[-1][0]:.1f}" '
                          f'y1="{y:.1f}" y2="{y:.1f}" stroke-width="2"/>')
        # Dots that would hide each other are moved apart vertically.
        dodge = 5 if xs[-1][0] - xs[0][0] < 12 else 0
        for index, (x, series, value, tip) in enumerate(xs):
            cy = y + dodge * (2 * index - (len(xs) - 1)) / max(1, len(xs) - 1)
            self.parts.append(f'<circle class="{series} ring" cx="{x:.1f}" cy="{cy:.1f}" r="5.5" '
                              f'stroke-width="2"><title>{esc(tip)}</title></circle>')
        self.value(xs[0][0] - 10, row, fmt(xs[0][2]), "end")
        self.value(xs[-1][0] + 10, row, fmt(xs[-1][2]), "start")

    def bar(self, row, value, series, text, tip):
        """A bar from the axis start (lo) to value, rounded at its data end."""
        y, x0, x1 = self.y(row), self.x(self.lo), self.x(value)
        h, r = 14, 4
        top = y - h / 2
        self.parts.append(
            f'<path class="{series}" d="M{x0:.1f},{top:.1f} H{x1 - r:.1f} '
            f'Q{x1:.1f},{top:.1f} {x1:.1f},{top + r:.1f} V{top + h - r:.1f} '
            f'Q{x1:.1f},{top + h:.1f} {x1 - r:.1f},{top + h:.1f} H{x0:.1f} Z">'
            f'<title>{esc(tip)}</title></path>')
        self.value(x1 + 8, row, text, "start")

    def save(self, path):
        with open(path, "w") as handle:
            handle.write("\n".join(self.parts + ["</svg>"]) + "\n")


def decade_ticks(lo, hi, fmt):
    ticks = []
    for power in range(math.floor(math.log10(lo)), math.ceil(math.log10(hi)) + 1):
        value = 10.0 ** power
        if lo <= value <= hi:
            ticks.append((value, fmt(value)))
    return ticks


def padded(values, pad=4.0):
    return min(values) / pad, max(values) * pad


def load_run(folder):
    with open(os.path.join(folder, "meta.json")) as handle:
        meta = json.load(handle)
    summary, order = {}, []
    with open(os.path.join(folder, "summary.csv")) as handle:
        for row in csv.DictReader(handle):
            case, impl = row["case"], row["impl"]
            summary.setdefault(case, {})[impl] = {
                "median": float(row["median_s"]), "min": float(row["min_s"]),
                "max": float(row["max_s"]), "cpu": float(row["cpu_s"]),
                "rss": float(row["peak_rss_mb"]), "n": int(row["n"]),
            }
            if impl.startswith("kc-") and impl not in order:
                order.append(impl)
    parity = ""
    if os.path.exists(os.path.join(folder, "parity.txt")):
        with open(os.path.join(folder, "parity.txt")) as handle:
            parity = handle.read()
    return meta, summary, order, parity


def ordered_cases(summary):
    known = [case for case in CASES if case in summary]
    return known + [case for case in summary if case not in CASES]


def case_label(case):
    return CASES.get(case, (case, None, ""))[0]


def charts(folder, meta, summary, order):
    os.makedirs(os.path.join(folder, "charts"), exist_ok=True)
    current = order[-1]
    previous = order[-2] if len(order) > 1 else None
    machine = meta["machine"]["model"].split(", ")[-1]
    versus = [case for case in ordered_cases(summary)
              if "krakentools" in summary[case] and current in summary[case]]
    made = []

    # Speedup over KrakenTools, largest first.
    speed = sorted(((summary[c]["krakentools"]["median"] / summary[c][current]["median"], c)
                    for c in versus), reverse=True)
    if speed:
        chart = Chart("KrakenClip speedup over KrakenTools",
                      f"Median wall time of KrakenTools ÷ KrakenClip {current[3:]}, "
                      f"{machine}; log scale", len(speed), 1, max(s for s, _ in speed) * 1.8,
                      [])
        chart.axis(decade_ticks(1, chart.hi, lambda v: f"{v:g}×"))
        for row, (ratio, case) in enumerate(speed):
            chart.label(row, case_label(case))
            chart.bar(row, ratio, "current", fmt_x(ratio),
                      f"{case_label(case)}: {fmt_x(ratio)} faster")
        chart.save(os.path.join(folder, "charts", "speedup.svg"))
        made.append(("speedup.svg", "KrakenClip speedup over KrakenTools"))

    def versus_chart(name, title, key, fmt, tick, unit_note):
        values = [summary[c][i][key] for c in versus for i in ("krakentools", current)]
        lo, hi = padded(values)
        chart = Chart(title, f"{unit_note}, {machine}; log scale", len(versus), lo, hi,
                      [("krakentools", "KrakenTools"),
                       ("current", f"KrakenClip {current[3:]}")])
        chart.axis(decade_ticks(lo, hi, tick))
        for row, case in enumerate(versus):
            chart.label(row, case_label(case))
            chart.dumbbell(row, [
                (impl_class, summary[case][impl][key],
                 f"{case_label(case)}, {impl_name}: {fmt(summary[case][impl][key])}")
                for impl, impl_class, impl_name in (
                    ("krakentools", "krakentools", "KrakenTools"),
                    (current, "current", f"KrakenClip {current[3:]}"))], fmt)
        chart.save(os.path.join(folder, "charts", name))
        made.append((name, title))

    if versus:
        versus_chart("time.svg", "Wall time: KrakenTools vs KrakenClip", "median", fmt_time,
                     tick_time, "Median of the repetitions")
        versus_chart("memory.svg", "Peak memory: KrakenTools vs KrakenClip", "rss", fmt_mb,
                     tick_mb, "Peak resident memory (max over the repetitions)")

    if previous:
        cases = [c for c in ordered_cases(summary)
                 if previous in summary[c] and current in summary[c]]
        values = [summary[c][i]["median"] for c in cases for i in (previous, current)]
        lo, hi = padded(values)
        chart = Chart("KrakenClip versions", f"Median wall time, {machine}; log scale",
                      len(cases), lo, hi,
                      [("previous", f"KrakenClip {previous[3:]}"),
                       ("current", f"KrakenClip {current[3:]}")])
        chart.axis(decade_ticks(lo, hi, tick_time))
        for row, case in enumerate(cases):
            chart.label(row, case_label(case))
            chart.dumbbell(row, [
                ("previous", summary[case][previous]["median"],
                 f"{case_label(case)}, {previous[3:]}: "
                 f"{fmt_time(summary[case][previous]['median'])}"),
                ("current", summary[case][current]["median"],
                 f"{case_label(case)}, {current[3:]}: "
                 f"{fmt_time(summary[case][current]['median'])}")], fmt_time)
        chart.save(os.path.join(folder, "charts", "versions.svg"))
        made.append(("versions.svg", "KrakenClip versions"))
    return made


def table(header, rows, align):
    lines = ["| " + " | ".join(header) + " |",
             "| " + " | ".join("---:" if a == "r" else "---" for a in align) + " |"]
    lines += ["| " + " | ".join(row) + " |" for row in rows]
    return "\n".join(lines)


def run_readme(folder, meta, summary, order, parity, made):
    current = order[-1]
    previous = order[-2] if len(order) > 1 else None
    m = meta["machine"]
    kt = meta["implementations"].get("krakentools", {})
    name = os.path.basename(folder)
    out = [f"# Benchmark run {name}", "",
           f"{m['model']}, {m['cpu_cores']} cores, {m['memory_gb']} GB, {m['os']}. "
           f"KrakenClip {', '.join(i[3:] for i in order)} (current: {current[3:]}); "
           f"KrakenTools {kt.get('commit', '?')[:7]} on Python {kt.get('python', '?')}. "
           f"Medians of {meta['method']['repetitions']['krakenclip']} KrakenClip and "
           f"{meta['method']['repetitions']['krakentools']} KrakenTools runs.", "",
           "Raw data: [`runs.csv`](runs.csv) (every run), [`summary.csv`](summary.csv) "
           "(per case), [`meta.json`](meta.json) (machine, versions, method, dataset), "
           "[`parity.txt`](parity.txt), [`bench.log`](bench.log).", ""]

    out += ["## Charts", ""]
    for file, title in made:
        out += [f"![{title}](charts/{file})", ""]

    versus = [c for c in ordered_cases(summary) if "krakentools" in summary[c]
              and current in summary[c]]
    if versus:
        rows = []
        for case in versus:
            k, c = summary[case]["krakentools"], summary[case][current]
            rows.append([case_label(case), f"`{CASES.get(case, ('', '', ''))[1]}`",
                         fmt_time(k["median"]), fmt_time(c["median"]),
                         f"**{fmt_x(k['median'] / c['median'])}**",
                         fmt_mb(k["rss"]), fmt_mb(c["rss"]),
                         f"{k['rss'] / c['rss']:.2f}"])
        out += ["## KrakenClip vs KrakenTools", "",
                f"KrakenClip {current[3:]}. *Speedup* is KrakenTools time ÷ KrakenClip time; "
                "*memory ratio* is KrakenTools peak memory ÷ KrakenClip peak memory "
                "(above 1: KrakenClip uses less).", "",
                table(["case", "KrakenTools script", "KrakenTools", "KrakenClip", "speedup",
                       "KrakenTools memory", "KrakenClip memory", "memory ratio"], rows,
                      "llrrrrrr"), ""]

    if previous:
        rows = []
        for case in ordered_cases(summary):
            if previous not in summary[case] or current not in summary[case]:
                continue
            p, c = summary[case][previous], summary[case][current]
            rows.append([case_label(case), fmt_time(p["median"]), fmt_time(c["median"]),
                         fmt_x(p["median"] / c["median"]), fmt_mb(p["rss"]), fmt_mb(c["rss"])])
        out += ["## KrakenClip versions", "",
                f"*Change* is {previous[3:]} time ÷ {current[3:]} time (above 1: faster now).",
                "", table(["case", f"{previous[3:]}", f"{current[3:]}", "change",
                           f"{previous[3:]} memory", f"{current[3:]} memory"], rows, "lrrrrr"),
                ""]

    rows = []
    for case in ordered_cases(summary):
        if current not in summary[case]:
            continue
        c = summary[case][current]
        rows.append([case_label(case), CASES.get(case, ("", "", ""))[2], fmt_time(c["median"]),
                     f"{fmt_time(c['min'])} – {fmt_time(c['max'])}", fmt_time(c["cpu"]),
                     f"{c['cpu'] / c['median']:.1f}"])
    out += ["## KrakenClip time and CPU use", "",
            f"KrakenClip {current[3:]}. *Cores busy* is CPU time ÷ wall time: about 1 for a "
            "single-threaded command.", "",
            table(["case", "input", "median", "range", "CPU", "cores busy"], rows, "llrrrr"), ""]

    if parity:
        out += ["## Output parity", "",
                "KrakenTools and KrakenClip run once on the same inputs "
                "([`scripts/parity.sh`](../../scripts/parity.sh)):", "", "```",
                parity.replace("PARITY_DONE\n", "").rstrip(), "```", ""]

    if meta.get("notes"):
        out += ["## Notes", ""] + [f"- {note}" for note in meta["notes"]] + [""]

    out += ["## Method and dataset", ""]
    out += [f"- **{key}**: {value}" for key, value in meta["method"].items()
            if not isinstance(value, dict)]
    out += [f"- **{key}**: {value}" for key, value in meta["dataset"].items()]
    with open(os.path.join(folder, "README.md"), "w") as handle:
        handle.write("\n".join(out) + "\n")


def index(results, runs):
    out = ["# Benchmark results", "",
           "End-to-end timings of KrakenClip and the KrakenTools scripts on the same "
           "synthetic data (see [`../README.md`](../README.md) for the method and how to "
           "reproduce a run). One folder per run, newest first; each has its tables, "
           "charts and raw data.", "",
           "| run | machine | KrakenClip | KrakenTools | speedup over KrakenTools |",
           "| --- | --- | --- | --- | --- |"]
    for name, meta, summary, order in runs:
        current = order[-1]
        speed = [summary[c]["krakentools"]["median"] / summary[c][current]["median"]
                 for c in summary if "krakentools" in summary[c] and current in summary[c]]
        span = f"{fmt_x(min(speed))} – {fmt_x(max(speed))}" if speed else ""
        m = meta["machine"]
        kt = meta["implementations"].get("krakentools", {}).get("commit", "")[:7]
        out.append(f"| [{name}]({name}/README.md) | {m['model']}, {m['cpu_cores']} cores, "
                   f"{m['memory_gb']} GB | {', '.join(i[3:] for i in order)} | {kt} | {span} |")
    name, meta, summary, order = runs[0]
    current = order[-1]
    out += ["", f"## Latest run: {name}", ""]
    for file, title in (("speedup.svg", "KrakenClip speedup over KrakenTools"),
                        ("time.svg", "Wall time"), ("memory.svg", "Peak memory")):
        if os.path.exists(os.path.join(results, name, "charts", file)):
            out += [f"![{title}]({name}/charts/{file})", ""]
    rows = []
    for case in ordered_cases(summary):
        if "krakentools" not in summary[case] or current not in summary[case]:
            continue
        k, c = summary[case]["krakentools"], summary[case][current]
        rows.append([case_label(case), fmt_time(k["median"]), fmt_time(c["median"]),
                     f"**{fmt_x(k['median'] / c['median'])}**", fmt_mb(k["rss"]),
                     fmt_mb(c["rss"])])
    out += [table(["case", "KrakenTools", f"KrakenClip {current[3:]}", "speedup",
                   "KrakenTools memory", "KrakenClip memory"], rows, "lrrrrr"), "",
            f"All tables, including the cases without a KrakenTools equivalent, are in "
            f"[{name}]({name}/README.md).", ""]
    with open(os.path.join(results, "README.md"), "w") as handle:
        handle.write("\n".join(out).rstrip("\n") + "\n")


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    results = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "..", "results")
    runs = []
    for name in sorted(os.listdir(results), reverse=True):
        folder = os.path.join(results, name)
        if not os.path.exists(os.path.join(folder, "summary.csv")) or \
                not os.path.exists(os.path.join(folder, "meta.json")):
            continue
        meta, summary, order, parity = load_run(folder)
        made = charts(folder, meta, summary, order)
        run_readme(folder, meta, summary, order, parity, made)
        runs.append((name, meta, summary, order))
        print(f"{name}: {len(summary)} cases, {len(made)} charts")
    if runs:
        index(results, runs)


if __name__ == "__main__":
    main()
