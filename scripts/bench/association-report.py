"""Summarize scripts/bench/run-benchmarks.sh --analysis results (tassel-6#206) as Markdown.

Usage: association-report.py RESULTS_TSV [--dataset NAME ...]

Every row of RESULTS_TSV is one run, warm-up included. Warm-ups are dropped; the median of the measured runs is
reported with its min and max, and a configuration whose (max - min) / median is over 10% is flagged with '!' so it
can be investigated before a speedup is quoted. tests/s is traits x markers over the median wall time. Scaling is the
one-thread median over the N-thread median of the same method, mode, and dataset; speedups divide matched methods at
the same thread count and mode.

With the stages and writer modes (tassel-6#276), the stages.tsv, writer.tsv, and checksums.tsv beside RESULTS_TSV add
the median seconds of each stage, the writer-only replays' rates, allocation, and collections, and whether every report
file is the same with the stage profile as without it.
"""
import csv
import os
import statistics
import sys
from collections import defaultdict

SPREAD_LIMIT = 0.10

# (faster candidate, baseline): the ratio printed is baseline / candidate, so above 1 means the first is faster.
PAIRS = [
    ("t6-fast", "t5-fast"),
    ("t6-glm-add", "t5-fast"),
    ("t6-glm-add", "t6-fast"),
    ("t6-glm", "t5-glm"),
    ("t6-glm-add", "plink2-glm"),
    ("t6-mlm", "t5-mlm"),
    ("t6-mlm-add", "gcta-mlma"),
    ("t6-mlm-em-add", "gemma-lmm"),
]


def number(text):
    try:
        return float(text)
    except ValueError:
        return None


def seconds(value):
    if value is None:
        return "-"
    return f"{value:.3f} s" if value < 10 else f"{value:.1f} s"


def read_tsv(path, only):
    if not os.path.exists(path):
        return []
    with open(path) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    return [r for r in rows if not only or r["dataset"] in only]


def configuration(r):
    return r["dataset"], r["analysis"], r["method"], int(r["threads"]), r["max_p"]


STAGE_ORDER = ["read", "align", "analysis", "collect", "wait", "adjust", "table", "format", "write", "spill", "replay",
               "close", "output", "other", "report_io", "spill_io"]


def print_stages(path, only):
    runs = defaultdict(lambda: defaultdict(dict))
    for r in read_tsv(path, only):
        if r["run"] == "warmup" or number(r["seconds"]) is None:
            continue
        runs[configuration(r) + (r["mode"],)][r["run"]][r["measure"]] = number(r["seconds"])
    if not runs:
        return
    print("\n## Stages\n")
    print("Median seconds per stage over the measured runs, and its share of the median total. Stages are exclusive and"
          " add up to each run's total; report_io and spill_io are the operating system's writes, which overlap write,"
          " spill, replay, close, and output. The stages mode leaves out JVM startup, which its e2e wall time"
          " includes; the writer mode is the replay alone.\n")
    print("| Dataset | Analysis | Method | Threads | maxP | Mode | Runs | Total | Spread | "
          + " | ".join(STAGE_ORDER) + " |")
    print("|---|---|---|---:|---:|---|---:|---:|---:|" + "---:|" * len(STAGE_ORDER))
    for key in sorted(runs):
        measured = list(runs[key].values())
        totals = sorted(m["total"] for m in measured)
        total = totals[(len(totals) + 1) // 2 - 1]
        spread = (totals[-1] - totals[0]) / total if total else 0.0
        cells = []
        for stage in STAGE_ORDER:
            median = statistics.median(m.get(stage, 0.0) for m in measured)
            cells.append(f"{median:.3f} ({median / total:.0%})" if total and median >= 0.0005 else "0")
        flag = " !" if spread > SPREAD_LIMIT else ""
        dataset, analysis, method, threads, maxp, mode = key
        print(f"| {dataset} | {analysis} | {method} | {threads} | {maxp} | {mode} | {len(measured)} |"
              f" {seconds(total)} | {spread:.1%}{flag} | " + " | ".join(cells) + " |")


def print_writer(path, only):
    replays = defaultdict(list)
    for r in read_tsv(path, only):
        if r["run"] != "warmup":
            replays[configuration(r)].append(r)
    if not replays:
        return
    print("\n## Writer-only replay\n")
    print("The replay with the median wall time. Allocation is the replaying thread's; the heap peak is the heap pools'"
          " (an upper bound, with the captured results in it); spill bytes are the temporary files'; peak RSS is the"
          " whole process's, run and capture included.\n")
    print("| Dataset | Analysis | Method | Threads | maxP | Replays | Median | Spread | Rows | Bytes | Rows/s | MiB/s |"
          " Alloc MiB | GCs | GC time | Heap peak MiB | Spill bytes | Peak RSS |")
    print("|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for key in sorted(replays):
        rows = sorted(replays[key], key=lambda r: number(r["wall_s"]))
        middle = rows[(len(rows) + 1) // 2 - 1]
        walls = [number(r["wall_s"]) for r in rows]
        median = number(middle["wall_s"])
        spread = (walls[-1] - walls[0]) / median if median else 0.0
        flag = " !" if spread > SPREAD_LIMIT else ""
        dataset, analysis, method, threads, maxp = key
        print(f"| {dataset} | {analysis} | {method} | {threads} | {maxp} | {len(rows)} | {seconds(median)} |"
              f" {spread:.1%}{flag} | {middle['rows']} | {middle['bytes']} | {middle['rows_per_s']} |"
              f" {middle['mib_per_s']} | {middle['alloc_mib']} | {middle['gc_count']} | {middle['gc_s']} s |"
              f" {middle['heap_peak_mib']} | {middle['spill_bytes']} | {middle['rss_mib']} MiB |")


def print_checksums(path, only):
    hashes = defaultdict(lambda: defaultdict(lambda: defaultdict(set)))
    for r in read_tsv(path, only):
        if r["run"] == "warmup":
            continue
        kind = r["mode"] if r["mode"] != "writer" else "writer-" + r["run"]
        hashes[configuration(r)][r["file"]][kind].add(r["sha256"])
    if not hashes:
        return
    print("\n## Reports with the stage profile on and off\n")
    print("Every measured run's SHA-256 of each report file: e2e (no profile) against stages (--stage-profile, the same"
          " paths), and the writer's run against its last replay. One hash per file means byte-identical.\n")
    print("| Dataset | Analysis | Method | Threads | maxP | Files | e2e = stages | Writer replay = run |")
    print("|---|---|---|---:|---:|---:|---|---|")

    def same(files, first, second):
        pairs = [(kinds.get(first), kinds.get(second)) for kinds in files.values()]
        pairs = [(a, b) for a, b in pairs if a and b]
        if not pairs:
            return "-"
        return "yes" if all(len(a | b) == 1 for a, b in pairs) else "NO"

    for key in sorted(hashes):
        files = hashes[key]
        dataset, analysis, method, threads, maxp = key
        print(f"| {dataset} | {analysis} | {method} | {threads} | {maxp} | {len(files)} |"
              f" {same(files, 'e2e', 'stages')} | {same(files, 'writer-run', 'writer-replay')} |")


def main():
    args = sys.argv[1:]
    if not args:
        raise SystemExit(__doc__)
    path = args[0]
    only = set(args[i + 1] for i, a in enumerate(args) if a == "--dataset")
    with open(path) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if only:
        rows = [r for r in rows if r["dataset"] in only]

    groups = defaultdict(list)
    problems = []
    for r in rows:
        key = (r["dataset"], r["analysis"], r["method"], r["mode"], int(r["threads"]), r["max_p"])
        if r["status"] != "ok":
            problems.append(r)
            continue
        if r["run"] == "warmup":
            continue
        groups[key].append(r)

    summary = {}
    print("## Medians\n")
    print("| Dataset | Analysis | Method | Mode | Threads | maxP | Median | Min | Max | Spread | Model | Test |"
          " tests/s | Peak RSS | Rows | Bytes | Report |")
    print("|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|")
    for key in sorted(groups):
        runs = groups[key]
        walls = sorted(number(r["wall_s"]) for r in runs)
        median = walls[(len(walls) + 1) // 2 - 1]
        middle = next(r for r in runs if number(r["wall_s"]) == median)
        spread = (walls[-1] - walls[0]) / median if median else 0.0
        tests = int(middle["traits"]) * int(middle["markers"])
        rss = statistics.median(number(r["rss_mib"]) or 0 for r in runs)
        summary[key] = median
        flag = " !" if spread > SPREAD_LIMIT else ""
        print(f"| {key[0]} | {key[1]} | {key[2]} | {key[3]} | {key[4]} | {key[5]} | {seconds(median)} |"
              f" {seconds(walls[0])} | {seconds(walls[-1])} | {spread:.1%}{flag} |"
              f" {seconds(number(middle['model_s']))} | {seconds(number(middle['test_s']))} |"
              f" {tests / median:,.0f} | {rss:,.0f} MiB | {middle['rows']} | {middle['bytes']} |"
              f" {middle['report']} |")

    print("\n## Scaling against one thread\n")
    print("| Dataset | Method | Mode | maxP | Threads | Median | Speedup | Efficiency |")
    print("|---|---|---|---:|---:|---:|---:|---:|")
    for key in sorted(summary):
        dataset, analysis, method, mode, threads, maxp = key
        one = summary.get((dataset, analysis, method, mode, 1, maxp))
        if one is None or threads == 1:
            continue
        speedup = one / summary[key]
        print(f"| {dataset} | {method} | {mode} | {maxp} | {threads} | {seconds(summary[key])} | {speedup:.2f}x |"
              f" {speedup / threads:.2f} |")

    print("\n## Matched methods\n")
    print("| Dataset | Mode | Threads | maxP | Faster? | Baseline | Candidate | Baseline / candidate |")
    print("|---|---|---:|---:|---|---:|---:|---:|")
    by_method = defaultdict(dict)
    for (dataset, analysis, method, mode, threads, maxp), median in summary.items():
        by_method[(dataset, mode, threads, maxp)].setdefault(method, median)
    for context in sorted(by_method):
        medians = by_method[context]
        for candidate, baseline in PAIRS:
            if candidate in medians and baseline in medians:
                dataset, mode, threads, maxp = context
                ratio = medians[baseline] / medians[candidate]
                print(f"| {dataset} | {mode} | {threads} | {maxp} | {candidate} vs {baseline} |"
                      f" {seconds(medians[baseline])} | {seconds(medians[candidate])} | {ratio:.2f}x |")

    if problems:
        print("\n## Skipped, failed, or timed out\n")
        print("| Dataset | Analysis | Method | Mode | Threads | Run | Status | Wall |")
        print("|---|---|---|---|---:|---|---|---:|")
        seen = set()
        for r in problems:
            key = (r["dataset"], r["analysis"], r["method"], r["mode"], r["threads"], r["status"])
            if key in seen:
                continue
            seen.add(key)
            print(f"| {r['dataset']} | {r['analysis']} | {r['method']} | {r['mode']} | {r['threads']} | {r['run']} |"
                  f" {r['status']} | {r['wall_s']} |")


    directory = os.path.dirname(os.path.abspath(path))
    print_stages(os.path.join(directory, "stages.tsv"), only)
    print_writer(os.path.join(directory, "writer.tsv"), only)
    print_checksums(os.path.join(directory, "checksums.tsv"), only)


if __name__ == "__main__":
    main()
