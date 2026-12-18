"""Summarize scripts/bench/run-benchmarks.sh --analysis results (tassel-6#206) as Markdown.

Usage: association-report.py RESULTS_TSV [--dataset NAME ...]

Every row of RESULTS_TSV is one run, warm-up included. Warm-ups are dropped; the median of the measured runs is
reported with its min and max, and a configuration whose (max - min) / median is over 10% is flagged with '!' so it
can be investigated before a speedup is quoted. tests/s is traits x markers over the median wall time. Scaling is the
one-thread median over the N-thread median of the same method, mode, and dataset; speedups divide matched methods at
the same thread count and mode.
"""
import csv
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


if __name__ == "__main__":
    main()
