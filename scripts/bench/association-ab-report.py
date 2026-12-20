#!/usr/bin/env python3
"""Summarizes scripts/bench/association-ab.sh OUT as Markdown: baseline against candidate end to end and in the
writer-only replay, with medians, min-max, an exact two-sided Mann-Whitney p, peak RSS, report agreement, and the
replays' stages, allocation, and collections (tassel-6#278). Standard library only.

Usage: python3 -I scripts/bench/association-ab-report.py OUT
"""
import csv
import glob
import itertools
import os
import re
import statistics
import sys

OUT = sys.argv[1]
METHODS = ["fast", "glm", "glm-bh", "mlm", "mlm-bh"]
LABEL = {
    "fast": "FastAssociation",
    "glm": "GLM legacy",
    "glm-bh": "GLM modern + BH",
    "mlm": "MLM legacy",
    "mlm-bh": "MLM modern + BH",
}


def mann_whitney_p(a, b):
    """Exact two-sided p for the rank-sum of a against b (no ties expected in wall times; ties get mid-ranks)."""
    pooled = sorted(a + b)
    rank = {}
    i = 0
    while i < len(pooled):
        j = i
        while j < len(pooled) and pooled[j] == pooled[i]:
            j += 1
        for k in range(i, j):
            rank.setdefault(pooled[k], (i + j + 1) / 2)
        i = j
    ranks = [rank[x] for x in pooled]
    observed = sum(rank[x] for x in a)
    n = len(a)
    mean = n * (len(pooled) + 1) / 2
    extreme = 0
    total = 0
    for combo in itertools.combinations(ranks, n):
        total += 1
        if abs(sum(combo) - mean) >= abs(observed - mean) - 1e-9:
            extreme += 1
    return extreme / total


def summary(values):
    m = statistics.median(values)
    spread = (max(values) - min(values)) / m * 100 if m else 0
    return m, min(values), max(values), spread


def fmt(values, unit="s", digits=2):
    m, lo, hi, spread = summary(values)
    flag = " !" if spread > 10 else ""
    return f"{m:.{digits}f} {unit} ({lo:.{digits}f}-{hi:.{digits}f}){flag}"


def e2e():
    rows = list(csv.DictReader(open(f"{OUT}/results.e2e.tsv"), delimiter="\t"))
    print("## End to end (CLI from files to finished reports), measured rounds only\n")
    print("| Report | Runs each | Baseline | Candidate | Candidate / baseline | Mann-Whitney p | Peak RSS base / cand "
          "| Bytes | Same bytes |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|---|")
    for m in METHODS:
        sel = [r for r in rows if r["method"] == m and r["round"] != "0"]
        if not sel:
            continue
        assert all(r["exit"] == "0" for r in sel), m
        base = [float(r["real_s"]) for r in sel if r["build"] == "base"]
        cand = [float(r["real_s"]) for r in sel if r["build"] == "cand"]
        rss_b = statistics.median(int(r["rss_bytes"]) for r in sel if r["build"] == "base") / 2**20
        rss_c = statistics.median(int(r["rss_bytes"]) for r in sel if r["build"] == "cand") / 2**20
        all_rows = [r for r in rows if r["method"] == m]
        shas = {r["files_sha"] for r in all_rows}
        sizes = {r["bytes"] for r in all_rows}
        ratio = statistics.median(cand) / statistics.median(base)
        print(f"| {LABEL[m]} | {len(base)} | {fmt(base)} | {fmt(cand)} | {ratio:.2f} | "
              f"{mann_whitney_p(base, cand):.2g} | {rss_b:,.0f} / {rss_c:,.0f} MiB | {int(next(iter(sizes))):,} | "
              f"{'yes' if len(shas) == 1 and len(sizes) == 1 else 'NO: ' + ' '.join(sorted(shas))} |")
    print()


PASS = re.compile(r"^pass=(\d+) (.*)$")


def replays(build, method):
    out = []
    for path in sorted(glob.glob(f"{OUT}/logs/writer/{method}/{build}.*.stdout")):
        round_ = int(os.path.basename(path).split(".")[1])
        if round_ == 0:
            continue
        identical = False
        for line in open(path):
            m = PASS.match(line)
            if m:
                fields = dict(kv.split("=", 1) for kv in m.group(2).split())
                out.append({k: float(v) for k, v in fields.items() if v != "NA"})
            if line.startswith("operation=") and "identical=true" in line:
                identical = True
        assert identical, path
    return out


def writer():
    print("## Writer-only replay (`tassel dev association-report-bench --runs 3`), measured rounds only\n")
    print("| Report | Replays each | Baseline wall | Candidate wall | Ratio | Mann-Whitney p | format base | "
          "format cand | Alloc base | Alloc cand | GCs base / cand |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for m in METHODS:
        b = replays("base", m)
        c = replays("cand", m)
        if not b or not c:
            continue
        bw = [x["wall"] for x in b]
        cw = [x["wall"] for x in c]
        ratio = statistics.median(cw) / statistics.median(bw)
        print(f"| {LABEL[m]} | {len(bw)} | {fmt(bw, digits=3)} | {fmt(cw, digits=3)} | {ratio:.2f} | "
              f"{mann_whitney_p(bw, cw):.2g} | {statistics.median(x['format'] for x in b):.3f} s | "
              f"{statistics.median(x['format'] for x in c):.3f} s | "
              f"{statistics.median(x['alloc_mib'] for x in b):,.0f} MiB | "
              f"{statistics.median(x['alloc_mib'] for x in c):,.0f} MiB | "
              f"{statistics.median(x['gc_count'] for x in b):.0f} / {statistics.median(x['gc_count'] for x in c):.0f} |")
    print()
    print("Median replay stages, seconds (base -> cand):\n")
    keys = ["format", "write", "spill", "replay", "close", "adjust"]
    print("| Report | rows (all reports) | bytes | " + " | ".join(keys) + " | rows/s base -> cand |")
    print("|---|---:|---:|" + "---:|" * len(keys) + "---:|")
    for m in METHODS:
        b = replays("base", m)
        c = replays("cand", m)
        if not b or not c:
            continue
        cells = [f"{statistics.median(x[k] for x in b):.3f} -> {statistics.median(x[k] for x in c):.3f}" for k in keys]
        print(f"| {LABEL[m]} | {b[0]['rows']:,.0f} | {b[0]['bytes']:,.0f} | " + " | ".join(cells) +
              f" | {statistics.median(x['rows_per_s'] for x in b):,.0f} -> "
              f"{statistics.median(x['rows_per_s'] for x in c):,.0f} |")
    print()


if os.path.exists(f"{OUT}/results.e2e.tsv"):
    e2e()
if glob.glob(f"{OUT}/logs/writer/*/*.stdout"):
    writer()
