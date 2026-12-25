#!/usr/bin/env python3
"""Summarizes scripts/bench/association-ab.sh OUT as Markdown, for two arms or more (tassel-6#278, tassel-6#281).

Each arm gets its median and range, its ratio to the reference arm (the first in OUT/arms.tsv) and to the arm before
it, and against the arm before it an exact two-sided Mann-Whitney p and the rounds it won. The sections are:
- end to end: peak RSS, report bytes, and whether the arm wrote the reference's bytes in every round;
- the writer-only replays: stages, allocation, collections, and, where the replays report them, allocation per row,
  temporary (spill) bytes, files opened, and the most open at once (tassel-6#279);
- the compute-only runs (tassel-6#281);
- for runs made with --profile, each arm's median stages end to end, the report writer's beside the run included
  (tassel-6#280);
- every report file by format, with its bytes, its SHA-256, and the arms and runs that wrote it.
An OUT written before arms.tsv existed has the two arms base and cand. The arm t5 is TASSEL 5 (tassel-6#288), whose rows
come in the order its threads finish them, so its bytes are not compared. Standard library only.

With --writer-tsv FILE it also writes every replay, warm-ups included, as one row of FILE.

Usage: python3 -I scripts/bench/association-ab-report.py OUT [--writer-tsv FILE]
"""
import csv
import glob
import os
import re
import statistics
import sys

OUT = sys.argv[1]
METHODS = ["fast", "fast-dominance", "glm", "glm-add", "glm-bh", "mlm", "mlm-bh"]
LABEL = {
    "fast": "FastAssociation",
    "fast-dominance": "FastAssociation, additive plus dominance",
    "glm": "GLM legacy",
    "glm-add": "GLM additive",
    "glm-bh": "GLM modern + BH",
    "mlm": "MLM legacy",
    "mlm-bh": "MLM modern + BH",
}


def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def arms():
    path = f"{OUT}/arms.tsv"
    if os.path.exists(path):
        return [r["arm"] for r in sorted(read_tsv(path), key=lambda r: int(r["index"]))]
    return ["base", "cand"]


ARMS = arms()


def mann_whitney_p(a, b):
    """Exact two-sided p for the rank sum of a against b: the share of all ways to split the pooled ranks into groups
    of len(a) and len(b) whose rank sum is at least as far from its mean as a's. Ties get mid-ranks (doubled here, so
    every rank is a whole number) and are counted exactly."""
    pooled = sorted(a + b)
    rank2 = {}
    i = 0
    while i < len(pooled):
        j = i
        while j < len(pooled) and pooled[j] == pooled[i]:
            j += 1
        rank2[pooled[i]] = i + j + 1  # twice the mid-rank of positions i+1 to j
        i = j
    n = len(a)
    ranks = [rank2[x] for x in pooled]
    observed = sum(rank2[x] for x in a)
    mean = n * (len(pooled) + 1)
    counts = [dict() for _ in range(n + 1)]  # counts[k][s]: subsets of k ranks summing to s
    counts[0][0] = 1
    for r in ranks:
        for k in range(n, 0, -1):
            for s, c in counts[k - 1].items():
                counts[k][s + r] = counts[k].get(s + r, 0) + c
    deviation = abs(observed - mean)
    extreme = sum(c for s, c in counts[n].items() if abs(s - mean) >= deviation - 1e-9)
    return extreme / sum(counts[n].values())


def summary(values):
    m = statistics.median(values)
    spread = (max(values) - min(values)) / m * 100 if m else 0
    return m, min(values), max(values), spread


def fmt(values, unit=" s", digits=2):
    if not values:
        return "NA"
    m, lo, hi, spread = summary(values)
    flag = " !" if spread > 10 else ""
    return f"{m:.{digits}f}{unit} ({lo:.{digits}f} to {hi:.{digits}f}){flag}"


def ratio(values, reference):
    if not values or not reference:
        return "NA"
    return f"{statistics.median(values) / statistics.median(reference):.2f}"


def p_value(values, previous):
    if not values or not previous:
        return "NA"
    return f"{mann_whitney_p(previous, values):.2g}"


def comparisons(values, reference, previous, paired=None):
    """The cells comparing an arm with the reference and with the arm before it; the first arm gets dashes."""
    if previous is None:
        cells = ["", "", ""]
        if paired is not None:
            cells.append("")
        return cells
    cells = [ratio(values, reference), ratio(values, previous), p_value(values, previous)]
    if paired is not None:
        won, rounds = paired
        cells.append(f"{won} of {rounds}")
    return cells


def measured(rows):
    return [r for r in rows if r["round"] != "0"]


def wins(rows, arm, previous):
    """Rounds in which ARM's run was faster than PREVIOUS's run of the same round."""
    by_round = {}
    for r in rows:
        by_round.setdefault(r["round"], {})[r["build"]] = float(r["real_s"])
    paired = [t for t in by_round.values() if arm in t and previous in t]
    return sum(t[arm] < t[previous] for t in paired), len(paired)


def e2e():
    rows = read_tsv(f"{OUT}/results.e2e.tsv")
    print("## End to end (CLI from files to finished reports), measured rounds only\n")
    print("Each cell is the median wall time, with the range; `!` marks a spread above 10% of the median. Ratios are "
          "of medians, against the first arm (reference) and the arm above (previous). p is an exact two-sided "
          "Mann-Whitney test against the arm above, and rounds won counts the rounds this arm beat it in. Same bytes "
          "means every run of the arm, warm-up included, wrote the hash of the first TASSEL 6 arm's report.\n")
    print("| Report | Arm | Runs | Wall | vs reference | vs previous | p vs previous | Rounds won vs previous | "
          "Peak RSS | Bytes | Same bytes |")
    print("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|")
    for m in METHODS:
        sel = [r for r in rows if r["method"] == m]
        if not sel:
            continue
        failed = [r for r in sel if r["exit"] != "0"]
        reference_shas = {r["files_sha"] for r in sel if r["build"] == next((a for a in ARMS if a != "t5"), ARMS[0])}
        reference = None
        previous = None
        previous_arm = None
        for arm in ARMS:
            mine = [r for r in sel if r["build"] == arm]
            if not mine:
                continue
            ok = [r for r in measured(mine) if r["exit"] == "0"]
            times = [float(r["real_s"]) for r in ok]
            rss = [int(r["rss_bytes"]) / 2**20 for r in ok if r["rss_bytes"]]
            shas = {r["files_sha"] for r in mine if r["exit"] == "0"}
            sizes = sorted({int(r["bytes"]) for r in mine if r["exit"] == "0"})
            same = "yes" if len(shas) == 1 and shas == reference_shas else "NO: " + " ".join(sorted(shas))
            if arm == "t5":
                same = "its own order"
            paired = wins(measured(sel), arm, previous_arm) if previous_arm else None
            fails = [r for r in mine if r["exit"] != "0"]
            note = f" ({len(fails)} failed: exit {','.join(sorted({r['exit'] for r in fails}))})" if fails else ""
            cells = comparisons(times, reference, previous, paired)
            rss_cell = f"{statistics.median(rss):,.0f} MiB" if rss else "NA"
            size_cell = " / ".join(f"{s:,}" for s in sizes) or "NA"
            print(f"| {LABEL[m]} | {arm} | {len(times)}{note} | {fmt(times)} | " + " | ".join(cells) +
                  f" | {rss_cell} | {size_cell} | {same} |")
            if reference is None:
                reference = times
            previous, previous_arm = times, arm
        if failed:
            print(f"| {LABEL[m]} | | | {len(failed)} runs failed | | | | | | | |")
    print()


def files_by_format(mode):
    """Every report file by format: its bytes and hash, and the arms and runs that wrote it."""
    path = f"{OUT}/files.{mode}.tsv"
    if not os.path.exists(path):
        return
    rows = read_tsv(path)
    if not rows:
        return
    print(f"### Report files ({mode}), every run\n")
    print("| Report | File | Bytes | SHA-256 (first 16) | Arms | Runs |")
    print("|---|---|---:|---|---|---:|")
    for m in METHODS:
        sel = [r for r in rows if r["method"] == m]
        names = sorted({r["file"] for r in sel})
        for name in names:
            versions = {}
            for r in sel:
                if r["file"] == name:
                    versions.setdefault((int(r["bytes"]), r["sha256"]), []).append(r)
            for (size, sha), runs in sorted(versions.items(), key=lambda kv: -len(kv[1])):
                wrote = [a for a in ARMS if any(r["build"] == a for r in runs)]
                label = "all" if len(versions) == 1 and len(wrote) == len({r["build"] for r in sel}) else ", ".join(wrote)
                print(f"| {LABEL[m]} | `{name}` | {size:,} | `{sha[:16]}` | {label} | {len(runs)} |")
    print()


PASS = re.compile(r"^pass=(\d+) (.*)$")


def replays(arm, method):
    out = []
    for path in sorted(glob.glob(f"{OUT}/logs/writer/{method}/{arm}.*.stdout")):
        round_ = int(os.path.basename(path).rsplit(".", 2)[1])
        if round_ == 0:
            continue
        identical = False
        with open(path) as f:
            for line in f:
                m = PASS.match(line)
                if m:
                    fields = dict(kv.split("=", 1) for kv in m.group(2).split())
                    out.append({k: float(v) for k, v in fields.items() if v != "NA"})
                if line.startswith("operation=") and "identical=true" in line:
                    identical = True
        assert identical, path
    return out


def med(xs, key):
    values = [x[key] for x in xs if key in x]
    return statistics.median(values) if values else None


def cell(value, spec, suffix=""):
    return "NA" if value is None else f"{value:{spec}}{suffix}"


def writer():
    print("## Writer-only replay (`tassel dev association-report-bench`), measured rounds only\n")
    print("Each replay rewrites the run's reports from its captured chunks, after a discarded in-process warm-up. "
          "Ratios and p as end to end, over every replay.\n")
    print("| Report | Arm | Replays | Wall | vs reference | vs previous | p vs previous | format | Allocated | GCs |")
    print("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for m in METHODS:
        reference = previous = None
        for arm in ARMS:
            xs = replays(arm, m)
            if not xs:
                continue
            walls = [x["wall"] for x in xs]
            cells = comparisons(walls, reference, previous)
            print(f"| {LABEL[m]} | {arm} | {len(walls)} | {fmt(walls, digits=3)} | " + " | ".join(cells) +
                  f" | {cell(med(xs, 'format'), '.3f', ' s')} | {cell(med(xs, 'alloc_mib'), ',.0f', ' MiB')} | "
                  f"{cell(med(xs, 'gc_count'), '.0f')} |")
            if reference is None:
                reference = walls
            previous = walls
    print()
    print("Median replay stages, seconds:\n")
    keys = ["format", "write", "spill", "replay", "close", "adjust"]
    print("| Report | Arm | Rows (all reports) | Bytes | " + " | ".join(keys) + " | Rows/s |")
    print("|---|---|---:|---:|" + "---:|" * len(keys) + "---:|")
    for m in METHODS:
        for arm in ARMS:
            xs = replays(arm, m)
            if not xs:
                continue
            cells = [cell(med(xs, k), ".3f") for k in keys]
            print(f"| {LABEL[m]} | {arm} | {xs[0]['rows']:,.0f} | {xs[0]['bytes']:,.0f} | " + " | ".join(cells) +
                  f" | {cell(med(xs, 'rows_per_s'), ',.0f')} |")
    print()
    files()


def files():
    """Allocation per row, temporary bytes, and files, where the replays report them (tassel-6#279)."""
    keys = ["alloc_per_row", "spill_bytes", "opens", "peak_open"]
    if not any(k in x for m in METHODS for a in ARMS for x in replays(a, m) for k in keys):
        return
    print("Median per replay: bytes allocated per row written and per byte written, temporary (spill) bytes, files "
          "opened, and the most open at once. NA where a build's replay does not report it:\n")
    print("| Report | Arm | Rows | Alloc per row | Alloc per byte | Spill bytes | Opens | Peak open |")
    print("|---|---|---:|---:|---:|---:|---:|---:|")
    for m in METHODS:
        for arm in ARMS:
            xs = replays(arm, m)
            if not xs:
                continue
            alloc = med(xs, "alloc_mib")
            per_byte = alloc * 2**20 / xs[0]["bytes"] if alloc is not None and xs[0]["bytes"] else None
            print(f"| {LABEL[m]} | {arm} | {xs[0]['rows']:,.0f} | {cell(med(xs, 'alloc_per_row'), ',.0f')} | "
                  f"{cell(per_byte, '.1f')} | {cell(med(xs, 'spill_bytes'), ',.0f')} | {cell(med(xs, 'opens'), ',.0f')} | "
                  f"{cell(med(xs, 'peak_open'), '.0f')} |")
    print()


RUN = re.compile(r"^run=(\d+) total=([0-9.]+) model=([0-9.]+|NA) test=([0-9.]+|NA) rows=(\d+)$")
READ = re.compile(r"^operation=\S+ read=([0-9.]+) ")


def compute_runs(arm, method):
    out = []
    for path in sorted(glob.glob(f"{OUT}/logs/compute/{method}/{arm}.*.stdout")):
        if int(os.path.basename(path).rsplit(".", 2)[1]) == 0:
            continue
        read = None
        runs = []
        with open(path) as f:
            for line in f:
                m = RUN.match(line.strip())
                if m:
                    model, test = (None if g == "NA" else float(g) for g in (m.group(3), m.group(4)))
                    runs.append({"total": float(m.group(2)), "model": model, "test": test, "rows": int(m.group(5))})
                m = READ.match(line)
                if m:
                    read = float(m.group(1))
        for r in runs:
            r["read"] = read
        out.extend(runs)
    return out


def compute():
    rows = read_tsv(f"{OUT}/results.compute.tsv")
    print("## Compute only (`tassel dev association-bench`: inputs read once, no reports), measured rounds only\n")
    print("Each process reads the inputs, then times a discarded warm-up and its runs. Ratios and p as end to end, over "
          "every timed run. `model` is the designs and null models, `test` the marker scans and the in-memory table.\n")
    print("| Report | Arm | Runs | Total | vs reference | vs previous | p vs previous | model | test | Read | Rows | "
          "Peak RSS |")
    print("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for m in METHODS:
        reference = previous = None
        for arm in ARMS:
            xs = compute_runs(arm, m)
            if not xs:
                continue
            totals = [x["total"] for x in xs]
            rss = [int(r["rss_bytes"]) / 2**20 for r in measured(rows)
                   if r["method"] == m and r["build"] == arm and r["exit"] == "0" and r["rss_bytes"]]
            cells = comparisons(totals, reference, previous)
            reads, models, tests = ([x[k] for x in xs if x[k] is not None] for k in ("read", "model", "test"))
            print(f"| {LABEL[m]} | {arm} | {len(totals)} | {fmt(totals, digits=3)} | " + " | ".join(cells) +
                  f" | {cell(statistics.median(models) if models else None, '.3f', ' s')}"
                  f" | {cell(statistics.median(tests) if tests else None, '.3f', ' s')}"
                  f" | {cell(statistics.median(reads) if reads else None, '.2f', ' s')} | "
                  f"{' / '.join(f'{n:,}' for n in sorted({x['rows'] for x in xs}))} | "
                  f"{cell(statistics.median(rss) if rss else None, ',.0f', ' MiB')} |")
            if reference is None:
                reference = totals
            previous = totals
    print()


PROFILE_RUN = ["read", "analysis", "collect", "wait", "adjust", "table", "format", "write", "spill", "replay", "close"]
PROFILE_WRITER = ["writer_adjust", "writer_format", "writer_write", "writer_spill", "writer_replay", "writer_close"]


def profiles():
    """Median seconds per stage of the e2e runs made with --profile, measured rounds only (tassel-6#280)."""
    print("## Stages end to end (`--stage-profile`), measured rounds only\n")
    print("Median seconds. The run's stages are exclusive and add up to its total; `wait` is the run waiting for a "
          "report writer beside it, whose own stages (`writer_*`) overlap the run's.\n")
    keys = PROFILE_RUN + PROFILE_WRITER
    print("| Report | Arm | Runs | total | " + " | ".join(keys) + " |")
    print("|---|---|---:|---:|" + "---:|" * len(keys))
    for m in METHODS:
        for arm in ARMS:
            runs = []
            for path in sorted(glob.glob(f"{OUT}/logs/e2e/{m}/{arm}.*.stages.tsv")):
                if os.path.basename(path).rsplit(".", 3)[1] == "0":
                    continue
                runs.append({r["measure"]: float(r["seconds"]) for r in read_tsv(path)})
            if not runs:
                continue
            cells = [f"{statistics.median(r.get(k, 0.0) for r in runs):.3f}" for k in ["total"] + keys]
            print(f"| {LABEL[m]} | {arm} | {len(runs)} | " + " | ".join(cells) + " |")
    print()


WRITER_COLUMNS = ["method", "build", "round", "pass", "wall", "rows", "bytes", "rows_per_s", "mib_per_s", "alloc_mib",
                  "alloc_per_row", "gc_count", "gc_s", "heap_peak_mib", "spill_bytes", "opens", "peak_open", "format",
                  "write", "spill", "replay", "close", "adjust", "collect", "report_io", "spill_io"]


def writer_tsv(path):
    """Every replay of every round, warm-ups included (pass `warmup`), one row each."""
    with open(path, "w") as out:
        out.write("\t".join(WRITER_COLUMNS) + "\n")
        for m in METHODS:
            for arm in ARMS:
                for log in sorted(glob.glob(f"{OUT}/logs/writer/{m}/{arm}.*.stdout")):
                    round_ = os.path.basename(log).rsplit(".", 2)[1]
                    with open(log) as f:
                        for line in f:
                            if not line.startswith("pass="):
                                continue
                            fields = dict(kv.split("=", 1) for kv in line.split())
                            row = {"method": m, "build": arm, "round": round_, **fields}
                            out.write("\t".join(row.get(c, "NA") for c in WRITER_COLUMNS) + "\n")


if os.path.exists(f"{OUT}/results.e2e.tsv"):
    e2e()
    files_by_format("e2e")
if glob.glob(f"{OUT}/logs/e2e/*/*.stages.tsv"):
    profiles()
if glob.glob(f"{OUT}/logs/writer/*/*.stdout"):
    writer()
    files_by_format("writer")
    if "--writer-tsv" in sys.argv:
        writer_tsv(sys.argv[sys.argv.index("--writer-tsv") + 1])
if os.path.exists(f"{OUT}/results.compute.tsv"):
    compute()
