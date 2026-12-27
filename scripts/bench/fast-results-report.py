#!/usr/bin/env python3
"""Summarizes scripts/bench/fast-results.sh OUT as Markdown (tassel-6#288).

Every campaign in OUT/STEP/CELL becomes rows of one table: the median and range of each arm's runs, tests (traits x
markers) a second, the ratio of its median to base's and to TASSEL 5's, peak RSS, and rows. A compute run is one scan of
inputs in memory, several to a process, after a discarded one; an e2e run is one process from files to a closed report.
Then the worker sweep, and for the three-trait control the ratio to base within each round, from the median of each
process, because runs of one process resemble each other more than runs of two. '!' marks a range above 10% of the
median, and (1) a single run. Standard library only.

With --runs-tsv FILE it also writes every run, warm-ups included, as one row of FILE.

Usage: python3 -I scripts/bench/fast-results-report.py OUT [--runs-tsv FILE]
"""
import csv
import glob
import os
import re
import statistics
import sys

OUT = sys.argv[1]
STEPS = ["control", "missing", "check", "many", "sweep", "permissive", "dominance", "million"]
ARMS = ["t5", "base", "reference", "selected"]
NAMES = {"t5": "TASSEL 5", "base": "Base", "reference": "Reference", "selected": "Selected"}
SHAPES = {
    "large": (3, 1_000_000), "medium": (3, 100_000), "medium-missing": (3, 100_000), "traits-check": (200, 10_000),
    "traits100k": (2_000, 100_000), "traits100k-first16384": (2_000, 16_384), "traits1m": (2_000, 1_000_000),
}
RUN = re.compile(r"^run=(\w+) total=([0-9.]+) model=\S+ test=\S+ rows=(\d+)$")
COLUMNS = ["step", "cell", "dataset", "arm", "method", "mode", "threads", "max_p", "heap", "round", "run", "seconds",
           "tests_per_s", "rows", "bytes", "files_sha", "rss_mib", "exit"]


def dataset(step, cell):
    if step == "control":
        return cell.split("-")[0]
    if step == "check" or cell == "check-8":
        return "traits-check"
    return {"missing": "medium-missing", "many": "traits100k", "permissive": "traits100k", "million": "traits1m"}.get(
        step, "traits100k-first16384")


def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def runs():
    """Every run of every campaign: COLUMNS, numbers as numbers. A compute process gives one row for each scan."""
    out = []
    for step in STEPS:
        for path in sorted(glob.glob(f"{OUT}/{step}/*/results.*.tsv")):
            directory = os.path.dirname(path)
            # A cell NAME-more holds further rounds of some of NAME's arms.
            cell, more = re.fullmatch(r"(.*?)(-more)?", os.path.basename(directory)).groups()
            earlier = max((r["round"] for r in out if (r["step"], r["cell"]) == (step, cell)), default=0) if more else 0
            data = dataset(step, cell)
            tests = SHAPES[data][0] * SHAPES[data][1]
            for r in read_tsv(path):
                row = {"step": step, "cell": cell, "dataset": data, "arm": r["build"], "method": r["method"],
                       "mode": r["mode"], "threads": int(r["threads"]), "max_p": r["max_p"], "heap": r["heap"],
                       "round": int(r["round"]) + earlier, "exit": r["exit"],
                       "rss_mib": round(int(r["rss_bytes"] or 0) / 2**20), "bytes": "NA", "files_sha": "NA"}
                scans = []
                if r["mode"] == "compute":
                    with open(f"{directory}/logs/compute/{r['method']}/{r['build']}.{r['round']}.stdout") as f:
                        scans = [m.groups() for m in map(RUN.match, map(str.strip, f)) if m]
                else:
                    row.update(bytes=int(r["bytes"]), files_sha=r["files_sha"])
                    scans = [("warmup" if r["round"] == "0" else "1", r["real_s"], r["rows"])]
                for run, seconds, rows in scans or [("failed", r["real_s"], "0")]:
                    out.append({**row, "run": run, "seconds": float(seconds), "rows": int(rows),
                                "tests_per_s": round(tests / float(seconds))})
    return sorted(out, key=lambda r: (STEPS.index(r["step"]), r["dataset"], r["mode"], r["method"], r["max_p"], r["threads"]))


def measured(rows):
    return [r for r in rows if r["run"] not in ("warmup", "failed") and r["exit"] == "0"]


def seconds(value):
    return f"{value:.3f} s" if value < 1 else f"{value:.2f} s" if value < 100 else f"{value:.0f} s"


def wall(values):
    if not values:
        return "failed"
    m = statistics.median(values)
    if len(values) == 1:
        return f"{seconds(m)} (1)"
    flag = " !" if (max(values) - min(values)) / m > 0.10 else ""
    return f"{seconds(m)} ({seconds(min(values))[:-2]} to {seconds(max(values))[:-2]}){flag}"


def grouped(rows, *keys):
    out = {}
    for r in rows:
        out.setdefault(tuple(r[k] for k in keys), []).append(r)
    return out


def medians(rows):
    return {a[0]: statistics.median(r["seconds"] for r in rs) for a, rs in grouped(measured(rows), "arm").items()}


def print_cells(rows):
    print("## Every campaign\n")
    print("| Data | Method | Mode | maxP | Workers | Arm | Runs | Wall | Tests/s | Base / arm | TASSEL 5 / arm | Peak RSS |"
          " Rows |")
    print("|---|---|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|")
    for (step, cell, method), cell_rows in grouped(rows, "step", "cell", "method").items():
        middle = medians(cell_rows)
        by_arm = grouped(cell_rows, "arm")
        for arm in ARMS:
            if (arm,) not in by_arm:
                continue
            first, ok = by_arm[(arm,)][0], measured(by_arm[(arm,)])
            traits, markers = SHAPES[first["dataset"]]
            ratios = [f"{middle[other] / middle[arm]:.2f}x" if other in middle and arm in middle and other != arm else ""
                      for other in ("base", "t5")]
            rate = f"{traits * markers / middle[arm] / 1e6:,.2f} M" if arm in middle else "-"
            rss = f"{statistics.median(r['rss_mib'] for r in ok):,.0f} MiB" if ok else "-"
            counts = " / ".join(f"{n:,}" for n in sorted({r["rows"] for r in ok}))
            print(f"| {first['dataset']} | {method} | {first['mode']} | {first['max_p']} | {first['threads']} |"
                  f" {NAMES[arm]} | {len(ok)} | {wall([r['seconds'] for r in ok])} | {rate} | {ratios[0]} | {ratios[1]} |"
                  f" {rss} | {counts} |")
    print()


def print_scaling(rows, title, cells):
    sel = [r for r in rows if r["mode"] == "compute" and r["method"] == "fast" and (r["step"], r["dataset"]) in cells]
    if not sel:
        return
    print(f"## {title}\n")
    print("Median compute time, the speedup over one worker, and how many times as fast as base and as TASSEL 5"
          " Selected is.\n")
    print("| Workers | " + " | ".join(NAMES[a] for a in ARMS) + " | Base / Selected | TASSEL 5 / Selected |")
    print("|---:|" + "---:|" * (len(ARMS) + 2))
    one = None
    for (threads,), cell_rows in sorted(grouped(sel, "threads").items()):
        m = medians(cell_rows)
        if any(a not in m for a in ARMS):
            continue  # a campaign still running, or an arm that failed
        one = one or m
        print(f"| {threads} | " + " | ".join(f"{seconds(m[a])}, {one[a] / m[a]:.1f}x" for a in ARMS) +
              f" | {m['base'] / m['selected']:.1f}x | {m['t5'] / m['selected']:.1f}x |")
    print()


def print_control(rows):
    print("## Against base, round by round\n")
    print("Ratio of the arm's time to base's in the same round (above 1 is slower), from the median of each process.\n")
    print("| Data | Method | Mode | Workers | Arm | Rounds | Median ratio | Range | Rounds slower | Over 1.05 |")
    print("|---|---|---|---:|---|---:|---:|---:|---:|---:|")
    three = [r for r in measured(rows) if SHAPES[r["dataset"]][0] == 3]
    for (step, cell, method), cell_rows in grouped(three, "step", "cell", "method").items():
        rounds = {k: statistics.median(r["seconds"] for r in rs) for k, rs in grouped(cell_rows, "round", "arm").items()}
        for arm in ("reference", "selected"):
            ratios = [t / rounds[(n, "base")] for (n, a), t in sorted(rounds.items()) if a == arm and (n, "base") in rounds]
            if ratios:
                first = cell_rows[0]
                print(f"| {first['dataset']} | {method} | {first['mode']} | {first['threads']} | {NAMES[arm]} | {len(ratios)}"
                      f" | {statistics.median(ratios):.3f} | {min(ratios):.3f} to {max(ratios):.3f} |"
                      f" {sum(x > 1 for x in ratios)} | {sum(x > 1.05 for x in ratios)} |")
    print()


def print_bytes(rows):
    print("## Report bytes\n")
    print("The TASSEL 6 arms' reports, warm-ups included. TASSEL 5 writes its rows in the order its threads finish them,"
          " so only their number is compared.\n")
    print("| Data | Method | maxP | Workers | TASSEL 6 reports | Different hashes | Rows, TASSEL 6 | Rows, TASSEL 5 |")
    print("|---|---|---:|---:|---:|---:|---:|---:|")
    for (_, _, method), cell_rows in grouped([r for r in rows if r["mode"] == "e2e"], "step", "cell", "method").items():
        first = cell_rows[0]
        six, five = ([r for r in cell_rows if (r["arm"] == "t5") == t5] for t5 in (False, True))
        counts = [" / ".join(f"{n:,}" for n in sorted({r["rows"] for r in rs})) or "-" for rs in (six, five)]
        print(f"| {first['dataset']} | {method} | {first['max_p']} | {first['threads']} | {len(six)} |"
              f" {len({r['files_sha'] for r in six})} | {counts[0]} | {counts[1]} |")
    print()


def main():
    rows = runs()
    if "--runs-tsv" in sys.argv:
        with open(sys.argv[sys.argv.index("--runs-tsv") + 1], "w") as f:
            f.write("\t".join(COLUMNS) + "\n")
            f.writelines("\t".join(str(r[c]) for c in COLUMNS) + "\n" for r in rows)
    print_cells(rows)
    print_scaling(rows, "Workers: 2,000 traits x 16,384 markers, maxP 1e-5", {("sweep", "traits100k-first16384")})
    print_scaling(rows, "Workers: 3 traits x 1,000,000 markers, maxP 1", {("control", "large")})
    print_control(rows)
    print_bytes(rows)
    failed = [r for r in rows if r["exit"] != "0" or r["run"] == "failed"]
    print(f"Failed or timed-out processes: {len(failed)}" + "".join(f"\n- {r}" for r in failed))


if __name__ == "__main__":
    main()
