#!/usr/bin/env python3
"""Markdown tables from the runs, scan profiles, and counters of scripts/bench/fast-scaling.sh (tassel-6#282).

Usage: python3 -I scripts/bench/fast-scaling-report.py OUT

Medians are of the measured runs, warm-ups left out; `!` marks a spread (max less min) over 10% of the median. Shares are
of worker time, workers x wall, so a row's shares and its idle time add up to 100%.
"""
import csv
import statistics
import sys
from collections import defaultdict

PHASES = ["decode", "code", "rotate", "test", "record"]
TAXA_RESIDUALS = 996  # 1,000 observations less the rank of the mean and three covariates


def load(path):
    try:
        with open(path, newline="") as file:
            return list(csv.DictReader(file, delimiter="\t"))
    except FileNotFoundError:
        return []


def run_key(row):
    return (row["suite"], row["dataset"], int(row["workers"]), row["placement"], row["kernel"], int(row["tile"]),
            int(row["chunk_records"]), int(row["traits"]), float(row["max_p"]), row["encoding"], row["profiled"])


def counter_key(text):
    suite, dataset, workers, placement, options = text.split("|")
    words = options.split()
    given = dict(zip(words[::2], words[1::2]))
    return (suite, dataset, int(workers), placement, given.get("--kernel", "shipped"), int(given.get("--tile", 1)),
            int(given.get("--chunk-records", 65536)), int(given.get("--traits", 2000)),
            float(given.get("--max-p", 1e-5)), given.get("--encoding", "additive"),
            str("--scan-profile" in given).lower())


def seconds(values):
    middle = statistics.median(values)
    flag = " !" if max(values) - min(values) > 0.1 * middle else ""
    return f"{middle:.2f} s ({min(values):.2f} to {max(values):.2f}){flag}"


def table(title, header, rows):
    if not rows:
        return
    print(f"\n## {title}\n")
    print("| " + " | ".join(header) + " |")
    print("|" + "---|" * len(header))
    for row in rows:
        print("| " + " | ".join(str(cell) for cell in row) + " |")


def main():
    out = sys.argv[1]
    runs, counters = defaultdict(list), defaultdict(list)
    for row in load(f"{out}/runs.tsv"):
        if row["run"] != "warmup":
            runs[run_key(row)].append(row)
    for row in load(f"{out}/counters.tsv"):
        if row["run"] != "warmup":
            counters[counter_key(row["key"])].append(row)
    profiles = defaultdict(lambda: defaultdict(float))
    for row in load(f"{out}/profile.tsv"):
        if row["run"] != "warmup":
            cell = (row["suite"], row["dataset"], int(row["workers"]), int(row["traits"]), float(row["max_p"]), row["encoding"])
            scope = "worker" if row["scope"].startswith("worker") else "scan"
            profiles[(cell, row["run"])][(scope, row["measure"])] += float(row["value"])

    def wall(key):
        return statistics.median(float(r["wall_s"]) for r in runs[key])

    def hardware(key):
        """Instructions per cycle, L2 fills in GB/s, and fills as a share of the residual matrix read per marker."""
        rows = counters.get(key)
        if not rows:
            return "NA", "NA", "NA"
        total = {name: sum(float(r[name]) for r in rows if r[name] != "NA") for name in ("cycles", "instructions", "l2_fills")}
        seconds_run = sum(float(r["wall_s"]) for r in rows)
        bytes_read = total["l2_fills"] * 64
        full = sum(int(r["markers"]) for r in runs[key]) * key[7] * TAXA_RESIDUALS * 8
        return (f"{total['instructions'] / total['cycles']:.2f}", f"{bytes_read / seconds_run / 1e9:.1f}",
                f"{100 * bytes_read / full:.0f}%")

    for suite, title in (("placement", "Memory placement"), ("variants", "Controlled variants")):
        keys = [k for k in runs if k[0] == suite]
        rows = []
        for key in keys:
            base = next((k for k in keys if k[2] == key[2] and k[3] == "default" and k[4:7] == ("shipped", 1, 65536)), key)
            first = runs[key][0]
            cpu = statistics.median(float(r["cpu_s"]) / float(r["wall_s"]) for r in runs[key])
            rows.append([key[2], key[3], key[4], key[5], first["run_markers"], seconds([float(r["wall_s"]) for r in runs[key]]),
                         f"{wall(base) / wall(key):.2f}x", f"{cpu:.1f}", *hardware(key), first["records"]])
        table(title, ["Workers", "Memory", "Kernel", "Tile", "Markers per run", "Wall", "vs shipped", "Busy CPUs",
                      "Instructions per cycle", "L2 fills, GB/s", "Fills, of matrix reads", "Pairs"], rows)

    for suite, title in (("sweep", "Traits, output, and workers"), ("extra", "Missing calls and dominance")):
        rows = []
        for key in [k for k in runs if k[0] == suite]:
            cell = (key[0], key[1], key[2], key[7], key[8], key[9])
            mine = [p for (c, _), p in profiles.items() if c == cell]
            time = sum(p[("scan", "wall_s")] for p in mine) * key[2]
            if not time:
                continue
            share = lambda scope, name: 100 * sum(p[(scope, name)] for p in mine) / time
            busy = [share("worker", f"{phase}_s") for phase in PHASES]
            waits = [share("worker", "start_s"), share("worker", "tail_s"), share("scan", "sink_s") * key[2]]
            one = key[:2] + (1,) + key[3:]
            speedup = f"{wall(one) / wall(key):.1f}x" if one in runs else "NA"
            tests = statistics.median(p[("scan", "tests")] / p[("scan", "wall_s")] for p in mine)
            sample = mine[0]
            per_worker = sample[("scan", "max_run_markers")] / sample[("scan", "max_bands")]
            band = 1e3 * sum(p[("worker", "busy_s")] for p in mine) / sum(p[("worker", "bands")] for p in mine)
            rows.append([key[7], f"{key[8]:g}", key[1].split("-first")[0] if suite == "extra" else key[9], key[2],
                         seconds([float(r["wall_s"]) for r in runs[key]]), speedup, f"{tests / 1e6:.2f}M",
                         f"{int(sample[('scan', 'max_run_markers')])} / {per_worker:.0f}", f"{band:.2f} ms",
                         *(f"{b:.1f}" for b in busy), *(f"{w:.1f}" for w in waits), f"{100 - sum(busy) - sum(waits):.1f}"])
            if suite == "extra":
                rows[-1][2] += f", {key[9]}"
        table(title, ["Traits", "maxP", "Panel" if suite == "extra" else "Model", "Workers", "Wall", "Speedup", "Tests/s",
                      "Markers per run / worker", "Band", *(f"{p} %" for p in PHASES), "start wait %", "tail wait %",
                      "sink %", "other %"], rows)

    rows = []
    for key in [k for k in runs if k[0] == "overhead" and k[10] == "true"]:
        off = key[:10] + ("false",)
        rows.append([key[7], f"{key[8]:g}", key[2], seconds([float(r["wall_s"]) for r in runs[off]]),
                     seconds([float(r["wall_s"]) for r in runs[key]]), f"{wall(key) / wall(off):.3f}",
                     "yes" if {r["records"] for r in runs[key]} == {r["records"] for r in runs[off]} else "NO"])
    table("Cost of the profile", ["Traits", "maxP", "Workers", "Off", "On", "On / off", "Same records"], rows)


if __name__ == "__main__":
    main()
