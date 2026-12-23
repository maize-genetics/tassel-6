#!/usr/bin/env python3
"""Hardware counters for each run of a benchmark, without `perf` (tassel-6#282). Linux on x86-64 only.

Usage: perf-counters.py OUT.tsv KEY COMMAND [ARGS...]

Runs COMMAND with every counter below on it and all its threads, in user mode, which perf_event_paranoid = 2 allows for
one's own processes. COMMAND prints `begin LABEL` and `end LABEL` on standard output around each run, as
`fast-scaling` of spikes/glm-bench does; the counters are read at each, and the difference is appended to OUT.tsv as
KEY, LABEL, wall seconds, and one column per counter, scaled up if the kernel had to time-share the counters.

`l2_fills` is AMD family 15h's PMCx07F, unit mask 1: 64-byte lines L2 took from the system, which is L3, another
module's cache, or DRAM, prefetches included. On another processor it is a raw event with another meaning, so it is
left out (NA). Telling L3 from DRAM needs the northbridge's counters, which need privileges.

`pages_migrated` is the pages the kernel moved between NUMA nodes meanwhile (numa_pages_migrated of /proc/vmstat). It
counts the whole machine, so it means something only when nothing else runs.
"""
import ctypes
import os
import struct
import subprocess
import sys
import time

PERF_EVENT_OPEN = 298  # x86-64
DISABLED, INHERIT, EXCLUDE_KERNEL, EXCLUDE_HV, ENABLE_ON_EXEC = 1 << 0, 1 << 1, 1 << 5, 1 << 6, 1 << 12
TIMES = 1 | 2  # read_format: time enabled, time running

COUNTERS = [("cycles", 0, 0), ("instructions", 0, 1), ("l2_fills", 4, 0x17F)]


def family():
    with open("/proc/cpuinfo") as info:
        fields = dict(line.split(":", 1) for line in info.read().split("\n\n")[0].splitlines() if ":" in line)
    fields = {key.strip(): value.strip() for key, value in fields.items()}
    return fields.get("vendor_id"), fields.get("cpu family")


def open_counter(libc, pid, kind, config):
    flags = DISABLED | INHERIT | EXCLUDE_KERNEL | EXCLUDE_HV | ENABLE_ON_EXEC
    attr = struct.pack("<IIQQQQQ", kind, 128, config, 0, 0, TIMES, flags).ljust(128, b"\0")
    descriptor = libc.syscall(PERF_EVENT_OPEN, attr, pid, -1, -1, 0)
    if descriptor < 0:
        error = ctypes.get_errno()
        sys.exit(f"perf-counters.py: perf_event_open failed: {os.strerror(error)} (see perf_event_paranoid)")
    return descriptor


def pages_migrated():
    with open("/proc/vmstat") as stat:
        return next((int(line.split()[1]) for line in stat if line.startswith("numa_pages_migrated ")), 0)


def read(counters):
    values = {}
    for name, descriptor in counters.items():
        count, enabled, running = struct.unpack("<QQQ", os.read(descriptor, 24))
        values[name] = (count, enabled, running)
    return time.monotonic(), values, pages_migrated()


def main():
    out, key, command = sys.argv[1], sys.argv[2], sys.argv[3:]
    libc = ctypes.CDLL(None, use_errno=True)
    usable = [c for c in COUNTERS if c[0] != "l2_fills" or family() == ("AuthenticAMD", "21")]
    # The child waits for the counters to be on it before it starts COMMAND.
    ready, go = os.pipe()
    child = subprocess.Popen(
        ["/bin/sh", "-c", 'read -r _ <&"$0"; exec "$@"', str(ready), *command],
        stdout=subprocess.PIPE, text=True, pass_fds=[ready],
    )
    counters = {name: open_counter(libc, child.pid, kind, config) for name, kind, config in usable}
    os.write(go, b"go\n")
    if not os.path.exists(out):
        with open(out, "w") as file:
            print("key", "run", "wall_s", *(c[0] for c in COUNTERS), "pages_migrated", sep="\t", file=file)
    started = None
    for line in child.stdout:
        word, _, label = line.strip().partition(" ")
        if word == "begin":
            started = read(counters)
        elif word == "end" and started:
            now, values, migrated = read(counters)
            cells = []
            for name, _, _ in COUNTERS:
                if name not in values:
                    cells.append("NA")
                    continue
                count, enabled, running = (b - a for a, b in zip(started[1][name], values[name]))
                cells.append(round(count * enabled / running) if running else "NA")
            with open(out, "a") as file:
                print(key, label, f"{now - started[0]:.3f}", *cells, migrated - started[2], sep="\t", file=file)
        else:
            print(line, end="")
    sys.exit(child.wait())


if __name__ == "__main__":
    main()
