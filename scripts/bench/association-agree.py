"""Agreement of the association outputs that scripts/bench/run-benchmarks.sh --analysis kept (tassel-6#206).

Usage: association-agree.py SCRATCH DATASET [THREADS]
       association-agree.py --reports [--max-p P] [--label TEXT] NAME=FILE NAME=FILE [NAME=FILE ...]

Reads the end-to-end outputs under SCRATCH/out/DATASET/ANALYSIS/METHOD/e2e-THREADS (default: the largest thread
count present) and compares matched methods by (trait, marker), never by row order:

  t6-glm vs t5-glm            genotype classes, the same model: p and marker_F
  t6-glm-add vs plink2-glm    additive, the same model (PLINK prints 6 significant digits): p
  t6-mlm vs t5-mlm            P3D, the same model: p and F
  t6-mlm-add vs gcta-mlma     P3D-style additive MLM (GCTA --mlma, no covariate pre-adjustment): p. GCTA's p is a
                              Wald chi-square with 1 df where TASSEL's is F(1, error df), so the pair is also
                              shown with TASSEL's F converted to a chi-square p (erfc(sqrt(F / 2)))
  t6-mlm-em-add vs gemma-lmm  per-marker REML, additive (GEMMA -lmm 1, Wald test): p
  t6-fast vs t5-fast          FastAssociation, the same test: p and r2
  t6-glm-add vs t6-fast       the same test only when no call is missing: GLM drops a marker's missing calls,
                              FastAssociation mean-imputes them

For each pair: the keys in both, the keys in one only (rows a threshold kept in one and not the other), the largest
and median |log10 p| difference, the largest relative difference of the statistic where both print it, and how many
common keys fall on different sides of 1e-5 and 1e-3.

--reports compares report files by name instead (tassel-6#288), each with the first: FastAssociation's compact report of
either TASSEL, or a GLM statistics report. Every file must have been written with the same maxP, --max-p (default 1).
A pair that only one report holds then has a larger p than maxP in the other, so it crosses every threshold its own p
reaches, and counts. A threshold above --max-p cannot be told from the files and prints as n/a. With --max-p 1 a missing
pair was not tested, and shows only as a key of one side. Files with equal bytes are marked identical.
"""
import filecmp
import gc
import glob
import math
import os
import re
import statistics
import sys

THRESHOLDS = (1e-5, 1e-3)


def rows(path):
    with open(path) as f:
        header = f.readline().rstrip("\n").lstrip("#").split("\t")
        for line in f:
            yield dict(zip(header, line.rstrip("\n").split("\t")))


def value(text):
    try:
        x = float(text)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(x) else x


def tassel(paths, p="p", stat=None, skip_none=False):
    out = {}
    for path in paths:
        for r in rows(path):
            if skip_none and r["Marker"] == "None":
                continue
            pv = value(r.get(p))
            if pv is None:
                continue
            out[(sys.intern(r["Trait"]), sys.intern(r["Marker"]))] = (pv, value(r.get(stat)) if stat else None)
    return out


def plink2(directory):
    out = {}
    for path in glob.glob(os.path.join(directory, "plink2.*.glm.linear")):
        trait = re.match(r"plink2\.(.*)\.glm\.linear$", os.path.basename(path)).group(1)
        for r in rows(path):
            pv = value(r["P"])
            if pv is not None:
                out[(trait, r["ID"])] = (pv, None)
    return out


def per_trait(directory, pattern, traits, marker, p):
    out = {}
    for path in glob.glob(os.path.join(directory, pattern)):
        k = int(re.search(r"\.(\d+)\.", os.path.basename(path)).group(1))
        with open(path) as f:
            header = f.readline().split()
            for line in f:
                r = dict(zip(header, line.split()))
                pv = value(r[p])
                if pv is not None:
                    out[(traits[k - 1], r[marker])] = (pv, None)
    return out


def log10(p):
    return math.log10(p) if p > 0 else -324.0


def crossings(a, b, threshold, maxp):
    """How many keys fall on different sides of THRESHOLD, of those in both reports and, where the reports were filtered
    at MAXP, of those in one of them."""
    if maxp is not None and threshold > maxp:
        return "n/a"
    count = sum((a[k][0] <= threshold) != (b[k][0] <= threshold) for k in a.keys() & b.keys())
    if maxp is not None and maxp < 1:
        count += sum(a[k][0] <= threshold for k in a.keys() - b.keys())
        count += sum(b[k][0] <= threshold for k in b.keys() - a.keys())
    return f"{count:,}"


def compare(name, a, b, maxp=None):
    common = a.keys() & b.keys()
    if not common:
        return f"| {name} | 0 | {len(a)} | {len(b)} | - | - | - | - |"
    dp = [abs(log10(a[k][0]) - log10(b[k][0])) for k in common]
    rel = [abs(a[k][1] - b[k][1]) / max(abs(b[k][1]), 1e-300) for k in common
           if a[k][1] is not None and b[k][1] is not None]
    crossed = " / ".join(crossings(a, b, t, maxp) for t in THRESHOLDS)
    return (f"| {name} | {len(common):,} | {len(a.keys() - b.keys()):,} | {len(b.keys() - a.keys()):,} |"
            f" {max(dp):.2e} | {statistics.median(dp):.2e} | {max(rel):.2e} |" if rel else
            f"| {name} | {len(common):,} | {len(a.keys() - b.keys()):,} | {len(b.keys() - a.keys()):,} |"
            f" {max(dp):.2e} | {statistics.median(dp):.2e} | - |") + f" {crossed} |"


HEADER = ("| Pair | Common keys | Only first | Only second | max abs d log10 p | median abs d log10 p |"
          " max rel d statistic | Crossings at 1e-5 / 1e-3 |\n|---|---:|---:|---:|---:|---:|---:|---:|")


def report(path):
    with open(path) as f:
        columns = f.readline().rstrip("\n").split("\t")
    return tassel([path], stat="r2" if "r2" in columns else None)


def compare_reports(args):
    options = {"--max-p": "1", "--label": ""}
    while len(args) > 1 and args[0] in options:
        options[args[0]] = args[1]
        args = args[2:]
    named = [a.split("=", 1) for a in args]
    if len(named) < 2 or any(len(n) != 2 for n in named):
        raise SystemExit(__doc__)
    maxp = float(options["--max-p"])
    first_name, first_path = named[0]
    first = report(first_path)
    if options["--label"]:
        print(f"### {options['--label']}, maxP {options['--max-p']}\n")
    print(HEADER)
    for name, path in named[1:]:
        identical = " (identical files)" if filecmp.cmp(first_path, path, shallow=False) else ""
        print(compare(f"{first_name} vs {name}{identical}", first, report(path), maxp), flush=True)


def main():
    gc.disable()  # millions of tuples and no cycles: the collector only slows the reading
    if sys.argv[1:2] == ["--reports"]:
        return compare_reports(sys.argv[2:])
    if len(sys.argv) not in (3, 4):
        raise SystemExit(__doc__)
    scratch, dataset = sys.argv[1], sys.argv[2]
    base = os.path.join(scratch, "out", dataset)
    if len(sys.argv) == 4:
        threads = sys.argv[3]
    else:
        counts = {int(d.split("-")[1]) for d in glob.glob(os.path.join(base, "*", "*", "e2e-*")) for d in [os.path.basename(d)]}
        threads = str(max(counts))
    traits_file = os.path.join(scratch, "data", dataset, "traits.txt")
    traits = open(traits_file).read().split() if os.path.exists(traits_file) else []

    def run(analysis, method):
        return os.path.join(base, analysis, method, f"e2e-{threads}")

    def files(analysis, method, pattern):
        return sorted(glob.glob(os.path.join(run(analysis, method), pattern)))

    loaders = {
        ("glm", "t5-glm"): lambda: tassel(files("glm", "t5-glm", "stats.txt"), stat="marker_F"),
        ("glm", "t6-glm"): lambda: tassel(files("glm", "t6-glm", "stats.txt"), stat="marker_F"),
        ("glm", "t6-glm-add"): lambda: tassel(files("glm", "t6-glm-add", "stats.txt")),
        ("glm", "plink2-glm"): lambda: plink2(run("glm", "plink2-glm")),
        ("mlm", "t5-mlm"): lambda: tassel(files("mlm", "t5-mlm", "*stats.txt"), stat="F", skip_none=True),
        ("mlm", "t6-mlm"): lambda: tassel(files("mlm", "t6-mlm", "*statistics.txt"), stat="F", skip_none=True),
        ("mlm", "t6-mlm-add"): lambda: tassel(files("mlm", "t6-mlm-add", "*statistics.txt"), stat="F", skip_none=True),
        ("mlm", "t6-mlm-em-add"): lambda: tassel(files("mlm", "t6-mlm-em-add", "*statistics.txt"), skip_none=True),
        ("mlm", "gcta-mlma"): lambda: per_trait(run("mlm", "gcta-mlma"), "gcta.*.mlma", traits, "SNP", "p"),
        ("mlm", "gemma-lmm"): lambda: per_trait(run("mlm", "gemma-lmm"), "gemma.*.assoc.txt", traits, "rs", "p_wald"),
        ("fast-association", "t5-fast"): lambda: tassel(files("fast-association", "t5-fast", "fast*.txt"), stat="r2"),
        ("fast-association", "t6-fast"): lambda: tassel(files("fast-association", "t6-fast", "fast*.txt"), stat="r2"),
        ("fast-association", "t6-glm-add"): lambda: tassel(files("fast-association", "t6-glm-add", "stats.txt")),
    }
    pairs = [
        ("glm", "t6-glm", "t5-glm"),
        ("glm", "t6-glm-add", "plink2-glm"),
        ("mlm", "t6-mlm", "t5-mlm"),
        ("mlm", "t6-mlm-add", "gcta-mlma"),
        ("mlm", "t6-mlm-em-add", "gemma-lmm"),
        ("fast-association", "t6-fast", "t5-fast"),
        ("fast-association", "t6-glm-add", "t6-fast"),
    ]
    print(f"### {dataset}, {threads} threads\n")
    print(HEADER)
    for analysis, first, second in pairs:
        if not (os.path.isdir(run(analysis, first)) and os.path.isdir(run(analysis, second))):
            continue
        a, b = loaders[(analysis, first)](), loaders[(analysis, second)]()
        if not a and not b:
            continue
        if second == "gcta-mlma":
            print(compare(f"{first} vs {second}, as printed", {k: (v[0], None) for k, v in a.items()}, b))
            chi = {k: (math.erfc(math.sqrt(v[1] / 2)), None) for k, v in a.items() if v[1] is not None}
            print(compare(f"{first} (F as chi-square) vs {second}", chi, b))
        else:
            print(compare(f"{first} vs {second}", a, b))


if __name__ == "__main__":
    main()
