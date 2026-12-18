"""Agreement of the association outputs that scripts/bench/run-benchmarks.sh --analysis kept (tassel-6#206).

Usage: association-agree.py SCRATCH DATASET [THREADS]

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
"""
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
            out[(r["Trait"], r["Marker"])] = (pv, value(r.get(stat)) if stat else None)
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


def compare(name, a, b):
    common = a.keys() & b.keys()
    if not common:
        return f"| {name} | 0 | {len(a)} | {len(b)} | - | - | - | - |"
    dp = [abs(log10(a[k][0]) - log10(b[k][0])) for k in common]
    rel = [abs(a[k][1] - b[k][1]) / max(abs(b[k][1]), 1e-300) for k in common
           if a[k][1] is not None and b[k][1] is not None]
    crossings = [sum((a[k][0] <= t) != (b[k][0] <= t) for k in common) for t in THRESHOLDS]
    return (f"| {name} | {len(common):,} | {len(a.keys() - b.keys()):,} | {len(b.keys() - a.keys()):,} |"
            f" {max(dp):.2e} | {statistics.median(dp):.2e} | {max(rel):.2e} |" if rel else
            f"| {name} | {len(common):,} | {len(a.keys() - b.keys()):,} | {len(b.keys() - a.keys()):,} |"
            f" {max(dp):.2e} | {statistics.median(dp):.2e} | - |") + f" {crossings[0]:,} / {crossings[1]:,} |"


def main():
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
    print("| Pair | Common keys | Only first | Only second | max abs d log10 p | median abs d log10 p |"
          " max rel d statistic | Crossings at 1e-5 / 1e-3 |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|")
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
