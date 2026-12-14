#!/usr/bin/env python3
"""The million-site glm input of the browser benchmark (docs/poc/benchmarks.md, tassel-6#202 and tassel-6#242).

Writes OUT_DIR/bench_1m.hmp.txt.gz, a HapMap of 1,000,000 biallelic A/C sites on 10 chromosomes of 100,000 sites each
and 48 homozygous taxa coded as single IUPAC letters, and OUT_DIR/bench_1m_traits.txt, two traits (EarHT, dpoll) that
are a few causal sites plus noise.

This is the generator in tassel-6#242 with the standard library's seeded generator in place of numpy's, so the shape
(sites, chromosomes, taxa, allele frequencies from 0.1 to 0.5, causal sites, effect sizes, noise) is the same and the
draws are not. The same seed always writes the same files.

Usage: scripts/bench/glm/browser-million-sites.py OUT_DIR
"""
import gzip
import random
import sys

SITES, TAXA, CHROMOSOMES = 1_000_000, 48, 10
CAUSAL = {"EarHT": [(2, 41_000), (5, 70_000), (8, 12_000)], "dpoll": [(1, 88_000), (6, 30_000)]}
HEADER = ["rs#", "alleles", "chrom", "pos", "strand", "assembly#", "center", "protLSID", "assayLSID", "panel", "QCcode"]


def main(out: str) -> None:
    rng = random.Random(202)
    names = [f"T{t:03d}" for t in range(TAXA)]
    per = SITES // CHROMOSOMES
    effects = {trait: [0.0] * TAXA for trait in CAUSAL}
    with gzip.open(f"{out}/bench_1m.hmp.txt.gz", "wt", compresslevel=6) as f:
        f.write("\t".join(HEADER + names) + "\n")
        for c in range(CHROMOSOMES):
            causal_here = {
                idx: trait for trait, sites in CAUSAL.items() for (chromosome, idx) in sites if chromosome == c
            }
            position = 10_000
            rows = []
            for i in range(per):
                position += rng.randrange(50, 4000)
                maf = rng.uniform(0.1, 0.5)
                calls = ["C" if rng.random() < maf else "A" for _ in range(TAXA)]
                trait = causal_here.get(i)
                if trait is not None:
                    for t, call in enumerate(calls):
                        if call == "C":
                            effects[trait][t] += 3.0
                fixed = f"S{c + 1}_{position}\tA/C\t{c + 1}\t{position}\t+" + "\tNA" * 6
                rows.append(fixed + "\t" + "\t".join(calls))
            f.write("\n".join(rows) + "\n")
    with open(f"{out}/bench_1m_traits.txt", "w") as f:
        f.write("<Trait>\t" + "\t".join(CAUSAL) + "\n")
        values = {trait: [effects[trait][t] + rng.gauss(0.0, 1.0) + 50 for t in range(TAXA)] for trait in CAUSAL}
        for t, name in enumerate(names):
            f.write(name + "\t" + "\t".join(f"{values[trait][t]:.3f}" for trait in CAUSAL) + "\n")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
