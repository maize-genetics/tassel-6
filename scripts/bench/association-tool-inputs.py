"""PLINK 2, GCTA, and GEMMA inputs for one association benchmark dataset (tassel-6#206).

Usage: association-tool-inputs.py DATASET_DIR [KINSHIP]

DATASET_DIR holds the files the TASSEL runs read: pheno.txt (a TASSEL <Phenotype> file with `data` traits and
`covariate` columns) and geno.bed/.bim/.fam, which the runner makes with `plink2 --vcf` from TASSEL 6's VCF export of
geno.hmp.txt, so every tool reads the same calls. KINSHIP is the TASSEL square-matrix text `tassel kinship` wrote.

Writes into DATASET_DIR, in .fam order:

  * plink2.pheno.txt, plink2.covar.txt: PLINK 2 --pheno and --covar, with a #FID IID header;
  * gcta.pheno.txt, gcta.qcovar.txt: the same without a header (GCTA's --pheno with --mpheno, and --qcovar);
  * traits.txt: the trait names, one per line, in the order of every phenotype file (--mpheno and -n count from 1);
  * with KINSHIP: kinship.grm.bin, kinship.grm.N.bin, kinship.grm.id (GCTA, lower triangle with the diagonal as
    float32), and gemma.kinship.txt (the full matrix as text); gemma.fam (geno.fam with the traits as columns 6, 7,
    ...), gemma.bed and gemma.bim (links to geno's), and gemma.covar.txt (an intercept column, then the covariates).

The phenotype cells are copied as written: the generator writes each value as the exact double of a float, which is
what TASSEL stores, so all tools read the same numbers. Kinship cells are copied as text for GEMMA and rounded to
float32 for GCTA, whose GRM format stores float32. Every tool is given the same kinship, so a difference in results
is a difference in the model or the arithmetic.
"""
import os
import struct
import sys


def read_phenotype(path):
    with open(path) as f:
        lines = [line.rstrip("\n").split("\t") for line in f if line.strip()]
    if lines[0][0] != "<Phenotype>":
        raise SystemExit(f"{path}: not a <Phenotype> file")
    kinds, names = lines[1], lines[2]
    rows = {row[0]: row for row in lines[3:]}
    traits = [i for i, k in enumerate(kinds) if k == "data"]
    covariates = [i for i, k in enumerate(kinds) if k == "covariate"]
    return names, rows, traits, covariates


def read_fam(path):
    with open(path) as f:
        return [line.split()[:2] for line in f if line.strip()]


def missing(cell):
    return "NA" if cell in ("", "NaN", "NA", "-999", "?", ".") else cell


def write_table(path, header, ids, rows, columns):
    with open(path, "w") as out:
        if header is not None:
            out.write("\t".join(header) + "\n")
        for fid, iid in ids:
            row = rows[iid]
            out.write("\t".join([fid, iid] + [missing(row[c]) for c in columns]) + "\n")


def read_kinship(path):
    with open(path) as f:
        lines = [line for line in f if not line.startswith("##")]
    n = int(lines[0].strip())
    names, matrix = [], []
    for line in lines[1 : n + 1]:
        cells = line.rstrip("\n").split("\t")
        names.append(cells[0])
        matrix.append(cells[1:])
    return names, matrix


def main():
    if len(sys.argv) not in (2, 3):
        raise SystemExit(__doc__)
    directory = sys.argv[1]
    names, rows, traits, covariates = read_phenotype(os.path.join(directory, "pheno.txt"))
    ids = read_fam(os.path.join(directory, "geno.fam"))
    absent = [iid for _, iid in ids if iid not in rows]
    if absent:
        raise SystemExit(f"{len(absent)} genotyped taxa have no phenotype row, for example {absent[0]}")
    trait_names = [names[i] for i in traits]
    covariate_names = [names[i] for i in covariates]
    join = os.path.join
    write_table(join(directory, "plink2.pheno.txt"), ["#FID", "IID"] + trait_names, ids, rows, traits)
    write_table(join(directory, "plink2.covar.txt"), ["#FID", "IID"] + covariate_names, ids, rows, covariates)
    write_table(join(directory, "gcta.pheno.txt"), None, ids, rows, traits)
    write_table(join(directory, "gcta.qcovar.txt"), None, ids, rows, covariates)
    with open(join(directory, "traits.txt"), "w") as out:
        out.write("".join(name + "\n" for name in trait_names))
    if len(sys.argv) == 2:
        return

    kinship_names, matrix = read_kinship(sys.argv[2])
    position = {name: i for i, name in enumerate(kinship_names)}
    order = [position[iid] for _, iid in ids]
    with open(join(directory, "kinship.grm.bin"), "wb") as grm, open(join(directory, "kinship.grm.N.bin"), "wb") as count:
        markers = sum(1 for _ in open(join(directory, "geno.bim")))
        for a, i in enumerate(order):
            row = matrix[i]
            values = [float(row[order[b]]) for b in range(a + 1)]
            grm.write(struct.pack(f"<{a + 1}f", *values))
            count.write(struct.pack(f"<{a + 1}f", *([float(markers)] * (a + 1))))
    with open(join(directory, "kinship.grm.id"), "w") as out:
        out.write("".join(f"{fid}\t{iid}\n" for fid, iid in ids))
    with open(join(directory, "gemma.kinship.txt"), "w") as out:
        for i in order:
            row = matrix[i]
            out.write("\t".join(row[j] for j in order) + "\n")
    with open(join(directory, "gemma.covar.txt"), "w") as out:
        for _, iid in ids:
            out.write("\t".join(["1"] + [missing(rows[iid][c]) for c in covariates]) + "\n")
    with open(join(directory, "geno.fam")) as fam, open(join(directory, "gemma.fam"), "w") as out:
        for line, (_, iid) in zip(fam, ids):
            cells = line.split()[:5]
            out.write(" ".join(cells + [missing(rows[iid][c]) for c in traits]) + "\n")
    for suffix in ("bed", "bim"):
        target = join(directory, f"gemma.{suffix}")
        if os.path.lexists(target):
            os.remove(target)
        os.symlink(f"geno.{suffix}", target)


if __name__ == "__main__":
    main()
