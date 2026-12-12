"""PLINK 2, GCTA, and GEMMA inputs from TASSEL test data (tassel-6#205, ADR-0029 kind 2).

Usage: tool-inputs.py TESTDATA OUT_DIR

Writes one directory per fixture in FIXTURES under OUT_DIR. Every tool reads exactly the numbers TASSEL 6
reads, so a difference in results is a difference in the model or the arithmetic, never in the inputs:

  * taxa: those in the genotypes, every phenotype file, and the kinship (when there is one), in genotype
    order; that is what TASSEL's intersect join keeps. Each tool then drops, per trait, the taxa whose trait
    or covariate is missing, as TASSEL does.
  * numbers: phenotype, covariate, and kinship cells are rounded to 32-bit floats as TASSEL reads them
    (Java's Float.parseFloat, correctly rounded), then written as the shortest decimal that reads back as
    that float widened to a double (text files), or as the float itself (the GCTA GRM).
  * missing values: TASSEL's legacy spellings (-999, -99, NA, NaN, ., ?) become NA. A value of -9, which
    PLINK and GCTA read as missing, stops the script.
  * sites: biallelic sites only (PLINK binary files hold two alleles). A site is left out when it has one
    allele or more than two among the fileset's taxa, and, with no_missing, when any of them has no call,
    because GCTA and GEMMA impute a missing call to the mean where TASSEL drops the observation.
  * alleles: A1 (column 5 of the .bim; the allele PLINK 2 reports with 'omit-ref', GCTA's A1, GEMMA's
    allele1, and the one every tool counts) is the allele with fewer copies among the fileset's taxa, and
    on a tie the later in ASCII order. A2 is the other. Records name the allele, so tests align signs by
    name, whichever allele TASSEL counts.

Files per fixture: geno.bed/.bim/.fam (PLINK 1 binary, SNP-major); pheno.txt and covar.txt (PLINK 2, with
a #FID header); traits.txt (the trait names, one per line, in the order of every phenotype file and of
GCTA's --mpheno and GEMMA's -n); gcta.pheno.txt and gcta.qcovar.txt (no header); with a kinship, kinship.grm.bin,
kinship.grm.N.bin, kinship.grm.id (GCTA), gemma.bed/.bim/.fam (the same genotypes, the traits as
phenotype columns 6, 7, ...), gemma.kinship.txt, and gemma.covar.txt (an intercept column first); and
sites.tsv, which lists every site with what happened to it.
"""
import os
import struct
import sys
from fractions import Fraction

# name, genotypes, phenotype files with the attribute names to keep (None: all), kinship, no_missing
FIXTURES = [
    (
        "glm-tutorial",
        "tutorial/mdp_genotype_chr9_10.hmp.txt",
        [("tutorial/mdp_traits.txt", None), ("tutorial/mdp_population_structure.txt", ["Q1", "Q2"])],
        None,
        False,
    ),
    (
        "glm-synthetic",
        "association/glm_synthetic.hmp.txt",
        [("association/glm_synthetic_traits.txt", None)],
        None,
        False,
    ),
    (
        "mlm-tutorial",
        "association/mdp_genotype_chr9_10_nomissing.hmp.txt",
        [("tutorial/mdp_traits.txt", None), ("tutorial/mdp_population_structure.txt", ["Q1", "Q2"])],
        "golden/kinship/centered_ibs.txt",
        True,
    ),
    (
        "mlm-synthetic",
        "association/glm_synthetic.hmp.txt",
        [("association/mlm_synthetic_traits.txt", None)],
        "association/mlm_synthetic_kinship.txt",
        True,
    ),
]

LEGACY_MISSING = {"-999", "-99"}
MISSING = {"NA", "NAN", ".", "?"}
IUPAC = {
    "A": "AA", "C": "CC", "G": "GG", "T": "TT", "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT",
    "M": "AC", "+": "++", "-": "--", "0": "+-", "N": None,
}


def die(message):
    sys.exit("tool-inputs: " + message)


def float32(text):
    """`text` as Java's Float.parseFloat reads it (correctly rounded), widened to a double."""
    double = float(text)
    narrowed = struct.unpack("<f", struct.pack("<f", double))[0]
    # The double rounding of text -> double -> float goes wrong only when the double is exactly halfway
    # between two floats; then the exact value of the text decides, as TASSEL's JavaFloat does.
    below = struct.unpack("<f", struct.pack("<I", struct.unpack("<I", struct.pack("<f", narrowed))[0] - 1))[0]
    above = struct.unpack("<f", struct.pack("<I", struct.unpack("<I", struct.pack("<f", narrowed))[0] + 1))[0]
    for neighbour in (below, above):
        if Fraction(double) == (Fraction(narrowed) + Fraction(neighbour)) / 2:
            exact = Fraction(text)
            if abs(exact - Fraction(neighbour)) < abs(exact - Fraction(narrowed)):
                narrowed = neighbour
    return narrowed


def number(value):
    """A float32 value (as a double) as the shortest decimal that reads back as the same double."""
    if value == -9.0:
        die("a value of -9, which PLINK and GCTA read as missing")
    return repr(value)


def lines(path):
    with open(path) as handle:
        return [line.rstrip("\r\n") for line in handle]


def read_phenotype(path, keep):
    """{attribute: (kind, {taxon: value or None})} for the numeric and factor attributes of a TASSEL file."""
    rows = [line.split("\t") for line in lines(path) if line.strip()]
    tag = rows[0][0]
    if tag == "<Phenotype>":
        kinds, names, body, missing = rows[1][1:], rows[2][1:], rows[3:], MISSING
    else:
        kind = "covariate" if tag == "<Covariate>" else "data"
        if tag == "<Covariate>":
            rows = rows[1:]
        if rows[0][0] != "<Trait>":
            die(f"{path}: expected <Trait>, found {rows[0][0]}")
        names = [name for name in rows[0][1:] if name]
        kinds, body, missing = [kind] * len(names), rows[1:], MISSING | LEGACY_MISSING
    attributes = {}
    for index, (kind, name) in enumerate(zip(kinds, names)):
        if keep is not None and name not in keep:
            continue
        values = {}
        for row in body:
            cell = row[index + 1].strip()
            if cell.upper() in missing:
                values[row[0]] = None
            elif kind == "factor":
                values[row[0]] = cell
            else:
                values[row[0]] = float32(cell)
        attributes[name] = (kind, values)
    return attributes


def read_kinship(path):
    rows = [line.split("\t") for line in lines(path) if line.strip() and not line.startswith("#")]
    size = int(rows[0][0])
    taxa = [row[0] for row in rows[1:size + 1]]
    matrix = {taxon: [float32(cell) for cell in row[1:size + 1]] for taxon, row in zip(taxa, rows[1:size + 1])}
    return taxa, matrix


def read_hapmap(path):
    rows = [line.split("\t") for line in lines(path) if line.strip()]
    taxa = [taxon.strip() for taxon in rows[0][11:]]
    sites = []
    for row in rows[1:]:
        calls = []
        for cell in row[11:]:
            cell = cell.strip()
            pair = IUPAC[cell] if len(cell) == 1 else cell
            calls.append(None if pair is None or "N" in pair else pair)
        sites.append((row[0], row[2], int(row[3]), calls))
    return taxa, sites


def write_bed(path, codes):
    """PLINK 1 binary, SNP-major: per site, 2 bits per sample, low bits first."""
    with open(path, "wb") as bed:
        bed.write(bytes([0x6C, 0x1B, 0x01]))
        for site in codes:
            packed = bytearray((len(site) + 3) // 4)
            for sample, code in enumerate(site):
                packed[sample // 4] |= code << (2 * (sample % 4))
            bed.write(bytes(packed))


def write_text(path, rows):
    with open(path, "w") as handle:
        for row in rows:
            handle.write("\t".join(row) + "\n")


def fixture(testdata, out, name, genotype_path, phenotype_files, kinship_path, no_missing):
    taxa, sites = read_hapmap(os.path.join(testdata, genotype_path))
    attributes = {}
    for path, keep in phenotype_files:
        attributes.update(read_phenotype(os.path.join(testdata, path), keep))
    kept = [taxon for taxon in taxa if all(taxon in values for _, values in attributes.values())]
    kinship = None
    if kinship_path is not None:
        kinship_taxa, kinship = read_kinship(os.path.join(testdata, kinship_path))
        kept = [taxon for taxon in kept if taxon in kinship]
    column = {taxon: taxa.index(taxon) for taxon in kept}
    traits = [n for n, (kind, _) in attributes.items() if kind == "data"]
    covariates = [n for n, (kind, _) in attributes.items() if kind != "data"]
    directory = os.path.join(out, name)
    os.makedirs(directory)

    site_rows, bim, codes = [["site", "chromosome", "position", "status", "a1", "a2", "a1_copies", "a2_copies"]], [], []
    for site, chromosome, position, calls in sites:
        observed = [calls[column[taxon]] for taxon in kept]
        copies = {}
        for pair in observed:
            if pair is not None:
                for allele in pair:
                    copies[allele] = copies.get(allele, 0) + 1
        if len(copies) != 2:
            status = "monomorphic" if len(copies) < 2 else "multiallelic"
        elif no_missing and any(pair is None for pair in observed):
            status = "missing-calls"
        else:
            status = "kept"
        if status != "kept":
            site_rows.append([site, chromosome, str(position), status, "", "", "", ""])
            continue
        a1, a2 = sorted(copies, key=lambda allele: (copies[allele], -ord(allele)))
        site_rows.append([site, chromosome, str(position), status, a1, a2, str(copies[a1]), str(copies[a2])])
        bim.append([chromosome, site, "0", str(position), a1, a2])
        codes.append([1 if pair is None else 0b00 if pair == a1 + a1 else 0b11 if pair == a2 + a2 else 0b10
                      for pair in observed])
    write_text(os.path.join(directory, "sites.tsv"), site_rows)

    def cell(attribute, taxon):
        value = attributes[attribute][1][taxon]
        return "NA" if value is None else value if isinstance(value, str) else number(value)

    write_bed(os.path.join(directory, "geno.bed"), codes)
    write_text(os.path.join(directory, "geno.bim"), bim)
    write_text(os.path.join(directory, "geno.fam"), [[t, t, "0", "0", "0", "-9"] for t in kept])
    write_text(os.path.join(directory, "pheno.txt"),
               [["#FID", "IID"] + traits] + [[t, t] + [cell(a, t) for a in traits] for t in kept])
    write_text(os.path.join(directory, "traits.txt"), [[trait] for trait in traits])
    write_text(os.path.join(directory, "covar.txt"),
               [["#FID", "IID"] + covariates] + [[t, t] + [cell(a, t) for a in covariates] for t in kept])
    if kinship is None:
        return
    if any(attributes[a][0] == "factor" for a in covariates):
        die(f"{name}: GCTA and GEMMA fixtures take numeric covariates only")
    write_text(os.path.join(directory, "gcta.pheno.txt"), [[t, t] + [cell(a, t) for a in traits] for t in kept])
    write_text(os.path.join(directory, "gcta.qcovar.txt"), [[t, t] + [cell(a, t) for a in covariates] for t in kept])
    write_bed(os.path.join(directory, "gemma.bed"), codes)
    write_text(os.path.join(directory, "gemma.bim"), bim)
    write_text(os.path.join(directory, "gemma.fam"),
               [[t, t, "0", "0", "0"] + [cell(a, t) for a in traits] for t in kept])
    write_text(os.path.join(directory, "gemma.covar.txt"), [["1"] + [cell(a, t) for a in covariates] for t in kept])
    index = {taxon: kinship_taxa.index(taxon) for taxon in kept}
    write_text(os.path.join(directory, "gemma.kinship.txt"),
               [[number(kinship[i][index[j]]) for j in kept] for i in kept])
    write_text(os.path.join(directory, "kinship.grm.id"), [[t, t] for t in kept])
    with open(os.path.join(directory, "kinship.grm.bin"), "wb") as grm, \
            open(os.path.join(directory, "kinship.grm.N.bin"), "wb") as counts:
        for row, i in enumerate(kept):
            for j in kept[:row + 1]:
                grm.write(struct.pack("<f", kinship[i][index[j]]))
                counts.write(struct.pack("<f", float(len(bim))))


def main():
    testdata, out = sys.argv[1], sys.argv[2]
    for entry in FIXTURES:
        fixture(testdata, out, *entry)


if __name__ == "__main__":
    main()
