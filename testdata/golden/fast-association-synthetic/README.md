# fast-association-synthetic

TASSEL 5 `v5.2.98` `FastMultithreadedAssociationPlugin` run on small inputs in `testdata/association/`
(tassel-6#244). Every report is kept rounded (`*.txt`, as `-export` writes it, compared with `format`)
and at full precision (`*.full.txt`, as `-writeToFile` writes it); rows are compared by
(Trait, Marker) because TASSEL 5's row order follows its thread scheduling. The commands and
tolerances are in `testdata/golden/MANIFEST`.

## What the plugin computes

For each trait, the factors and covariates are projected out once and the residual is centered and
scaled. Each marker is coded per observation as

    x = (copies of the major allele) / 2 - (major-allele frequency)

with a missing call coded 0, which is mean imputation at that frequency. Every allele other than the
major one counts as zero copies, so a multiallelic site is one regressor. `x` is projected on the same
base model, centered and scaled; `r2` is its squared inner product with the trait residual, which is
the partial R^2 of the marker given the base model, and `p` is the F test with 1 and
`n - baseDf - 1` degrees of freedom (`baseDf` counts the mean). A marker whose `x` has nothing left
after the base model is projected out (norm below 1e-10; usually because `x` is constant over the
observations) is skipped, and TASSEL 5 prints `siteValues null at position ..., probably invariant`.

The major allele and its frequency come from the joined genotype table, counted over non-missing
alleles. `-intersect` filters that table to the taxa that have a phenotype first; `-union` keeps every
genotyped taxon. The two joins therefore impute a missing call at different frequencies.

## Genotypes: `glm_synthetic.hmp.txt` (40 taxa `S01`..`S40`, 10 sites)

The GLM synthetic genotypes, described in `golden/glm-synthetic/README.md`. Allele counts below are
over the 36 phenotyped taxa (intersect) and over all 40 (union).

| Site | 36 taxa | 40 taxa | What it exercises |
|------|---------|---------|-------------------|
| `common_biallelic` | A 36, C 36 | A 42, C 38 | complete calls, with a tie for the major allele in the subset. Whichever allele wins, the two joins' `x` differ by a sign and a constant, which centering removes, so `r2` is the same in both joins |
| `no_hets` | A 38, G 34 | A 44, G 36 | complete, two homozygous classes |
| `multiallelic` | A 33, C 22, G 17 | A 36, C 25, G 19 | three alleles coded as one regressor (A copies) |
| `indel` | + 42, - 30 | + 46, - 34 | `+`/`-` calls |
| `monomorphic` | A 72 | A 80 | invariant: skipped in both joins |
| `rare_het` | C 54, T 18 | C 62, T 18 | complete |
| `rare_homozygote` | G 63, T 9 | G 71, T 9 | complete |
| `missing_calls` | A 29, C 27, 8 `NN` | A 34, C 30, 8 `NN` | missing calls imputed at A frequency 29/56 (intersect) or 34/64 (union), so `r2` differs between the joins |
| `mostly_missing` | A 10, 31 `NN` | A 10, T 8, 31 `NN` | among the phenotyped taxa the only called genotype is AA. Intersect: A frequency 1, every `x` is 0, skipped. Union: A frequency 10/18, so AA and the imputed calls differ and the site is tested on imputed values alone |
| `two_class_het` | A 60, G 12 | A 65, G 15 | complete, AA and AG |

## Phenotype: `fast_synthetic_traits.txt` (36 taxa)

A `<Phenotype>` file for every genotyped taxon except `S04`, `S06`, `S29`, and `S32` (the `TT` calls at
`mostly_missing`), with no missing values. It was built once by a fixed-seed script (Python
`random.Random(244)`, normal deviates by Box-Muller); the script is not part of the repository, so edit
the file only through a new issue.

| Column | Role | Construction |
|--------|------|--------------|
| `y1` | data | `10 + 1.8 * A copies at common_biallelic + 0.6 * c1 + grp effect + N(0, 0.7^2)`: reported at the default threshold |
| `y2` | data | `4 + 1.2 * A copies at missing_calls (1 where missing) - 0.3 * c2 + N(0, 0.9^2)`: reported at the default threshold |
| `y3` | data | `20 + 0.4 * c2 + grp effect + N(0, 1)`: no marker effect |
| `grp` | factor | `east`, `west`, `north`, 12 taxa each; effects 0, 1.5, -1 |
| `c1` | covariate | `N(5, 1.5^2)` |
| `c2` | covariate | `N(0, 2^2)` |

With 36 observations and a base model of the mean, two `grp` contrasts, `c1`, and `c2`, the error
degrees of freedom are 36 - 5 - 1 = 30.

## Runs

| Run | Join | MaxPValue |
|-----|------|-----------|
| `intersect.max-p-1` | `-intersect` | 1: every tested pair |
| `union.max-p-1` | `-union` | 1 |
| `intersect.default` | `-intersect` | 0.001, the plugin default |

The independent OLS fit of every pair in the unfiltered runs is `testdata/oracle/models/fast-association.tests.tsv`.
