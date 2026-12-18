# fast-association-dominance-synthetic

TASSEL 5 `v5.2.98` `EqtlAssociationPlugin` with `-addOnly false`, its additive + dominance default, run on
small inputs in `testdata/association/` (tassel-6#248). Every report is kept rounded (`*.txt`, as
`-export` writes it, compared with `format`) and at full precision (`*.full.txt`, as `-writeToFile`
writes it). The commands and tolerances are in `testdata/golden/MANIFEST`.

## What the plugin computes

The base model and the traits are those of `FastMultithreadedAssociationPlugin`
(`golden/fast-association-synthetic/README.md`): the factors and covariates are projected out of each
trait once, and the residual is centered and scaled. Each marker becomes two columns over the tested
observations:

    add = (copies of the major allele) / 2, with a call N/N set to the mean of the other add values
    dom = 1 when the call's two alleles differ, else 0

The major allele comes from the joined genotype table, as for the additive plugin, but a missing call
is imputed at the mean over the tested observations, so `-intersect` and `-union` give the same rows
here. A half call such as `A/N` counts its called allele in `add` and is heterozygous in `dom`; `N/N`
is not heterozygous, so its `dom` is 0. Every allele other than the major one counts as zero copies.

Both columns are projected on the base model; `dom` is then orthogonalized against `add`. `r2` is the
squared length of the trait residual's projection on the two, the marker's partial R^2, and `p` is the
F test with `df` and `n - baseDf - df` degrees of freedom:

- `df = 2` when both columns have something left (norm at least 1e-10);
- `df = 1` when `dom` has nothing left once the base model and `add` are fitted: no heterozygote, every
  call heterozygous, or a heterozygote and one homozygote only, where `dom` is a linear function of `add`;
- no row when `add` has nothing left: TASSEL 5 then divides by zero and gets `NaN`, which no threshold keeps.

The report writes `df = 1` on every row whatever the test's df (`Marker.degreesOfFreedom()`); TASSEL 6
writes the df its `p` uses, a departure listed in `[fast-association-departures]` of the MANIFEST.

## Genotypes and the df each site is tested with

Counts are over the 36 phenotyped taxa of `fast_synthetic_traits.txt` (see
`golden/fast-association-synthetic/README.md`), for which the base model leaves 36 - 5 = 31 degrees of
freedom: 30 for a 1-df test and 29 for a 2-df test.

`glm_synthetic.hmp.txt` (runs `intersect.max-p-1`, `union.max-p-1`, `intersect.default`):

| Site | Calls | df |
|------|-------|----|
| `common_biallelic` | AA 13, AC 10, CC 13 | 2 |
| `no_hets` | AA 19, GG 17 | 1: no heterozygote |
| `multiallelic` | AA 13, AC 4, AG 3, CC 9, GG 7 | 2 (A copies and any heterozygote) |
| `indel` | ++ 18, +- 6, -- 12 | 2 |
| `monomorphic` | AA 36 | not tested |
| `rare_het` | CC 26, CT 2, TT 8 | 2 |
| `rare_homozygote` | GG 29, GT 5, TT 2 | 2 |
| `missing_calls` | AA 12, AC 5, CC 11, NN 8 | 2 |
| `mostly_missing` | AA 5, NN 31 | not tested: the only call is AA, so `add` is constant in both joins |
| `two_class_het` | AA 24, AG 12 | 1: `dom = 2 - 2 add` |

`fast_dominance_edges.hmp.txt` (run `edges.max-p-1`, intersect), hand-built for this section with the
same 40 taxa:

| Site | Calls | df |
|------|-------|----|
| `half_calls` | AA 11, AC 10, CC 9, AN 2, CN 2, NN 2 | 2; a half call counts its allele and is heterozygous |
| `het_only` | AC 31, NN 5 | not tested: `add` is 0.5 everywhere once N/N is imputed, while `dom` is 1 or 0 |
| `two_class_missing` | AA 24, AG 8, NN 4 | 2: the imputed calls break `dom = 2 - 2 add` |
| `hom_missing` | CC 21, TT 10, NN 5 | 1: no heterozygote, and N/N is not one |
| `multiallelic_hets` | AC 13, AG 15, CG 8 | 1: every call is heterozygous, and `add` varies |

## Runs

| Run | Genotypes | Join | MaxPValue |
|-----|-----------|------|-----------|
| `intersect.max-p-1` | `glm_synthetic` | `-intersect` | 1: every tested pair |
| `union.max-p-1` | `glm_synthetic` | `-union` | 1: the same rows as the intersect |
| `intersect.default` | `glm_synthetic` | `-intersect` | 0.001, the plugin default |
| `edges.max-p-1` | `fast_dominance_edges` | `-intersect` | 1 |

The independent OLS fit of every pair in the unfiltered runs, with its df, is
`testdata/oracle/models/fast-association-dominance.tests.tsv`.
