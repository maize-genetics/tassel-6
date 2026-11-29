# mlm-synthetic

TASSEL 5 `v5.2.98` `-mlm` (`WeightedMLMPlugin`), uncompressed, on small hand-built inputs in
`testdata/association/`. The inputs are static files (fixed-seed NumPy scripts built them once); the
generators are not part of the repository, so edit the files only through a new issue. Every report is kept
rounded (`*.txt`, compared with `format`) and at full precision (`*.full.txt`, `rel 1e-6`); residuals are
one phenotype file per trait. Commands and tolerances are in `testdata/golden/MANIFEST`.

## Inputs

| File | What it is |
|------|------------|
| `glm_synthetic.hmp.txt` | the GLM synthetic genotypes (40 taxa `S01`..`S40`, 10 sites; missing calls, `mostly_missing`, multiallelic, indel, monomorphic; see `golden/glm-synthetic/README.md`) |
| `mlm_synthetic_kinship.txt` | a full-rank kinship (Centered-IBS-like, scaled to mean diagonal 1) from 300 random markers |
| `mlm_synthetic_kinship_singular.txt` | a rank-deficient kinship: 12 random markers (rank at most 12 of 40) and two clone pairs (`S01 = S02`, `S05 = S06`), so some eigenvalues are zero or round to slightly negative |
| `mlm_synthetic_traits.txt` | `y_upper`, `y_lower`, `y_mid` (data) and `c1` (covariate); one `NA` each in `y_upper`, `y_lower`, `y_mid`, and `c1` (listed below) |

## Traits and the `h^2` boundary

With the full-rank kinship and P3D, TASSEL 5's null model puts each trait here:

| Trait | Null-model fit | Why |
|-------|----------------|-----|
| `y_upper` | genetic variance about 2.6e-5, residual 2.6 (`delta` at the 1e5 upper limit of the search) | pure noise, so `h^2` is at its lower boundary |
| `y_lower` | genetic variance 8.5, residual 8.5e-5 (`delta` at the 1e-5 lower limit) | a draw from the kinship's own covariance, so `h^2` is at its upper boundary |
| `y_mid` | genetic 3.0, residual 6.5 | an interior optimum |

Missing values: `y_upper` is `NA` for `S04`, `y_lower` for `S28`, `y_mid` for `S12`, and `c1` for `S21`, so each
trait has its own observation set and `S21` drops out of every trait's model.

## Runs

`kinship.*` use the full-rank kinship, `kinship_singular.*` the rank-deficient one; `p3d` and `each-marker`
are the two variance-component estimators. All use `-mlmCompressionLevel None`.
