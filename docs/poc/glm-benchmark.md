# GLM benchmark: TASSEL 5 vs TASSEL 6

**Summary.** Measured on one Apple M2 Max (8 performance and 4 efficiency cores, 64 GB). Every figure below is
from the sections that follow.

- **Speed.** TASSEL 6's optimized GLM kernel is 4.2 to 5.2x faster than TASSEL 5 GLM on one worker and 25 to 43x on
  12, from 300 x 10k to 5,000 x 1M. Collecting the results into a table, as the operation does, trims that by 4 to
  5% on one worker and 27 to 30% on twelve.
- **Files to reports.** At 1,000 x 1M, TASSEL 5 takes 372 s and TASSEL 6 92.7 s on one worker (4.0x) or 31.2 s on
  twelve (11.9x). Reading is a tie. Writing the reports is 1.4 to 1.5x slower in TASSEL 6, and on twelve workers
  it is half of TASSEL 6's time.
- **Where the speed comes from.** Per fit, the Householder QR is 8 to 36% slower than TASSEL 5's sweep once there are
  covariates. TASSEL 6 wins by factoring less:
  - FWL, 2.8x when dropped rows are cheap;
  - closed-form dropped rows, 1.7x at 2% missing calls;
  - batching traits that share an observation set, 1.9 to 2.3x with three traits;
  - workers, 7.2 to 7.4x on 12 cores, with byte-identical results.
- **Accuracy.** Against a 100-digit refit, TASSEL 6's F is within 1e-7 relative on every panel, within a factor of
  6 of R `lm()`. TASSEL 5's F is off by up to 8.4e-3 on hard panels, and it reports `p = 0` below 1e-300. On
  ordinary data the two tools' reports differ only in the last printed digit or in F statistics below 1e-7.
- **Memory.** About the same: the smallest heap that completes 1,000 x 100k is 394 to 424 MB for TASSEL 5 and 338
  to 394 MB for TASSEL 6.
- **Where TASSEL 5 wins.**
  - Fast Association is 2.2 to 3.2x faster than TASSEL 6's equivalent additive test on complete genotypes.
  - TASSEL 5 read the 3,000 and 5,000 x 1M panels, and TASSEL 6's readers refused any file with more than 2^31
    genotypes. PR #224 has since lifted that cap on `develop`; the TASSEL 6 runs at those sizes were not repeated.

## Method

### Implementations

| Id | Implementation | Algorithm | Threads |
|---|---|---|---|
| `t5-glm` | TASSEL 5.2.98 `FixedEffectLMPlugin` (`DiscreteSitesFELM`) | Builds `X'X`, `X'y` per marker from the model effects and applies the Goodnight G2 sweep (`SweepFast`). The base model is rebuilt and re-swept for every marker, twice: once for the genotype-class model, once for the additive model behind `add_F` and `dom_F`. | 1 |
| `t5-fast@N` | TASSEL 5.2.98 `FastMultithreadedAssociationPlugin` | Shabalin (Matrix eQTL) style. One SVD of the centered covariates. Traits are projected once and scaled. Each marker's major-allele dosage is mean-imputed, projected, and correlated with every trait. 1-df test, `r2` and `p` only. | N testers, plus a reader thread and a writer thread |
| `t6-ref` | TASSEL 6 `glmReference` (tassel-6#191) | One Householder QR of `[X0 | M]` per trait and marker. Sums of squares are read from `Q'y`. | 1 |
| `t6-fast@N` | TASSEL 6 `glm` (tassel-6#192, PR #220) | Base QR once per observation set (FWL). Each marker block is residualized and gets a small QR. Dropped rows use closed-form indicator columns or a cached pattern base. Traits that share an observation set are batched. Markers are split across N workers. | N |

TASSEL 6 runs the code on `develop` at `8c6f8b8`, before PR #224 changed how `InMemoryGenotypeTable` stores
genotypes. Every version is in [`results/environment.tsv`](../../spikes/glm-bench/results/environment.tsv). The
harness commit it names, `d4687b2`, was a local commit that was squashed into the PR adding this report, so it is not
on `develop`.

### Making the comparisons statistically equivalent

- **GLM rows** (`t5-glm`, `t6-ref`, `t6-*`): identical model and output.
  - The model is the mean, the covariates, and the genotype classes as a factor, with the last class as the reference.
  - A marker's missing calls drop those observations from that marker's test only.
  - Permutations are off and `maxP` is 1.
  - Both sides compute the additive and dominance tests for biallelic sites as well as the omnibus test.
  - The accuracy suite confirms the outputs match: every degree of freedom and observation count agrees, and every
    statistic agrees to rounding (see Accuracy).
- **Fast Association** fits a different model.
  - It tests one column, the major-allele dosage, and mean-imputes missing calls. It refuses missing phenotypes.
  - Its counterpart is TASSEL 6's `additive` encoding: minor-allele copies, the same test up to the sign of the
    effect.
  - The two give the same statistics only when no call is missing. Head-to-head rows use complete genotypes.
  - Rows with missing calls are reported separately (`fastassoc-missing`), because there the two compute different
    things.
- **Same inputs.** Both tools read the same files. Every phenotype value is written as a float's exact double, and
  both tools store phenotypes as `float`. R and the high-precision refit read that same exact value.
- **Same JVM.** Every process runs on Eclipse Temurin 25.0.4.1+1 with `-Xms` equal to `-Xmx`, G1, and the same heap
  for both tools at each dataset size. Runs are sequential, one JVM at a time, on an otherwise idle machine.
- **Same accounting.** Every run records the marker-trait combinations attempted and those tested; monomorphic
  markers are skipped.
- **Not the same output path in kernel runs.** TASSEL 5's kernel time includes building the two result tables that
  `FixedEffectLMPlugin` returns. TASSEL 6's kernel runs pass every record to a counting sink, which counts and
  drops it. Two measurements put TASSEL 6 on the same footing:
  - The `sink` suite times `glmTable`, which collects the records into an `AssociationTable` the way the
    operation does.
  - The end-to-end runs use `glmTable` too.

  The cost of the table is reported under Output tables.

### Measurements

- **Kernel runs** (`kernel.tsv`).
  - Inputs are read once and not timed. Then each configuration gets one warm-up run and five measured runs; the
    figure is the median, with the min and max shown.
  - When one run takes longer than a fifth of the configuration's time budget, fewer runs are measured, at least
    one. Every row of `kernel.tsv` says how many runs it has.
  - At 1,000,000 markers the long kernels run once, cold. JIT warm-up is noise in a run of minutes.
  - Each run records wall time, process CPU time (CPU utilization is CPU over wall), GC time and count, bytes
    allocated by all threads, and the peak occupancy of the heap pools.
  - The heap peak mostly shows how far G1 lets the young generation grow inside a fixed heap. It is not the live
    data. For memory, the report uses allocation and peak RSS.
- **Files to reports** (`e2e.tsv`, `e2e-rss.tsv`). One process per run under `/usr/bin/time -l`, which gives peak
  RSS. Inside the process each stage is timed: read genotypes, read phenotypes, join and align, fit and statistics,
  write the reports.
  - TASSEL 5 is run both through `TasselPipeline` (the command line users run) and through the harness (for stage
    times).
  - TASSEL 6's CLI has no `glm` command yet (tassel-6#200). Its pipeline is the harness: `HapMap.read`,
    `PhenotypeFiles.read`, `AssociationData.of`, `glmTable`, and the TASSEL 5-compatible `writeGlmStatistics` and
    `writeGlmEffects`.
- **Accuracy** (`accuracy-*.tsv`). Every (trait, marker) of the omnibus test is compared with a refit in 100-digit
  decimal arithmetic, and with R `lm()` on the same rows.
  - The refit computes `X'X`, `X'y`, and `y'y` exactly, then eliminates in model order (the sweep, exactly), with
    exact rank.
  - The reference `log10 p` is R's `pf(log.p = TRUE)` evaluated at the high-precision F.

### Datasets

Synthetic panels come from `Generate.kt`, seed 2026, so the same command writes the same bytes.

- **Population.** Three subpopulations, Balding-Nichols `F = 0.1`, admixture `Dirichlet(0.5, 0.5, 0.5)`. Mostly
  inbred lines: 90% homozygous, about 3% of calls heterozygous. Ancestral minor-allele frequency is `U(0.05, 0.5)`.
- **Traits.** Mean 50, plus the structure effect (`Q1`, `Q2`), plus covariate effects, plus 10 causal markers per
  trait (effects 0.2 to 0.6 per copy), plus `N(0, 1)` noise.
- **Covariates.** `Q1` and `Q2` (admixture), then `E3`, `E4`, and so on (Gaussian; optionally correlated with `Q1`).

The baseline is 3 traits on one shared observation set, 3 covariates, 2% of calls missing at random, and the
genotype-class model. Each sweep changes one setting from that baseline.

| Group | Datasets |
|---|---|
| Size ladder | 300 x 10k, 1,000 x 100k, 1,000 x 1M, 3,000 x 1M, 5,000 x 1M |
| Taxa sweep | 300, 1,000, 3,000, 5,000 taxa at 100k markers |
| Marker sweep | 10k, 20k, 100k, 1M markers at 1,000 taxa |
| Sweeps around 1,000 x 20k | traits 1, 3, 10, 25, 50 (shared set); covariates 0, 3, 10, 25; random missing calls 0, 1, 2, 5, 10, 20%; structured missing calls 2, 5, 20% in 16 or 256 shared patterns; phenotype missing 5, 10%, shared or distinct across traits; extra covariates correlated with `Q1` at 0.9, 0.99, 0.9999 |
| Fast Association | 1,000 x 100k and 1,000 x 1M with no missing calls |
| Accuracy (300 x 2,000) | baseline; no missing calls; structured missing; exactly aliased covariates (`E90 = E3`, `E91 = 2 E3`); covariates correlated with `Q1` at 0.999999 and at `1 - 1e-10`; mean 1e5 with noise 0.05; one strong QTL per trait with noise 0.001 (p below 1e-300). The first 40 markers of each panel are monomorphic, singletons, doubletons, or a single heterozygote. |

The real panel is the TASSEL tutorial (`testdata/tutorial`, 281 x 3,093).
[`tutorial-dataset.R`](../../spikes/glm-bench/R/tutorial-dataset.R) converts it to the same layout:

- Traits `EarHT`, `dpoll`, and `EarDia`. Each has its own missing phenotypes, so each trait has its own observation
  set.
- Covariates `Q1` and `Q2`.

The Ames diversity panel was not available offline and was not run.

## Results

All times are medians of the measured runs on one host: Apple M2 Max (8 performance and 4 efficiency cores),
64 GB, macOS 27.2.1, Temurin 25.0.4.1+1. Every number has a row in [`results/`](../../spikes/glm-bench/results/).
[`results/tables.md`](../../spikes/glm-bench/results/tables.md) has the full tables.

### Size ladder

![Kernel time across dataset sizes](../images/glm-benchmark/size-ladder.png)

| Taxa x markers | TASSEL 5 GLM | TASSEL 6 reference | Optimized, 1 worker | Optimized, 12 workers | Speedup over TASSEL 5 (1 / 12 workers) |
|---|---|---|---|---|---|
| 300 x 10k | 1.11 s | 1.21 s | 0.267 s | 0.044 s | 4.2x / 25x |
| 1,000 x 100k | 35.0 s | 38.3 s | 7.14 s | 0.985 s | 4.9x / 36x |
| 1,000 x 1M | 357 s (1 run) | 384 s (1 run) | 70.9 s | 9.85 s | 5.0x / 36x |
| 3,000 x 1M | 1,040 s (1 run) | not run | 201 s (chunked) | 25.6 s (chunked) | 5.2x / 41x |
| 5,000 x 1M | 1,749 s (1 run) | not run | 335 s (chunked) | 41.1 s (chunked) | 5.2x / 43x |

3 traits, 3 covariates, 2% missing calls, genotype-class model.

- **Repeats.** Small and medium are medians of 5 runs; the 1M-marker optimized times are medians of 3. The
  reference at 1,000 x 1M is one cold run.
- **TASSEL 5 at 1M markers** is the analysis stage of one end-to-end run (see Files to reports). That stage and the
  kernel time the same plugin call. At 1,000 x 100k they agree: 35.5 s cold against a 35.0 s kernel median.
- **Scaling.** Time is linear in markers. It grows a little less than linearly in taxa: 3x and 5x the taxa cost the
  optimized kernel 2.8x and 4.7x, and TASSEL 5 2.9x and 4.9x. The speedup over TASSEL 5 therefore grows slightly
  with the panel.
- **When this was measured, TASSEL 6's readers could not open the 3,000 and 5,000 x 1M panels.**
  - `HapMap.read` stopped with "HapMap file is too large to hold in memory: 1000000 sites x 3000 taxa".
  - `InMemoryGenotypeTable` kept every genotype in one `ByteArray`, and the reader refused more than
    `Int.MAX_VALUE` (2,147,483,647) genotypes. `Vcf.read` had the same check.
  - TASSEL 5 reads both panels.
  - PR #224 has since lifted the cap: `InMemoryGenotypeTable` stores genotypes in segments of at most 256 MiB, so
    `HapMap.read` and `Vcf.read` are limited by the heap. The rows below that say a file cannot be read were not
    rerun.
- **How the kernel was timed at those sizes.** The spike's chunked reader
  ([`Chunked.kt`](../../spikes/glm-bench/src/main/kotlin/net/maizegenetics/tassel/association/bench/Chunked.kt))
  passes `HapMap.read` 65,536 sites at a time and serves the pieces as one `GenotypeTable`.
  - The GLM kernel reads genotypes only through `GenotypeTable.siteBlocks`, so it runs its usual path.
  - On 1,000 x 1M, which both readers hold, the chunked table took 71.4 s and 9.57 s against 70.9 s and 9.85 s
    (1 and 12 workers).

### What each optimization contributes

![Cumulative ablation](../images/glm-benchmark/ablation-ladder.png)

The ladder starts at the reference kernel and adds one optimization per step. Each step is a tuning setting or a
calling pattern that `tassel-core` already has (see the spike README); none changes the statistics.

| Step | 1,000 x 100k, 2% random missing | 1,000 x 20k, no missing calls | 1,000 x 20k, 5% missing in 16 patterns |
|---|---|---|---|
| TASSEL 5 GLM | 34.9 s | 7.04 s | 6.74 s |
| TASSEL 6 reference: QR of `[X0 \| M]` per trait and marker | 38.2 s | 7.43 s | 7.45 s |
| + FWL: base QR once, marker block residualized | 22.8 s (1.68x) | 2.64 s (2.81x) | 4.45 s (1.67x) |
| + base QR cached per missingness pattern | 23.0 s (0.99x) | 2.65 s (1.00x) | 2.59 s (1.72x) |
| + dropped rows in closed form | 13.8 s (1.67x) | 2.64 s (1.00x) | 2.68 s (0.96x) |
| + traits batched by observation set | 7.18 s (1.92x) | 1.17 s (2.26x) | 1.40 s (1.92x) |
| + 12 workers | 0.99 s (7.28x) | 0.16 s (7.15x) | 0.19 s (7.36x) |
| **Reference to 12 workers** | **38.8x** | **45.5x** | **39.3x** |

Each parenthesis is the speedup over the row above. The TASSEL 5 column for the structured panel comes from the
`structured` suite, the same data.

The steps do not add up, and their order matters:

- **The pattern cache only pays when patterns repeat.** With random missing calls every marker has its own
  pattern. The cache missed all 300,000 lookups and saved nothing. With 16 shared patterns it hit 59,952 of 60,000
  and gave 1.72x.
- **The closed form does the cache's job, for any pattern.** With no missing calls it has nothing to do (1.00x).
  On the structured panel it replaces the cache rather than adding to it (0.96x).
- **FWL is worth 2.8x when the dropped rows are cheap.** That is the factor with no missing calls (7.43 s to
  2.64 s) and, with the closed form, with 2% missing (38.2 s to 13.8 s, 2.77x). With 2% missing and a base QR
  rebuilt for every marker (no cache), it is 1.68x.
- **Batching is worth about 2x with three traits.** That is the ratio between `t6-fwl-closed` (one call per trait)
  and `t6-fast` (one call for all three).

Leave-one-out runs remove one optimization from the full single-worker kernel:

| Variant | 1,000 x 100k, 2% random | 1,000 x 20k, none missing | 1,000 x 20k, 5% in 16 patterns |
|---|---|---|---|
| Optimized, 1 worker | 7.18 s | 1.17 s | 1.40 s |
| without the closed form (cached pattern base instead) | 10.3 s | 1.17 s | **1.15 s** |
| without the pattern cache | 7.18 s | 1.17 s | 1.39 s |
| encoding alone (scan and load every marker, no fit) | 0.94 s | 0.18 s | 0.18 s |

Two findings:

- **The default can lose.** With few repeated patterns, the cached pattern base beats the closed form, which is
  the default: 1.15 s against 1.40 s, 18% faster. Recommendations proposes a way to pick between them.
- **Encoding is 13 to 15% of the single-worker time.** That is scanning and loading every marker, with no fit.

### QR vs the G2 sweep

The reference kernel (Householder QR, nothing reused) and TASSEL 5 GLM (G2 sweep, nothing reused) do the same work
per marker, so their ratio isolates the factorization.

| Covariates | TASSEL 5 GLM | TASSEL 6 reference | Reference / TASSEL 5 |
|---|---|---|---|
| 0 | 4.11 s | 3.57 s | 0.87 |
| 3 | 7.18 s | 7.74 s | 1.08 |
| 10 | 17.8 s | 22.6 s | 1.27 |
| 25 | 56.8 s | 77.1 s | 1.36 |

At 1,000 x 20k with 3 traits, the sweep is faster once there are covariates, and the gap grows with the
covariate count. Without covariates the reference takes 13% less time.

The arithmetic explains the direction but not the size:

- Both cost about `n p^2` per marker for `p` model columns.
- A Householder QR does about twice the arithmetic of forming `X'X`, which is where the sweep starts. The sweep
  itself then runs on a `p x p` matrix rather than an `n x p` one.
- The measured gap (up to 1.36x) is smaller than that 2x count.

The QR buys accuracy (see Numerical accuracy):

- On every panel the reference's F agrees with the 100-digit refit to 1e-7 or better.
- TASSEL 5's F is off by up to 6e-3 on ill-conditioned covariates and 8e-3 at a large trait mean.

The optimized kernel uses QR too. It is faster than the sweep because it factors much less, not because QR is
cheap.

### Genotype missingness

![Effect of genotype missingness](../images/glm-benchmark/genotype-missingness.png)

| Missing calls (random) | 0 | 1% | 2% | 5% | 10% | 20% |
|---|---|---|---|---|---|---|
| TASSEL 5 GLM | 7.04 s | 7.08 s | 7.22 s | 7.10 s | 6.90 s | 6.38 s |
| TASSEL 6 reference | 7.43 s | 7.85 s | 7.76 s | 7.55 s | 7.21 s | 6.54 s |
| FWL, pattern base rebuilt per marker | 2.64 s | 4.69 s | 4.63 s | 4.52 s | 4.35 s | 4.05 s |
| FWL, closed form | 2.64 s | 2.79 s | 2.76 s | 2.74 s | 2.70 s | 2.68 s |
| Optimized, 1 worker | 1.19 s | 1.45 s | 1.44 s | 1.42 s | 1.38 s | 1.33 s |
| Optimized, 12 workers | 0.17 s | 0.20 s | 0.20 s | 0.20 s | 0.19 s | 0.19 s |

1,000 x 20k, 3 traits, 3 covariates.

- **Most of the cost comes with the first missing call, not with how many.** At 1% random missing almost every
  marker has a dropped row, so every marker leaves the no-drop path:
  - The optimized kernel slows 22% (1.19 s to 1.45 s), then gets slightly faster as more rows drop.
  - The closed form costs 2 to 6% over the no-missing FWL time at every rate.
  - Rebuilding the base QR for each marker's pattern costs 1.5 to 1.8x.
- **TASSEL 5 and the reference get a little faster with more missing calls.** They factor fewer rows. Neither
  has a no-drop fast path to lose.
- **The fallback is rare.** At 20% missing, 12 of 20,000 marker-set fits fell back from the closed form to the
  pattern base.
- **Structured missingness** (2, 5, or 20% missing in 16 or 256 shared patterns) gives the same picture.
  - The cache hit 99.9% (16 patterns) or 98.7% (256 patterns) of lookups.
  - With the cache, the pattern base beat the closed form at every rate: 1.15 to 1.18 s against 1.39 to 1.43 s at
    2 and 5%, and 1.02 to 1.08 s against 1.27 to 1.32 s at 20%.
- **The cache is per worker.** With 12 workers and 256 patterns, each worker warms its own cache. The hit rate
  fell to 18 to 22%, and the pattern-base variant became slower than the default (0.21 to 0.26 s against 0.17 to
  0.19 s). With 16 patterns it stayed above 99%.

### Phenotype missingness and observation sets

| 1,000 x 20k, 3 traits | 5% shared | 5% distinct | 10% shared | 10% distinct |
|---|---|---|---|---|
| TASSEL 5 GLM | 6.75 s | 6.84 s | 6.57 s | 6.37 s |
| TASSEL 6 reference | 7.26 s | 7.37 s | 6.95 s | 6.91 s |
| FWL, closed form, one call per trait | 2.60 s | 2.67 s | 2.50 s | 2.49 s |
| Optimized, 1 worker | 1.36 s | 2.47 s | 1.30 s | 2.31 s |
| Optimized, 12 workers | 0.18 s | 0.31 s | 0.18 s | 0.30 s |

"Shared" means the same taxa are missing for every trait, which gives one observation set. "Distinct" means each
trait misses its own taxa, which gives three observation sets.

- Batching works per observation set. With distinct sets, the optimized kernel is close to one call per trait:
  2.47 s against 2.67 s.
- With a shared set it is 1.9x faster than one call per trait.
- TASSEL 5 and the reference fit each trait separately either way, so the difference does not touch them.

### Traits

![Effect of the number of traits](../images/glm-benchmark/traits.png)

| Traits (one shared set) | 1 | 3 | 10 | 25 | 50 |
|---|---|---|---|---|---|
| TASSEL 5 GLM | 2.33 s | 6.98 s | 23.4 s | 60.2 s | 117 s |
| TASSEL 6 reference | 2.54 s | 7.58 s | 25.7 s | 64.4 s | 128 s |
| FWL, closed form, one call per trait | 0.92 s | 2.74 s | 9.17 s | 22.9 s | 45.8 s |
| Optimized, 1 worker | 0.91 s | 1.42 s | 3.22 s | 7.06 s | 13.5 s |
| Optimized, 12 workers | 0.15 s | 0.20 s | 0.42 s | 0.87 s | 1.75 s |
| Speedup over TASSEL 5 (1 / 12 workers) | 2.6x / 16x | 4.9x / 35x | 7.3x / 56x | 8.5x / 69x | 8.7x / 67x |

1,000 x 20k, 3 covariates, 2% missing calls.

Every per-trait approach is linear in traits: about 2.3 s per trait for TASSEL 5 and 0.92 s for FWL. The batched
kernel is not:

- The first trait costs 0.91 s. Each further trait costs about 0.26 s.
- So about 72% of a single-trait fit is work that every trait on the same rows shares: scanning, encoding,
  residualizing, and factoring the marker block.
- At 50 traits, batching is 3.4x faster than one call per trait.

With distinct observation sets (5% phenotype missing per trait, independently), batching is worth 1.1x at 25
traits: 19.8 s against 22.0 s.

### Covariates and collinearity

![Effect of the number of covariates](../images/glm-benchmark/covariates.png)

| Covariates | 0 | 3 | 10 | 25 | 0 to 25 |
|---|---|---|---|---|---|
| TASSEL 5 GLM | 4.11 s | 7.18 s | 17.8 s | 56.8 s | 13.8x |
| TASSEL 6 reference | 3.57 s | 7.74 s | 22.6 s | 77.1 s | 21.6x |
| Optimized, 1 worker | 1.20 s | 1.43 s | 1.96 s | 3.28 s | 2.7x |
| Optimized, 12 workers | 0.18 s | 0.20 s | 0.25 s | 0.41 s | 2.3x |

1,000 x 20k, 3 traits.

- The methods that refactor everything per marker slow down 14 to 22x from 0 to 25 covariates. In theory their
  per-marker cost grows with the square of the model width.
- The optimized kernel slows down 2.7x. It factors the covariates once per observation set. Per marker it only
  residualizes the marker block against them, which in theory is linear in their number.
- At 25 covariates it is 17x faster than TASSEL 5 on one worker and 139x on 12.

Collinearity costs no time. The medians moved by under 2.5% with 10 covariates correlated with `Q1` at 0.9, 0.99,
and 0.9999:

- TASSEL 5: 17.06 to 17.07 s.
- Reference: 21.6 to 22.2 s.
- Optimized: 1.95 to 1.96 s.

### Workers

![Worker scaling](../images/glm-benchmark/workers.png)

| Workers | 1 | 2 | 4 | 8 | 12 |
|---|---|---|---|---|---|
| Optimized, 1,000 x 100k | 7.14 s | 3.68 s (1.94x) | 1.94 s (3.67x) | 1.06 s (6.74x) | 0.95 s (7.49x) |
| Optimized, 1,000 x 1M | 71.4 s | 36.5 s (1.96x) | 19.4 s (3.69x) | 10.4 s (6.84x) | 9.87 s (7.23x) |
| Optimized, additive, 1,000 x 100k complete | 5.07 s | 2.61 s (1.95x) | 1.38 s (3.67x) | 0.75 s (6.75x) | 0.77 s (6.62x) |
| Fast Association, 1,000 x 100k complete (testers) | 1.56 s | 0.84 s (1.86x) | 0.39 s (4.02x) | 0.31 s (4.96x) | 0.32 s (4.95x, 11 testers) |

- **Up to 8 workers, efficiency is 0.84 to 0.98.** The host has 8 performance cores.
- **Past 8, workers land on the efficiency cores.** Going from 8 to 12 changed the time by -2% to +11%.
- **The 1M-marker run scales the same as the 100k run.**
- **Fast Association stops at about 5x.** Its single reader and writer threads may be the limit; that was not
  profiled. It also used 1.6 cores with one tester.
- **The worker count does not change results.** In every accuracy panel, the 12-worker records and effects are
  byte-identical to the 1-worker ones.

### Fast Association vs TASSEL 6 additive

Both fit the same 1-df test when no call is missing.

| Complete genotypes | 1,000 x 20k | 1,000 x 100k | 1,000 x 1M |
|---|---|---|---|
| Fast Association, 1 tester | 0.31 s | 1.59 s | 16.8 s |
| Fast Association, 11 testers | 0.065 s | 0.31 s | 3.21 s |
| TASSEL 6 optimized, additive, 1 worker | 0.99 s | 4.94 s | 49.3 s |
| TASSEL 6 optimized, additive, 12 workers | 0.15 s | 0.73 s | 7.15 s |
| TASSEL 6 reference, additive | 4.52 s | 22.7 s | not run |
| TASSEL 5 GLM, genotype classes (for scale) | 7.09 s | 36.3 s | |

Fast Association is the one place where TASSEL 5 beats the optimized kernel:

- 2.9 to 3.2x faster with one tester against one worker. The one tester used 1.6 cores, counting its reader and
  writer threads.
- 2.2 to 2.4x faster with every core.
- Both agree with the 100-digit refit in F: Fast Association to 9.0e-12, TASSEL 6 to 2.5e-10. Fast Association's
  p-values are less accurate: `log10 p` is off by up to 3.7e-6 relative.

These runs do not show where the gap comes from. Both kernels do a residualization and a few dot products per
marker and trait. TASSEL 6 also computes an effect, a standard error, and a full record for each. Profiling the
additive path is one of the Recommendations below.

With 2% of calls missing the two compute different things, so these times are not a comparison:

- Fast Association mean-imputes: 1.61 s, or 0.30 s with 11 testers.
- TASSEL 6 drops the rows for that marker: 7.19 s, or 0.99 s with 12 workers.

### Output tables

The kernel rows above pass TASSEL 6's records to a counting sink, while TASSEL 5's kernel time includes building its
two result tables. The `sink` suite times TASSEL 6 both ways: `glm` into the counting sink, and `glmTable`, which
collects the records into an `AssociationTable` as the operation does.

| Dataset | Kernel | Counting sink | `glmTable` | Change |
|---|---|---|---|---|
| 1,000 x 20k | TASSEL 6 reference | 7.76 s | 7.61 s | -2% |
| 1,000 x 20k | Optimized, 1 worker | 1.44 s | 1.49 s | +4% |
| 1,000 x 20k | Optimized, 12 workers | 0.197 s | 0.249 s | +27% |
| 1,000 x 100k | Optimized, 1 worker | 7.16 s | 7.48 s | +5% |
| 1,000 x 100k | Optimized, 12 workers | 0.993 s | 1.29 s | +30% |

TASSEL 5 GLM took 7.21 s on 1,000 x 20k in the same suite.

- **One worker: the table costs 4 to 5%.** The single-worker speedups in this report overstate TASSEL 6 by that
  much. On 1,000 x 20k the speedup over TASSEL 5 is 4.8x with the table and 5.0x without.
- **Twelve workers: it costs 27 to 30%.** CPU use falls from 8.8 to 7.1 cores on 1,000 x 20k and from 8.3 to 6.8 on
  1,000 x 100k. The collector takes the chunks one at a time, which may be the serial step; that was not profiled.
  On 1,000 x 20k the speedup over TASSEL 5 is 29x with the table and 37x without.
- **The reference kernel was 2% faster with the table.** The run-to-run ranges do not overlap. The cause is not
  known.
- **Allocation** rises by about 3%.

### Files to reports

![Stage times, files to reports](../images/glm-benchmark/stages.png)

In-process time from reading the files to writing both reports, median:

| Taxa x markers | TASSEL 5 GLM | TASSEL 6, 1 worker | TASSEL 6, 12 workers | Speedup (1 / 12 workers) |
|---|---|---|---|---|
| 300 x 10k | 1.63 s | 0.972 s | 0.899 s | 1.7x / 1.8x |
| 1,000 x 100k | 37.3 s | 10.1 s | 4.26 s | 3.7x / 8.8x |
| 1,000 x 1M | 372 s | 92.7 s | 31.2 s | 4.0x / 11.9x |
| 3,000 x 1M | 1,062 s | cannot read the file | cannot read the file | |
| 5,000 x 1M | 1,776 s | cannot read the file | cannot read the file | |

Runs: 5 at 300 x 10k, 3 at 1,000 x 100k, 1 at 1M markers. "Cannot read the file" is TASSEL 6 before PR #224 (see
Size ladder).

- **Reading is a tie.** TASSEL 6 reads the genotypes as fast as TASSEL 5: 2.76 s against 2.72 s at 1,000 x 1M.
- **Writing is the one stage where TASSEL 6 is slower.**
  - Both tools write the same reports (see below), and TASSEL 6 takes 1.4 to 1.5x as long: 15.9 s against 11.5 s at
    1,000 x 1M, 1.97 s against 1.29 s at 1,000 x 100k.
  - With 12 workers, writing is half of TASSEL 6's time at 1,000 x 1M (15.9 of 31.2 s). It takes longer than the fit
    (12.3 s).
- **The fit inside the pipeline matches the kernel runs plus the table:** 73.8 s and 12.3 s at 1,000 x 1M, against
  kernel times of 70.9 s and 9.85 s with the counting sink.
- **TASSEL 5 spent 3.2 s in GC** during the fit at 1,000 x 1M. TASSEL 6 spent 0.27 s.

**Process time.** `/usr/bin/time` gives each whole process:

| Taxa x markers | TASSEL 5 command line | TASSEL 5 harness | TASSEL 6, 1 worker | TASSEL 6, 12 workers |
|---|---|---|---|---|
| 300 x 10k | 6.91 s | 6.93 s | 1.04 s | 0.96 s |
| 1,000 x 100k | 43.3 s | 42.6 s | 10.2 s | 4.36 s |
| 1,000 x 1M | 374 s | 378 s | 92.9 s | 31.3 s |

- **The harness stands in for the command line.** `TasselPipeline` and the harness write byte-identical reports,
  and their process times differ by 2% at most.
- **Every TASSEL 5 process on this host spends 5.0 s looking up its own hostname.**
  - TASSEL 5 configures log4j at startup, and log4j calls `InetAddress.getLocalHost()`. On this Mac that lookup
    of the machine's `.local` name waits 5 s before it answers.
  - The JVM's class-loading log shows the 5-second stall at that call. A five-line Java program on the same JDK
    takes 5.01 s for the same call, and 0.000 s for a second call.
  - This is the host's name resolution, not TASSEL 5's work. It would vanish on a machine whose name resolves at
    once, and the in-process times above exclude it.
  - It explains why the small panel takes 6.9 s with TASSEL 5 and 1.0 s with TASSEL 6.
- **TASSEL 6's process time is within 0.15 s of its in-process time.**

**The reports agree.** The TASSEL 6 effects report is byte-identical to TASSEL 5's at 300 x 10k, 1,000 x 100k, and
1,000 x 1M. The statistics reports differ in 4 of 30,000 lines, 59 of 300,000, and 519 of 3,000,000:

- Each difference is either one unit in the last printed digit or an F statistic below 1e-7 (`add_F` or `dom_F` of
  a marker with almost no effect).
- Near zero, TASSEL 5's sweep loses precision. It printed `dom_F = -6.3924E-13` for one marker, and an F cannot be
  negative.

### Memory

![Peak RSS, files to reports](../images/glm-benchmark/memory.png)

| Taxa x markers (heap) | TASSEL 5 command line | TASSEL 5 harness | TASSEL 6, 1 worker | TASSEL 6, 12 workers |
|---|---|---|---|---|
| 300 x 10k (4 GiB) | 0.96 GiB | 1.05 GiB | 0.61 GiB | 0.62 GiB |
| 1,000 x 100k (8 GiB) | 5.36 GiB | 5.47 GiB | 5.42 GiB | 5.42 GiB |
| 1,000 x 1M (16 GiB) | 14.3 GiB | 13.7 GiB | 13.5 GiB | 13.5 GiB |
| 3,000 x 1M (40 GiB) | not run | 31.3 GiB | cannot read the file | cannot read the file |
| 5,000 x 1M (48 GiB) | not run | 38.4 GiB | cannot read the file | cannot read the file |

"Cannot read the file" is TASSEL 6 before PR #224 (see Size ladder).

- **Peak RSS follows the heap, not the data.** Every JVM gets `-Xms = -Xmx`, and G1 fills most of that heap with
  young garbage before it collects. At 1,000 x 1M both tools peak at 13.5 to 14.3 GiB of a 16 GiB heap. Only the
  smallest panel stays well under its heap.
- **Allocation, the churn the collector has to clear, favours TASSEL 6.** At 1,000 x 100k, TASSEL 5's kernel
  allocates 35.1 GiB, the optimized kernel 16.7 GiB, and the reference 112 GiB.

**The smallest heap that completes.** The `minheap` suite reruns files to reports with `-Xms = -Xmx` set lower
and lower, bisecting to within 10% between a heap that ran out of memory and one that completed:

| Taxa x markers | TASSEL 5 GLM | TASSEL 6, 1 worker | TASSEL 6, 12 workers |
|---|---|---|---|
| 300 x 10k | 40 to 42 MB | 40 to 42 MB | 40 to 42 MB |
| 1,000 x 100k | 394 to 424 MB | 338 to 364 MB | 364 to 394 MB |

- **The two tools need about the same memory.** At 1,000 x 100k TASSEL 6 completes with roughly 15% less heap on one
  worker and 7% less on twelve. Twelve workers need about 8% more heap than one.
- **The edge is not sharp.** In an earlier, interrupted run of the suite, TASSEL 5 completed at 394 MB; here it ran
  out of memory at 394 MB. Read each range as approximate.
- **Both need several times the genotype bytes.** The 1,000 x 100k genotypes are 100 MB at one byte per call, and
  both tools need about four times that heap to read, fit, and write.

### Column norms in the Householder QR

PR #220 stopped `HouseholderQr.of(pivot = false)` from computing column norms that only the pivoting path reads.
The `qrnorms` suite builds the commit before (a812743) and the commit itself (d110258) in temporary worktrees and
times both. At those commits `glm` is still the reference kernel.

| Benchmark | Norms computed | Norms skipped | Change |
|---|---|---|---|
| QR alone, 300 x 6 | 12.5 µs | 8.72 µs | -30% |
| QR alone, 1,000 x 6 | 41.4 µs | 29.3 µs | -29% |
| QR alone, 1,000 x 15 | 187 µs | 156 µs | -17% |
| QR alone, 1,000 x 30 | 652 µs | 585 µs | -10% |
| QR alone, 5,000 x 6 | 203 µs | 144 µs | -29% |
| Reference GLM, 300 x 10k | 1.63 s | 1.43 s | -12% |
| Reference GLM, 1,000 x 20k | 10.4 s | 9.06 s | -13% |

- The saving is largest for narrow matrices, where the norm pass is a larger share of the work.
- These runs are inside the Gradle test JVM at those commits. Compare them with each other, not with the
  `kernel.tsv` times.

### Numerical accuracy

![Accuracy against the 100-digit refit](../images/glm-benchmark/accuracy.png)

Largest relative error of F against the 100-digit refit, over every tested (trait, marker):

| Panel | Fits | TASSEL 5 GLM | TASSEL 6 reference | TASSEL 6 optimized | R `lm()` |
|---|---|---|---|---|---|
| Baseline | 5,967 | 2.2e-10 | 1.0e-11 | 1.3e-13 | 5.0e-13 |
| No missing calls | 5,967 | 1.1e-10 | 3.3e-12 | 3.3e-12 | 6.1e-13 |
| Structured missing | 5,961 | 2.3e-10 | 3.9e-12 | 1.7e-13 | 1.8e-12 |
| Exactly aliased covariates | 5,967 | 2.2e-10 | 1.0e-11 | 1.3e-13 | 5.0e-13 |
| Collinear, rho 0.999999 | 5,967 | 8.7e-7 | 1.1e-10 | 2.4e-11 | 2.2e-11 |
| Ill-conditioned, rho 1 - 1e-10 | 5,967 | **6.0e-3** | 1.2e-8 | 1.2e-8 | 2.3e-9 |
| Mean 1e5, noise 0.05 | 5,967 | **8.4e-3** | 7.1e-8 | 3.6e-8 | 2.0e-8 |
| p down to 1e-780 | 19,890 | 8.6e-6 | 2.3e-11 | 7.1e-13 | 3.6e-12 |
| TASSEL tutorial | 8,839 | 9.8e-8 | 1.8e-11 | 2.4e-12 | 3.5e-12 |

- **Degrees of freedom and observation counts agree everywhere.** No implementation differs from the refit on any
  panel.
- **TASSEL 6 is at R's level.** The optimized kernel is within a factor of 6 of `lm()` on every panel and better
  than it on five. The reference is within a factor of 20.
- **TASSEL 5's errors are systematic.** On the mean-1e5 panel the median error of F is 6.1e-3, so almost every
  fit is off by about half a percent. This matches traits measured in large units with small variation.
  - TASSEL 5's effects are off by up to 4.5e-3 relative on the ill-conditioned panel, and 1e-6 at the large mean.
  - Anyone comparing TASSEL 5 and TASSEL 6 output on such data should expect differences of that size, and they
    are TASSEL 5's error.
- **TASSEL 5 underflows small p-values.** It reported `p = 0` for all 10 fits whose true p is below 1e-300; their
  true `log10 p` runs from -616 to -780. The panel has no fit between 1e-300 and 1e-616, so the exact threshold
  was not found. The optimized TASSEL 6 kernel reports `log10 p` to within 7e-13 relative, down to -780.
- **Exactly aliased covariates are handled exactly.** Every implementation drops `E90 = E3` and `E91 = 2 E3`:
  - TASSEL 6's records are byte-identical to the baseline panel's.
  - TASSEL 5's differ in the last one or two digits.
- **The optimized kernel is never less accurate than the reference.** It is better on seven panels and equal on
  two. One plausible reason, not tested: it factors residualized marker columns, which are better conditioned than
  the raw design.
- **Fast Association** was compared with TASSEL 6 additive on the panel with no missing calls (5,967 fits):
  - F: Fast Association 9.0e-12, TASSEL 6 optimized 2.5e-10. The TASSEL 6 maximum is at a marker with
    F = 2.4e-9, where the marker sum of squares is almost zero. Its median is 1.2e-14.
  - `log10 p`: Fast Association 3.7e-6.
  - Standard error of the additive effect: TASSEL 6 within 1.7e-15.

### The tutorial panel

| 281 x 3,093, 3 traits, 2 covariates | Time | vs TASSEL 5 |
|---|---|---|
| TASSEL 5 GLM | 0.239 s | |
| TASSEL 6 reference | 0.232 s | 1.03x |
| FWL, pattern base, no cache | 0.149 s | 1.6x |
| + pattern cache | 0.141 s | 1.7x |
| FWL, closed form | 0.102 s | 2.3x |
| Optimized, 1 worker | 0.094 s | 2.5x |
| Optimized, 12 workers | 0.015 s | 15.5x |

Median of 10 runs each.

- The real panel's three traits have different missing phenotypes, so batching adds little (9%).
- The pattern cache hit 17% of lookups.
- 8,839 fits were tested; 440 were skipped as monomorphic in a trait's observation set. The counts are the same
  in both tools.

## Answers to the research questions

1. **Is a Householder QR slower than the G2 sweep?** Per fit, yes, once there are covariates. TASSEL 6's
   reference QR takes 1.08x TASSEL 5's time at 3 covariates and 1.36x at 25; with none it takes 0.87x. On the four
   stress panels it is four to six orders of magnitude more accurate. The optimized kernel keeps the QR and wins by
   factoring far less.
2. **What does FWL gain?** 2.8x over the reference when dropped rows are cheap: with no missing calls, or with the
   closed form at 2% missing. It is 1.7x when every marker's pattern needs its own base QR. The gain grows with
   the covariates. The reference-to-optimized ratio, which also includes batching, runs from 3.0x with no
   covariates to 23.5x with 25.
3. **What does genotype missingness cost?** Mostly the first missing call:
   - The optimized kernel is 22% slower at 1% random missing than at 0%. It is no slower at 20%.
   - When missing calls fall in a few shared patterns, the cached pattern base is 18% faster than the default
     closed form.
4. **How much work is shared across traits?** About 72% of a single-trait fit, when the traits share an
   observation set. Fifty such traits cost 3.4x less per trait than separate runs. When each trait has its own
   missing phenotypes, batching gives 1.1x.
5. **How does it scale with cores?** 6.7 to 6.8x on 8 workers (efficiency 0.84 to 0.86), and 6.6 to 7.5x on 12 on
   this 8 + 4 core chip. Fast Association stops at about 5x. TASSEL 6 results are byte-identical for any worker
   count.
6. **Is it numerically stable?** Yes:
   - TASSEL 6's optimized kernel is within a factor of 6 of R `lm()` on every panel.
   - It agrees with a 100-digit refit to 1e-7 or better.
   - TASSEL 5's F is off by up to 8.4e-3 at a large trait mean and 6e-3 with nearly aliased covariates.
   - TASSEL 5 returned `p = 0` for every fit whose true p is below 1e-300.
7. **When does TASSEL 5 outperform TASSEL 6?**
   - **Fast Association against TASSEL 6's additive test, on complete genotypes.** 2.9 to 3.2x faster on one
     thread, 2.2 to 2.4x on every core. This is the one measured case where TASSEL 5 beats TASSEL 6's default
     kernel.
   - **TASSEL 5 GLM against the TASSEL 6 reference kernel with covariates.** 1.08 to 1.36x faster. The reference
     is a test oracle, not what users run.
   - **TASSEL 5 GLM against the optimized kernel: never.** The smallest single-worker margin was the tutorial
     panel, 2.5x.
   - **Capacity, when this was measured.** TASSEL 5 opened the 3,000 and 5,000 x 1M panels. TASSEL 6's readers
     refused any file with more than 2,147,483,647 genotypes (see Size ladder). PR #224 has since removed that
     limit.

8. **What does a user wait for, files to reports?** At 1,000 x 1M, 372 s with TASSEL 5, 92.7 s with TASSEL 6 on
   one worker (4.0x), and 31.2 s on twelve (11.9x). Reading takes the same time in both. On twelve workers half of
   TASSEL 6's time is writing the reports.
9. **How much memory does each need?** About the same. The smallest heap that completes is 40 to 42 MB for both at
   300 x 10k. At 1,000 x 100k it is 394 to 424 MB for TASSEL 5 and 338 to 394 MB for TASSEL 6. Peak RSS follows the
   heap each JVM is given, so it does not separate them.

## What was not measured

- **TASSEL 6 end to end at 3,000 and 5,000 taxa x 1M markers.** Its readers could not open them when this ran (see
  Size ladder). PR #224 has since fixed that, but the runs were not repeated. Its kernel times at those sizes come
  from the spike's chunked reader.
- **One host.** An Apple M2 Max under macOS. No x86, no Linux, no server-class memory system. The scaling past 8
  workers reflects this chip's 4 efficiency cores.
- **No TASSEL 6 reference at 3,000 or 5,000 taxa x 1M markers.** It would take an estimated 20 to 35 minutes a
  run, by the taxa and marker sweeps.
- **TASSEL 5 GLM at 1M markers ran once per tier.** It ran as the analysis stage of one end-to-end run, cold.
- **No Ames panel.**
- **No other GLM options.** Only the genotype-class model, plus the additive model for the Fast Association
  comparison. Permutations were off, and `minClassSize`, `biallelicOnly`, and output filtering stayed at the
  harness settings.
- **The smallest workable heap at 1M markers.** The `minheap` suite bisects only the 300 x 10k and 1,000 x 100k
  panels. At 1,000 x 1M each TASSEL 5 attempt takes over six minutes, so a bisection of both tools would take about an
  hour. The heap peaks in `kernel.tsv` are pool occupancy under a fixed `-Xms = -Xmx`, not what each tool needs.
- **No TASSEL 6 command line.** The CLI has no `glm` command yet (tassel-6#200), so TASSEL 6's end-to-end
  pipeline is the harness.
- **No BLAS and no GPU**, by design.

## Recommendations

From the measurements, in order of the gain they point to:

1. **Lift the 2^31 genotype cap. Done in PR #224.** `InMemoryGenotypeTable` kept every genotype in one
   `ByteArray`, and `HapMap.read` and `Vcf.read` refused anything larger. That is 2,147 taxa at 1M sites, or 5,000
   taxa at 429k sites. The `GenotypeTable` interface does not need the cap:
   - The GLM reads genotypes through `siteBlocks`.
   - The spike's chunked table ran the kernel at 5,000 x 1M (see Size ladder).
   - A segmented store inside `InMemoryGenotypeTable` would leave the frozen contract alone. PR #224 is that store:
     segments of whole sites, at most 256 MiB each, with `GenotypeTable` unchanged.
2. **Profile and speed up the report writers.** `writeGlmStatistics` and `writeGlmEffects` take 1.4 to 1.5x
   TASSEL 5's time for the same bytes. With 12 workers they take longer than the fit: 15.9 s against 12.3 s at
   1,000 x 1M. Halving the write would cut that run from 31 s to about 23 s. They were not profiled; number
   formatting is one place to look.
3. **Keep result collection off the workers' path.** `glmTable` adds 4 to 5% on one worker and 27 to 30% on 12,
   where CPU use drops by 1.5 to 1.8 cores. Whether the collector's one-chunk-at-a-time step is the cause was not
   profiled.
4. **Profile the 1-df additive path against Fast Association.** It is 2.2 to 3.2x slower on the same test. Fast
   Association projects the traits once and correlates each marker with all of them. Two candidates to time:
   - TASSEL 6's per-marker fixed costs: encoding is 13 to 15% of single-worker time.
   - The per-trait effect, standard error, and record.
5. **Choose the dropped-row method per observation set.** Start with the closed form and switch a set to the
   cached pattern base when its patterns repeat. The live cache hit rate can decide. The measured gain on
   structured missingness is 18%.
6. **Share the pattern cache across workers, or keep a pattern's markers on one worker.** At 12 workers and 256
   patterns the per-worker caches hit 18 to 22% of lookups, against 98.7% for one worker.
7. **Share marker scanning across observation sets.** With distinct sets each set is a separate pass over the
   markers, and batching gives 1.1x. The scan and encode could be done once for all sets. A larger change would
   treat a trait's missing phenotypes as dropped rows, so that all traits batch together. Neither was measured.
8. **Use a tolerance or the high-precision refit in parity tests on hard data.** Differences of 1e-3 relative
   between TASSEL 5 and TASSEL 6 on ill-conditioned covariates or large trait means are TASSEL 5's error.

## Reproduce

See [`spikes/glm-bench/README.md`](../../spikes/glm-bench/README.md). In short:

```bash
scripts/bench/glm/run-glm-benchmarks.sh setup generate accuracy tutorial
scripts/bench/glm/run-glm-benchmarks.sh ablation genomissing structured phenomissing collinearity covariates traits
scripts/bench/glm/run-glm-benchmarks.sh workers fastassoc scaling qrnorms size e2e sink minheap
Rscript spikes/glm-bench/R/plots.R spikes/glm-bench/results docs/images/glm-benchmark
```

The datasets take about 22 GB under `build/glm-bench/` and are not committed; the seed regenerates them byte for
byte. The performance suites took about six hours on the reference host.
