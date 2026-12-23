# GLM benchmark spike (TASSEL 5 vs TASSEL 6)

Performance, memory, scaling, and numerical accuracy of GLM association in TASSEL 5.2.98 and TASSEL 6. It is not
part of the shipped program. Nothing here changes `tassel-core`, `tassel-cli`, or `tassel-app`. The report is
[docs/poc/glm-benchmark.md](../../docs/poc/glm-benchmark.md).

## What is here

| Path | What it is |
|---|---|
| `src/main/kotlin/.../bench/Generate.kt` | Deterministic synthetic datasets: a one-letter HapMap, a `<Phenotype>` file, and `dataset.tsv` (settings and causal markers). |
| `src/main/kotlin/.../bench/T6Bench.kt` | TASSEL 6 kernel timings (`t6-kernel`), files-to-reports runs (`t6-e2e`), and the optimization variants. |
| `src/main/kotlin/.../bench/Accuracy.kt` | Full-precision TASSEL 6 dumps (`t6-dump`) and the independent 100-digit refit (`hp-refit`). |
| `src/main/kotlin/.../bench/Chunked.kt` | Reads a HapMap past TASSEL 6's reader cap before PR #224 (`Int.MAX_VALUE` genotypes), 65,536 sites at a time with `HapMap.read`, for the 3,000 and 5,000 x 1M kernel runs. |
| `src/main/kotlin/.../bench/FastScaling.kt` | `fast-scaling` (#282): the shipped FastAssociation scan against copies that change one thing at a time (tiles, cached columns, unrolling, run length). Driven by `scripts/bench/fast-scaling.sh`; results in [docs/poc/benchmarks.md](../../docs/poc/benchmarks.md#fastassociation-across-traits-and-workers-282). |
| `src/main/kotlin/.../bench/Metrics.kt` | Wall time, process CPU time, GC time and count, allocated bytes, and peak heap, from the platform MX beans. |
| `tassel5/Tassel5Bench.java` | The TASSEL 5 side: `kernel`, `e2e`, and `dump` modes against `sTASSEL.jar`. It is compiled by the driver script, not by Gradle. |
| `qr-ablation/QrNormsAblationTest.kt` | The column-norm ablation. The driver copies it into two temporary worktrees. |
| `R/accuracy.R` | Compares every implementation and R `lm()` against the high-precision refit. |
| `R/plots.R` | Figures (`docs/images/glm-benchmark/`) and Markdown tables (`results/tables.md`). |
| `R/tutorial-dataset.R` | Converts the TASSEL tutorial panel (`testdata/tutorial`) to the benchmark's layout. |
| `results/` | Raw results: `kernel.tsv`, `e2e.tsv`, `e2e-rss.tsv`, `minheap.tsv`, `qr-norms.tsv`, `accuracy-*.tsv`, `environment.tsv`. The per-record `accuracy-records.tsv.gz` and `accuracy-lm.tsv.gz` (about 38 MB) are not committed; the `accuracy` suite writes them. |

The module is compiled only with `-Ptassel.spikes=true`, the same arrangement `spikes/gpu-gram` uses. The kernels are
`internal` to `tassel-core`, so the module reads them as a friend module (`friendPaths` in `build.gradle.kts`), the
way a module's own tests do. That is a spike-only arrangement.

## Reproduce

Requirements:

- macOS or Linux with `/usr/bin/time`.
- The Gradle toolchain JDK 25 (`./gradlew` provisions it).
- R with `data.table`, `ggplot2`, and `scales`.
- About 22 GB of disk for the datasets.
- 64 GB of RAM for the 5,000 x 1,000,000 tier. The script gives that tier a 48 GB heap.

The TASSEL 5.2.98 standalone release is downloaded and checksummed, the same pin as `scripts/generate-goldens.sh`.

```bash
scripts/bench/glm/run-glm-benchmarks.sh setup generate
scripts/bench/glm/run-glm-benchmarks.sh accuracy tutorial
scripts/bench/glm/run-glm-benchmarks.sh ablation genomissing structured phenomissing collinearity covariates traits
scripts/bench/glm/run-glm-benchmarks.sh workers fastassoc scaling qrnorms size e2e sink minheap
Rscript spikes/glm-bench/R/plots.R spikes/glm-bench/results docs/images/glm-benchmark
```

`scripts/bench/glm/run-glm-benchmarks.sh all` runs every suite in that order.

- The `minheap` suite finds, by bisection, the smallest heap with which each files-to-reports run completes on the
  300 x 10k and 1,000 x 100k panels. Peak RSS cannot show that, because it follows the heap each JVM is given.
- The `tutorial` suite converts `testdata/tutorial` with `R/tutorial-dataset.R`, then times it and adds it to the
  accuracy tables.
- On the reference host (Apple M2 Max, 12 cores, 64 GB) the performance suites took about six hours. Most of that is
  the TASSEL 5 runs at 1,000,000 markers.

Settings:

- `GLM_BENCH_RUNS` sets the measured runs per configuration (default 5).
- `GLM_BENCH_RESULTS` sends the TSVs elsewhere.
- `GLM_BENCH_JAVA_HOME` picks the JDK.

Results are appended, so delete `results/*.tsv` (except `environment.tsv`) before a clean rerun.

Single measurements:

```bash
CP=$(cat spikes/glm-bench/build/glm-bench/classpath.txt)
java -Xms8g -Xmx8g -cp "$CP" net.maizegenetics.tassel.association.bench.MainKt \
  t6-kernel --data build/glm-bench/data/base --variants t6-ref,t6-fast,t6-fast@12 --out /tmp/k.tsv
java -Xms8g -Xmx8g -cp build/goldens/tassel-5-standalone-v5.2.98/sTASSEL.jar:build/glm-bench/t5classes \
  Tassel5Bench --mode kernel --data build/glm-bench/data/base --variants t5-glm,t5-fast@1 --out /tmp/k.tsv
```

## Variants

| Id | What runs |
|---|---|
| `t5-glm` | `FixedEffectLMPlugin.processData` with defaults (`DiscreteSitesFELM`, G2 sweep), in-memory reports. |
| `t5-fast@N` | `FastMultithreadedAssociationPlugin`, `maxp 1.0`. Runs N site testers (`maxThreads N + 1`), plus its reader and writer threads. |
| `t6-ref` | `glmReference`: one Householder QR of the whole design per trait and marker. |
| `t6-fwl` | `glm` with `DroppedRows.PatternBase` and no pattern cache, one call per trait. This is FWL with base-QR reuse only. |
| `t6-fwl-cache` | As `t6-fwl`, with the missingness-pattern cache. |
| `t6-fwl-closed` | As `t6-fwl`, with closed-form dropped rows (the default `DroppedRows.Indicators`). |
| `t6-fast[@N]` | `glm` defaults: all of the above, plus traits batched by observation set, on N workers. |
| `t6-fast-pattern`, `t6-fast-nocache` | Leave-one-out from `t6-fast`: no closed form, or no cache. |
| `t6-encode` | Scan and encode every marker for every observation set, with no fit. |
| `t6-table`, `t6-table-ref` | `glmTable` (results collected into an `AssociationTable`, as the operation does) with the fast or reference kernel. The `sink` suite times them next to the counting-sink variants. |

`t6-kernel --reader chunked` reads the genotypes with `Chunked.kt`. The `size-chunked` rows of `kernel.tsv` use it:

- The 3,000 and 5,000 x 1M panels, which `HapMap.read` refused when the spike ran.
- The 1,000 x 1M panel, to show what the chunking costs.

PR #224 has since lifted the reader cap (`InMemoryGenotypeTable` stores genotypes in segments), so `HapMap.read` now
opens those panels given the heap. The driver still runs them as recorded: chunked for the kernel, and TASSEL 5 only
end to end.

Every variant uses tuning knobs that `tassel-core` already exposes (`GlmFastTuning`, `workers`), or a calling pattern
(one call per trait). The one optimization with no knob is the column-norm pass that PR #220 removed. The `qrnorms`
suite measures it by building the two commits around that change in temporary worktrees.
