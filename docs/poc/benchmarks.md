# TASSEL 6 PoC benchmarks

How the TASSEL 6 proof of concept performs against TASSEL 5 on the same inputs and the same
analyses. Reproduce every JVM number in this document with:

```bash
scripts/bench/run-benchmarks.sh --runs 3
```

The script downloads the pinned TASSEL 5 standalone release, builds the TASSEL 6 CLI, generates the
synthetic inputs with `tassel dev simulate`, and prints the table below. See
[`scripts/bench/run-benchmarks.sh`](../../scripts/bench/run-benchmarks.sh) for the exact pipelines
and subcommands each row runs.

## What was measured

| | |
|---|---|
| Host | Apple M2 Max, 12 cores, 64 GiB, macOS 27.0.1 (26A434) |
| JDK | Eclipse Temurin 25.0.4.1+1, `-Xmx8g` for both tools |
| TASSEL 5 | v5.2.98 standalone, `-maxThreads 4` |
| TASSEL 6 | 6.0.0-dev at commit `68e0325` |
| Runs | Median of 3, after one warm-up run that is discarded |

Both tools get the same heap so neither wins on memory configuration alone. TASSEL 5 is pinned to
four threads for the same reason `scripts/generate-goldens.sh` pins it: it fixes Centered IBS at
1,000-site blocks, so results do not depend on the host's core count. The pipeline table below was
measured when TASSEL 6 was single threaded. The kinship kernel section later in this document is
the blocked product, which uses every core the JVM dispatcher has.

Datasets are the tutorial HapMap (281 taxa x 3,093 sites) and a synthetic 1,000 taxa x 100,000
sites HapMap from `tassel dev simulate --seed 0`. The 1,000 x 1,000,000 set the roadmap also asks
for is behind `--million`; it was not run for this document because TASSEL 5's PCA already needs
7.7 GiB at 100,000 sites and does not fit the 8 GiB budget ten times over.

## Results

Ratio above 1 means TASSEL 6 is faster. Peak is the peak resident set of the whole process.

| Dataset | Analysis | TASSEL 5 time | TASSEL 6 time | Ratio | TASSEL 5 peak | TASSEL 6 peak |
|---------|----------|--------------:|--------------:|------:|--------------:|--------------:|
| none | startup only | 5.34 s | 0.18 s | 29.67x | 105 MiB | 83 MiB |
| tutorial | load | 5.48 s | 0.25 s | 21.92x | 150 MiB | 105 MiB |
| tutorial | summary | 5.54 s | 0.30 s | 18.47x | 159 MiB | 130 MiB |
| tutorial | filter-sites | 5.52 s | 0.26 s | 21.23x | 154 MiB | 109 MiB |
| tutorial | filter-taxa | 5.53 s | 0.29 s | 19.07x | 153 MiB | 109 MiB |
| tutorial | kinship | 5.50 s | 0.33 s | 16.67x | 156 MiB | 125 MiB |
| tutorial | pca | 6.19 s | 0.52 s | 11.90x | 235 MiB | 123 MiB |
| synthetic-100k | load | 7.84 s | 1.72 s | 4.56x | 708 MiB | 820 MiB |
| synthetic-100k | summary | 8.32 s | 2.16 s | 3.85x | 864 MiB | 914 MiB |
| synthetic-100k | filter-sites | 8.00 s | 2.13 s | 3.76x | 721 MiB | 913 MiB |
| synthetic-100k | filter-taxa | 7.92 s | 2.10 s | 3.77x | 708 MiB | 906 MiB |
| synthetic-100k | kinship | 8.13 s | 19.51 s | 0.42x | 713 MiB | 811 MiB |
| synthetic-100k | pca | 274.14 s | 57.13 s | 4.80x | 7,721 MiB | 887 MiB |

### Read the tutorial rows carefully

The "startup only" row runs TASSEL 5's pipeline with no plugin and TASSEL 6 with `--version`.
Neither does any work. TASSEL 5 still takes 5.34 s, so **every tutorial row is about 97% startup**,
and the 12x-to-22x ratios there say almost nothing about the analyses. Subtracting the startup row
gives the actual work:

| Analysis | TASSEL 5 work | TASSEL 6 work |
|----------|--------------:|--------------:|
| tutorial load | 0.14 s | 0.07 s |
| tutorial summary | 0.20 s | 0.12 s |
| tutorial kinship | 0.16 s | 0.15 s |
| tutorial pca | 0.85 s | 0.34 s |

On tutorial-sized data the two tools do comparable work and TASSEL 5's cost is the JVM plus its
plugin registry. That startup cost is not a rounding error for users: it is the difference between
a tool that feels interactive and one that does not, and it is why the 100,000-site rows are the
honest comparison of the analyses themselves.

### Parity

For `load`, `filter-sites`, and `filter-taxa` on the tutorial data, the two tools' output files are
**byte-for-byte identical**. Kinship from the default kernel agrees with
`golden/kinship/centered_ibs.txt` within `abs 8e-6`, and `Centered_IBS.SumPk` within `abs 1e-4`
([ADR-0020](../adr/0020-kinship-numerics.md)). The retained TASSEL 5-order kernel is still
byte-identical, including the `SumPk` text. That split is what `CenteredIbsTest` enforces.

## Kinship kernel baseline

`centeredIbs` on its own, after one discarded warm-up, median of 3. The file is read before the
clock starts. TASSEL 5 is the whole kinship pipeline, so its columns include JVM startup (about
5.3 s on this host; see the startup row above) and the HapMap read. Reproduce with:

```bash
scripts/bench/run-benchmarks.sh --only kinship-kernel --dataset tutorial --runs 3
scripts/bench/run-benchmarks.sh --only kinship-kernel --dataset synthetic-100k --runs 3
scripts/bench/run-benchmarks.sh --only kinship-kernel --dataset synthetic-5k --heap 16g --runs 3
scripts/bench/run-benchmarks.sh --only kinship-kernel --dataset synthetic-1m --heap 16g --million --runs 3
```

`synthetic-5k` is 5,000 taxa x 100,000 sites and `synthetic-1m` is 1,000 x 1,000,000. Both need
`--heap 16g`. A smaller heap skips them, unless `--dataset` names one, in which case the script
stops. The 1,000,000-site HapMap is about 2 GB of text. Neither of those two sizes was run for the
table below.

| | |
|---|---|
| Host | Apple M2 Max, 12 cores, 64 GiB, Darwin 27.0.0 arm64 |
| TASSEL 6 JDK | Eclipse Temurin 25.0.4.1+1, `-Xmx8g` (Gradle toolchain; the CLI is JDK 25) |
| TASSEL 5 JDK | Eclipse Temurin 21.0.7, `-Xmx8g` |
| TASSEL 6 | `tassel dev kinship-bench`, median of 3 after one warm-up |
| TASSEL 5 | v5.2.98 pipeline, median of 3 after one warm-up |

| Dataset | T6 kernel median | T6 peak | T5 1 thread | T5 4 threads | T5 8 threads |
|---------|-----------------:|--------:|------------:|-------------:|-------------:|
| tutorial (281 x 3,093) | 0.025 s | 146 MiB | 5.55 s | 5.52 s | 5.52 s |
| synthetic-100k (1,000 x 100,000) | 3.207 s | 845 MiB | 14.55 s | 8.11 s | 7.11 s |

On 1,000 x 100,000 the kernel is 3.2 s. The PoC kernel on the same shape was 19.3 s of work, and
TASSEL 5's 4-thread pipeline was 8.13 s of wall time, about 2.8 s of work after startup. Tutorial
rows do not separate thread counts: TASSEL 5's startup is the whole measurement.

The kernel line for the 100,000-site run was
`taxa=1000 sites=100000 panelColumns=524 panelSites=524 min=3.193361 median=3.206955`.
The tutorial run was
`taxa=281 sites=3093 panelColumns=1865 panelSites=100 min=0.021417 median=0.024996`.

On the tutorial file the written `SumPk` is `918.729785675474`, against the golden
`918.7297856754799` (absolute difference 5.9e-12). The largest absolute difference in the matrix
is 6.0e-7, inside the `abs 8e-6` contract.

## VCF reading

Whole-file VCF reads at a size both tools can load with `--heap 8g`, plus htslib on that file and on a
bgzipped wheat VCF larger than 2 GiB. Reproduce with:

```bash
scripts/bench/run-benchmarks.sh --only vcf --runs 3
```

The script writes the VCFs under `build/bench/work/` with
[`scripts/bench/generate-wheat-vcf.sh`](../../scripts/bench/generate-wheat-vcf.sh) and reuses them
when the taxa, site count, and seed match. Contig lengths are IWGSC RefSeq v2.1 (the same 21
chromosomes as the htslib fixtures, `chr1A` through `chr7D`). Every chromosome has sites, and
positions run from 1 through that chromosome's length. Genotypes are biallelic `A/C` calls from
Park-Miller seed 81. Nothing under `build/bench/` is committed.

| | |
|---|---|
| Host | Apple M2 Max, 12 cores, 64 GiB, macOS 27.0.1, Darwin 27.0.0 arm64 |
| JDK | TASSEL 6: 25.0.4.1. TASSEL 5: 21.0.7. Both `-Xmx8g` |
| TASSEL 5 | v5.2.98, `-maxThreads 4` |
| TASSEL 6 | 6.0.0-dev on `feature/90-indexed-vcf-region` (parent `1a12c3a`) |
| htslib | 1.25 (`bgzip`, `bcftools`) |
| Runs | Median of 3, after one warm-up run that is discarded |

The loadable file is 1,000 taxa by 1,000,000 sites. Both tools finish it at `--heap 8g`. Plain text
is 4,033,841,662 bytes (3.76 GiB); `bgzip -c -@ 1` is 524,156,980 bytes (0.49 GiB).

The region file is 1,000 taxa by 5,110,342 sites, streamed into `bgzip -c -@ 1` and indexed with
`bcftools index -c`. The site count comes from a 100,000-site sample of the same generator, which
compressed to 52,527,890 bytes (525.28 bytes per site), so this count would land near 2.5 GiB. The
file is 2,674,378,477 bytes (2.49 GiB), past 2 GiB. `tabix` is not used: sites on `chr3B` pass 2^29,
which a TBI cannot store.

TASSEL 6's whole-file rows are `tassel --quiet filter-sites` with no filters, which reads the VCF
and writes HapMap. The `.vcf.gz` row goes through the parallel BGZF reader. TASSEL 5 is `-vcf` and
`-exportType Hapmap` on the plain file and on the bgzipped file. Those rows include JVM startup and
the HapMap write.

TASSEL 6 decompression is `tassel dev bgzf-bench`: inflate only, one warm-up discarded, JVM startup
excluded. `--workers 1` is the single-worker row. Omitting `--workers` uses the processor count, 12
on this host. htslib decompression is `bgzip -d -@ N -o /dev/null` at 1 thread and at 4, process
startup included. Parsing is `bcftools view -Ou -o /dev/null`. htslib region rows are
`bcftools view -H -r` on the large file for `chr3B:1-1000000` (1 Mbp), `chr3B:1-50000000` (50 Mbp),
and `chr3B` (the whole contig, 851,934,019 bp), process startup included. TASSEL 6 region rows are
`tassel dev vcf-region-bench` on the same queries. The header and index are opened before the clock
starts, one warm-up is discarded, and JVM startup is excluded.

Inflate at 12 workers is 1.29 s, against 10.40 s at one worker. The whole-file `.vcf.gz` read is
20.93 s, next to 21.26 s for the plain file, so that read is no longer waiting on inflate. A 1 Mbp
region is 0.03 s once the file is open, against 0.22 s for `bcftools` including process startup.
The 50 Mbp region is 1.03 s, and all of `chr3B` is 16.87 s, against 0.81 s and 10.45 s for
`bcftools`. The whole-contig row builds an in-memory table; `bcftools` streams the lines and
discards them.

| Tool | Read | Input | Median | Peak |
|------|------|-------|-------:|-----:|
| TASSEL 6 | whole-file read | loadable .vcf | 21.26 s | 3455 MiB |
| TASSEL 6 | whole-file read | loadable .vcf.gz | 20.93 s | 3831 MiB |
| TASSEL 6 | decompress, 1 worker | loadable .vcf.gz | 10.40 s | 694 MiB |
| TASSEL 6 | decompress, 12 workers | loadable .vcf.gz | 1.29 s | 710 MiB |
| TASSEL 5 | whole-file read | loadable .vcf | 41.67 s | 5698 MiB |
| TASSEL 5 | whole-file read | loadable .vcf.gz | 42.25 s | 4050 MiB |
| htslib | decompress, 1 thread | loadable .vcf.gz | 1.88 s | 6 MiB |
| htslib | decompress, 4 threads | loadable .vcf.gz | 0.57 s | 8 MiB |
| htslib | decompress and parse | loadable .vcf.gz | 17.86 s | 8 MiB |
| TASSEL 6 | region `chr3B:1-1000000` | region .vcf.gz | 0.03 s | 747 MiB |
| htslib | region `chr3B:1-1000000` | region .vcf.gz | 0.22 s | 108 MiB |
| TASSEL 6 | region `chr3B:1-50000000` | region .vcf.gz | 1.03 s | 1187 MiB |
| htslib | region `chr3B:1-50000000` | region .vcf.gz | 0.81 s | 107 MiB |
| TASSEL 6 | region `chr3B` | region .vcf.gz | 16.87 s | 3487 MiB |
| htslib | region `chr3B` | region .vcf.gz | 10.45 s | 107 MiB |

The same loadable VCF, converted with `bcftools view --no-version -Ob`, compared in-process.
`scripts/bench/run-benchmarks.sh --only vcf` prints these two rows after the table above. The clock
is `tassel dev bcf-bench`: one warm-up discarded, JVM startup excluded, `-Xmx8g`. The `.bcf` row is
`Bcf.read` of the BGZF file. The `.vcf.gz` row is `Vcf.read` of the bgzipped VCF, not the CLI row
above, which also writes HapMap.

The BCF is 429,114,980 bytes (0.40 GiB). `Bcf.read` took 6.89 s and `Vcf.read` took 8.65 s.
Genotypes are decoded from the integer block. A multi-digit allele index, a negative token, and
every error still rebuild the ASCII `call` reads, so those records match the previous reader.

| | |
|---|---|
| Host | Apple M2 Max, 12 cores, 64 GiB, macOS 27.0.1, Darwin 27.0.0 arm64 |
| JDK | 25.0.4.1, `-Xmx8g` |
| TASSEL 6 | 6.0.0-alpha.1 on `feature/145-bcf-direct-gt` |
| htslib | 1.25 (`bcftools view --no-version -Ob`) |
| Runs | Median of 3, after one warm-up run that is discarded |

| Tool | Read | Input | Median | Peak |
|------|------|-------|-------:|-----:|
| TASSEL 6 | whole-file read | loadable .bcf | 6.89 s | 5396 MiB |
| TASSEL 6 | whole-file read | loadable .vcf.gz | 8.65 s | 5422 MiB |

`sites=1000000 reader=bcf min=6.791637 median=6.888574` and
`sites=1000000 reader=vcf min=8.591694 median=8.649285`.

## BGZF writing

The same loadable VCF, compressed by `BgzfWriter` and by htslib `bgzip`. Reproduce with:

```bash
scripts/bench/run-benchmarks.sh --only vcf --runs 3
```

The script prints this table after the `Bcf.read` rows. The clock is `tassel dev bgzf-write-bench`: the file is streamed in 1 MiB chunks, the compressed bytes are counted and dropped, one warm-up is discarded, and JVM startup is excluded. `--workers 1` is the single-worker row. Omitting `--workers` uses the processor count, 12 on this host. `--layout vcf` splits on newlines. `--layout bcf` packs 65280-byte blocks. The BCF input is `bcftools view --no-version -Ou` of the loadable `.vcf.gz`, 2,042,975,779 bytes (1.90 GiB). htslib rows are `bgzip -@ N -o /dev/null` of the plain VCF, process startup included.

One worker takes 319.03 s for the plain VCF and 240.04 s for the uncompressed BCF. Twelve workers take 36.56 s and 25.24 s (8.7x and 9.5x). Both counts write the same bytes: 514,170,018 for the VCF and 424,235,227 for the BCF. `bgzip` compresses the plain VCF in 116.22 s at one thread and 29.93 s at four. A pure-Kotlin worker is 2.7x behind one `bgzip` thread, and twelve workers (36.56 s) are slower than `bgzip` at four threads (29.93 s). A platform zlib or libdeflate fast path stays a later spike (ADR-0022).

| | |
|---|---|
| Host | Apple M2 Max, 12 cores, 64 GiB, macOS 27.0.1, Darwin 27.0.0 arm64 |
| JDK | 25.0.4.1, `-Xmx8g` |
| TASSEL 6 | 6.0.0-alpha.1 on `feature/132-parallel-bgzf-write` |
| htslib | 1.25 (`bgzip`, `bcftools view --no-version -Ou`) |
| Runs | Median of 3, after one warm-up run that is discarded |

| Tool | Write | Input | Median | Peak |
|------|-------|-------|-------:|-----:|
| TASSEL 6 | compress, 1 worker | plain .vcf | 319.03 s | 701 MiB |
| TASSEL 6 | compress, 12 workers | plain .vcf | 36.56 s | 766 MiB |
| TASSEL 6 | compress, 1 worker | uncompressed .bcf | 240.04 s | 699 MiB |
| TASSEL 6 | compress, 12 workers | uncompressed .bcf | 25.24 s | 729 MiB |
| htslib | compress, 1 thread | plain .vcf | 116.22 s | 7 MiB |
| htslib | compress, 4 threads | plain .vcf | 29.93 s | 13 MiB |

`bytes=514170018 workers=1 layout=vcf min=319.015451 median=319.029291` and
`bytes=514170018 workers=12 layout=vcf min=36.483727 median=36.559411`.
`bytes=424235227 workers=1 layout=bcf min=239.464637 median=240.040428` and
`bytes=424235227 workers=12 layout=bcf min=25.091332 median=25.241959`.

## Known limits

### Centered IBS at scale

The PoC kernel was single-threaded and took 19.3 s of work on 1,000 x 100,000 sites, against 2.8 s
for TASSEL 5 at 4 threads. The default kernel is now the blocked dosage product in
`distance.centeredIbs` (ADR-0020), parallel on the JVM and on Native, and the baseline above is the
number to beat. `distance.centeredIbsTassel5Order` keeps the bit-exact port for tests. wasmJs stays
one thread. JVM SIMD and a native BLAS were not faster paths we shipped; see
[kinship-jvm-fast-path.md](kinship-jvm-fast-path.md) and
[kinship-native-fast-path.md](kinship-native-fast-path.md).

### The eigensolver is the PoC's slowest primitive

Measured separately in #39 on the JVM after warm-up, over five runs, for the pure-Kotlin
`SymmetricEigenDecomposition`:

| Matrix | Time | Max residual \|Av - lambda v\| |
|--------|-----:|-------------------------------:|
| 1000 x 1000 | 1,277 ms minimum, 1,518 ms median | 1.4e-13 |
| 281 x 281 | 29 ms | 9.2e-14 |

PCA only ever decomposes a taxa-sized matrix, so 281 x 281 is the size the tutorial actually hits
and 1000 x 1000 is the size the synthetic set hits. Even at 1000 x 1000 the decomposition is under
3% of the 57 s PCA run, which is why the maintainer accepted these figures for the PoC. A LAPACK
`dsyevd` fast path is out of scope. The accuracy is what matters more: this is one pure-Kotlin
solver producing the same answer on all four targets, with no native dependency.

### Memory on the synthetic set

TASSEL 6 holds 820-914 MiB where TASSEL 5 holds 708-864 MiB for the three streaming analyses, so
TASSEL 6 is slightly heavier there. The reverse is true where it counts: TASSEL 5's PCA peaks at
7.7 GiB of the 8 GiB heap against TASSEL 6's 887 MiB, because TASSEL 5 materializes intermediate
matrices that the site-block API ([ADR-0012](../adr/0012-streaming-genotype-access.md)) lets
TASSEL 6 stream.

## Cost of the responsive-UI change

ADR-0019, written in [#56](https://github.com/maize-genetics/tassel-6/pull/56) and since accepted, makes
`ProgressReporter.report` a suspending function so that long-running core work yields to the event
loop, which is what keeps the browser drawing. Yielding is not free, so it was measured on the JVM
before and after:

| Path | Before | After |
|------|-------:|------:|
| Tutorial HapMap read | 22.1 ms | 22.7 ms |
| `centeredIbs` on the tutorial data | 58.6 ms | 59.8 ms |

Both are inside the run-to-run noise. The engine path, which performs 31 real yields on this input,
also lands at 59.8 ms, so the yields themselves cost roughly 0.6 ms in total.

The table above was measured on `develop` at `68e0325`, which does **not** include the ADR-0019
change ([#56](https://github.com/maize-genetics/tassel-6/pull/56) and
[#57](https://github.com/maize-genetics/tassel-6/pull/57) were open at the time). Given deltas this
small relative to the reported times, re-running after those merge should not move any row.

## The browser

The same `commonMain` code compiled to WebAssembly, on the tutorial data. Load and PCA were measured
on 2026-11-06 against the production bundle (`./gradlew :tassel-app:wasmJsBrowserDistribution`) at
`dd6e29f`. Kinship was measured again the same day, after the heatmap was painted in slices, against
a fresh production bundle served the same way: `http://127.0.0.1:8765`, Chrome on the same Mac, tab
in the foreground. That window's animation frames were 16.7 ms apart.

Wall time is from the click to the result appearing. **Longest frame gap** is the longest interval
between two `requestAnimationFrame` callbacks during that window, which is the number that decides
whether the page feels alive: anything past about 100 ms reads as a freeze. Each step was run twice
on a freshly loaded page. The two runs did not agree to a few milliseconds, so both are reported.

| Step | Wall time | Longest frame gap | Frame gaps over 50 ms |
|------|----------:|------------------:|----------------------:|
| Load tutorial dataset, run 1 | 229 ms | 66 ms | 1 |
| Load tutorial dataset, run 2 | 169 ms | 100 ms | 1 |
| kinship, run 1 | 632 ms | 65 ms | 1 |
| kinship, run 2 | 502 ms | 34 ms | 0 |
| pca, run 1 | 638 ms | 583 ms | 1 |
| pca, run 2 | 454 ms | 417 ms | 1 |

Loading paints before the grid. A compositor frame between the click and the genotype grid showed
"Opening mdp_genotype.hmp.txt" and an indeterminate progress bar, with the Load button disabled.
The other frames in that window were 16.7 ms apart except for the one longer gap in the table.
Four later loads of the same file, on pages that had already parsed it once, had longest gaps of
50 ms, 33 ms, 17 ms, and 33 ms.

Kinship was remeasured on 2026-11-06 in a foreground Chrome window whose idle frames were 16.7 ms
apart (the tab `document.visibilityState` was `visible`). Load and PCA in the table are still the
earlier numbers; PCA was not part of this remeasure. Before the heatmap change below, the same
window spent kinship in one 317 ms gap: `centeredIbs` was already reporting about every 100 sites
and those reports were reaching the screen (the frames during the matrix stayed within 33 ms), and
the 317 ms was the first paint of the 281 by 281 heatmap, one rect per taxon pair. The heatmap is
now painted 24 rows at a time into a bitmap, yielding between slices (`yieldToEventLoop`). The two
kinship rows above are that build. Wall time is from the Run click to the last frame gap over 22 ms,
which is when the heatmap had finished and the matrix was on screen. Both gaps are under 100 ms.

`yield()` on wasm resumes as a microtask, so the wasm UI reporter suspends with `delay(1)`
(`yieldToEventLoop`), a timer and therefore a macrotask. Desktop stays on `yield()` so JVM kinship
time does not pick up a sleep. The worker question is in
[wasm-worker-spike.md](wasm-worker-spike.md).

The table this remeasure replaced, taken before the running banner yielded after each report:

| Step | Wall time | Longest frame gap | Frame gaps over 50 ms |
|------|----------:|------------------:|----------------------:|
| Load tutorial dataset | 160 ms | 33 ms | 0 |
| summary | 162 ms | 33 ms | 0 |
| kinship | 905 ms | 583 ms | 2 |
| pca | 1,216 ms | 1,083 ms | 1 |

What was measured between progress reports, which is the stretch a yield can break up if the
browser actually paints there:

| Path | Reports | Longest stretch between reports |
|------|--------:|--------------------------------:|
| `centeredIbs`, JVM, warm | 31 | 3 ms (about 60 ms for the whole matrix) |
| `centeredIbs`, wasmJs on Node, warm | 31 | 22 ms (604 ms for the whole matrix) |
| PCA Gram pass, JVM, warm | 13 | 11 ms |
| PCA Gram pass, wasmJs on Node, warm | 13 | 17 ms |
| PCA eigensolver, JVM, warm | none | about 35 ms, inside the gap before the first eigenvector report |
| PCA eigensolver, wasmJs on Node, warm | none | 139 ms, in that same gap |

`centeredIbs` reports 31 times on this file, about every 100 sites. On wasmJs under Node those steps
are about 22 ms. In the foreground Chrome window those reports already became frames; the gap that
used to cover the whole kinship run was the heatmap drawing every taxon pair in one task, and the
sliced bitmap is what brought that gap under 100 ms. The block size of the retained TASSEL 5-order
kernel, not its reporting interval, still fixes that kernel's summation order. The default kernel's
panel size was not changed, so its `Double` grouping stays the one ADR-0020 fixes from the table
shape.

PCA's passes report every 256 sites. That splits the Gram pass on Node (17 ms). It does not split
the eigensolver: `SymmetricEigenDecomposition` has no progress report, and ADR-0019 does not give it
one. On a warm Wasm run under Node that stretch is 139 ms. In Chrome the whole PCA run is still one
gap of 417 ms or 583 ms, so the per-report yields are not reaching the screen there either.

For scale, the same two analyses on the same data through the JVM CLI take 0.15 s and 0.34 s of
work. The browser walls above are about 0.6 s for kinship and about 0.5 s for PCA, so kinship is
about 4x the JVM work and PCA is under 2x. That is the expected cost of the target, not a
regression. The extra PCA reports did not slow the JVM down: four warmed tutorial runs took 181
to 193 ms (median 188 ms) with 39 reports, against 229 ms for one warmed run when each pass
reported once.

![TASSEL 6 running Centered IBS on the tutorial data in a browser](../images/browser-kinship.png)

## Manhattan and QQ plots at a million markers

Measured on 2026-12-10 for #202, the same way as the browser table above: the production bundle
(`./gradlew :tassel-app:wasmJsBrowserDistribution`, on `feature/202-manhattan-qq`) served at
`http://127.0.0.1:8765`, a Chromium tab in the foreground on the same Mac whose idle frames were
16.7 ms apart, viewport 1440 x 900 at a device pixel ratio of 2. The input is synthetic: a seeded
HapMap of 1,000,000 biallelic sites on 10 chromosomes of 100,000 sites each, 48 homozygous taxa,
and two traits (`EarHT`, `dpoll`) with a few causal sites plus noise. `glm` with
`encoding = additive` writes 2,000,000 statistics rows; `EarHT` has 999,715 tested markers.

Wall time runs from the frame that first shows the result pane, or from the click, to the last
frame that changes a plot. The longest frame gap is measured as above, and anything past 100 ms
reads as a freeze.

| Step | Wall time | Longest frame gap | Frame gaps over 50 ms |
|------|----------:|------------------:|----------------------:|
| Both plots after `glm`, run 1 | 1,322 ms | 67 ms | 1 |
| Both plots after `glm`, run 2 | 1,252 ms | 33 ms | 0 |
| Switch trait to `dpoll` | 723 ms | 50 ms | 0 |
| Switch trait back to `EarHT` | 714 ms | 50 ms | 0 |
| Manhattan SVG export (1.22 MB) | 608 ms | 18 ms | 0 |
| QQ SVG export (12.6 KB) | 718 ms | 18 ms | 0 |

In run 1, reading the points from the result's columns took 532 ms in slices of 65,536 rows. The
Manhattan plot then kept 19,566 of the 999,715 points at that size and finished painting at
796 ms. The QQ plot finished sorting at 1,232 ms and was drawn by 1,271 ms. Before the read paused
between slices, it ran as one 200 ms task, and the same step had a 216 ms gap. Switching traits
rebuilds the trait's arrays during the click's composition, which is the 50 ms gap in those rows.
The rest of each switch stays under 35 ms.

![TASSEL 6 drawing a Manhattan and a QQ plot of 999,715 markers in a browser](../images/browser-manhattan-1m.png)

The `glm` run that makes this result was not part of #202 and was not responsive in a browser. On
the same page, the first run took 77.5 s with a longest frame gap of 1,617 ms and 245 gaps over
100 ms. A second run on the same page took 210 s, with one gap of 35.6 s and a 1,773 MB heap. Both
runs had a gap of about 1.6 s just before the result appeared. The JVM CLI runs `glm` with
additive encoding on this input in 54 s. The next section is the fix.

## `glm` at a million sites in the browser

Measured on 2026-12-12 for #242. The input is the same shape as the #202 input above: 1,000,000
biallelic sites on 10 chromosomes of 100,000 sites each, 48 homozygous taxa coded as single IUPAC
letters, gzipped HapMap, and two traits (`EarHT`, `dpoll`) of a few causal sites plus noise.
[`scripts/bench/glm/browser-million-sites.py`](../../scripts/bench/glm/browser-million-sites.py)
writes it. That script is the generator in #242 with the standard library's seeded generator in
place of numpy's, so the draws are not #202's. Both files are opened in the web app, both datasets
are ticked, and `glm` runs with `encoding = additive`, which writes 2,000,000 statistics rows.

| | |
|---|---|
| Host | Apple M2 Max, 12 cores, 64 GiB, macOS 27.0.1 |
| Browser | The Claude desktop app's browser pane, Chromium 156, foreground, idle frames 16.7 ms apart, JS heap limit 4.4 GB |
| Page | Production bundle (`./gradlew :tassel-app:wasmJsBrowserDistribution`) served from `127.0.0.1`, viewport 1440 x 900, device pixel ratio 2 |
| Before | `develop` at `3d1d9e0` |
| After | `feature/242-glm-browser-responsive` |

Frame gaps are measured as in the browser section above: the longest interval between
`requestAnimationFrame` callbacks, from the click on Run until the result pane and both plots are
drawn. Run time is from the click to the moment the app logs the run's lambda GC, which is the end
of the analysis. Both runs are on the same page, and the first result stays open during the second.

| Build | Run | Run time | Longest frame gap | Gaps over 100 ms | Gaps over 50 ms | Peak JS heap |
|-------|-----|---------:|------------------:|-----------------:|----------------:|-------------:|
| Before | 1 | 49.5 s | 1,201 ms | 245 | 245 | 1.58 GB |
| Before | 2 | 50.9 s | 1,119 ms | 245 | 245 | 2.70 GB |
| After | 1 | 58.4 s | 50 ms | 0 | 0 | 1.51 GB |
| After | 2 | 57.6 s | 67 ms | 0 | 3 | 2.81 GB |

After the change, frames during the scan are mostly 17 to 34 ms apart; the longest gaps are one of
50 ms in run 1 and three of 50 to 67 ms in run 2. Run time varied by about 2 s between runs of the
same build on this machine (56.1 s and 58.4 s for run 1). The page records `visibilitychange` events,
because the pane throttles a hidden page to one frame a second: one run that had a single 1,033 ms
gap, with the pane briefly hidden, is not in the table.

The live heap is `performance.memory.usedJSHeapSize` read just after a full collection. The page
forces one by allocating arrays it keeps for a few rounds and then drops, until the heap falls by
more than 150 MB, and then subtracts what it still holds. `performance.measureUserAgentSpecificMemory`
is not available in this browser pane.

| State | Before | After |
|-------|-------:|------:|
| Both files loaded | 285 MB | 285 MB |
| After run 1, its result open | 1,011 MB | 978 MB |
| After run 2, both results open | 1,626 MB | 1,593 MB |
| First result closed | 1,626 MB | 946 MB |
| Both results closed | 1,591 MB | 297 MB |

A `glm` result of 2,000,000 additive records holds about 610 to 730 MB here: 40 primitive columns,
the marker names, the plot points, and the row index of its statistics pane. With both results
open, the second run adds one result and nothing else, before and after. What changed is closing
one: before, a closed result stayed in memory for the rest of the page.

Where each gap came from, from a build that timed each step (the timing is not in the branch):

- **The 245 gaps of about 200 ms were `glm`'s site blocks.** The progress reports did reach the
  screen, once per block of 4,096 markers, and each block was one turn of the page's only thread.
  Over the run, fitting took 46.6 s, encoding 0.3 s, the sink 1.0 s, and the 245 reports with their
  frames 1.2 s. The median block was 196 ms and the longest 224 ms. On wasmJs a block now holds
  about 1,000,000 units of `glm`'s work (`associationBlockSize` and `glmWorkPerMarker`, below): 596
  markers of 48 taxa and two traits here, about 28 ms. The JVM and Native keep 4,096 markers, so
  their scans are unchanged. The block size does not change the results (`GlmFastTest` runs several
  sizes against each other). The 1,678 blocks cost about 4.6 ms each over the 245, for the yield and
  the frame drawn in it, which is why the run is longer.
- **The gap of 1.1 to 1.2 s before the result appeared was the statistics pane's row index.**
  `ReportTable` built it the first time the pane asked for its row count, during the frame that
  showed the result: 1.118 s for 2,000,000 records, because it rebuilt a record object for every row,
  and again for the first row of every marker.
  Collecting the result into its table took 40 ms (lambda GC) and the rest under 1 ms. The index
  now reads only the trait, marker, and status cells, and the app builds it before the result is
  shown (`ReportTable.prepare`), pausing every 262,144 rows: 252 ms in 28 slices here.
- **The second run was not slower here, but the heap kept every result.** Three things held a
  result after its node was closed: the engine handle `glm` returned, which the app never released;
  the result pane, whose table's lazy list kept the rows of the result shown before it; and the data
  tree, whose lazy list kept the composition of a removed row with the result it was given. The app
  now releases the handle once it has the output, the pane is keyed by the result, and a tree row is
  given only an id and a label. The 210 s second run and 35.6 s gap of #202 were not reproduced in
  this tab (4.4 GB heap limit). That run's 1.77 GB heap matches two kept results on top of the
  inputs, so the collector working near a smaller limit is the likely cause there.

A marker's cost in `glm`'s fast kernel is mostly fixed, so the block size comes from a model of
that cost rather than from the number of values fitted. Microseconds per marker for the fast kernel
in wasm on Node, one worker, `encoding = additive`, homozygous calls, no covariates, 4,096 markers
after a warm-up run:

| Taxa | One trait | Two traits | Three traits |
|-----:|----------:|-----------:|-------------:|
| 48 | 25 | 46 | 68 |
| 281 | 29 | 35 | 48 |
| 1,000 | 40 | 50 | 62 |
| 2,000 | 66 | 81 | 93 |
| 5,000 | 162 | 210 | 253 |

`glmWorkPerMarker` counts 920 units per group of traits that share their observations, plus those
observations, and 700 units plus a sixth of them for each further trait of a group. A block of
1,000,000 units is then 17 ms to 28 ms in each of these fifteen shapes. A first version sized blocks
by traits times observations, which gave blocks of about 4 ms at 281 taxa and three traits, so a run
would have spent about as long yielding as fitting.

`ClosedResultMemoryTest` draws the app's screen off screen on the JVM and checks that a closed
result is collected while another is shown, and once both are closed.

`mlm` on the same input and page, with a 48 x 48 Centered IBS kinship from `kinship` and
`encoding = additive`, after this change: run time 57.6 s, longest frame gap 150 ms, 142 gaps over
100 ms, 488 over 50 ms, peak JS heap 2.56 GB. Its reports share the row index, so its four result
tables were prepared in 377 ms in 42 slices, with no gap there. Its scan still uses 4,096-marker
blocks, which is what the 100 ms to 150 ms gaps are; #269 sizes them with `associationBlockSize`
(the next section). `kinship` on this input took about 23 s with no frame gap over 19 ms.

On the JVM the scan did not change: the block stays 4,096 markers and the desktop reporter still
calls `yield()`. `tassel --quiet glm --encoding additive` on this input, with `develop`'s CLI and this
branch's interleaved, three runs each on JDK 25 with `-Xmx8g` (JVM startup, reading the gzipped
HapMap, and writing both reports included): `develop` 14.43 s, 14.99 s, 15.12 s (median 14.99 s);
this branch 14.14 s, 14.50 s, 15.89 s (median 14.50 s). The two `glm_stats.txt` files (2,000,000
rows, 208 MB) are byte-identical.

## `mlm` at a million sites in the browser

Measured on 2026-12-13 for #269, with the input, host, browser, page, and harness of the `glm`
section above. `kinship` runs on the genotypes first (a 48 x 48 Centered IBS matrix); then the
genotypes, the traits, and the kinship are ticked and `mlm` runs with `encoding = additive` and the
default P3D, which writes 2,000,000 statistics rows.

| | |
|---|---|
| Before | `feature/242-glm-browser-responsive` at `6cae93c`; `mlm`'s code is the same at `d0abc4f` |
| After | `feature/269-mlm-browser-responsive` |

Frame gaps and run time are measured as in the `glm` section, both runs on one freshly loaded page,
with the first result open during the second. Besides the `requestAnimationFrame` loop, the page
ran a `setTimeout(0)` heartbeat and a `longtask` observer, which time how long the page's thread
stayed busy whether or not frames are drawn. The table has only runs whose idle frames stayed
16.7 ms apart: while the pane was hidden it drew one frame a second, and those runs are left out.

| Build | Run | Run time | Longest frame gap | Gaps over 100 ms | Gaps over 50 ms | Tasks over 50 ms | Peak JS heap |
|-------|-----|---------:|------------------:|-----------------:|----------------:|-----------------:|-------------:|
| Before | 1 | 57.8 s | 167 ms | 101 | 488 | 488 | 2.50 GB |
| Before | 2 | 61.4 s | 183 ms | 177 | 488 | 488 | 2.88 GB |
| After | 1 | 66.6 s | 50 ms | 0 | 1 | 0 | 2.48 GB |
| After | 2 | 69.6 s | 34 ms | 0 | 0 | 0 | 3.02 GB |

- **The gaps were `mlm`'s site blocks.** `mlm` scans one trait at a time, and each of the 488
  blocks of 4,096 markers (244 a trait) was one task of 113 ms (121 ms with a result open). On
  wasmJs a block now holds about `WASM_BLOCK_WORK` of `mlm`'s work (`mlmWorkPerMarker`, below): 888
  markers of 48 rows here, 2,254 blocks of 29 ms to 30 ms. No task of either after run reached
  50 ms (`longtask` saw none; the heartbeat's longest busy stretch was 54 ms). The two 50 ms frame
  gaps of run 1 are at 1.1 s, while the running banner first draws, and at 33 s, where the first
  trait ends and the heap fell by 1.2 GB. The JVM and Native keep 4,096 markers. The block size
  does not change the results (`MlmTest` runs several sizes and worker counts against each other).
- **Major collections did not stop the page.** The heap fell by 0.8 GB to 1.6 GB two or three
  times in each run, before and after, and no after run had a task of 50 ms there.
- **The run is 13% to 15% longer** (8.8 s and 8.2 s), for 1,766 more reports: 5.0 ms and 4.6 ms
  each, for the yield's timer, the state update, and the frames drawn. That is what a `glm` report
  costs (4.6 ms, above), and it does not grow with a result open. A fit of the blocks' busy time
  gives 26 µs to 28 µs a marker.

`mlm`'s markers cost more than `glm`'s, and the cost grows with the rows, so the block size comes
from its own model. Microseconds per marker in wasm on Node, one worker, one trait, homozygous
calls, `encoding = additive`, no covariates, timed between progress reports by a test that is not
in the branch:

| Rows | P3D | EachMarker | Block, P3D | Block, EachMarker |
|-----:|----:|-----------:|-----------:|------------------:|
| 48 | 28 | 460 | 888 markers, 25 ms | 54 markers, 24 ms |
| 281 | 44 | 2,500 | 505 markers, 23 ms | 9 markers, 22 ms |
| 1,000 | 300 | 9,000 to 10,000 | 81 markers, 25 ms | 2 markers, 18 ms |
| 2,000 | 1,100 | not run | 21 markers, 26 ms | not run |

The block columns are the median block with `mlmWorkPerMarker` in the same runs. A marker costs a
fixed part and its rotation into the trait's eigenbasis, `n^2` multiply-adds, which takes over past
a few hundred rows; EachMarker's REML search adds about 9 µs a row. `mlmWorkPerMarker` counts
1,100 units a marker, plus a unit for every 90 multiply-adds of the rotation, plus 360 units a row
under EachMarker, for the trait with the most rows, since a block holds one trait. Under `genotype` the 48-row P3D blocks were
5 ms, and the 2,000-row ones 26 ms. Missing calls and compression change what a marker costs, and
the count leaves them out.

On the JVM the scan did not change: `associationBlockSize` still gives 4,096 markers there.
`tassel --quiet mlm --encoding additive` on this input with the same kinship, before and after
interleaved, three runs each on JDK 25 with `-Xmx8g` (JVM startup, reading the gzipped HapMap, and
writing the reports included): before 15.57 s, 16.41 s, 16.31 s (median 16.31 s); after 15.66 s,
15.94 s, 16.61 s (median 15.94 s). The statistics (2,000,000 rows, 222 MB), effects, and both
residuals reports are byte-identical.

## Association at HPC and eQTL scale (#206)

This section times GLM, MLM, and FastAssociation against TASSEL 5 v5.2.98, PLINK 2, GCTA, and GEMMA,
from the tutorial up to 25,000 taxa x 1,000,000 markers and 2,000 traits. The full medians, the
scaling table, and every skipped or failed run are in
[`bench-206/report.md`](bench-206/report.md). The raw per-run rows are in
[`bench-206/results.tsv`](bench-206/results.tsv).

### Machine

| | |
|---|---|
| Node | BioHPC compute node, one user, no scheduler: affinity `0-63`, no cgroup memory limit, no CPU-time limit |
| CPU | 4 x AMD Opteron 6272 (2011, Bulldozer), 64 cores, 1 thread per core, no AVX2. Each pair of cores (a module) shares its FPU and L2, so 64 cores have 32 FPUs. Per core it is about 5x slower than the M2 Max above |
| NUMA | 8 nodes of 8 cores |
| Memory | 503 GiB |
| Scratch | local ext4, 14 TB |
| OS | Rocky Linux 9.8, kernel 5.14.0-687.60.1.el9_8 |
| JDK | Temurin 25.0.5.1 for both TASSEL 5 and TASSEL 6; `-Xms` = `-Xmx` per dataset (4 to 384 GiB) |
| Tools | TASSEL 5 v5.2.98 standalone, PLINK v2.0.0-b.1.6LM (8 Dec 2026), GCTA 1.94.1, GEMMA 0.98.5, pinned and checked as in #205 |
| TASSEL 6 | commit `3799f84` plus this branch |
| Runs | One warm-up, then the median of 3; spread over 10% is flagged `!` in the report. Exceptions are listed under the tables |

Threads are pinned with `taskset`, one core per module first (even CPUs, then odd), so 32 threads use
32 FPUs and 64 threads double up on them. `-XX:ActiveProcessorCount=N` sets TASSEL 6's worker count
and GC threads. TASSEL 5's FastAssociation gets `-maxThreads N+1`, which gives N site testers plus
its reader and writer. PLINK 2 and GCTA get N threads. GEMMA is single threaded apart from
OpenBLAS.

### Reproduce

```bash
# smoke: tutorial-sized and 1,000 x 100,000, every method, both modes
scripts/bench/run-benchmarks.sh --analysis glm,mlm,fast-association --datasets small,medium

# the HPC runs (each line one step of the campaign; see scripts/bench/association.sh for datasets)
B="scripts/bench/run-benchmarks.sh --scratch /local/scratch/tassel-bench --timeout 21600"
$B --analysis fast-association --datasets large --threads 1,2,4,8,16,32,64
$B --analysis fast-association --datasets traits-check --threads 64 --max-p 1
$B --analysis fast-association --datasets traits100k,medium-missing,cohort3k,wide,cohort10k --threads 64
$B --analysis glm,mlm --datasets tutorial,small,medium,large,wide --threads 64
$B --analysis fast-association --datasets traits100k --threads 1,2,4,8,16,32 --modes compute --warmup 0 --runs 1
$B --analysis fast-association --datasets traits1m,cohort25k --threads 64 --warmup 0 --runs 1
python3 scripts/bench/association-agree.py /local/scratch/tassel-bench large 64
```

The campaign narrowed some steps with `--methods` and `--warmup 0 --runs 1` to fit in two days. The
tables mark every single run, and `bench-206/report.md` lists what was skipped or timed out.

`--scratch` holds the inputs (`data/`), every output (`out/`), the logs, the machine record
(`environment-*.tsv`), and `results.tsv`. The runner builds the CLI and the
[`spikes/glm-bench`](../../spikes/glm-bench) generator, downloads and checks the four external tools
into `build/bench/tools`, and writes inputs once, outside every timer. That covers the HapMap and
phenotypes, the Centered IBS kinship from `tassel kinship`, and the PLINK files that `plink2 --vcf
... --mac 1` makes from TASSEL 6's VCF export. `--mac 1` drops monomorphic markers, which GCTA
refuses. `--methods`, `--modes`, `--heap`, `--max-p`, and `--warmup` narrow a run.

Two modes are timed. **compute** runs the analysis on inputs already in memory, with no report I/O:
`tassel dev association-bench` for TASSEL 6 and `Tassel5Bench` kernel mode for TASSEL 5. It also
splits TASSEL 6's time into model (designs, base model, null models) and test from the progress
reports. **e2e** is the CLI from files to written reports. External tools have no in-process mode,
so they are end to end only.

### Inputs

All generated sets come from the `glm-bench` generator, seed 2026: three Balding-Nichols
subpopulations, covariates Q1, Q2, and E3, and 10 QTL per trait with no polygenic background.

| Name | Taxa x markers x traits | Notes | `geno.hmp.txt` sha256 |
|---|---|---|---|
| tutorial | 281 x 3,093 x 3 | `testdata/tutorial`, Q1 and Q2 | (in the repository) |
| small | 300 x 3,000 x 3 | | `5c810f3abeef...` |
| medium | 1,000 x 100,000 x 3 | | `748a3ffe9b45...` |
| medium-missing | 1,000 x 100,000 x 3 | 2% missing calls | |
| large | 1,000 x 1,000,000 x 3 | the #247 baseline | `da1c19470760...` |
| wide | 5,000 x 1,000,000 x 3 | plan §9 | `c48348ba587e...` |
| cohort3k, cohort10k, cohort25k | 3,000 / 10,000 / 25,000 x 1,000,000 x 3 | | |
| traits-check | 1,000 x 10,000 x 200 | unfiltered check of the many-trait path | |
| traits100k, traits1m | 1,000 x 100,000 / 1,000,000 x 2,000 | maxP 1e-5, genotypes identical to medium / large | |

Every dataset directory keeps a `checksums.sha256` of its files. The Ames panel and the Tripsacum
set are not available offline, so the seeded panels stand in for them.

### FastAssociation and the #247 baseline

1,000 x 1,000,000 x 3, maxP 1, all 3M tests reported. TASSEL 5 is FastMultithreadedAssociationPlugin.

| Threads | TASSEL 5 compute | TASSEL 6 compute | TASSEL 6 GLM additive compute | TASSEL 5 e2e | TASSEL 6 e2e | TASSEL 6 GLM additive e2e |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 82.2 s | 41.1 s | 191.1 s | 124.2 s | 86.2 s | 296.4 s |
| 2 | 41.7 s | 26.0 s | 119.5 s | 64.3 s | 74.8 s ! | 208.5 s |
| 4 | 19.5 s | 17.6 s | 64.1 s | 35.9 s | 59.9 s | 165.4 s |
| 8 | 19.6 s | 12.1 s | 38.4 s | 40.9 s | 58.1 s | 150.1 s |
| 16 | 17.7 s | 9.4 s ! | 23.5 s | 33.0 s ! | 53.8 s | 142.9 s |
| 32 | 20.0 s | 8.1 s ! | 17.3 s | 36.2 s | 55.1 s | 137.0 s |
| 64 | 17.6 s | 7.7 s | 14.7 s | 31.7 s | 53.0 s | 130.5 s |

The #247 comparison of 11 TASSEL 5 testers against 12 TASSEL 6 workers falls between the 8 and 16
rows here. TASSEL 5 stops scaling at 4 testers. TASSEL 6 keeps going to about 32 workers, and its
compute is 2.3x faster at 64. TASSEL 6's read of the HapMap, outside the compute timer, takes
11 to 14 s.

**End to end, TASSEL 6 loses from 2 threads up.** At 64 threads, TASSEL 5 spends 14 s outside its
compute time: reading and writing. TASSEL 6 spends 45 s for FastAssociation and 116 s for GLM
additive, of which reading is 11 to 14 s. The rest is writing the report. In the code, every full-precision
double goes through an exact big-decimal round-trip check (`shortestRoundTrip` in
`table/ShortestDecimal.kt`), even though JDK 19 and later already print the shortest form. Writing
also happens on the scan's driver coroutine, between site blocks, so formatting and compute never
overlap. This is a follow-up, not part of #206.

Larger cohorts, 64 threads:

| Taxa | TASSEL 5 compute | TASSEL 6 compute | TASSEL 6 GLM additive compute | TASSEL 5 e2e | TASSEL 6 e2e | Peak RSS T5 / T6 / GLM additive (compute) |
|---:|---:|---:|---:|---:|---:|---|
| 1,000 | 17.6 s | 7.7 s | 14.7 s | 31.7 s | 53.0 s | 17 / 8 / 24 GiB |
| 3,000 | 114.2 s | 16.1 s | 27.9 s | 225.6 s | 81.0 s | 42 / 11 / 64 GiB |
| 5,000 | 212.2 s ! | 23.6 s ! | 39.3 s | 373.8 s (2 runs) | 111.2 s | 79 / 26 / 86 GiB |
| 10,000 | hung | 43.0 s ! | 67.3 s | 746.8 s (warm-up only) | 222.5 s | - / 53 / 132 GiB |
| 25,000 | not run | 109.6 s (1 run) | 178.6 s (1 run) | not run | 431.3 s (1 run) | - / 92 / 262 GiB |

From 3,000 taxa up, TASSEL 6 is 7x to 9x faster in compute and about 3x faster end to end. TASSEL 5
hung twice at 64 testers:
- At 5,000 taxa, the third end-to-end run had all 64 testers and the report thread print
  "finished", but it had written 88,041 of 3M rows and did not exit for 6 hours.
- At 10,000 taxa, the compute run printed nothing in 6 hours, while its warm-up end-to-end run had
  finished in 747 s.

So TASSEL 5 was not run at 25,000 taxa. At 25,000 taxa TASSEL 6's GLM additive path peaks at
262 GiB and FastAssociation at 92 GiB. Why GLM needs that much was not investigated.

### Many traits

1,000 taxa, 2,000 traits, maxP 1e-5, streamed reports. traits100k keeps 18,133 rows and traits1m
keeps 36,343.

| Set | Threads | TASSEL 5 compute | TASSEL 6 compute | TASSEL 5 e2e | TASSEL 6 e2e | TASSEL 6 GLM additive e2e |
|---|---:|---:|---:|---:|---:|---:|
| traits100k | 1 | 481.8 s (1 run) | 386.6 s (1 run) | | | |
| traits100k | 4 | 141.8 s (1 run) | 123.8 s (1 run) | | | |
| traits100k | 16 | 82.7 s (1 run) | 122.6 s (1 run) | | | |
| traits100k | 64 | 29.0 s | 75.6 s ! (61.5 to 96.0) | 38.4 s | 90.1 s | 886.1 s |
| traits1m | 64 | 327.3 s (1 run) | 814.8 s (1 run) | 383.0 s (1 run) | 695.4 s (1 run) | 9,088 s (1 run) |

**With 2,000 traits, TASSEL 6 FastAssociation is 2.5x slower than TASSEL 5 at 64 threads.** (No
longer: since #274 it is 5.1x as fast in compute there and 2.8x as a command, see
[FastAssociation's scaling and agreement](#fastassociations-scaling-and-agreement-288).) It
stops scaling at 4 workers, while TASSEL 5 scales to 64. The kernel does a dot product of each
marker with all 2,000 residual columns, a 16 MB matrix, for each marker separately. It also cuts a
block into runs of `max(65,536 / traits, workers)` markers, which is 32 to 64 here, with a
synchronization and a chunk hand-off after each run. Either the memory traffic or the hand-offs, or
both, plausibly limit it. That is a hypothesis from reading the code; a follow-up should profile it.
GLM additive is about 12x slower than TASSEL 6 FastAssociation here, as expected for one QR per
test.

### GLM and MLM

64 threads. Median of 3 unless marked. Kinship construction (`tassel kinship`, Centered IBS) is
timed separately and is not part of any MLM time.

| Set | TASSEL 5 GLM e2e | TASSEL 6 GLM compute / e2e | PLINK 2 `--glm` e2e | Kinship e2e | TASSEL 5 MLM e2e | TASSEL 6 MLM compute (model + test) / e2e | GCTA `--mlma` e2e | TASSEL 6 EachMarker additive e2e | GEMMA `-lmm 1` e2e |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| tutorial | 2.8 s | 0.12 / 3.5 s | not run | 1.6 s | 28.8 s | 0.48 (0.26 + 0.22) / 5.4 s | not run | 14.4 s | not run |
| small | 3.1 s | 0.25 / 3.2 s | 0.09 s | 1.8 s | 23.4 s | 0.64 (0.42 + 0.23) / 5.7 s | 15.9 s | 8.6 s | 12.1 s |
| medium | 94.4 s | 2.7 / 28.7 s | 0.32 s | 11.1 s | 9,553 s (1 run) | 66.1 (15.1 + 51.0) / 105.3 s | failed | 465.3 s | 917.0 s |
| large | 927.0 s | 25.6 / 223.8 s | 2.6 s | 78.5 s | over 6 h (1 run) | 565.7 (17.0 + 548.7) / 774.9 s | failed | not run | not run |
| wide | not run (§9) | 73.8 / 316.4 s | 3.1 s | 1,654 s (1 run) | not run (§9) | additive: over 6 h (1 run) | not run | not run | not run |

- TASSEL 6 GLM computes 33x faster than TASSEL 5 on medium and large. End to end the margin is
  3.3x to 4.1x, because of the report cost above. PLINK 2 is 50x to 70x faster than TASSEL 6 GLM
  additive end to end. It reads PLINK binary
  genotypes rather than HapMap, prints six significant digits, and fits only the additive model.
- TASSEL 6 MLM (P3D) is 90x faster than TASSEL 5 on medium. On large, TASSEL 5 did not finish in
  6 hours, and TASSEL 6 took 13 minutes.
- On 5,000 taxa, TASSEL 6's P3D did not finish in 6 hours. The marker test rotates every marker by
  the 5,000 x 5,000 eigenvector matrix, so it costs about 25x the 1,000-taxon run per marker. The
  kinship alone took 28 minutes. Making MLM fast at this size, for example by compressing or
  projecting the kinship, is outside this issue.
- Per-marker REML (`EachMarker`) is 2x faster than GEMMA on medium. It was timed only up to medium,
  where a run takes minutes and not days.
- GCTA's REML failed on medium and large because the traits sit at the h^2 = 1 boundary for this
  kinship. Medium y2 stopped with "more than half of the variance components are constrained". Large
  y1 overflowed to `-nan`. TASSEL 6 fits these null models at the boundary, with a residual variance of 1e-5 of the genetic
  variance. GEMMA's null REML on medium y1 returned `nan`, and so did 99,980 of its 99,984 marker
  tests. On small, GCTA took 15.9 s and GEMMA
  12.1 s.

### Agreement

`association-agree.py` compares the end-to-end reports by (trait, marker). It reports the largest
and median |Δ log10 p|, the largest relative difference of the statistic (F or r²), and how many
pairs fall on different sides of p = 1e-5 and 1e-3.

| Pair | Sets | Pairs compared | Max \|Δ log10 p\| | Crossings |
|---|---|---:|---:|---:|
| TASSEL 6 vs TASSEL 5 FastAssociation | large, cohort3k, traits-check (unfiltered), medium-missing | up to 3.0M per set | 7.6e-12 | 0 |
| same, maxP 1e-5 | traits100k, traits1m | 18,133 and 36,343, identical sets | 3.9e-13 | 0 |
| same, partial TASSEL 5 output | wide, cohort10k | 88,039 and 108,283 | 3.3e-12 | 0 |
| TASSEL 6 GLM additive vs TASSEL 6 FastAssociation | every FastAssociation set but medium-missing | up to 3.0M | 4.8e-10 | 0 |
| TASSEL 6 vs TASSEL 5 GLM | tutorial, small, medium, large | 2,999,607 at large | 2.0e-10 | 0 |
| TASSEL 6 GLM additive vs PLINK 2 | small, medium, large, wide | 2,999,955 at wide | 2.2e-6 | 0 |
| TASSEL 6 vs TASSEL 5 MLM (P3D) | tutorial, small | 8,839 and 8,994 | 6.4e-9 | 0 |
| TASSEL 6 MLM additive vs GCTA, F read as chi-square | small; medium y1 | 8,994; 99,984 | 3.5e-3; 3.7e-2 | 0; 1 at 1e-3 |
| TASSEL 6 EachMarker additive vs GEMMA | small; medium y2, y3 | 8,952; 199,967 | 2.1e-6; 1.1e-5 | 0 |

- **PLINK 2:** its differences are its six printed digits.
- **GCTA:** it uses a Wald chi-square with 1 df, where TASSEL uses F(1, error df). Read as printed,
  the p-values differ by up to 0.56 in log10 on small, with 2 crossings at 1e-5. After converting
  TASSEL's F to chi-square, what remains is GCTA's single-precision arithmetic and REML stopping
  rule.
- **GEMMA:** it printed `nan` for 42 of 8,994 tests on small, where its per-marker REML did not
  converge. On medium y1 its null REML failed, as described above.
- **medium-missing:** GLM and FastAssociation differ there by design, since GLM drops a missing call
  and FastAssociation mean-imputes it. The largest difference is 0.30, with 18 crossings at 1e-3.
- **Matched departures:** TASSEL 5 MLM reports `errordf` 300 where TASSEL 6 reports 294 (plan Q6,
  departure M1).

The JVM, Native, and Wasm builds are checked for agreement by the same commonTest suites on every
target (`./gradlew :tassel-core:allTests` runs jvm, wasmJs, and linuxX64). That includes the
external-tool oracles of #205 (`ExternalToolOracleTest`), the GLM and MLM goldens, and the
FastAssociation reference test. There is no native or Wasm CLI to time yet.

## Association report stages (#276)

This section splits an association run into stages, so the work on report generation (#273) targets
measured costs: how long the analysis takes, and how long formatting, writing, spilling, replaying,
adjusting, and closing the reports take after it. The numbers below are smoke runs on the M5
MacBook Pro, `small` and `medium` only. The `large` baselines belong on the designated benchmark node
(commands under [Reproduce](#reproduce-1)). The raw rows and the full summary are in
[`bench-276/`](bench-276/).

### Instruments

- **`tassel --stage-profile PATH <subcommand>`** writes the run's time by stage as tab-separated
  text. It is off by default. A profile is an `AssociationProfile` in the coroutine context of the
  run, which reaches the operation through the engine's context, so no frozen contract changed. With
  the profile on, every report is byte for byte what it is without one (`StageProfileTest`,
  `AssociationProfileTest`, and the harness's checksums below).
- **`tassel dev association-report-bench`** is the writer-only replay. It runs `glm`, `mlm`, or
  `fast-association` once with its reports streamed to files and keeps every chunk the report streams
  were given. Then, after one discarded warm-up, it writes the same reports again from those chunks
  through the same code, with no analysis in the way. Each replay records its wall time, rows and
  bytes and their rates, the replaying thread's allocation, collections and their time, the heap
  peak, the spill files' bytes (temporary bytes), and its stages. A replay whose bytes differ from the
  run's fails the command.
- **`scripts/bench/run-benchmarks.sh --analysis ...`** has two more modes, both off by default.
  `stages` is the e2e command with `--stage-profile`, written to the e2e run's paths so the two runs'
  reports can be compared byte for byte. The modern header records the output paths. `writer` is the
  replay. `--methods` may name `t6-glm-bh` and `t6-mlm-bh`, the modern report with BH adjustment.
  `--max-p` takes a list. `association-report.py` adds the stage medians, the replays, and the
  on/off comparison. Without `taskset` or `timeout` (macOS) a run is unpinned and unlimited, and off
  Linux x86-64 the external tools are skipped, so the smoke datasets now run on a Mac.

Stages are exclusive. Time in a stage entered inside another counts for the inner one only, so a
run's stages add up to its total.

| Stage | Covers |
|---|---|
| `read` | The CLI reading the input files |
| `align` | Joining genotypes and phenotypes, choosing the traits and fixed effects |
| `analysis` | Designs, null models, marker tests, and the operation's own bookkeeping |
| `collect` | Putting chunks in order, counting records, the `maxP` filter |
| `adjust` | Lambda GC and corrections: keeping p-values, computing the adjustments, indexing the rows of a streamed modern report |
| `table` | Appending to the in-memory table and building it |
| `format` | The text of streamed report rows |
| `write` | Handing that text to a report file: the header, UTF-8 encoding, buffering, the operating system's writes, the flush after each chunk, MLM's residual files |
| `spill` | Writing rows that cannot go to their report yet to spill files |
| `replay` | Appending the spill files at the end, filling in adjusted p-values on the way |
| `close` | Deferred headers, the last flush and close, deleting the spill files |
| `output` | The CLI writing an in-memory result (`--output`): formatting, encoding, and writing together |
| `other` | The CLI's own time outside the other stages |
| `report_io`, `spill_io` | Nested, not stages: the operating system's writes to report and spill files, inside `write`, `spill`, `replay`, `close`, and `output`, with their bytes |

JVM startup comes before the profile. A `stages` run's wall time minus its profile's total is the
startup of that same process.

### Machine

| | |
|---|---|
| Host | MacBook Air, Apple M5: 10 cores (4 performance, 6 efficiency), no fan, 24 GiB |
| OS | macOS 26.6.2 |
| JDK | Temurin 25.0.5.1 (the Gradle toolchain); `-Xms` = `-Xmx`, 4 GiB for `small` and 16 GiB for `medium` |
| TASSEL 6 | candidate `ccbfb71` (this branch's code); baseline `f99a560` (`develop` before it) |
| Threads | 10 (`-XX:ActiveProcessorCount=10`), not pinned: macOS has no `taskset` |
| Runs | One warm-up, then 3 measured runs per mode; a spread over 10% is flagged `!` |
| Inputs | `small` (300 x 3,000 x 3) and `medium` (1,000 x 100,000 x 3), the seed-2026 generator's files of #206: `geno.hmp.txt` `5c810f3abeef...` and `748a3ffe9b45...` (full hashes in `bench-276/environment.tsv`) |

The machine has no fan, so a long run slows as it heats. MLM's 30 to 60 s runs drifted up to 15% over
a method's 16 runs, in run order. That drift is why `stages` reads slower than `e2e` for MLM below.
The two modes ran one after the other, not interleaved. The checks further down interleave their
runs.

### Reproduce

```bash
# smoke, any host: small and medium, TASSEL 6's methods, all four modes, full, sparse, and zero-hit
scripts/bench/run-benchmarks.sh --analysis glm,mlm,fast-association --datasets small,medium \
  --methods t6-glm,t6-glm-bh,t6-mlm,t6-mlm-bh,t6-fast --modes compute,e2e,stages,writer --max-p 1,1e-3,1e-300

# the designated node: opt-in, scratch storage, never shared CI
scripts/bench/run-benchmarks.sh --scratch /local/scratch/tassel-bench --timeout 21600 --threads 64 \
  --analysis glm,mlm,fast-association --datasets large --methods t6-glm,t6-glm-bh,t6-mlm,t6-mlm-bh,t6-fast \
  --modes compute,e2e,stages,writer --max-p 1,1e-3,1e-300

# one profile, or one writer-only replay, by hand
tassel --stage-profile glm.stages.tsv glm -i geno.hmp.txt -i pheno.txt --save-to-file --site-file out/stats.txt
tassel dev association-report-bench --operation glm -i geno.hmp.txt -i pheno.txt --set saveToFile=true \
  --set siteFile=out/stats.txt --set alleleFile=out/genotypes.txt --replay-dir out/replay
```

The thresholds are full (`maxP` 1), sparse (1e-3), and zero-hit (1e-300). At zero-hit no marker
passes. FastAssociation and GLM then write only headers. MLM still writes each trait's null-model row
and the markers with no p, which TASSEL 5's MLM rule keeps. The legacy runs are `t6-glm`, `t6-mlm`, and
`t6-fast` (TASSEL 5's reports). The modern runs, `t6-glm-bh` and `t6-mlm-bh`, write the modern reports
with BH adjustment. Rows are the statistics report's rows. Bytes are every report file's. `startup`
is a `stages` run's wall time minus its profile's total.

### Results on `medium`

Wall times, the medians of 3 measured runs after a warm-up. `compute` is `tassel dev association-bench`
(inputs in memory, no reports), `e2e` and `stages` are the CLI from files to finished reports (`stages`
with the profile), and `writer replay` is a replay alone:

| Report | maxP | Rows | Bytes | compute | e2e | stages | startup | writer replay |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| FastAssociation | 1 (full) | 299,952 | 18,453,825 | 0.34 s ! | 1.65 s | 1.61 s | 0.13 s | 0.46 s ! |
| FastAssociation | 1e-3 (sparse) | 327 | 20,599 | 0.22 s | 0.89 s | 0.91 s | 0.14 s | 0.00 s ! |
| FastAssociation | 1e-300 (zero-hit) | 0 | 29 | 0.22 s ! | 0.80 s | 0.86 s | 0.13 s | 0.00 s ! |
| GLM legacy | 1 (full) | 300,000 | 104,083,701 | 2.28 s ! | 5.63 s | 5.76 s | 0.19 s | 3.96 s |
| GLM legacy | 1e-3 (sparse) | 356 | 123,659 | 1.11 s ! | 2.36 s | 2.30 s | 0.23 s | 0.01 s ! |
| GLM legacy | 1e-300 (zero-hit) | 0 | 173 | 1.00 s | 2.17 s | 2.17 s | 0.22 s | 0.00 s ! |
| GLM modern + BH | 1 (full) | 899,904 | 256,416,035 | 1.75 s ! | 9.97 s | 9.38 s ! | 0.20 s | 8.61 s ! |
| GLM modern + BH | 1e-3 (sparse) | 1,068 | 304,373 | 1.22 s ! | 2.64 s | 2.69 s | 0.22 s | 0.02 s ! |
| GLM modern + BH | 1e-300 (zero-hit) | 0 | 2,423 | 1.08 s | 2.29 s | 2.27 s | 0.20 s | 0.00 s ! |
| MLM legacy | 1 (full) | 300,003 | 114,169,401 | 29.11 s | 35.12 s | 40.08 s | 0.37 s | 5.88 s |
| MLM legacy | 1e-3 (sparse) | 369 | 185,032 | 36.94 s | 35.85 s | 32.58 s | 0.36 s | 0.01 s ! |
| MLM legacy | 1e-300 (zero-hit) | 51 | 64,698 | 28.18 s | 27.15 s | 29.24 s | 0.50 s | 0.01 s ! |
| MLM modern + BH | 1 (full) | 898,698 | 358,029,083 | 35.20 s | 55.90 s | 57.27 s | 0.33 s | 20.63 s |
| MLM modern + BH | 1e-3 (sparse) | 996 | 387,855 | 34.03 s | 32.13 s | 31.19 s | 0.30 s | 0.03 s ! |
| MLM modern + BH | 1e-300 (zero-hit) | 48 | 12,126 | 34.27 s | 32.91 s | 33.52 s | 0.52 s | 0.00 s ! |

The `stages` runs' profiles, as median seconds and share of the median total:

| Report | maxP | Total | read | analysis | format | write | spill | replay | close | adjust | collect | report_io | spill_io |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| FastAssociation | 1 | 1.48 | 0.315 (21%) | 0.495 (34%) | 0.637 (43%) | 0.033 (2%) | 0 | 0 | 0 | 0 | 0.019 (1%) | 0.011 (1%) | 0 |
| FastAssociation | 1e-3 | 0.774 | 0.315 (41%) | 0.430 (56%) | 0.010 (1%) | 0.003 (0%) | 0 | 0 | 0 | 0 | 0.001 (0%) | 0.001 (0%) | 0 |
| FastAssociation | 1e-300 | 0.730 | 0.307 (42%) | 0.406 (56%) | 0 | 0.001 (0%) | 0 | 0 | 0 | 0 | 0.001 (0%) | 0 | 0 |
| GLM legacy | 1 | 5.57 | 0.296 (5%) | 1.32 (24%) | 3.70 (66%) | 0.040 (1%) | 0.055 (1%) | 0.034 (1%) | 0.002 (0%) | 0.031 (1%) | 0.047 (1%) | 0.033 (1%) | 0.029 (1%) |
| GLM legacy | 1e-3 | 2.07 | 0.336 (16%) | 1.53 (74%) | 0.030 (1%) | 0.004 (0%) | 0.015 (1%) | 0 | 0.001 (0%) | 0.042 (2%) | 0.093 (5%) | 0.001 (0%) | 0.004 (0%) |
| GLM legacy | 1e-300 | 1.95 | 0.321 (16%) | 1.48 (76%) | 0.001 (0%) | 0.001 (0%) | 0 | 0 | 0 | 0.039 (2%) | 0.090 (5%) | 0 | 0 |
| GLM modern + BH | 1 | 9.19 | 0.298 (3%) | 1.44 (16%) | 4.99 (54%) | 0.037 (0%) | 0.143 (2%) | 2.03 (22%) | 0.003 (0%) | 0.166 (2%) | 0.067 (1%) | 0.140 (2%) | 0.068 (1%) |
| GLM modern + BH | 1e-3 | 2.47 | 0.340 (14%) | 1.76 (71%) | 0.032 (1%) | 0.003 (0%) | 0.013 (1%) | 0.010 (0%) | 0.003 (0%) | 0.174 (7%) | 0.098 (4%) | 0.003 (0%) | 0.003 (0%) |
| GLM modern + BH | 1e-300 | 2.07 | 0.320 (15%) | 1.49 (72%) | 0 | 0.001 (0%) | 0 | 0 | 0 | 0.164 (8%) | 0.086 (4%) | 0 | 0 |
| MLM legacy | 1 | 39.70 | 0.444 (1%) | 30.09 (76%) | 8.82 (22%) | 0.171 (0%) | 0 | 0 | 0.001 (0%) | 0.046 (0%) | 0.096 (0%) | 0.074 (0%) | 0 |
| MLM legacy | 1e-3 | 32.22 | 0.456 (1%) | 31.51 (98%) | 0.045 (0%) | 0.024 (0%) | 0 | 0 | 0 | 0.053 (0%) | 0.138 (0%) | 0.008 (0%) | 0 |
| MLM legacy | 1e-300 | 28.74 | 0.469 (2%) | 28.08 (98%) | 0.012 (0%) | 0.017 (0%) | 0 | 0 | 0 | 0.040 (0%) | 0.107 (0%) | 0.003 (0%) | 0 |
| MLM modern + BH | 1 | 56.91 | 0.437 (1%) | 30.32 (53%) | 21.38 (38%) | 0.001 (0%) | 0.339 (1%) | 3.92 (7%) | 0.021 (0%) | 0.257 (0%) | 0.129 (0%) | 0.157 (0%) | 0.180 (0%) |
| MLM modern + BH | 1e-3 | 30.89 | 0.453 (1%) | 30.00 (97%) | 0.056 (0%) | 0.001 (0%) | 0.045 (0%) | 0.015 (0%) | 0.001 (0%) | 0.198 (1%) | 0.116 (0%) | 0.001 (0%) | 0.022 (0%) |
| MLM modern + BH | 1e-300 | 33.08 | 0.451 (1%) | 32.25 (97%) | 0.017 (0%) | 0.001 (0%) | 0.012 (0%) | 0.001 (0%) | 0.001 (0%) | 0.189 (1%) | 0.140 (0%) | 0 | 0.004 (0%) |

Writer-only replay of the full reports (the replay with the median wall time):

| Report | maxP | Replay | format | write | spill | replay | close | Rows/s | MiB/s | Allocated | Temporary bytes |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| FastAssociation | 1 | 0.462 s | 0.445 | 0.013 | 0.000 | 0.000 | 0.000 | 648,951 | 38.1 | 2129.0 MiB | 0 |
| GLM legacy | 1 | 3.96 s | 3.82 | 0.025 | 0.062 | 0.030 | 0.001 | 302,973 | 25.1 | 12887.5 MiB | 69,379,696 |
| GLM modern + BH | 1 | 8.61 s | 5.51 | 0.041 | 0.122 | 2.88 | 0.002 | 208,899 | 28.4 | 26848.3 MiB | 168,514,922 |
| MLM legacy | 1 | 5.88 s | 5.75 | 0.107 | 0.000 | 0.000 | 0.004 | 203,997 | 18.5 | 14960.3 MiB | 0 |
| MLM modern + BH | 1 | 20.63 s | 16.04 | 0.000 | 0.213 | 4.29 | 0.006 | 87,164 | 16.6 | 44905.8 MiB | 322,942,052 |

`align`, `table`, and `other` stay under 0.02 s in every run. The small set, every mode's spread, and
the replays of the sparse and zero-hit reports (all under 0.04 s) are in
[`bench-276/report.md`](bench-276/report.md).

### What the stages show

- **With every row written, formatting is the cost.** It is 66% of a legacy GLM run (3.7 of 5.6 s,
  against 1.3 s of analysis). It is 54% of a modern GLM run with BH and 43% of FastAssociation's.
  Even under MLM's 30 s of model fitting it is 22% (legacy) and 38% (modern).
- **Writing bytes is not.** The operating system's writes (`report_io`) take 0.01 to 0.16 s for 18 to
  358 MB, at most 2% of a run.
- **The modern report spills every row and reads it back.** Its header carries each trait's lambda
  GC and its rows the adjusted p-values, so every row goes to a spill file, and `replay` reads it back
  line by line to fill in BH. That takes 2.0 s of 9.2 s for GLM and 3.9 s of 57 s for MLM. Its
  temporary bytes are the rows held back before their adjusted cells are filled in: 169 MB for GLM's
  statistics and 323 MB for MLM's statistics and effects. TASSEL 5's GLM report spills its second and
  third traits: 69 MB, 0.09 s.
- **Allocation is large, and collections are not.** A replay allocates 120 to 130 bytes on its thread
  for each byte it writes: 12.6 GiB for GLM's 104 MB, 43.9 GiB for MLM's modern 358 MB, 2.1 GiB for
  FastAssociation's 18 MB. With a 16 GiB heap that is 1 to 4 young collections and under 30 ms. The
  allocation's cost is in the formatting time, not in GC pauses.
- **Below full output, the analysis is the run.** At sparse and zero-hit, analysis and reading the
  inputs are 85% or more. BH keeps every test's p-value (`adjust`, 0.16 to 0.20 s, against 0.04 s for
  lambda GC alone). For GLM and MLM, the ordering, counting, and filtering (`collect`) take 0.09 to
  0.14 s.
- **The replay agrees with the run.** GLM's writer stages inside the full run add up to 3.83 s, and
  the isolated replay of the same report takes 3.96 s. FastAssociation's are 0.67 s and 0.46 s. The
  replay runs warm, after a discarded pass in the same JVM, so for a short report it is a lower bound
  on the run's writer time.

For #273, number formatting (#278) and row allocation (#279) are the measured costs, and the modern
report's spill and replay comes next. Overlapping the scan with writing (#280) can save at most the
smaller of the two: about 1.3 s of GLM's full 5.6 s, where writing is the larger, and for MLM most of
its 9 to 21 s of formatting, which the 30 s of analysis could cover.

### Checks

**Reports with the profile on and off.** In all 30 configurations (2 datasets x 5 reports x 3
thresholds), every report file of every measured `e2e` and `stages` run has one SHA-256, and every
writer replay wrote its run's bytes ([`bench-276/checksums.tsv`](bench-276/checksums.tsv)). The
interleaved runs under the profile's own cost, below, also wrote one hash per case.

**Compute-only timings with the profile off, against the baseline.** `tassel dev association-bench`
on `medium` at `maxP` 1, with `f99a560` and `ccbfb71` in alternating processes on the same inputs,
heap, and processor count. The first pass ran 3 rounds of baseline then candidate, each process with
a warm-up and 3 timed runs. GLM's first-pass median was pulled up by two single runs of the
candidate at 2.5 s, so a second pass ran 6 rounds, alternating which build went first, each process
with a warm-up and 5 timed runs.

| Operation | Runs each | Baseline median | Candidate median | Candidate / baseline | Mann-Whitney p |
|---|---:|---:|---:|---:|---:|
| FastAssociation | 9 | 0.293 s | 0.291 s | 0.99 | 0.35 |
| GLM, first pass | 9 | 1.112 s | 1.220 s | 1.10 | 0.40 |
| GLM, alternating | 30 | 1.050 s | 1.082 s | 1.03 | 0.88 |
| MLM | 9 | 32.84 s | 32.67 s | 0.99 | 0.83 |

There is no repeatable change. The two builds' interquartile ranges overlap, which build is faster
changes from round to round, and no p is below 0.35. The raw runs are
[`bench-276/compute-only.tsv`](bench-276/compute-only.tsv) and
[`bench-276/compute-only-glm.tsv`](bench-276/compute-only-glm.tsv).

**The profile's own cost when on.** The same `e2e` command without and with `--stage-profile`,
interleaved, into the same paths, on `medium` at `maxP` 1: a warm-up pair, then 4 runs of each
([`bench-276/profile-on-off.tsv`](bench-276/profile-on-off.tsv)).

| Report | Off | On | On / off |
|---|---:|---:|---:|
| GLM legacy | 5.08 s (5.06 to 5.19) | 5.23 s (5.11 to 5.28) | 1.03 |
| GLM modern + BH | 8.40 s (8.27 to 8.91) | 8.42 s (8.38 to 9.17) | 1.00 |
| FastAssociation | 1.52 s (1.51 to 1.54) | 1.51 s (1.50 to 1.53) | 0.99 |

### Not measured here

- **`large` on the designated node.** That is the #247 baseline, where FastAssociation took 53.0 s
  end to end for 7.7 s of compute. The commands are under Reproduce. [End-to-end association report benchmarks (#281)](#end-to-end-association-report-benchmarks-281) has since
  measured it.
- **TASSEL 5 and the external tools.** They have no stage instrumentation, and this issue attributes
  TASSEL 6's own time.
- **The `--output` path.** The CLI profiles writing an in-memory result as `output`, but the
  harness's `e2e` runs stream their reports.
- **A pause.** The session paused after the `medium` sparse runs. The `medium` zero-hit runs of MLM
  and FastAssociation ran afterwards, with the same build and inputs, in a second harness invocation
  (`--max-p 1e-300`).

## JVM decimal conversion (#278)

On the JVM, `table.doubleToString` now returns the JDK's own `Double.toString`. Every full-precision
report cell goes through `doubleToString`: TASSEL 5's `saveToFile`, `mlmOutputFile`, and `writeToFile`
reports, and every modern report. Before this change the JVM took the portable path that wasmJs and
Native still take (`portableDoubleToString`). That path reads Kotlin's digits, checks that no shorter
decimal reads back as the value, and lays the digits out as Java does. For a 16 or 17 digit value
the check expands the value exactly in decimal, and nearly every p-value, statistic, and effect has
16 or 17 digits. On the JVM the check never shortens anything and the layout never changes it.
Since JDK 19, `Double.toString` is the shortest decimal that reads back, the one nearest the value
when two are as short, and TASSEL 6 runs on JDK 25 (ADR-0011). So on the JVM the portable path only
re-derived the JDK's string.

### Same bytes

- **The two paths agree.** `ShortestDecimalJvmTest` requires the JDK, JVM, and portable spellings to
  be the same string for about two million signed values. These are random bit patterns, report-like
  values, signed zero, NaN payloads, the first and last 20,000 subnormals and the first normals,
  every power of two and of ten with 8 neighbours on each side, 5,000 neighbours on each side of both
  layout switches (`0.001` and `1.0E7`), and 500 runs of 256 adjacent doubles. `ShortestDecimalTest`
  holds a JDK 25 table for each of those value classes and checks both functions against it on
  every target.
- **The #277 contracts are unchanged.** `AssociationReportMatrixTest`, `AssociationReportGoldenTest`,
  `AssociationFilesTest`, and the CLI suites pass with the JVM path enabled.
- **The same reports, byte for byte.** Every report of every run below has one hash across both
  builds (the `Same bytes` column). So do the files and standard error of the other commands that
  reach `doubleToString`. Those are the issue's tutorial commands, MLM with
  `--kinship-tolerance 0.01`, GLM permutation thresholds in the modern header, `dev simulate` with
  phenotypes, and kinship matrices with their `SumPk`: 37 files in all. `medium`'s kinship, written by
  each build, is also byte-identical.
- **What does not change.** `floatToString` (matrix cells, phenotype values), `NumberForm.Tassel`
  (`DoubleFormat`), and every non-JVM target keep their code.

### Machine and protocol

The machine is #276's: an Apple M5 MacBook Air (4 performance and 6 efficiency cores, no fan) with
24 GiB, macOS 26.6.2, and Temurin 25.0.5.1. Every JVM got `-Xms16g -Xmx16g
-XX:ActiveProcessorCount=10`, unpinned. The inputs were `medium` (1,000 x 100,000 x 3) at `maxP` 1, so
every row is written; the hashes are #276's and are in
[`bench-278/environment.tsv`](bench-278/environment.tsv). The baseline is `47c4899`, `develop`
before this change, remeasured here. #276's figures are not the baseline. The candidate is this
branch.

`scripts/bench/association-ab.sh` ran the two CLI installs alternately: a discarded warm-up round,
then each round ran both builds, alternating which went first. That gave 5 rounds for FastAssociation
and GLM and 3 for MLM end to end. The writer-only replay got 3 rounds of `association-report-bench
--runs 3`, so 9 replays per build. Mann-Whitney p is exact and two-sided. With every candidate run
below every baseline run, it is the smallest such a sample allows: 0.0079 for 5 against 5, 0.1 for
3 against 3, and 4.1e-5 for 9 against 9. A spread (max minus min over the median) above 10% is
flagged `!`.

### Formatter

`scripts/bench/DecimalFormatBench.java` runs both paths in one JVM, alternating which goes first.
It first checks that every value has the same string on both paths. Then, after 3 warm-up rounds,
it reports the median of 9 rounds, with min to max in parentheses. The report sets are the numeric cells of
the candidate's `medium` reports, the first million of each.

| Values | Portable ns/value | JDK ns/value | Speedup | Portable bytes/value | JDK bytes/value |
|---|---:|---:|---:|---:|---:|
| Uniform p-values | 552 (548 to 556) | 32 (31 to 35) | 17.5x | 3,330 | 104 |
| Log-uniform p, 1e-300 to 1 | 5,424 (5,403 to 5,457) | 33 (33 to 38) | 163x | 13,310 | 104 |
| F statistics, 0 to 1,000 | 534 (531 to 543) | 34 (33 to 39) | 15.6x | 3,282 | 103 |
| Integers (df, counts) | 70 (69 to 73) | 22 (21 to 23) | 3.2x | 482 | 88 |
| FastAssociation report | 303 (299 to 310) | 24 (22 to 25) | 12.6x | 1,685 | 94 |
| GLM `glm_stats` | 419 (411 to 424) | 27 (26 to 30) | 15.2x | 2,306 | 98 |
| GLM modern statistics | 317 (314 to 344) | 25 (24 to 27) | 12.7x | 1,785 | 95 |
| MLM `mlm_statistics` | 481 (474 to 503) | 28 (28 to 28) | 17.1x | 2,714 | 100 |
| MLM modern statistics | 394 (388 to 407) | 25 (25 to 25) | 15.8x | 2,279 | 97 |

The portable path's cost grows with the value's decimal exponent, which the exact expansion has to
cover. That is why p-values near 1e-300 cost ten times what p-values near 0.5 do. The JDK's cost
does not grow with it.

### Writer-only replay

`tassel dev association-report-bench --runs 3`: the same reports written again from the run's
captured chunks, with no analysis. The table gives medians of 9 replays. Bytes are every report
file's.

| Report | Bytes | Baseline | Candidate | Candidate / baseline | `format` stage | Allocated | Young GCs |
|---|---:|---:|---:|---:|---:|---:|---:|
| FastAssociation | 18,453,825 | 0.500 s ! | 0.061 s ! | 0.12 | 0.483 to 0.043 s | 2,144 to 200 MiB | 0 to 0 |
| GLM legacy | 104,083,701 | 2.915 s | 0.420 s ! | 0.14 | 2.765 to 0.283 s | 12,887 to 1,079 MiB | 1 to 0 |
| GLM modern + BH | 256,415,655 | 6.160 s ! | 1.389 s | 0.23 | 4.184 to 0.647 s | 26,869 to 3,795 MiB | 2 to 0 |
| MLM legacy | 114,169,401 | 3.800 s ! | 0.366 s | 0.10 | 3.666 to 0.259 s | 14,960 to 1,176 MiB | 1 to 0 |
| MLM modern + BH | 358,028,893 | 11.337 s ! | 1.883 s ! | 0.17 | 9.002 to 0.805 s | 44,906 to 5,138 MiB | 4 to 0 |

The modern reports' `replay` stage also drops, from 1.76 to 0.55 s (GLM) and from 2.21 to 0.76 s
(MLM), because the adjusted p-values it fills in are formatted too. Writing, spilling, and closing
are unchanged. The modern report's spill and replay now cost as much as its formatting: 0.65 s
against 0.65 s of GLM's 1.39 s replay, and 0.97 s against 0.81 s of MLM's 1.88 s. Allocation is now
11 to 16 bytes for each byte written, against 110 to 137 before. What remains is row text and the
spill round trip, which is #279's subject. Every replay wrote its run's bytes.

### End to end

The CLI from input files to finished reports, with JVM startup and reading the inputs included:

| Report | Runs each | Baseline | Candidate | Candidate / baseline | Mann-Whitney p | Peak RSS, base and candidate |
|---|---:|---:|---:|---:|---:|---:|
| FastAssociation | 5 | 1.46 s (1.33 to 1.51) ! | 0.92 s (0.91 to 0.99) | 0.63 | 0.0079 | 1,835 and 1,282 MiB |
| GLM legacy | 5 | 4.95 s (4.89 to 5.60) ! | 2.28 s (2.19 to 3.27) ! | 0.46 | 0.0079 | 10,336 and 10,310 MiB |
| GLM modern + BH | 5 | 9.03 s (8.18 to 9.31) ! | 3.58 s (3.45 to 4.80) ! | 0.40 | 0.0079 | 10,372 and 10,478 MiB |
| MLM legacy | 3 | 33.42 s (31.11 to 33.73) | 30.54 s (28.25 to 30.66) | 0.91 | 0.1 | 11,520 and 11,550 MiB |
| MLM modern + BH | 3 | 37.69 s (36.99 to 38.28) | 31.24 s (29.74 to 31.80) | 0.83 | 0.1 | 11,544 and 11,216 MiB |

Every candidate run was faster than every baseline run, in every report. Both builds alternated
which ran first, so the machine's drift fell on both. A full GLM report now takes less than half
the time it took. FastAssociation saves 0.5 s of 1.5 s. MLM saves 3 to 6 s under the same 30 s of
model fitting. The `!` spreads follow the run order. The candidate's two slow GLM runs (3.27 s and
4.80 s) each went first in their round. The baseline's GLM runs were slower when they went second
(5.60 s, and 9.03 to 9.31 s for the modern report) than when they went first.

This baseline is faster than #276's figures for the same reports (MLM modern + BH: 37.7 s end to end
and 11.3 s replayed, against 55.9 s and 20.6 s). The formatting code is the same between the two
commits, and a replay allocates the same 44.9 GiB, so the gap is the machine's state on the day,
not code. The interleaving keeps it out of the comparison.

### Reproduce

```bash
# the two CLI installs: the baseline from a worktree at 47c4899, the candidate from this branch
git worktree add --detach ../tassel-base 47c4899
(cd ../tassel-base && ./gradlew :tassel-cli:installDist)
./gradlew :tassel-cli:installDist
# medium's inputs and kinship, as scripts/bench/association.sh makes them; JAVA_HOME names a JDK 25
ab() {
  scripts/bench/association-ab.sh --base ../tassel-base/tassel-cli/build/install/tassel \
    --candidate tassel-cli/build/install/tassel --data build/bench/association/data/medium \
    --out build/bench/ab-278 "$@"
}
ab --mode e2e --rounds 5 --methods fast,glm,glm-bh
ab --mode e2e --rounds 3 --methods mlm,mlm-bh
ab --mode writer --rounds 3 --methods fast,glm,glm-bh,mlm,mlm-bh
python3 -I scripts/bench/association-ab-report.py build/bench/ab-278
# the formatter, with the numeric cells of any reports named
java -Xms4g -Xmx4g -cp "tassel-cli/build/install/tassel/lib/*" scripts/bench/DecimalFormatBench.java 9 REPORT...
```

The raw rows are [`bench-278/e2e.tsv`](bench-278/e2e.tsv), [`bench-278/writer.tsv`](bench-278/writer.tsv)
(one row per replay), and [`bench-278/writer-runs.tsv`](bench-278/writer-runs.tsv) (one per
process). The formatter output is [`bench-278/format-bench.txt`](bench-278/format-bench.txt), and
the generated summary is [`bench-278/report.md`](bench-278/report.md).

### Not measured here

- **`large` on the designated node.** These are smoke runs on `medium`. The same commands with
  `large`'s inputs, `--heap 32g`, and `--threads 64` are the node's. [End-to-end association report benchmarks (#281)](#end-to-end-association-report-benchmarks-281)
  has since measured it.
- **wasmJs and Native.** They keep the portable path, so nothing there changed.
- **`floatToString`.** On the JVM it re-lays out `Float.toString`, which is already Java's layout. A
  kinship matrix of 1,000 taxa is a million cells, and its time was not measured here.



## Report rows and spill files (#279)

After #278, formatting a full report was mostly copying text around it. Every row was built as a
list of strings. Every chunk's rows became one string, which was copied into the file's buffer and
copied again to be encoded. The modern statistics report read every spilled row back as a string
and rebuilt it around its adjusted p-values. This change removes those copies:

- **Rows are spelled cell by cell into the file's buffer.** Each row function (`glmStatisticsRow`,
  `modernRow`, `mlmMarkerRow`, `fastAssociationRow`, and the rest) gives its cells one at a time to
  `Cells`. A front end's table gets them as a list (`glmStatisticsCells` and the rest keep their
  results). A streamed report appends them, tab separated, to its file's `RowText`, which holds at
  most 8,192 characters plus the row being written, and encodes them into the file when full. The
  modern report's lowercase enum names are spelled once, not once per row.
- **A GLM chunk is written trait by trait.** A chunk lists every trait marker by marker, and TASSEL
  5's reports list trait by trait. The chunk's rows are indexed by trait, a few integers per row, and
  each trait's rows go to its segment in turn. A report keeps at most one spill file open, and a
  segment with no rows opens none.
- **BH's adjusted p-values are filled in from bytes.** `replayRows` reads the spill file 64 KiB at a
  time, counts tab bytes to the empty `p_adjusted` cell, and writes the row's bytes around the two
  new cells. Before, every row was read back with `readLine` and rebuilt with `substring` and
  concatenation.

The spill files themselves are unchanged. They hold the same bytes, and they are still opened and
closed once per chunk and segment. The flush after each chunk is unchanged as well. Both were
measured and neither is a cost here (see Files and writes below).

### What the profiles showed

The baseline's writer-only replays, under JFR allocation sampling, split what the report streams
allocated on the main thread as follows. The candidate's are beside them.

| Report | Formatter (`Double.toString`) | Text copies: chunk strings and buffer growth | Per-row lists, `Integer.toString`, `lowercase` | BH replay: a string per spilled row | Candidate: formatter |
|---|---:|---:|---:|---:|---:|
| FastAssociation | 27% | 38% | 35% | | 100% |
| GLM legacy | 57% | 12% | 32% | | 99% |
| GLM modern + BH | 24% | 32% | 17% | 26% | 97% |
| MLM modern + BH | 28% | 22% | 19% | 29% | 98% |

Everything the writers allocated for themselves is gone. What remains is the formatter's own two
arrays per value, plus 1.5 to 3% for BH's bookkeeping (`StreamedAdjustments.add`). Reopening the
spill files was 106 opens for GLM's two legacy reports and 154 for MLM's two modern ones, at tens of
microseconds each. That is too small to change.

### Same bytes

- **Every report of every run.** In the A/B runs below, every report file has one hash across both
  builds and every round, end to end and replayed. So do the single profiled runs under Files and
  writes.
- **The contracts.** The #277 suite (`AssociationReportMatrixTest`, `AssociationReportCleanupTest`,
  `AssociationReportMatrixCliTest`) passes unchanged, as do the goldens and `AssociationFilesTest`.
- **New tests.** `AssociationReportBuffersTest` streams a synthetic four-trait scan through every
  stream with buffers of one character and one byte, odd sizes, and the defaults. Its names are not
  ASCII, it has a trait TASSEL 5 does not report, and one chunk has no rows. Every size writes the
  in-memory writers' bytes for GLM and FastAssociation, and the same bytes for MLM. Breaking the
  replay by one byte fails this suite and the #277 matrix.

### Machine and protocol

The machine is #278's: an Apple M5 MacBook Air (4 performance and 6 efficiency cores, no fan) with
24 GiB, macOS 26.6.2, and Temurin 25.0.5.1. Every JVM got `-Xms16g -Xmx16g
-XX:ActiveProcessorCount=10`, unpinned. The inputs are `medium` at `maxP` 1, with the same hashes
as #276 and #278 ([`bench-279/environment.tsv`](bench-279/environment.tsv)).

The baseline is `2d2947f`. That is `develop` (`ebca95c`) plus this branch's first commit, which only
counts opened files and allocation per row, so both builds report them. Its report code is
`develop`'s. The candidate is `0fabaa7`. `scripts/bench/association-ab.sh` ran them alternately
after a discarded warm-up round. That gave 3 writer rounds of `association-report-bench --runs 3`
(9 replays per build), and 5 rounds end to end for FastAssociation and GLM, 3 for MLM. Mann-Whitney
p is exact and two-sided. A spread above 10% is flagged `!`.

### Writer-only replay

`tassel dev association-report-bench --runs 3` writes the same reports again from the run's
captured chunks, with no analysis. The table gives medians of 9 replays.

| Report | Bytes | Baseline | Candidate | Candidate / baseline | Mann-Whitney p | Allocated | Bytes allocated per row | Per byte written |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| FastAssociation | 18,453,825 | 0.059 s ! | 0.048 s ! | 0.82 | 0.00016 | 200 to 60 MiB | 699 to 208 | 11.4 to 3.4 |
| GLM legacy | 104,083,701 | 0.410 s | 0.350 s | 0.85 | 4.1e-5 | 1,079 to 454 MiB | 943 to 397 | 10.9 to 4.6 |
| GLM modern + BH | 256,415,655 | 1.404 s | 1.037 s | 0.74 | 4.1e-5 | 3,815 to 903 MiB | 2,224 to 526 | 15.6 to 3.7 |
| MLM legacy | 114,169,401 | 0.373 s ! | 0.305 s | 0.82 | 4.1e-5 | 1,176 to 461 MiB | 1,028 to 403 | 10.8 to 4.2 |
| MLM modern + BH | 358,028,893 | 1.717 s ! | 1.300 s | 0.76 | 4.1e-5 | 5,138 to 1,383 MiB | 2,996 to 807 | 15.0 to 4.1 |

In GLM, MLM, and both modern reports, every candidate replay was faster than every baseline replay.
p = 4.1e-5 is the smallest 9 against 9 allows. FastAssociation's ranges overlap (0.052 to 0.065 s
against 0.045 to 0.055 s). No replay of either build collected garbage. The stages, median seconds:

| Report | `format` | `spill` | `replay` | `write` |
|---|---:|---:|---:|---:|
| FastAssociation | 0.042 to 0.034 | | | 0.013 to 0.014 |
| GLM legacy | 0.275 to 0.238 | 0.048 to 0.051 | 0.035 to 0.034 | 0.025 to 0.023 |
| GLM modern + BH | 0.644 to 0.438 | 0.107 to 0.112 | 0.560 to 0.435 | 0.035 to 0.034 |
| MLM legacy | 0.266 to 0.222 | | | 0.084 to 0.081 |
| MLM modern + BH | 0.783 to 0.562 | 0.206 to 0.223 | 0.651 to 0.494 | 0.000 to 0.000 |

`format` and `replay` drop. `spill` rises by up to 8% (0.017 s for MLM), because spilled rows now
reach their file in 8,192-character pieces rather than a chunk at a time. Larger buffers do not
recover it. Candidates built with 32,768 and 65,536 characters, replayed interleaved with this one
(15 replays each), had medians within 2 to 5% of it in every stage, the spill stage within 0.01 s.
So the buffer stays at the smallest of the three.

The replay of the modern statistics is still 0.44 to 0.49 s. Its CPU samples split into formatting
the two adjusted cells (23 to 37%), BH's binary search for each row's adjusted value
(`Log10PAdjustment.indexOf`, 20 to 27%), and finding the newlines and tabs (19 to 39%). Merging the
search for the tabs with the search for the newline would save about a third of the last of these,
roughly 5% of a replay. It was left out.

### End to end

The CLI from input files to finished reports, JVM startup and reading the inputs included:

| Report | Runs each | Baseline | Candidate | Candidate / baseline | Mann-Whitney p | Peak RSS, base and candidate |
|---|---:|---:|---:|---:|---:|---:|
| FastAssociation | 5 | 0.99 s (0.93 to 1.02) | 0.93 s (0.86 to 1.04) ! | 0.94 | 0.45 | 1,283 and 1,276 MiB |
| GLM legacy | 5 | 2.70 s (2.58 to 2.89) ! | 2.66 s (2.46 to 3.06) ! | 0.99 | 0.55 | 10,309 and 10,294 MiB |
| GLM modern + BH | 5 | 3.68 s (3.64 to 3.91) | 3.41 s (3.34 to 3.55) | 0.93 | 0.0079 | 10,486 and 10,324 MiB |
| MLM legacy | 3 | 29.02 s (28.99 to 29.34) | 29.34 s (29.21 to 30.27) | 1.01 | 0.3 | 12,884 and 12,950 MiB |
| MLM modern + BH | 3 | 31.30 s (31.20 to 31.43) | 30.91 s (30.52 to 31.03) | 0.99 | 0.1 | 12,877 and 12,900 MiB |

Only GLM modern + BH improves repeatably end to end: every candidate run beat every baseline run, by
0.27 s. MLM modern + BH also separates, as far as 3 runs each can (p = 0.1 is their smallest), by
0.39 s of 31 s. For FastAssociation and GLM legacy, the 0.01 to 0.06 s the replay saves is inside
the runs' spread. MLM legacy is within its spread too, and neither direction repeats. Peak RSS does
not change: the heap is set, and what the writers allocate is short-lived.

### Files and writes

One `--stage-profile` run per build and report, end to end, on `medium` at `maxP` 1
([`bench-279/stage-profile.tsv`](bench-279/stage-profile.tsv)), with the replays' counts beside it:

| Report | Temporary (spill) bytes | Files opened (replay) | Most open at once | Hand-offs to spill files | Hand-offs to report files |
|---|---:|---:|---:|---:|---:|
| FastAssociation | 0 | 1 | 1 | 0 | 76 to 2,294 |
| GLM legacy | 69,379,696 | 106 | 3 | 300 to 8,602 | 8,622 to 12,777 |
| GLM modern + BH | 168,514,922 | 28 | 3 | 75 to 20,385 | 24,492 to 9,572 |
| MLM legacy | 0 | 5 | 3 | | |
| MLM modern + BH | 322,942,052 | 154 | 3 | 450 to 39,175 | 43,445 to 11,222 |

Temporary bytes, files opened, and the most open at once are the same in both builds. A hand-off is
one call from kotlinx-io's buffered sink to the file, counted by the profile's `spill_io` and
`report_io`. Each carries one or more 8 KiB segments, and the file sink writes a segment at a time,
so the system's writes follow the bytes in both builds. What changed is how often the buffer is
handed on. Rows now reach their file in pieces of about 8,192 characters as they are written, where
a chunk's rows used to go at once. The BH replay hands on 64 KiB at a time, where it used to hand on
each row's text as it went.

**Bounded buffers.** A streamed report now holds, per open file, at most 8,192 characters of text
plus the row being written, or a whole header, which goes in at once. A replay holds a 64 KiB
window, which grows only for a row longer than that, and the rows collected for the next write, at
most 64 KiB plus a row. A GLM stream also holds three integers per row of TASSEL 5's reports in the
chunk at hand, reused from chunk to chunk. None of these depend on how many rows a report has.
`AssociationReportBuffersTest` checks the high-water marks at 100 and 1,000 markers and at 4 and 8
traits. The most open files stay at five for four GLM reports: four temporary files and one spill
file.

**What BH keeps is apart from that, and unchanged.** For exact BH and lambda GC, a streamed modern
report keeps 12 bytes per row (each row's family and `log10 p`, `StreamedAdjustments`). The
collector keeps 8 bytes per counted test under BH, and 8 per (trait, marker) for lambda GC,
until the end. `ReportWriterMemoryTest` streams 155 MiB of GLM reports with BH from a synthetic
scan (4 traits, 60,000 markers, 1.19 million rows) in a child JVM with a 48 MB heap. The child runs
in 20 MB and runs out of memory in 16 MB. Most of those 20 MB are BH's arrays, about 9 MiB and up to
twice that while they grow.

### Reproduce

```bash
# the two CLI installs: the baseline from a worktree at 2d2947f, the candidate from this branch
git worktree add --detach ../tassel-base 2d2947f
(cd ../tassel-base && ./gradlew :tassel-cli:installDist)
./gradlew :tassel-cli:installDist
# medium's inputs and kinship, as scripts/bench/association.sh makes them; JAVA_HOME names a JDK 25.
# association-ab.sh runs each build from its own directory, so give it absolute paths.
ab() {
  scripts/bench/association-ab.sh --base "$PWD/../tassel-base/tassel-cli/build/install/tassel" \
    --candidate "$PWD/tassel-cli/build/install/tassel" --data "$PWD/build/bench/association/data/medium" \
    --out build/bench/ab-279 "$@"
}
ab --mode writer --rounds 3 --methods fast,glm,glm-bh,mlm,mlm-bh
ab --mode e2e --rounds 5 --methods fast,glm,glm-bh
ab --mode e2e --rounds 3 --methods mlm,mlm-bh
python3 -I scripts/bench/association-ab-report.py build/bench/ab-279 --writer-tsv writer.tsv
# allocation by site: any replay above with JFR on
JAVA_OPTS="-Xms16g -Xmx16g -XX:StartFlightRecording=settings=profile,filename=rec.jfr" \
  tassel dev association-report-bench ...
jfr print --json --stack-depth 30 --events jdk.ObjectAllocationSample rec.jfr
```

The raw rows are [`bench-279/e2e.tsv`](bench-279/e2e.tsv),
[`bench-279/writer.tsv`](bench-279/writer.tsv) (one row per replay, with allocation per row, spill
bytes, opens, and the most open at once), and [`bench-279/writer-runs.tsv`](bench-279/writer-runs.tsv)
(one per process). The generated summary is [`bench-279/report.md`](bench-279/report.md).

### Not measured here

- **`large` on the designated node.** These are smoke runs on `medium`. The same commands with
  `large`'s inputs, `--heap 32g`, and `--threads 64` are the node's. [End-to-end association report benchmarks (#281)](#end-to-end-association-report-benchmarks-281)
  has since measured it.
- **wasmJs and Native.** They run the same writer code, and their tests pass. Their timings were not
  taken: the browser writes no streamed reports, and there is no native CLI yet.
- **Many traits.** With 2,000 traits (`traits100k`), a GLM chunk has 2,000 segments, and its spill
  files are opened once per chunk and trait, as before. The baseline kept every trait's text for
  the chunk until the chunk's end. This change keeps one row's worth per open file. Neither was
  timed at that size.


## Overlapped report writing (#280)

Up to #279, the scan's own coroutine wrote every chunk's reports between site blocks. It formatted
the rows, spilled them, and, for modern reports with BH, replayed them at the end. No block was
scanned meanwhile. On the JVM, a report writer can now run beside the scan instead.

- **Hand-off.** `ReportWriter` (`commonMain`) takes each chunk after the `maxP` filter, in the
  order the ordered sink releases them, through a rendezvous `Channel`. One coroutine on a
  dispatcher of its own writes them in turn to the run's `ReportStream`. On the JVM that
  dispatcher is `Dispatchers.IO.limitedParallelism(1)`, a thread apart from the workers on
  `Dispatchers.Default`. The scan suspends in the hand-off until the writer has taken the chunk,
  so a slow writer holds the scan back and never queues chunks.
- **Finish.** After the scan, the collector closes the channel and runs its own adjustments while
  the writer drains. The stream's `finish` then runs on the writer's dispatcher: BH's replay, the
  summaries, and moving the reports into place.
- **Failure.** The scan and the writer share one `coroutineScope`. If the scan fails or is
  cancelled, even while it waits to hand over a chunk, the writer is cancelled. If the writer
  fails, the scan is cancelled at its next suspension and the run fails with the writer's error.
  The scope ends only once both have stopped, and only then does the run discard the stream. So
  nothing is written after the discard and no job outlives the run. The sink contract
  (`AssociationSink`, `ReportStream`) is unchanged.
- **Choosing.** A `ReportWriting` coroutine context element picks the path for a run:
  `ReportWriting.synchronous` or `ReportWriting.overlapped(dispatcher)`. The CLI's root option
  `--report-writer sync|overlapped` sets it. Without one, GLM and MLM overlap on the JVM and
  FastAssociation does not (see Decision below). wasmJs and Native have no writer dispatcher and
  always write synchronously.
- **Profile.** `--stage-profile` adds `wait`, the time the run spends waiting for its writer to
  take a chunk or to finish. It also adds a `writer_<stage>` line, of kind `writer`, for each of
  the writer's own stages. Those overlap the run's stages and are not part of its total.

### Memory bound

At most two chunks past the `maxP` filter are in flight: the one being written and the one being
handed over. The scan builds no other while it waits. The synchronous path holds one.

- **FastAssociation.** A chunk stays within `max(chunkRecords, workers x traits)` records
  (`chunkRecords` 65,536 by default, unchanged), so at most twice that is in flight.
- **GLM and MLM.** Two site blocks' records and effects (4,096 markers a block by default).
- **Size per record.** An `AssociationRecord` holds 24 doubles, 10 integers and about 17
  references, about 300 bytes of its own on the JVM, and shares its strings. On `medium`, two
  FastAssociation chunks are about 38 MiB, and two GLM blocks of 3 traits about 7 MiB plus their
  effects.
- **What doesn't change.** The writers' buffers (#279) are the same on both paths, and what BH and
  lambda GC keep is apart from both.

`ReportWriterMemoryTest` streams 155 MiB of GLM reports with BH both ways in a child JVM with a
48 MB heap. Both paths run in 18 MB and run out of memory in 16 MB. End to end below, the
overlapped path's median peak RSS is at most 12 MiB above the synchronous path's (FastAssociation),
and for GLM modern + BH up to 1 GiB below it.

### Same bytes and the failure matrix

- **Every report of every run.** Every report file has one hash across both paths and every round
  below, profiled runs included.
- **The #277 matrix, on both paths.** `AssociationFilesTest` and `AssociationReportCleanupTest`
  run as before with `ReportWriting.synchronous`, and again as `OverlappedAssociationFilesTest`
  and `OverlappedAssociationReportCleanupTest` with a writer, on every target. On wasmJs and
  Native the tests' writer runs on `Dispatchers.Default`, since neither has a writer dispatcher.
- **`ReportWriterTest`, in virtual time.** It covers:
  - a writer slower than the scan, which loses, duplicates and reorders no row;
  - at most two chunks in flight, with the scan going on while the writer writes;
  - cancellation while the run waits for its writer, and before the writer has started;
  - a writer that fails, and a scan that fails while the writer writes;
  - `finish` failing on both paths;
  - the profile's `wait` and `writer_*` stages.
- **`ReportWriterStressTest` (JVM).** It runs 150 trials on real threads, with a writer that
  sleeps. Each trial finishes, fails in the writer, the scan or `finish`, or is cancelled at a
  random point, under a 30-second deadline. The test records any concurrent write, write after
  the discard, out-of-order chunk, or finish or discard while the writer is busy. It also checks
  that no child job is left. None was found.
- **`ReportWriterCliTest`.** It writes GLM, MLM and FastAssociation reports with no flag, with
  `--report-writer sync` and with `--report-writer overlapped`, and gets the same bytes. It also
  checks that a run refused for a report path leaves the directory as it was either way.

### Machine and protocol

The machine is an Apple M2 Max (8 performance and 4 efficiency cores) with 64 GiB, macOS 27.2.1,
and Temurin 25.0.4.1. It is not #279's M5, so these times aren't comparable with #279's. Every
JVM got `-Xms16g -Xmx16g`, and both arms the same `-XX:ActiveProcessorCount` and `--max-threads`. macOS cannot pin
cores, so the runs were not pinned. The inputs are `medium` at `maxP` 1, with the same hashes as
#276 to #279 ([`bench-280/environment.tsv`](bench-280/environment.tsv)).

Both arms are one install of this branch: the baseline runs `tassel --report-writer sync`, the
candidate `tassel --report-writer overlapped`. `scripts/bench/association-ab.sh` ran them
alternately, the arm that runs first alternating by round, after a discarded warm-up round.
Mann-Whitney p is exact and two-sided. A spread above 10% is flagged `!`.

**Equal CPU budgets.** A whole-machine budget is 12 workers on 12 cores. There, the writer's
thread competes with the workers for the same cores, so the two arms have the same CPU. This is
the default worker count here and the one the decision rests on. A budget of 10 workers is also
shown. It leaves the writer two idle cores, so it shows what overlap gains when a machine has
cores to spare.

The two campaigns' timed runs and their `--stage-profile` runs were separate. Nothing below is
inferred by subtraction.

### End to end

The CLI from input files to finished reports, JVM startup and reading the inputs included. Each
cell gives the median, with the range in parentheses.

| Report | Workers | Runs each | Synchronous | Overlapped | Overlapped / sync | Mann-Whitney p | Rounds overlapped won |
|---|---:|---:|---:|---:|---:|---:|---:|
| FastAssociation | 12 | 5 | 1.28 s (1.19 to 1.33) ! | 1.22 s (1.16 to 1.41) ! | 0.95 | 0.42 | 4 of 5 |
| FastAssociation | 12 | 8 more | 1.25 s (1.22 to 1.35) ! | 1.16 s (1.10 to 1.32) ! | 0.93 | 0.034 | 6 of 8 |
| GLM legacy | 12 | 5 | 2.94 s (2.88 to 2.97) | 2.40 s (2.37 to 2.48) | 0.82 | 0.0079 | 5 of 5 |
| GLM modern + BH | 12 | 5 | 4.20 s (4.12 to 4.23) | 3.40 s (3.32 to 3.52) | 0.81 | 0.0079 | 5 of 5 |
| MLM legacy | 12 | 5 | 21.16 s (21.00 to 21.77) | 20.57 s (20.30 to 21.30) | 0.97 | 0.095 | 4 of 5 |
| MLM legacy | 12 | 8 more | 20.68 s (20.57 to 20.92) | 20.25 s (20.05 to 20.46) | 0.98 | 0.00016 | 8 of 8 |
| MLM modern + BH | 12 | 5 | 22.74 s (22.63 to 23.29) | 21.92 s (21.84 to 22.39) | 0.96 | 0.0079 | 5 of 5 |
| FastAssociation | 10 | 5 | 1.30 s (1.26 to 1.31) | 1.18 s (1.16 to 1.24) | 0.91 | 0.0079 | 5 of 5 |
| GLM legacy | 10 | 5 | 2.98 s (2.90 to 3.15) | 2.47 s (2.44 to 2.52) | 0.83 | 0.0079 | 5 of 5 |
| GLM modern + BH | 10 | 5 | 4.30 s (4.24 to 4.34) | 3.37 s (3.27 to 3.47) | 0.78 | 0.0079 | 5 of 5 |
| MLM legacy | 10 | 3 | 21.95 s (21.72 to 21.98) | 21.55 s (21.32 to 21.79) | 0.98 | 0.2 | 3 of 3 |
| MLM modern + BH | 10 | 3 | 23.50 s (23.28 to 23.60) | 22.40 s (22.29 to 22.46) | 0.95 | 0.1 | 3 of 3 |

How the results break down:

- **GLM.** Both reports are faster in every round at both budgets: 0.54 s of 2.9 s for legacy
  and 0.80 s of 4.2 s for modern + BH at 12 workers.
- **MLM modern + BH.** Faster in every round at both budgets, by 0.82 s of 22.7 s at 12.
- **MLM legacy.** Its first five whole-machine rounds did not separate (p 0.095). Eight more
  rounds did: every overlapped run beat every synchronous run, by 0.43 s of 20.7 s. That makes 12
  of 13 paired rounds at 12 workers.
- **FastAssociation.** Faster in every round with cores to spare, but at 12 workers it won 10 of
  13 paired rounds. Its spread was above 10% in both arms, and its first five rounds did not
  separate (p 0.42).

Median peak RSS was 1,258 to 1,286 MiB for FastAssociation, 9,263 to 10,330 MiB for GLM, and
12,905 to 13,042 MiB for MLM, on both paths. Most of it is the 16 GiB heap the JVM was given.

### Stages

One `--stage-profile` run per arm, report and round, separate from the timed runs. The table gives
median seconds at 12 workers over 2 rounds. The 3 rounds at 10 workers agree with it and are in
[`bench-280/report.md`](bench-280/report.md). The writer's stages (`writer_*`) are the overlapped
run's, apart from its total.

| Report | Path | Total | `analysis` | `wait` | `format` | `spill` | `replay` | `write` |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| FastAssociation | sync | 1.172 | 0.629 | | 0.059 | | | 0.044 |
| FastAssociation | overlapped | 0.973 | 0.534 | 0.002 | writer 0.084 | | | writer 0.059 |
| GLM legacy | sync | 2.660 | 1.504 | | 0.457 | 0.086 | 0.043 | 0.064 |
| GLM legacy | overlapped | 2.230 | 1.660 | 0.069 | writer 0.786 | writer 0.204 | writer 0.042 | writer 0.102 |
| GLM modern + BH | sync | 3.875 | 1.508 | | 0.779 | 0.202 | 0.631 | 0.057 |
| GLM modern + BH | overlapped | 3.142 | 1.637 | 0.863 | writer 1.134 | writer 0.326 | writer 0.633 | writer 0.061 |
| MLM legacy | sync | 20.823 | 19.519 | | 0.393 | | | 0.149 |
| MLM legacy | overlapped | 20.199 | 19.430 | 0.004 | writer 0.615 | | | writer 0.236 |
| MLM modern + BH | sync | 22.454 | 19.481 | | 0.946 | 0.357 | 0.730 | 0.003 |
| MLM modern + BH | overlapped | 21.355 | 19.701 | 0.768 | writer 1.457 | writer 0.698 | writer 0.758 | writer 0.003 |

What the stages show:

- **The overlapped run waits little, apart from BH's replay.** Legacy reports wait 0.07 s or
  less. Modern + BH waits 0.77 to 0.86 s, most of it for BH's replay at the end, which needs
  every row's p-value and so cannot overlap the scan.
- **The writer's own stages take longer beside the scan.** GLM's `format` rises from 0.46 to 0.79
  s and `spill` doubles. MLM legacy's `format` rises from 0.39 to 0.62 s. The writer shares cores
  and memory bandwidth with the workers.
- **The scan slows a little.** GLM's `analysis` rises by 0.13 to 0.16 s.
- **The gain is what the scan no longer waits for, less those costs.** For FastAssociation, the
  writer's work is about 0.1 s of a 1.2 s run, which is inside the run's spread. The 0.1 s drop
  in its `analysis` in the table is that spread, not the writer.

### Decision

Overlap is the default where it was repeatably faster with the whole machine:

- **GLM and MLM overlap** by default on the JVM. Both GLM reports and MLM modern + BH separated
  in every round. MLM legacy separated across 13 rounds.
- **FastAssociation stays synchronous.** The simpler path keeps one chunk in flight instead of
  two, and the most overlap can save is its writer's 0.1 s, about the run's spread.
  `--report-writer overlapped` turns it on for a run on a machine with cores to spare, where it
  was faster in every round.

The defaults are `StreamingAnalysis` in `ReportWriting.kt`. Changing one changes no output.

### Reproduce

```bash
# one install; its two arms are --report-writer sync and --report-writer overlapped
./gradlew :tassel-cli:installDist
# medium's inputs and kinship, as scripts/bench/association.sh makes them; JAVA_HOME names a JDK 25.
# association-ab.sh runs each build from its own directory, so give it absolute paths.
ab() {
  scripts/bench/association-ab.sh --base "$PWD/tassel-cli/build/install/tassel" \
    --candidate "$PWD/tassel-cli/build/install/tassel" --base-opts "--report-writer sync" \
    --candidate-opts "--report-writer overlapped" --data "$PWD/build/bench/association/data/medium" \
    --heap 16g --threads 12 "$@"
}
ab --out build/bench/ab-280-t12 --mode e2e --rounds 5 --methods fast,glm,glm-bh,mlm,mlm-bh
ab --out build/bench/ab-280-t12-more --mode e2e --rounds 8 --methods fast,mlm
ab --out build/bench/ab-280-t12-profile --mode e2e --rounds 2 --profile --methods fast,glm,glm-bh,mlm,mlm-bh
python3 -I scripts/bench/association-ab-report.py build/bench/ab-280-t12-profile
# the 10-worker campaigns: the same with --threads 10, 5 rounds of fast,glm,glm-bh, 3 of mlm,mlm-bh, 3 profiled
```

The raw rows are in [`bench-280/`](bench-280/): `e2e.workers-12.tsv`, `e2e.workers-12-more.tsv`
and `e2e.workers-10.tsv` hold one row per run, and `stages.workers-12.tsv` and
`stages.workers-10.tsv` one row per stage of each profiled run. The generated summaries are in
[`bench-280/report.md`](bench-280/report.md).

### Not measured here

- **`large` on the designated node, with lower CPU budgets pinned by `taskset`.** These are smoke
  runs on `medium` on one Mac, which cannot pin cores. The node's runs would show whether
  FastAssociation separates there, and how the overlap behaves at 64 workers. [End-to-end association report benchmarks (#281)](#end-to-end-association-report-benchmarks-281)
  has since measured both.
- **wasmJs and Native.** They write synchronously. Their tests run both paths' code, but neither
  was timed, and async writing there is out of this issue's scope.
- **The writer-only replay.** `tassel dev association-report-bench` replays the reports with no
  scan, so there is nothing for the writer to overlap. It stays synchronous and was not rerun.

## End-to-end association report benchmarks (#281)

#273 set out to shorten the time from a finished statistical test to a finished report. Its four
children changed the report path one step at a time: #276 added the instruments, #278 the
formatter, #279 the buffers and spill, and #280 the writer beside the scan. #276 to #280 measured
on `medium` on Macs. This section measures the merged chain on `large` (1,000 taxa x 1,000,000
markers x 3 traits, 3M tests at `maxP` 1) on the #206 node, one build per step, so that every gain is
attributed to the step that made it.

### The #273 targets

| Target | Verdict | Evidence |
|---|---|---|
| At least 2x faster report generation on the full-output workload | **Met** | Replaying the full reports with no scan, the current build is faster than `base` by 11.6x for FastAssociation, 9.2x for GLM legacy, 6.6x for GLM modern + BH, 13.4x for MLM legacy and 8.9x for MLM modern + BH. Every step separated in every replay comparison: p = 0.0022 with 6 replays an arm, and 0.1 with MLM's 3. In the end-to-end profiles, the synchronous report stages are 10.8x, 8.2x and 6.1x faster, and 7.4x and 6.0x for MLM legacy and modern + BH (single profiled runs). |
| A repeatable end-to-end improvement | **Met** | At `maxP` 1, `base` to `develop`'s defaults: FastAssociation 53.6 to 23.1 s (0.43), GLM legacy 220.7 to 43.1 s (0.20), GLM modern + BH 429.6 to 83.1 s (0.19), MLM legacy 751.8 to 534.0 s (0.71), MLM modern + BH 1,164.5 to 524.7 s (0.45). Every round won, in every campaign. Five more rounds of `base` against `dev` (`large-e2e-base-dev`): 0.43, 0.19 and 0.19, p = 0.0079, every round won. |
| A matched benchmark identifies the gains and the remaining costs | **Met** | One build per merge, so each step is measured against the one before it (below). The formatter (#278) gives most of the gain, buffering (#279) the next most for BH, and overlap (#280) 0.80 to 0.89 of what is left. The remaining costs are the HapMap read (11 s of every run), the MLM scan (470 to 580 s), formatting (2 s for FastAssociation, 15 to 55 s for GLM and MLM), BH's replay of the spill (22 to 29 s) and the spill (6 to 18 s). |
| Failures leave no incomplete results | **Met for failed runs. A signal leaves hidden temporary files** | Tests: `AssociationReportCleanupTest` and `AssociationFilesTest` cover a run that is cancelled, fails while writing, fails while finishing or is refused. `ReportWriterTest` covers the writer or the scan failing beside the other, and `AssociationReportMatrixCliTest` has `aRefusedRunLeavesTheDirectoryAsItWas` and `aFailedRunKeepsEarlierReports`. Each runs on every target, and the core suites run on both writers. On `large` (see Failures on `large`), every report on both writers was made to fail at a 64 MiB file size limit, 10 runs. Each exited 1 with "File too large", kept the earlier reports at its paths and left no other file. Runs stopped by SIGINT, SIGTERM or SIGKILL also kept the earlier reports, but left their hidden temporary and spill files behind, 1.1 to 1.5 GB: nothing discards them when the JVM is stopped. A failure while the finished reports are moved into place keeps the reports moved before it, each one whole (`aFailedMoveNamesItsReportAndTheReportsMovedBeforeItStay`). None of the 368 timed A/B processes failed. |
| Every supported output mode passes parity tests | **Met** | `AssociationReportMatrixTest` pins the bytes of every output contract, in memory and streamed, for GLM, MLM and FastAssociation. `ReportWriterCliTest` checks that `sync`, `overlapped` and the default write the same bytes. `GlmGoldenTest`, `MlmGoldenTest`, `FastAssociationReferenceTest` and `AssociationReportGoldenTest` pass on the JVM, wasmJs and linuxX64 (see the PR's verification). On `large`, every report and threshold had one hash across every arm from `pre` to `ovl` (see Report bytes). |

### Builds

Every arm is a `:tassel-cli:installDist` of a merge commit on `develop`, built in a worktree of its
own. Adjacent arms differ by one merge, so the ratio of adjacent arms is that merge's effect.

| Arm | Commit | Merge | What it adds over the arm above |
|---|---|---|---|
| `pre` | `f99a560` | #271 (#206) | The state #206 timed. It has no `--stage-profile` and no writer replay |
| `base` | `47c4899` | #312 | The pinned baseline (also #278's). It adds #276's instruments, #277's report matrix, and the report fixes #303, #304, #306 and #308. No report-speed change |
| `fmt` | `ebca95c` | #313 (#278) | On the JVM, `doubleToString` is the JDK's `Double.toString`, with no exact decimal check |
| `buf` | `ddcf8b0` | #314 (#279) | Rows spelled cell by cell into the file's buffer, GLM chunks written trait by trait, and BH filled in from the spill's bytes |
| `sync` | `5078c47` | #315 (#280) | The same build with `--report-writer sync`: #280's code, writing on the scan's coroutine |
| `ovl` | `5078c47` | #315 (#280) | `--report-writer overlapped`: the report writer beside the scan |

`dev` is `5078c47` with no flag: `develop`'s defaults, which overlap GLM and MLM and keep
FastAssociation synchronous. For FastAssociation, `dev` is `sync`; for GLM and MLM, it is `ovl`.

### Machine and protocol

| | |
|---|---|
| Node | The #206 node, one user, no scheduler: affinity `0-63`, no cgroup CPU or memory limit |
| CPU | 4 x AMD Opteron 6272 (2011, Bulldozer), 64 cores in 32 modules, 1 thread per core, 8 NUMA nodes |
| Memory | 503 GiB |
| Storage | local ext4, 14 TB; inputs and reports on it, the inputs in the page cache after the warm-up |
| OS | Rocky Linux 9.9, kernel 5.14.0-741.35.1.el9_9 |
| JDK | Temurin 25.0.5.1, `-Xms32g -Xmx32g`, `-XX:ActiveProcessorCount=64` (16 or 32 for the pinned runs) |
| Inputs | `large` from #206: `geno.hmp.txt` `da1c194707603686...`, `pheno.txt` `e572a613e4fb5911...`, `kinship.txt` `856c9f25ae49d958...` (full hashes in [`bench-281/environment.tsv`](bench-281/environment.tsv)) |

`scripts/bench/association-ab.sh` now takes any number of arms (`--arm NAME=INSTALL`, repeated).
Each round runs every arm once per report, starting one arm later than the round before, so each
arm takes each place in turn and a drift of the machine falls on every arm. The first arm is the
reference; each arm is also compared with the arm above it. Mann-Whitney p is exact and two-sided,
and a spread above 10% of the median is flagged `!`. Three runs per arm give a smallest possible p
of 0.1; five give 0.0079.

Every run of every mode was separate:

- **e2e**: the CLI from input files to finished reports, JVM start and the 2 GB HapMap read
  included, under `/usr/bin/time -v`.
- **writer**: `tassel dev association-report-bench`, which replays the run's reports from captured
  chunks after an in-process warm-up, with no scan.
- **compute**: `tassel dev association-bench`, the analysis on inputs read once, with no reports.
- **profile**: e2e runs with `--stage-profile`, never the timed runs.

Nothing below is inferred by subtracting one run from another. The host ran nothing else apart
from a terminal monitor (`btop`) and this session.

### Full output end to end

`large` at `maxP` 1: every one of the 3M tests is reported. One discarded warm-up round, then 3
rounds of all six arms (campaign `large-e2e-full`). Each cell is the median wall time with the
range; the ratio and p are against the arm above.

| Report | `pre` | `base` | `fmt` | `buf` | `sync` | `ovl` |
|---|---:|---:|---:|---:|---:|---:|
| FastAssociation | 55.19 s (54.55 to 55.52) | 53.61 s (52.29 to 55.06) | 24.24 s (23.09 to 26.21) ! | 22.92 s (22.54 to 23.13) | 23.05 s (22.92 to 24.72) | 20.00 s (19.65 to 21.08) |
| ratio, p | | 0.97, 0.2 | 0.45, 0.1 | 0.95, 0.2 | 1.01, 0.5 | 0.87, 0.1 |
| GLM legacy | 226.15 s (217.96 to 228.67) | 220.74 s (217.18 to 221.65) | 59.54 s (59.42 to 59.67) | 54.17 s (52.90 to 54.32) | 54.16 s (52.70 to 55.30) | 43.14 s (42.24 to 43.70) |
| ratio, p | | 0.98, 0.4 | 0.27, 0.1 | 0.91, 0.1 | 1.00, 1 | 0.80, 0.1 |
| GLM modern + BH | 439.53 s (430.35 to 449.84) | 429.63 s (429.24 to 452.61) | 126.68 s (123.03 to 127.83) | 94.03 s (93.01 to 95.52) | 96.44 s (93.37 to 98.12) | 83.12 s (80.84 to 86.19) |
| ratio, p | | 0.98, 0.7 | 0.29, 0.1 | 0.74, 0.1 | 1.03, 0.4 | 0.86, 0.1 |

With 3 runs an arm, p cannot go below 0.1; p = 0.1 means every run of one arm beat every run of
the other. Five more rounds of `buf`, `sync` and `ovl` (campaign `large-e2e-full-more`) repeat
the last three columns:

| Report | `buf` | `sync` | `ovl` | `sync` / `buf` | `ovl` / `sync`, p, rounds won |
|---|---:|---:|---:|---:|---:|
| FastAssociation | 23.26 s (22.78 to 23.41) | 22.82 s (22.49 to 22.87) | 20.21 s (18.92 to 20.67) | 0.98 | 0.89, 0.0079, 5 of 5 |
| GLM legacy | 53.12 s (52.04 to 53.29) | 52.15 s (51.70 to 53.58) | 42.52 s (41.06 to 43.68) | 0.98 | 0.82, 0.0079, 5 of 5 |
| GLM modern + BH | 95.05 s (94.53 to 95.34) | 94.49 s (94.01 to 98.02) | 81.55 s (81.49 to 84.26) | 0.99 | 0.86, 0.0079, 5 of 5 |

Five rounds of `base` against `dev` (campaign `large-e2e-base-dev`) repeat the cumulative
comparison:

| Report | `base` | `dev` | `dev` / `base` | Speed-up | p | Rounds won |
|---|---:|---:|---:|---:|---:|---:|
| FastAssociation | 54.85 s (54.41 to 55.65) | 23.33 s (21.30 to 23.59) | 0.43 | 2.4x | 0.0079 | 5 of 5 |
| GLM legacy | 226.34 s (216.22 to 227.54) | 42.64 s (41.32 to 43.08) | 0.19 | 5.3x | 0.0079 | 5 of 5 |
| GLM modern + BH | 437.92 s (428.46 to 449.74) | 84.18 s (80.51 to 86.19) | 0.19 | 5.2x | 0.0079 | 5 of 5 |

What the runs show:

- **`pre` to `base` changed nothing measurable.** #276's instruments and the fixes between them
  (#303 to #308) are 0.97 to 0.98 with p 0.2 to 0.7, inside the runs' spread. `base` is a fair stand-in for what #206
  timed.
- **The formatter (#278) is most of the gain.** It cuts FastAssociation from 53.6 to 24.2 s, GLM
  legacy from 220.7 to 59.5 s, and GLM modern + BH from 429.6 to 126.7 s.
- **Buffering (#279) is the next largest for modern + BH:** 126.7 to 94.0 s (0.74), most of it in
  BH's replay. It gives 0.91 for GLM legacy and 0.95 for FastAssociation.
- **#280's code costs nothing when it is off.** `sync` against `buf` is 0.98 to 1.03 in both
  campaigns, never separated.
- **Overlap (#280) wins in every round** for all three reports: 0.80 to 0.89.
- **Peak RSS.** FastAssociation falls from 17.2 GiB at `base` to 5.0 GiB at `fmt` and 3.9 GiB from
  `buf` on: it allocates a tenth as much, so the JVM never grows its heap as far. GLM's stays at 21.6 to 22.1 GiB on every arm, most of
  it the 32 GiB heap the JVM was given.

### Report generation alone

`tassel dev association-report-bench` replays the full reports from the run's captured chunks,
with no scan and no input read, so its time is report generation alone. Two rounds of one process
per arm, each process timing 3 replays after its warm-up, so 6 replays an arm. The wall is the
median replay, with the range; p compares an arm's 6 replays with the arm above's.

| Report | `base` | `fmt` | `buf` | `5078c47` | Current / base | Speed-up |
|---|---:|---:|---:|---:|---:|---:|
| FastAssociation | 29.51 s (28.94 to 32.37) ! | 3.58 s (3.53 to 3.59) | 2.53 s (2.42 to 2.63) | 2.55 s (2.47 to 2.59) | 0.087 | 11.6x |
| GLM legacy | 175.05 s (172.38 to 177.31) | 25.04 s (24.27 to 26.13) | 18.88 s (17.85 to 19.41) | 18.93 s (18.19 to 20.34) ! | 0.108 | 9.2x |
| GLM modern + BH | 377.14 s (370.57 to 386.71) | 76.06 s (73.26 to 80.04) | 56.78 s (53.32 to 58.38) | 56.85 s (53.79 to 57.22) | 0.151 | 6.6x |

- **Each step is repeatable.** `fmt` against `base` and `buf` against `fmt` give p = 0.0022 for
  every report, every one of 6 replays apart from every one of the other arm's.
- **#280 does not change the replay**, as it should not: the replay has no scan to overlap and
  stays synchronous. `5078c47` against `buf` is 1.00 to 1.01, p 0.59 to 1.
- **Allocation.** Per replay, FastAssociation allocates 22,576 MiB at `base`, 2,151 MiB at `fmt`
  and 641 MiB from `buf` on (224 bytes a row). GLM modern + BH allocates 288,422, 41,903 and
  9,779 MiB, and collects 14, 2 and 0 times.

Median replay stages, seconds (`5078c47`'s are `buf`'s within 0.6 s):

| Report | Arm | Rows (all reports) | `format` | `write` | `spill` | `replay` | `adjust` | Rows/s |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| FastAssociation | base | 2,999,607 | 28.33 | 1.01 | | | | 101,652 |
| FastAssociation | fmt | | 2.39 | 0.99 | | | | 839,082 |
| FastAssociation | buf | | 1.94 | 0.53 | | | | 1,184,208 |
| GLM legacy | base | 11,993,067 | 167.18 | 2.14 | 3.22 | 1.40 | | 68,519 |
| GLM legacy | fmt | | 17.17 | 1.87 | 3.32 | 1.39 | | 479,234 |
| GLM legacy | buf | | 14.04 | 1.05 | 2.10 | 1.40 | | 635,343 |
| GLM modern + BH | base | 17,992,281 | 254.36 | 1.88 | 5.32 | 112.18 | 0.88 | 47,715 |
| GLM modern + BH | fmt | | 34.23 | 1.84 | 5.49 | 30.95 | 0.96 | 236,547 |
| GLM modern + BH | buf | | 25.49 | 1.60 | 5.15 | 22.08 | 1.10 | 316,891 |

**MLM** (campaign `large-writer-mlm`): one process per arm for `base`, `fmt` and `5078c47`, each
timing 3 replays after its warm-up. `buf` is left out, as in the other MLM campaigns.

| Report | `base` | `fmt` | `5078c47` | Current / base | Speed-up |
|---|---:|---:|---:|---:|---:|
| MLM legacy | 201.99 s (200.33 to 203.35) | 24.74 s (23.90 to 25.81) | 15.07 s (14.93 to 15.15) | 0.075 | 13.4x |
| MLM modern + BH | 664.06 s (654.58 to 665.92) | 110.53 s (106.99 to 114.23) | 74.53 s (73.07 to 74.57) | 0.112 | 8.9x |

Every replay of each arm beat every replay of the arm before it: p = 0.1, the smallest possible
with 3 against 3.

- **Legacy:** formatting falls from 193.7 s at `base` to 16.5 s at `fmt` and 11.6 s at
  `5078c47`.
- **Modern + BH:** formatting falls from 510.5 to 33.5 s, and BH's replay of the spill from
  132.9 to 29.3 s. Spilling stays at about 10 s.
- **Allocation per replay:** from 158,466 to 4,986 MiB for legacy, and from 474,563 to 14,961 MiB
  for modern + BH.
- **Rows:** 11,993,070 for legacy and 17,980,773 for modern + BH, every report included. Every
  replay wrote the same bytes as the e2e runs.


### Stages and the remaining costs

Two `--stage-profile` runs per arm and report (campaign `large-profile`), separate from the timed
runs; their wall times are within 1.5% of the timed medians. Median seconds. The stages of a run
are exclusive and add up to its total. `wait` is the run waiting for its writer; the writer's own
stages (`writer_*`) run beside the scan and are not part of the total, so they are shown as
"writer".

| Report | Arm | Total | `read` | `analysis` | `collect` | `wait` | `adjust` | `format` | `write` | `spill` | `replay` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| FastAssociation | base | 53.35 | 11.33 | 8.35 | 0.46 | | | 31.70 | 1.43 | | |
| FastAssociation | fmt | 23.53 | 11.37 | 7.29 | 0.46 | | | 2.91 | 1.43 | | |
| FastAssociation | buf | 22.70 | 11.93 | 7.45 | 0.24 | | | 2.01 | 0.99 | | |
| FastAssociation | sync | 22.29 | 11.49 | 7.40 | 0.25 | | | 2.05 | 1.03 | | |
| FastAssociation | ovl | 19.46 | 11.30 | 7.77 | 0.24 | 0.08 | | writer 2.38 | writer 1.15 | | |
| GLM legacy | base | 224.82 | 11.16 | 24.10 | 1.94 | | 1.70 | 178.11 | 2.48 | 3.45 | 1.62 |
| GLM legacy | fmt | 60.39 | 11.68 | 18.09 | 1.88 | | 1.53 | 19.33 | 2.40 | 3.45 | 1.76 |
| GLM legacy | buf | 52.98 | 11.33 | 17.42 | 0.82 | | 1.51 | 15.34 | 1.49 | 2.24 | 1.60 |
| GLM legacy | sync | 52.99 | 11.24 | 18.11 | 0.79 | | 1.53 | 15.42 | 1.74 | 2.25 | 1.64 |
| GLM legacy | ovl | 42.72 | 11.21 | 18.97 | 0.85 | 10.06 | 1.55 | writer 20.31 | writer 2.36 | writer 3.43 | writer 1.62 |
| GLM modern + BH | base | 438.56 | 11.46 | 25.47 | 3.07 | | 6.23 | 262.71 | 3.12 | 8.69 | 117.30 |
| GLM modern + BH | fmt | 126.78 | 11.15 | 17.95 | 3.01 | | 6.20 | 39.54 | 3.02 | 8.72 | 36.68 |
| GLM modern + BH | buf | 95.05 | 11.71 | 16.81 | 0.78 | | 5.79 | 25.84 | 1.83 | 6.29 | 25.50 |
| GLM modern + BH | sync | 95.35 | 12.04 | 17.55 | 0.81 | | 5.76 | 25.34 | 1.80 | 5.96 | 25.61 |
| GLM modern + BH | ovl | 80.52 | 11.32 | 18.27 | 0.78 | 46.20 | 3.87 | writer 29.16 | writer 1.70 | writer 7.62 | writer 24.56 |

`table`, `close`, `align` and `other` are under 1.2 s everywhere and are left out; every stage is
in [`bench-281/stages.tsv`](bench-281/stages.tsv).

- **Report stages, base to the current build.** On the synchronous path the report stages
  (`format`, `write`, `spill`, `replay`, `adjust`, `close`) take 33.1 s at `base` and 3.1 s at
  `sync` for FastAssociation, 187.5 s and 22.8 s for GLM legacy, and 398.5 s and 64.9 s for GLM
  modern + BH: 10.8x, 8.2x and 6.1x. The replays above give 11.6x, 9.2x and 6.6x.
- **Where the time goes now.** FastAssociation's 19.5 s is mostly the 2 GB HapMap read (11.3 s)
  and the scan (7.8 s); its report waits 0.08 s. GLM legacy's 42.7 s is the read, the scan (19.0
  s) and 10.1 s of waiting for a writer that spends 20.3 s formatting. GLM modern + BH waits
  46.2 s: the writer formats for 29.2 s, and BH's replay (24.6 s) can start only after the last
  p-value, so it cannot overlap the scan.
- **The remaining costs**, largest first: reading HapMap text (11 s of every run), formatting
  (2 s for FastAssociation, 15 to 29 s for GLM), BH's replay of the spilled modern report (22 to
  25 s), and spilling it (6 to 8 s).
- **The scan slows a little beside the writer:** GLM's `analysis` rises by 0.7 to 0.9 s with
  overlap, and the writer's `format` is 3.8 to 4.9 s slower than on the scan's coroutine, as #280
  saw on `medium`.

### Sparse output

`maxP` 1e-3 (FastAssociation's default): thousands of rows instead of millions. `base` against `dev`,
one warm-up round and 3 rounds (campaign `large-e2e-sparse`).

| Report | Rows (statistics + effects) | Bytes | `base` | `dev` | `dev` / `base` | p | Rounds won |
|---|---:|---:|---:|---:|---:|---:|---:|
| FastAssociation | 3,026 | 196,259 | 20.14 s (19.24 to 20.88) | 19.17 s (18.17 to 20.20) ! | 0.95 | 0.4 | 3 of 3 |
| GLM legacy | 3,051 + 9,146 | 1,084,926 | 35.46 s (35.14 to 35.68) | 33.73 s (33.15 to 35.67) | 0.95 | 0.4 | 3 of 3 |
| GLM modern + BH | 9,153 + 9,146 | 2,654,517 | 38.70 s (36.43 to 39.14) | 36.83 s (36.14 to 37.98) | 0.95 | 0.4 | 2 of 3 |

With little to write, a run is its read and its scan, and the two builds are within 5%: faster
in 8 of 9 rounds, but not separated in 3 rounds. The modern report with BH still keeps every
p-value for the adjustment, but writes only the rows that pass.

### Compute only

`tassel dev association-bench`: the inputs read once, then a discarded warm-up and 3 timed runs
of the analysis into the in-memory table, with no report. Two processes per arm (campaign
`large-compute`), so 6 timed runs an arm.

| Report | `pre` | `base` | `fmt` | `buf` | `5078c47` | Rows |
|---|---:|---:|---:|---:|---:|---:|
| FastAssociation | 7.88 s (7.51 to 8.38) ! | 7.79 s (7.60 to 8.27) | 7.79 s (7.47 to 8.00) | 7.74 s (7.51 to 8.28) | 7.69 s (7.37 to 8.14) ! | 2,999,607 |
| GLM legacy | 27.12 s (26.48 to 27.55) | 27.34 s (27.09 to 28.11) | 27.69 s (26.84 to 28.20) | 27.90 s (27.11 to 28.91) | 26.94 s (26.53 to 27.48) | 3,000,000 |
| GLM, BH | 40.76 s (39.92 to 41.38) | 39.49 s (38.73 to 41.18) | 40.52 s (40.05 to 41.38) | 40.41 s (38.94 to 40.91) | 40.09 s (38.54 to 41.73) | 3,000,000 |

- **No regression, no statistical change.** Every arm is within 3% of the one above. The one
  separated step, `5078c47` against `buf` for GLM legacy (0.97, p 0.0087), is faster, and nothing
  in #280 touches the analysis. Every arm tests the same rows, and every report of every e2e and
  replay run has one hash across all arms.
- **Compute is a small part of the end-to-end run.** FastAssociation computes in 7.7 s and runs
  in 23 s; GLM in 27 s and runs in 43 s. The read of the inputs, outside the compute timer, is
  11.2 to 12.5 s.
- **GLM, BH** is the in-memory table with BH's adjustment, as `association.sh`'s compute mode
  times it. It costs 13 s more than without, on every arm.
- **Peak RSS** is 7.5 to 8.3 GiB for FastAssociation and 31.4 to 32.1 GiB for GLM: the in-memory
  table of 3M rows fills the 32 GiB heap.

**MLM**, `base` against `dev` only, with no warm-up round. Each process still discards one
in-process warm-up before its timed runs. One process of one timed run per arm
(`large-compute-mlm`), then two processes of two timed runs per arm (`large-compute-mlm-more`):

| Campaign | Timed runs an arm | `base` | `dev` | `dev` / `base` | p | `model` (`base`, `dev`) | `test` (`base`, `dev`) | Rows |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `large-compute-mlm` | 1 | 530.30 s | 492.02 s | 0.93 | | 18.98, 15.04 s | 511.33, 476.98 s | 3,000,003 |
| `large-compute-mlm-more` | 4 | 535.75 s (514.59 to 555.13) | 539.87 s (481.70 to 579.37) ! | 1.01 | 1 | 16.51, 16.18 s | 519.85, 523.69 s | 3,000,003 |

The first pair alone suggested that `dev` was 7% faster. Four more runs per arm put the two
builds within 1%, with ranges that overlap (p = 1). As for GLM, MLM's compute has not changed. Its
scan varies by up to 18% between runs of the same build, and that variation, not the report,
sets how precisely MLM can be timed end to end. Peak RSS is 27.0 to 29.7 GiB.

### Overlap at lower CPU budgets

`--report-writer sync` against `overlapped`, one install, pinned with `taskset` to 16 or 32 CPUs
(one core of each module first), with `-XX:ActiveProcessorCount` and FastAssociation's
`--max-threads` set to the same number. The writer's thread shares those CPUs with the workers,
so both arms get the same CPU budget. One warm-up round, then 5 rounds (campaigns
`large-e2e-overlap-t16` and `-t32`). The 64-CPU row is `large-e2e-full-more`, unpinned.

| Report | CPUs | `sync` | `ovl` | `ovl` / `sync` | p | Rounds won |
|---|---:|---:|---:|---:|---:|---:|
| FastAssociation | 16 | 22.85 s (22.71 to 23.27) | 20.44 s (20.09 to 22.32) ! | 0.89 | 0.0079 | 5 of 5 |
| FastAssociation | 32 | 22.54 s (21.83 to 22.68) | 19.78 s (19.20 to 20.24) | 0.88 | 0.0079 | 5 of 5 |
| FastAssociation | 64 | 22.82 s (22.49 to 22.87) | 20.21 s (18.92 to 20.67) | 0.89 | 0.0079 | 5 of 5 |
| GLM legacy | 16 | 59.42 s (58.76 to 64.75) ! | 47.00 s (46.24 to 47.25) | 0.79 | 0.0079 | 5 of 5 |
| GLM legacy | 32 | 54.21 s (53.50 to 55.13) | 40.79 s (39.46 to 42.22) | 0.75 | 0.0079 | 5 of 5 |
| GLM legacy | 64 | 52.15 s (51.70 to 53.58) | 42.52 s (41.06 to 43.68) | 0.82 | 0.0079 | 5 of 5 |

**FastAssociation separates on this node at every budget**, by 2.4 to 2.8 s of 23 s. With the 3
rounds of `large-e2e-full` and 2 profiled rounds, overlapped won all 10 of its paired rounds at
64 CPUs. #280 measured on an M2 Max, where FastAssociation's writer was 0.1 s of a 1.2 s run and
the gain was inside the spread, and kept it synchronous. Here its writer is 3.5 s of a 23 s run
(2.4 s formatting and 1.2 s writing in the profile), and the run waits 0.08 s for it.

### MLM

MLM (P3D) on `large`, with #206's Centered IBS kinship of the same 1,000 taxa (`kinship.txt`,
built once, outside every timer). Its scan takes 470 to 580 s on 64 threads, so one round of four
arms and two reports takes 1.5 hours. The MLM campaigns therefore have no warm-up round, and they
leave out `pre` and `buf`: `pre` changed nothing against `base` for GLM or FastAssociation, and `sync`
stands in for `buf`, since the two were within 2% for every report in two campaigns. Three rounds
(campaign `large-e2e-full-mlm`):

| Report | `base` | `fmt` | `sync` | `ovl` |
|---|---:|---:|---:|---:|
| MLM legacy | 751.82 s (678.07 to 756.87) ! | 550.42 s (545.40 to 560.07) | 536.81 s (524.06 to 544.94) | 533.99 s (478.93 to 543.49) ! |
| ratio, p, rounds won | | 0.73, 0.1, 3 of 3 | 0.98, 0.1, 3 of 3 | 0.99, 0.7, 2 of 3 |
| MLM modern + BH | 1,164.49 s (1,147.90 to 1,168.88) | 673.86 s (626.30 to 679.35) | 642.20 s (634.97 to 653.24) | 524.74 s (502.45 to 600.02) ! |
| ratio, p, rounds won | | 0.58, 0.1, 3 of 3 | 0.95, 0.7, 2 of 3 | 0.82, 0.1, 3 of 3 |

One `--stage-profile` run per arm and report (campaign `large-profile-mlm`); these are single runs.

| Report | Arm | Total | `read` | `analysis` | `collect` | `wait` | `adjust` | `format` | `write` | `spill` | `replay` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| MLM legacy | base | 734.19 | 16.74 | 472.31 | 2.18 | | 1.64 | 232.49 | 8.74 | | |
| MLM legacy | fmt | 567.58 | 12.62 | 514.34 | 2.79 | | 1.85 | 24.84 | 11.07 | | |
| MLM legacy | sync | 517.67 | 13.56 | 470.14 | 0.91 | | 1.99 | 22.33 | 8.65 | | |
| MLM legacy | ovl | 554.00 | 12.54 | 538.42 | 0.94 | 0.13 | 1.89 | writer 40.73 | writer 17.91 | | |
| MLM modern + BH | base | 1,155.74 | 12.14 | 483.31 | 4.06 | | 6.59 | 504.31 | 0.01 | 17.73 | 126.71 |
| MLM modern + BH | fmt | 704.05 | 12.22 | 542.47 | 5.31 | | 7.93 | 69.04 | 0.01 | 23.13 | 43.06 |
| MLM modern + BH | sync | 613.55 | 12.18 | 491.37 | 0.92 | | 7.08 | 54.61 | 0.01 | 17.65 | 28.83 |
| MLM modern + BH | ovl | 555.93 | 12.10 | 508.31 | 1.01 | 29.87 | 4.57 | writer 112.96 | writer 0.03 | writer 50.09 | writer 28.92 |

- **The report path speeds up as GLM's did.** In the profiled runs, the synchronous report stages
  fall from 242.9 s at `base` to 33.0 s at `sync` for the legacy report (7.4x), and from 656.2 s to
  109.0 s for modern + BH (6.0x). The formatter alone cuts legacy formatting from 232.5 to 24.8 s.
- **End to end, MLM gains less, because the scan dominates.** From `base` to `develop`'s default
  (`ovl` for MLM), the legacy report goes from 751.8 to 534.0 s (0.71) and modern + BH from 1,164.5
  to 524.7 s (0.45, 2.2x), with every round won.
- **The scan is also the noise.** `analysis` ranges from 470 to 542 s across the eight profiled
  runs, the same code on every arm, and that spread is wider than everything left in the
  reports. Steps smaller than it are not separated in three rounds: `sync` against `fmt` for
  modern + BH (0.95) and `ovl` against `sync` for legacy (0.99).
- **Overlap hides the legacy writer completely:** the run waits 0.13 s. What it can save is the
  33 s of synchronous report stages, which is within the scan's spread, so overlap is not
  separated for legacy MLM in 3 rounds. For modern + BH, the run waits 29.9 s for a writer that
  formats for 113.0 s and spills for 50.1 s beside 64 scan threads, about twice and three times
  its synchronous times. It still wins every round, at 0.82.
- **Peak RSS** medians are 21.8 to 22.5 GiB on every arm for both reports: the 32 GiB heap, not the
  reports, sets it.

**Sparse MLM.** `maxP` 1e-3, `base` against `dev`, 3 rounds with no warm-up (campaign
`large-e2e-sparse-mlm`). Legacy statistics rows include one null-model row per trait; legacy bytes
include the three residual files (55,919 bytes).

| Report | Rows (statistics + effects) | Bytes | `base` | `dev` | `dev` / `base` | p | Rounds won |
|---|---:|---:|---:|---:|---:|---:|---:|
| MLM legacy | 3,189 + 8,372 | 1,188,603 | 512.54 s (488.84 to 523.56) | 534.04 s (485.78 to 559.31) ! | 1.04 | 0.7 | 1 of 3 |
| MLM modern + BH | 8,758 + 8,372 | 3,471,216 | 521.73 s (452.24 to 560.15) ! | 546.54 s (511.81 to 549.91) | 1.05 | 1 | 2 of 3 |

With a few MB to write, a sparse MLM run is its read and its scan. The medians differ by 4 to 5%,
in opposite directions round to round, inside a scan spread of up to 108 s. They are not
separated. The MLM rows of Compute only, above, check the scan itself: it has not changed.

### Report bytes, checksums and memory

Every run of a report at one threshold wrote the same bytes: on every arm, in every campaign
(warm-ups, the pinned runs and the profiled runs included), and in the writer replays. The
table gives the first 16 hex digits of each file's SHA-256; [`bench-281/files.tsv`](bench-281/files.tsv)
has the full hashes, with one row per run and file.

| Report | File | Bytes, `maxP` 1 | SHA-256 | Bytes, `maxP` 1e-3 | SHA-256 |
|---|---|---:|---|---:|---|
| FastAssociation | `fast.txt` | 190,538,923 | `0c8d1e95fae33f3c` | 196,259 | `54cd225a1d632953` |
| GLM legacy | `stats.txt` | 694,469,598 | `d1ae4a3e2fa703db` | 710,948 | `1641b178ca8be119` |
| GLM legacy | `genotypes.txt` | 371,231,951 | `3c58eaa39504766f` | 373,978 | `5d0b3ed6769d4d8b` |
| GLM modern + BH | `stats.tsv` | 2,066,266,400 | `139e4fbd2b5e973b` | 2,094,690 | `16a2fe31ea6deb3f` |
| GLM modern + BH | `genotypes.tsv` | 553,158,583 | `0de6b2827d883147` | 559,827 | `8678366f4fc22586` |
| MLM legacy | `mlm.mlm_statistics.txt` | 795,523,850 | `42c7f6ff495dfdaa` | 790,374 | `10e5cabffd5a10d8` |
| MLM legacy | `mlm.mlm_effects.txt` | 371,233,605 | `ceb783b6ff59c603` | 342,310 | `24499acaa6250fd9` |
| MLM legacy | `mlm.residuals_y1.txt` to `_y3.txt` | 55,919 | the same at both thresholds | 55,919 | |
| MLM modern + BH | `mlm.association.tsv` | 3,097,128,499 | `a7f36099ad80416d` | 2,958,804 | `8c8d54f9f6d7fade` |
| MLM modern + BH | `mlm.association_effects.tsv` | 553,160,087 | `0eb9ae4e5d5ad1c3` | 512,412 | `077430f6fcf146d1` |

The legacy files are TASSEL 5's formats. The modern files are the `association.tsv` and
`association_effects.tsv` schemas with BH's `p_adjusted`, named here by the paths the commands
give them.

Peak RSS, the median of the timed runs, in MiB:

| Report | `base`, `maxP` 1 | `dev`, `maxP` 1 | `base`, `maxP` 1e-3 | `dev`, `maxP` 1e-3 |
|---|---:|---:|---:|---:|
| FastAssociation | 17,211 | 3,966 | 3,641 | 3,631 |
| GLM legacy | 21,709 | 21,658 | 21,637 | 21,634 |
| GLM modern + BH | 21,943 | 21,847 | 21,790 | 21,725 |
| MLM legacy | 22,339 | 22,644 | 22,720 | 22,728 |
| MLM modern + BH | 23,065 | 22,976 | 22,869 | 22,307 |

Only FastAssociation's full report changes the memory. The JDK formatter's garbage made the JVM
touch 17 GiB of its heap, and the run now peaks where a sparse run does. GLM and MLM sit at 21 to
23 GiB with full or sparse reports, so their reports do not set it.

### Failures on `large`

The tests listed under the targets cover every failure path, on small inputs. To check at full
size, each report of the current build (`5078c47`) was run into a directory where:

- each of its report paths already held a one-line earlier report;
- an unrelated file sat beside them.

Each run was then made to fail partway through, in one of two ways:

- **A failed write.** `ulimit -f 65536` caps every file at 64 MiB. That is below every full
  report and spill file, so the first write past it fails with "File too large". Every report ran
  this way on both writers.
- **A signal.** `SIGINT`, `SIGTERM` or `SIGKILL`, 40 s into a GLM modern + BH run with the
  overlapped writer. At that point the scan and the writer are both running.

One run per case. The rows are in [`bench-281/failcheck.tsv`](bench-281/failcheck.tsv).

| Report | Writer | Stopped by | Exit | Seconds | Earlier reports kept | Left behind |
|---|---|---|---:|---:|---|---|
| FastAssociation | sync, overlapped | file size limit | 1, 1 | 19, 19 | yes | nothing |
| GLM legacy | sync, overlapped | file size limit | 1, 1 | 28, 24 | yes | nothing |
| GLM modern + BH | sync, overlapped | file size limit | 1, 1 | 19, 19 | yes | nothing |
| MLM legacy | sync, overlapped | file size limit | 1, 1 | 64, 70 | yes | nothing |
| MLM modern + BH | sync, overlapped | file size limit | 1, 1 | 41, 34 | yes | nothing |
| GLM modern + BH | overlapped | `SIGINT` at 40 s | 130 | 40 | yes | `.stats.tsv.0.part` (1,011,738,442 bytes), `.genotypes.tsv.part` (324,913,675), `.stats.tsv.part` (0) |
| GLM modern + BH | overlapped | `SIGTERM` at 40 s | 143 | 40 | yes | the same three files: 867,128,754, 277,204,848 and 0 bytes |
| GLM modern + BH | overlapped | `SIGKILL` at 40 s | 137 | 41 | yes | the same three files: 1,094,926,336, 352,108,028 and 0 bytes |

- **A failed write cleans up on both writers.** The error reaches the run, which deletes its
  temporary and spill files. The earlier reports stay, and so does the unrelated file. The MLM
  runs fail later than the others because their first 64 MiB of output comes after the null
  models and part of the scan.
- **A signal does not clean up.** The JVM exits without running the run's cleanup: neither the
  CLI nor the core installs a shutdown hook.
  - The earlier reports stay, because nothing moves into place until the run finishes.
  - The hidden `.NAME.part` and `.NAME.N.part` files stay too.
  - A later run beside them takes other names (`-2.part`, as #304 made it) and never touches
    them, so they pile up until someone deletes them.
  - `SIGKILL` cannot be caught. `SIGINT` and `SIGTERM` could be, with a shutdown hook that
    discards the open reports. That would change behaviour, so it is outside this issue; the PR's
    handoff proposes it.

### Against TASSEL 5 and PLINK 2

`scripts/bench/run-benchmarks.sh` on `large`, as #206 ran it: 64 threads pinned with `taskset`, one
warm-up and the median of 3, the current build (`5078c47`) against TASSEL 5 v5.2.98 and PLINK
2.0.0-b.1.6. The #206 column is the same commands with #206's build (`3799f84` plus its branch), on the same node.
The rows are in [`bench-281/harness/`](bench-281/harness/report.md).

| Method | #206 e2e | Now e2e | Now compute |
|---|---:|---:|---:|
| TASSEL 5 FastAssociation | 31.7 s | 31.4 s (30.9 to 32.5) | 18.1 s |
| TASSEL 6 FastAssociation | 53.0 s | 23.0 s (22.4 to 23.1) | 7.62 s ! |
| TASSEL 5 GLM | 927.0 s | 925.4 s (916.4 to 935.9) | 863.9 s |
| TASSEL 6 GLM | 223.8 s | 41.6 s (41.2 to 41.7) | 27.5 s |
| TASSEL 6 GLM, modern + BH | | 82.0 s (79.4 to 82.4) | 38.8 s |
| PLINK 2 `--glm` | 2.6 s | 2.60 s (2.58 to 2.61) | |

- **TASSEL 6 FastAssociation now beats TASSEL 5 end to end**, 23.0 s against 31.4 s (1.37x). In #206
  it lost from 2 threads up, 53.0 s against 31.7 s, because of the report.
- **TASSEL 6 GLM is 22x faster than TASSEL 5 end to end**, up from 4.1x. Its compute is 31x
  faster, so the report is no longer most of the gap.
- **TASSEL 5 and PLINK 2 did not change**: within 1% of #206. PLINK 2 is still 16x faster than
  TASSEL 6 GLM: it reads binary genotypes, prints six significant digits and fits only the
  additive model.
- The harness's own TASSEL 6 runs agree with the A/B campaigns: the same report hashes for
  FastAssociation and GLM legacy, and e2e, profiled and replayed times within 5% of `dev`'s.
  The modern report's bytes differ by its `##parameter.` lines, which name the files written.

### The smoke datasets

The issue's smoke command, `scripts/bench/run-benchmarks.sh --analysis glm,mlm,fast-association
--datasets small,medium`, ran as three invocations:

- `small`, with every method.
- `medium`, without TASSEL 5's MLM.
- TASSEL 5's MLM on `medium` alone. It takes 2.7 hours, so it got one run and no warm-up.

A fourth invocation profiled TASSEL 6 FastAssociation's stages on `medium`. Every run used 64
threads pinned with `taskset`, one warm-up and the median of 3, on the current build. The rows
are in [`bench-281/harness/`](bench-281/harness/report.md), with the `large` runs above. End to end:

| Method | `small` | `medium` | `medium`, #206 |
|---|---:|---:|---:|
| TASSEL 5 FastAssociation | 1.96 s | 5.05 s ! | |
| TASSEL 6 FastAssociation | 1.65 s | 6.21 s ! | |
| TASSEL 5 GLM | 3.02 s | 95.6 s | 94.4 s |
| TASSEL 6 GLM | 2.02 s | 9.73 s ! | 28.7 s |
| PLINK 2 `--glm` | 0.07 s ! | 0.33 s | 0.32 s |
| TASSEL 5 MLM | 23.2 s | 9,572.5 s (1 run) | 9,553 s (1 run) |
| TASSEL 6 MLM | 4.54 s ! | 82.3 s | 105.3 s |
| GCTA `--mlma` | 16.2 s ! | failed | failed |
| TASSEL 6 EachMarker additive | 7.71 s | 441.2 s | 465.3 s |
| GEMMA `-lmm 1` | 12.2 s | 915.7 s | 917.0 s |

- **GLM and MLM on `medium` gain as on `large`.** TASSEL 6 GLM goes from 28.7 to 9.7 s, 9.8x faster
  than TASSEL 5 end to end, up from 3.3x. MLM goes from 105.3 to 82.3 s, 116x faster than TASSEL 5.
- **TASSEL 6 FastAssociation is still slower than TASSEL 5 end to end on `medium`**, 6.2 s against
  5.0 s, though its compute is 1.8x faster (0.91 s against 1.66 s).
  - The report is not the cause. A stage profile (3 runs, spread 27% !) puts 3.66 s of a
    5.92 s run in the scan, and 0.39 s in formatting and writing.
  - The same scan takes 0.91 s in the compute mode, which times it after an in-process warm-up.
    The first scan in a fresh JVM takes about four times as long.
  - Why was not measured here. JIT compilation and thread start-up are the usual suspects.
  - On `large`, the same build is 1.37x faster than TASSEL 5 end to end.
- **GCTA's REML failed on `medium`**, as in #206: it stops on the second trait, with more than half
  of the variance components constrained, because the traits sit at the h^2 = 1 boundary.
- **MLM compute on `medium`** is 74.8 s ! (72.0 to 82.1), against #206's 66.1 s. The test part is
  59.7 s against 51.0 s. That compares two sessions and two builds, and #273 did not touch the
  analysis. The controlled check is `base` against `dev` on `large`, under Compute only.

### The defaults

`develop` overlaps GLM and MLM and keeps FastAssociation synchronous (`StreamingAnalysis` in
`ReportWriting.kt`). #280 chose these on `medium` on an M2 Max. On `large` on this node:

- **GLM: overlap, confirmed.** It wins every round. For the legacy report that holds at 16, 32
  and 64 CPUs, at 0.75 to 0.82. Modern + BH, timed at 64 CPUs only, is at 0.86.
- **MLM: overlap, confirmed for modern + BH** (0.82, every round). For legacy, the writer is fully
  hidden, but the 33 s it can save is inside the scan's spread: the medians are 534.0 and 536.8 s,
  not separated in 3 rounds. #280 separated it on `medium` across 13 rounds.
- **FastAssociation: the evidence here favours overlap.** It wins every one of 20 paired rounds: 5
  each at 16 and 32 CPUs, and 10 at 64 across three campaigns. It is 0.87 to 0.89 of the synchronous
  time, 2.4 to 2.8 s of 23 s. #280 kept FastAssociation synchronous because, on the M2 Max, its
  writer's work was 0.1 s of a 1.2 s run. Here the writer's work is 3.5 s, and the run waits
  0.08 s for it. Changing the default is a change of behaviour, and it is not part of this issue.
  It is a one-line follow-up in `ReportWriting.kt`, and the PR's handoff proposes it.

### Labels and limitations

- **Single runs.** `large-profile-mlm` (one profiled run per arm and report), `large-compute-mlm`
  (one timed run per arm, repeated with 4 in `large-compute-mlm-more`), TASSEL 5 MLM on `medium`,
  and the failure checks (one run per case). Their tables say so.
- **Three-round campaigns.** `large-e2e-full`, `large-e2e-sparse`, `large-e2e-full-mlm` and
  `large-e2e-sparse-mlm` give 3 runs an arm, so p cannot go below 0.1. Every claim made from them
  either has p = 0.1 with every round won, or is repeated by a 5-round campaign
  (`large-e2e-full-more`, `large-e2e-base-dev`, the pinned campaigns), or is called not separated.
- **Noisy cells** carry `!` (spread above 10% of the median). The MLM scan is the noisiest part
  of any run here: 470 to 580 s for the same code. So MLM steps under about 5% are not separated.
- **No warm-up round** in the MLM campaigns, `large-e2e-base-dev`, the profiles, and the replay and
  compute campaigns.
  - Each e2e run is a fresh JVM either way, and the inputs were already in the page cache from the
    campaign before.
  - The replay and compute processes each discard an in-process warm-up before they time anything.
- **Timeouts and failures:** none.
  - No run timed out. The harness ran with a 6-hour limit; the A/B script has none.
  - All 368 A/B processes exited 0, and so did every harness run, with one exception: GCTA's REML
    on `medium`, which fails as it did in #206 (see The smoke datasets).
  - The failure checks fail on purpose.
- **One machine, one shape.** A 2011 64-core Opteron node, one JDK, 1,000 taxa and 3 traits, on
  local ext4. The 64-CPU runs are unpinned across 8 NUMA nodes, as a user would run them. The ratios
  should carry over better than the seconds do.
- **`pre` has no instruments**, so it is missing from the stage, replay and compute-stage tables.
  In the MLM campaigns, `sync` stands in for `buf`.

### Reproduce

```bash
# One install per arm: a worktree of each merge, built with its own Gradle. JAVA_HOME names a JDK 25.
S=/path/to/scratch; B=$S/builds O=$S/ab
for arm in pre:f99a560 b0:47c4899 fmt:ebca95c buf:ddcf8b0 ovl:5078c47; do
  git worktree add --detach "$B/${arm%%:*}" "${arm#*:}"
  (cd "$B/${arm%%:*}" && ./gradlew :tassel-cli:installDist)
done
I() { echo "$B/$1/tassel-cli/build/install/tassel"; }
# large and its kinship, as scripts/bench/run-benchmarks.sh --scratch "$S/hpc" --datasets large writes them
D=$S/hpc/data/large
PRE=(--arm "pre=$(I pre)") BASE=(--arm "base=$(I b0)") STEPS=(--arm "fmt=$(I fmt)" --arm "buf=$(I buf)")
OVL=(--arm "sync=$(I ovl)" --arm "ovl=$(I ovl)" --arm-opts "sync=--report-writer sync"
  --arm-opts "ovl=--report-writer overlapped")
DEV=(--arm "dev=$(I ovl)")
ab() { scripts/bench/association-ab.sh --data "$D" --heap 32g --threads 64 "$@"; }
FG=(--methods fast,glm,glm-bh)
ab "${PRE[@]}" "${BASE[@]}" "${STEPS[@]}" "${OVL[@]}" --out $O/large-e2e-full --rounds 3 "${FG[@]}"
ab "${BASE[@]}" "${STEPS[@]}" "${DEV[@]}" --out $O/large-writer --mode writer --rounds 2 --warmup 0 --runs 3 "${FG[@]}"
ab "${BASE[@]}" "${STEPS[@]}" "${OVL[@]}" --out $O/large-profile --rounds 2 --warmup 0 --profile "${FG[@]}"
ab "${BASE[@]}" "${DEV[@]}" --out $O/large-e2e-sparse --rounds 3 --max-p 1e-3 "${FG[@]}"
ab "${PRE[@]}" "${BASE[@]}" "${STEPS[@]}" "${DEV[@]}" --out $O/large-compute --mode compute --rounds 2 --warmup 0 \
  --runs 3 "${FG[@]}"
for t in 16 32; do
  ab "${OVL[@]}" --threads $t --pin --out $O/large-e2e-overlap-t$t --rounds 5 --methods fast,glm
done
ab --arm "buf=$(I buf)" "${OVL[@]}" --out $O/large-e2e-full-more --rounds 5 "${FG[@]}"
ab "${BASE[@]}" --arm "fmt=$(I fmt)" "${OVL[@]}" --out $O/large-e2e-full-mlm --rounds 3 --warmup 0 --methods mlm,mlm-bh
ab "${BASE[@]}" --arm "fmt=$(I fmt)" "${OVL[@]}" --out $O/large-profile-mlm --rounds 1 --warmup 0 --profile \
  --methods mlm,mlm-bh
ab "${BASE[@]}" "${DEV[@]}" --out $O/large-e2e-sparse-mlm --rounds 3 --warmup 0 --max-p 1e-3 --methods mlm,mlm-bh
ab "${BASE[@]}" "${DEV[@]}" --out $O/large-compute-mlm --mode compute --rounds 1 --warmup 0 --runs 1 --methods mlm
ab "${BASE[@]}" "${DEV[@]}" --out $O/large-e2e-base-dev --rounds 5 --warmup 0 "${FG[@]}"
ab "${BASE[@]}" "${DEV[@]}" --out $O/large-compute-mlm-more --mode compute --rounds 2 --warmup 0 --runs 2 --methods mlm
ab "${BASE[@]}" --arm "fmt=$(I fmt)" "${DEV[@]}" --out $O/large-writer-mlm --mode writer --rounds 1 --warmup 0 --runs 3 \
  --methods mlm,mlm-bh
python3 -I scripts/bench/association-ab-report.py $O/large-e2e-full   # and so on, one campaign at a time

# TASSEL 5 and PLINK 2 against the current build, and the smoke datasets
scripts/bench/run-benchmarks.sh --scratch "$S/harness" --timeout 21600 --analysis glm,fast-association \
  --datasets large --threads 64 --methods t5-glm,t6-glm,t6-glm-bh,plink2-glm,t5-fast,t6-fast \
  --modes compute,e2e,stages,writer
scripts/bench/run-benchmarks.sh --analysis glm,mlm,fast-association --datasets small
scripts/bench/run-benchmarks.sh --analysis glm,mlm,fast-association --datasets medium --methods \
  t5-glm,t6-glm,t6-glm-add,plink2-glm,kinship,t6-mlm,t6-mlm-add,gcta-mlma,t6-mlm-em-add,gemma-lmm,t5-fast,t6-fast
scripts/bench/run-benchmarks.sh --analysis mlm --datasets medium --methods t5-mlm --modes e2e --warmup 0 --runs 1
scripts/bench/run-benchmarks.sh --analysis fast-association --datasets medium --methods t6-fast --modes stages

# One failure check: earlier reports in place, a 64 MiB file size limit, then what is left. The other cases change
# the command, the writer, or replace the limit with kill -s INT|TERM|KILL 40 s after the start.
F=$(mktemp -d -p "$S") && cd "$F" && echo earlier >stats.tsv && echo earlier >genotypes.tsv && echo unrelated >unrelated.txt
(ulimit -f 65536; JAVA_OPTS="-Xms32g -Xmx32g -XX:ActiveProcessorCount=64" "$(I ovl)/bin/tassel" --report-writer sync \
  glm -i "$D/geno.hmp.txt" -i "$D/pheno.txt" --max-p 1 --save-to-file --site-file stats.txt \
  --allele-file genotypes.txt --report modern --correction bh); echo "exit $?"
ls -A; cat stats.tsv genotypes.tsv   # the three files as they were, and nothing else
```

Everything ran one at a time on an otherwise idle node, in the order above, with two exceptions.
The `large` harness run and the first three smoke runs came between `large-e2e-base-dev` and
`large-compute-mlm-more`. The failure checks came before the `medium` stage profile. The arms'
order in each command is the order of the tables.

Raw rows, in [`bench-281/`](bench-281/):

- **A/B campaigns** (first column `campaign`):
  - [`results.tsv`](bench-281/results.tsv): one row per process, warm-ups included.
  - [`files.tsv`](bench-281/files.tsv): every report file of every run, with its bytes and SHA-256.
  - [`compute.tsv`](bench-281/compute.tsv): every timed compute run.
  - [`writer.tsv`](bench-281/writer.tsv): every writer replay.
  - [`stages.tsv`](bench-281/stages.tsv): every stage of every profiled run.
  - [`arms.tsv`](bench-281/arms.tsv) and [`environment.tsv`](bench-281/environment.tsv): the builds,
    the machine, the input hashes and the settings.
  - [`report.md`](bench-281/report.md): `association-ab-report.py`'s summary of each campaign.
- **The harness runs**, in [`bench-281/harness/`](bench-281/harness/report.md):
  - `run-benchmarks.sh`'s `results.tsv`, `stages.tsv`, `writer.tsv` and `checksums.tsv`, for `large`,
    `small` and `medium`.
  - `environment.tsv`, one block per invocation.
  - `report.md`, `association-report.py`'s summary.
- **The failure checks:** [`failcheck.tsv`](bench-281/failcheck.tsv).

An empty field is written `-`. No file holds a host name or a local path.

### Not measured here

- **wasmJs and Native.** They write synchronously and keep the portable formatter (#278). The
  browser writes no streamed reports, and there is no native CLI to time.
- **TASSEL 5 MLM on `large`.** It took more than 6 hours in #206. The current build's MLM is
  compared with `base` above, not with TASSEL 5. TASSEL 5's MLM is timed on `medium` instead.
- **Lower CPU budgets for GLM modern + BH and for MLM.** The pinned campaigns cover FastAssociation
  and GLM legacy.
- **Many traits, more taxa and the `--output` path.** `traits100k`, the 5,000- to 25,000-taxon
  cohorts, and in-memory results written with `--output` were not rerun.

## FastAssociation across traits and workers (#282)

With 2,000 traits, FastAssociation is slower than TASSEL 5 at 64 threads (#206), and more workers
barely help. This section finds out why before #284 to #288 change the scan. Nothing here changes
the shipped arithmetic, order or output.

### Ranked causes

"Gain" is what a controlled variant recovered on 2,000 traits x 4,096 markers x 996 observations,
sparse output, unless it says otherwise.

| # | Cause | Evidence | Gain | Confidence |
|---|---|---|---|---|
| 1 | **Memory traffic on the trait matrix.** Every marker reads all 16 MB of residuals, on every worker | Time per test goes from 2.0 to 19 µs between 1 and 64 workers, and instructions per cycle from 0.79 to 0.12. Reusing 32 cached columns under the same schedule, or testing 8 markers per pass over the matrix, removes it | 5.6x (tile of 8) to 6.6x (cached columns) at 64 workers; 1.1x to 1.2x at 1 and 4 | High |
| 2 | **Where the matrix lives.** It behaves as if it sat on one of the 8 NUMA nodes | Default placement (3.91 s) matches memory bound to one node (3.99 s); interleaved pages take 2.19 s. TASSEL 5 gains from interleaving too (1.66 to 1.24 s) | 1.8x as shipped; 1.2x once tiled | High that placement matters, medium on why: page locations were not read |
| 3 | **Scalar arithmetic.** Each dot product is one chain of dependent additions | At 1 worker 98% of worker time is the test phase, and removing the memory traffic alone gains little. Unrolling plus a tile of 8 reaches 2.55 instructions per cycle | 2.0x at 1 worker, 1.9x at 4, nothing beyond the tile at 64 | High on this CPU, which has no AVX2 |
| 4 | **Records, when every pair is reported.** p-value, F and allocation | 38% to 48% of worker time at 1 and 4 workers from 30 traits up: 1.9 µs a record at 1 worker, as long as the test itself. JFR puts at least 12% of all samples at 64 workers in the p-value functions and 3.5% in building records | Not isolated by a variant | High on the cost, medium on the split |
| 5 | **Genotype blocks copied by one coroutine, with few traits.** The scan always names its taxa, so `siteBlocks` takes the generic path, one `genotype()` call per byte | 3 traits, 100,000 markers, 64 workers: 0.27 to 0.30 s of a 0.42 to 0.46 s scan is spent there, while the workers wait | Not isolated by a variant; it caps the 3-trait speedup near 12x | High |
| 6 | **Barriers after short runs.** 64 markers a run at 2,000 traits is one marker per worker | Workers wait 48% of the time, but mostly because of cause 1. With no tests at all, the same schedule takes 0.19 s, decoding included, against 3.91 s. Runs 8x longer gain nothing by default | 0.98x by default, 1.7x with interleaved memory | High that hand-off is cheap, medium on the rest |
| 7 | **Formatting and writing the complete report.** The scan waits for the sink | `traits-check` at `maxP` 1, end to end: 1.25 s formatting and 0.70 s writing against 2.29 s of analysis (stage profile, 3 runs). Sparse output: 0.05 s | Not isolated here; see #281 | High |

Decode, coding and rotation (`Q'`) are not on the list with many traits: together about 1% of worker
time or less at 2,000 traits. At 3 traits they are 60% of it at 1 worker, and they scale.

What this suggests for the follow-ups:

- **#284 (tiles)** addresses the largest cause, and makes placement (cause 2) nearly irrelevant.
  At 64 workers it is the tile that matters; unrolling adds nothing there but doubles 1 to 4 workers.
- **#285 (scheduling)** gains little on its own. It is needed so that a tile fits in a worker's share:
  one marker per worker leaves nothing to tile. `runLength` also ignores divisibility: 1,000 traits
  give runs of 65 markers for 64 workers, so one worker gets two markers and 63 wait for it. That is
  read off the formula; no variant isolates it.
- **#287 (kernel choice)** should keep the 3-trait case, where the matrix fits in cache and cause 5
  dominates.

### Throughput

Median of 3, profiled, sparse output (`maxP` 1e-5), millions of tests a second:

| Traits | Matrix | 1 worker | 4 workers | 64 workers | Speedup at 64 | Markers per run, 64 workers |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 0.02 MB | 0.06 | 0.22 | 0.67 | 12.0x | 4,096 |
| 30 | 0.2 MB | 0.34 | 1.05 | 4.86 | 14.2x | 2,184 |
| 200 | 1.6 MB | 0.50 | 1.51 | 9.77 | 19.6x | 327 |
| 1,000 | 8 MB | 0.53 | 1.51 | 3.41 | 6.5x | 65 |
| 2,000 | 16 MB | 0.50 | 1.55 | 1.66 | 3.3x | 64 |

Two cores share 2 MB of L2 and eight share 6 MB of L3, so the fall starts where the matrix stops
fitting. Complete output, missing calls and dominance have the same shape
([`report.md`](bench-282/report.md)).

### Run length against placement

64 workers. Each cell is three separate processes in rotated order, 3 timed runs each: the median of
the processes' medians, and their range.

| Kernel | Markers per run | Default | One node | Interleaved |
|---|---:|---:|---:|---:|
| shipped | 64 | 3.91 s (3.76 to 4.06) | 3.99 s (3.88 to 4.02) | 2.19 s (2.15 to 2.20) |
| shipped | 512 | 3.99 s (3.88 to 4.38) | 4.03 s (4.00 to 4.05) | 1.29 s (1.24 to 1.35) |
| shipped | 4,096 | 2.97 s (2.71 to 3.32) | 3.88 s (3.87 to 4.09) | 1.10 s (0.95 to 1.13) |
| 32 cached columns | 64 | 0.59 s (0.55 to 0.66) | 0.62 s (0.62 to 0.64) | 0.58 s (0.58 to 0.59) |
| tile of 8 | 512 | 0.70 s (0.68 to 0.73) | 0.63 s (0.63 to 0.65) | 0.60 s (0.58 to 0.63) |

The cached kernel reads the wrong columns for most traits on purpose, so its results are not
associations. It only shows what the same schedule costs without the traffic.

### Full size

`traits100k` (1,000 taxa x 100,000 markers x 2,000 traits), 64 workers, 3 runs. Every row reports
18,133 pairs.

| Scan | Median |
|---|---:|
| TASSEL 5, 64 testers | 29.4 s (28.4 to 31.6) |
| TASSEL 6 as shipped (`bc0c8e7`) | 105.6 s (89.6 to 111.3) |
| Shipped scan, interleaved memory | 49.7 s (49.5 to 49.8) |
| Spike kernel, tile of 8, 512 markers a run | 14.8 s (14.6 to 15.0) |

The first two come from the benchmark harness and the last two from the spike, which counts records
instead of keeping them. The tiled kernel is a measurement, not an implementation: #284 has to show
its statistical agreement.

### Uncertainty

- **Processes differ more than runs.** 18 timed runs of the shipped scan, same input, 64 workers,
  default placement, span 2.45 to 4.62 s (median 3.88 s). An early suite put 8x longer runs at 1.4x to
  1.7x; the rotated rounds do not support that. Use the rounds table for 64-worker ratios, not the
  single-process suites.
- **Whole-block runs at default placement are not settled.** They were 1.3x faster in all three
  rounds (2.97 s) but slower in the variants suite (3.28 s against 2.59 s).
- **Placement is inferred** from the match between default and one-node timings. Under default
  placement slower runs also migrated more pages (Spearman 0.63 to 0.87, 9 runs a cell), so automatic
  NUMA balancing may add to the spread. One-node runs hardly migrate and are just as slow, so
  migration is not the main cost.
- **The counter cannot tell L3 from memory.** "L2 fills" are lines that entered a core's L2 from
  anywhere else.
- **One machine.** A 2011 Opteron with 8 NUMA nodes, two cores to an FPU, and no AVX2. The order of
  causes 2 and 3 may well change on a current CPU with one or two nodes.

### The instrument

`FastScanProfile` is a coroutine-context element, absent unless a caller adds one.
`tassel dev association-bench --operation fast-association --scan-profile FILE` adds it and writes the time per phase and
worker. With it on, records are identical (`FastScanProfileTest`), and a scan took 0.93x to 1.12x as
long at 1 worker. At 64 workers with 2,000 traits the ratio is lost in the noise.

With it off, the branch matches the baseline `bc0c8e7`:

| Case | Baseline | Branch | Ratio | p |
|---|---:|---:|---:|---:|
| `medium`, 1 thread, 9 runs | 4.302 s | 4.533 s | 1.05 | 0.6 |
| `medium`, 64 threads, 25 runs | 0.843 s | 0.842 s | 1.00 | 0.49 |
| 2,000 traits, 4 threads, 9 runs | 5.498 s | 5.484 s | 1.00 | 0.93 |
| 2,000 traits, 64 threads, interleaved, 9 runs | 2.122 s | 2.091 s | 0.99 | 0.55 |
| `traits-check` to files, `maxP` 1, 3 runs | 5.81 s | 6.16 s | 1.06 | 0.4 |
| 2,000 traits to files, `maxP` 1e-5, 3 runs | 9.06 s | 8.79 s | 0.97 | 0.4 |

No difference is separated from noise. The two 1.05 to 1.06 cells could hide a cost of a few percent.
The report files are byte-identical in both end-to-end cases.

### Protocol and data

Same node as #206: 4x Opteron 6272, 64 cores, 8 NUMA nodes, 503 GiB, JDK 25.0.5.1, idle, pinned with
`taskset`. `-Xms` = `-Xmx` = 16 GB for the suites and rounds, 32 GB for the full-size runs. Every process
discards a warm-up scan. "1", "4" and "64 workers" also set the JVM's processor count.

```bash
scripts/bench/run-benchmarks.sh --analysis fast-association --datasets traits100k   # writes the inputs
./gradlew -Ptassel.spikes=true :tassel-cli:installDist :spikes:glm-bench:writeClasspath
scripts/bench/fast-scaling.sh --data build/bench/association/data --out OUT placement variants sweep extra overhead
scripts/bench/fast-scaling.sh --data build/bench/association/data --out OUT-ROUNDS rounds
python3 -I scripts/bench/fast-scaling-report.py OUT --profile-summary OUT/profile-summary.tsv
```

In [`bench-282/`](bench-282/): `report.md` (every generated table), `runs.tsv` (every timed run and
warm-up), `counters.tsv`, `profile.tsv` (one row per profiled run), `jfr.tsv` (top frames),
`baseline-compute.tsv` and `baseline-e2e.tsv`, `tassel5-placement.tsv`, `traits100k-baseline.tsv`, and
`environment.tsv` with the input hashes.

## FastAssociation in marker and trait tiles (#284)

`FastKernel.Tiled` tests up to 32 markers against four traits at a time instead of one marker against one
trait. Its records are the scalar scan's **bit for bit**. It is internal and not the default: #285 has to give
workers enough markers to fill a tile, and [#287](#fastassociations-choice-of-kernel-287) chooses the kernel.

### Result

Additive model, about 1,000 taxa, `maxP` 1e-5 unless noted, compute only. Median wall time (range).

| Traits x markers | Workers | Markers per run | Reference | Tiled | Speedup |
|---|---:|---:|---:|---:|---:|
| 3 x 100,000 (control) | 1 | 4,096 | 4.25 s (4.24 to 4.28) | 3.58 s (3.54 to 3.60) | 1.19x |
| | 4 | 4,096 | 1.27 s (1.26 to 1.30) | 1.02 s (1.01 to 1.06) | 1.25x |
| | 64 | 4,096 | 0.42 s (0.36 to 0.49) | 0.42 s (0.39 to 0.48) | 1.00x |
| 200 x 10,000 (`traits-check`) | 1 | 327 | 5.22 s (5.20 to 5.32) | 1.89 s (1.83 to 1.92) | 2.77x |
| | 4 | 327 | 1.43 s (1.27 to 1.45) | 0.57 s (0.46 to 0.59) | 2.52x |
| | 64 | 327 | 0.19 s (0.16 to 0.21) | 0.12 s (0.11 to 0.14) | 1.54x |
| | 64 | 2,048 | 0.17 s (0.13 to 0.19) | 0.11 s (0.09 to 0.13) | 1.57x |
| `traits-check`, `maxP` 1 | 1 | 327 | 9.47 s (9.41 to 9.66) | 4.96 s (4.90 to 5.06) | 1.91x |
| | 4 | 327 | 2.53 s (2.44 to 2.64) | 1.63 s (1.54 to 1.68) | 1.55x |
| | 64 | 327 | 0.37 s (0.28 to 0.42) | 0.27 s (0.23 to 0.30) | 1.33x |
| | 64 | 2,048 | 0.31 s (0.24 to 0.37) | 0.25 s (0.22 to 0.28) | 1.22x |
| 2,000 x 4,096 | 1 | 32 | 17.13 s (16.83 to 17.16) | 4.40 s (4.38 to 4.85) | 3.89x |
| | 4 | 32 | 5.30 s (5.09 to 5.42) | 1.64 s (1.51 to 1.82) | 3.22x |
| | 4 | 128 | 5.25 s (5.02 to 5.45) | 1.49 s (1.35 to 1.65) | 3.53x |
| | 64 | 64 | 3.93 s (2.53 to 4.76) | 3.95 s (2.22 to 4.33) | 1.00x |
| | 64 | 2,048 | 2.46 s (2.01 to 4.14) | 0.32 s (0.29 to 0.46) | **7.69x** |

Both kernels report the same number of pairs in every cell. Runs of 327, 4,096, 32 (1 and 4 workers), and 64
markers are what the shipped schedule gives. The other rows raise `chunkRecords` so that a run holds 32 markers for
every worker.

- **With 2,000 traits and 64 workers the gain depends on #285.** The shipped schedule gives each worker one marker, so
  there is nothing to tile and the kernel runs the scalar loop.
- **With complete output the gain is smaller**, because building records takes as long as testing.

### Full size

`traits100k` (1,000 taxa x 100,000 markers x 2,000 traits), 64 workers, 18,133 pairs from each:

| Scan | Runs | Wall |
|---|---:|---:|
| Reference, shipped schedule | 1, no warm-up | 83.3 s |
| Tiled, 2,048 markers a run | 3 | 5.4 s (5.2 to 5.5) |
| For comparison, from #282 on this host the same day: reference | 3 | 105.6 s (89.6 to 111.3) |
| TASSEL 5, 64 testers, from #282 | 3 | 29.4 s (28.4 to 31.6) |

The tiled row changes the kernel and the schedule together. The 2,000-trait rows above separate them: longer runs alone
do not make the reference reliably faster. The #274 target (2x on this panel) is within reach but not met by anything a
user can run yet.

### Default path and whole command

`base` is `ae3ca7f`, `branch` this change as it ships, and `tiled` the same build with the default switched to `Tiled`,
which exists only for this table. `medium` has three traits.

| Case | base | branch | tiled |
|---|---:|---:|---:|
| `traits-check` to a file, `maxP` 1, 64 workers, 3 runs | 5.94 s (5.50 to 5.97) | 5.75 s (5.70 to 6.45) | 5.25 s (5.17 to 5.32) |
| `medium`, compute, 64 workers, 24 runs | 0.84 s (0.73 to 0.93) | 0.79 s (0.74 to 0.96) | 0.82 s (0.71 to 0.95) |
| `medium`, compute, 1 worker, 9 runs | 4.24 s (4.20 to 4.61) | 4.35 s (4.20 to 4.74) | 3.47 s (3.38 to 3.87) |
| `traits-check`, compute, `maxP` 1, 1 worker, 9 runs | 9.59 s (9.10 to 10.53) | 9.62 s (9.21 to 10.65) | 7.01 s (6.55 to 7.41) |

The default is unchanged within noise (p 0.38 or more in every compute case). All 12 runs that wrote the
121,950,224-byte report wrote the same bytes, whichever build.

### Microbenchmark

`FastAssociationBenchmarkTest`, in-memory synthetic panels of 1,000 taxa, 3 runs after a warm-up. It fails unless the
records are equal, which they were.

| Traits | Workers | Markers per run | Reference | Tiled | Speedup |
|---:|---:|---:|---:|---:|---:|
| 3 | 1 | 4,096 | 0.362 s (0.356 to 0.375) | 0.272 s (0.272 to 0.274) | 1.33x |
| 3 | 64 | 4,096 | 0.058 s (0.056 to 0.086) | 0.059 s (0.059 to 0.063) | 0.98x |
| 200 | 1 | 327 | 1.915 s (1.651 to 1.917) | 0.505 s (0.493 to 0.528) | 3.80x |
| 200 | 64 | 327 | 0.091 s (0.088 to 0.097) | 0.070 s (0.063 to 0.074) | 1.31x |
| 200 | 64 | 2,048 | 0.077 s (0.077 to 0.079) | 0.053 s (0.048 to 0.060) | 1.46x |
| 2,000 | 1 | 32 | 8.285 s (8.276 to 8.344) | 2.116 s (2.102 to 2.149) | 3.91x |
| 2,000 | 64 | 64 | 2.114 s (2.100 to 2.191) | 1.802 s (1.543 to 2.393) | 1.17x |
| 2,000 | 64 | 2,048 | 2.319 s (2.159 to 2.364) | 0.163 s (0.160 to 0.174) | 14.21x |

### Tile sizes and layouts

`scripts/bench/TileLayoutBench.java` times the inner products alone, on random numbers: microseconds of one thread per
pair, 2,000 traits x 996 observations (400 x 4,996 in the last column). Every kernel adds each pair's products in
observation order, and every one gave the plain loop's bits.

| Kernel | Tile | 1 thread | 64 threads | 1 thread, 4,996 observations |
|---|---:|---:|---:|---:|
| One pair at a time (reference) | 1 | 2.65 | 15.26 | 9.59 |
| One pair at a time, tiled | 32 | 2.09 | 3.32 | 8.71 |
| 1 marker x 4 traits | 32 | 0.83 | 1.78 | 3.11 |
| **2 markers x 4 traits** | 2 | 0.82 | 7.81 | 3.30 |
| | 8 | 0.69 | 2.34 | 2.79 |
| | 16 | 0.68 | 1.61 | 2.96 |
| | **32** | **0.66** | **1.61** | **2.24** |
| | 64 | 0.66 | 1.50 | 2.49 |
| 4 markers x 2 traits | 32 | 1.04 | 1.71 | 2.91 |
| 2 x 4 in blocks of 256 observations | 32 | 0.81 | 1.90 | 3.40 |
| Markers interleaved | 32 | 1.31 | 2.30 | 5.40 |
| Traits interleaved | 32 | 1.16 | 2.34 | 6.43 |

- **2 x 4 on the matrices as they are stored** is as fast as anything here, so nothing is repacked.
- **32 markers.** 16 to 64 are close at 64 threads. 32 is the best or level with it on one thread at both sizes, and
  costs 256 KB a worker at 1,000 observations.
- **Tiling matters at 64 threads and passes at one**, as #282 found: the tiled plain loop is 4.6x the reference at 64
  threads and 1.3x at one.

### Why no recheck at the threshold

The issue asked for borderline pairs to be settled by the reference path. A kernel that adds in another order needs that.
This one keeps a separate sum for each pair in the reference's order, so `r2` has the same bits and the recheck could never
fire. `FastTiledKernelTest` compares whole records for equality at every tile size and trait remainder, and the #283 suite
puts `maxP` within one ulp of single pairs' p-values.

### Uncertainty

- **Short scans needed more warm-up.** With one warm-up and three runs, 64-worker cells under a second gave ratios from
  0.68x to 1.51x. The rows above for them, and for 2,000 traits at 64 markers a run, are from a rerun: four processes
  each in alternating kernel order, with five warm-ups and 15 runs (one and three at 2,000 traits). `runs.tsv` keeps both;
  the rerun's suites start with `short-`.
- **The 2,000-trait, 64-worker rows are bimodal** between processes, as in #282. At 64 markers a run both kernels run the
  same loop, so that row shows the noise.
- **One machine**, the Opteron of #282. The two-core FPU and 16 KB of L1 may favor other shapes than a current CPU does.
- **Wasm and Native are tested, not timed.** #287 (below) timed them before it picked a kernel there.

### Protocol and data

Same node, inputs, JDK, and pinning as #282, heap 16 GB (32 GB at full size), one warm-up scan discarded unless noted.
Cells of 1 and 4 workers ran at the same time on NUMA nodes of their own; 64-worker cells ran alone.

```bash
./gradlew -Ptassel.spikes=true :tassel-cli:installDist :spikes:glm-bench:writeClasspath
scripts/bench/fast-scaling.sh --data build/bench/association/data --out OUT kernels
python3 -I scripts/bench/fast-scaling-report.py OUT
java -Xms4g -Xmx4g scripts/bench/TileLayoutBench.java 64 64
TASSEL_BENCHMARK=1 ./gradlew :tassel-core:jvmTest --tests '*FastAssociationBenchmarkTest*' --rerun -i
```

`jvmTest` normally runs under Kover's coverage agent, whose counters dominate the time when every core runs the same
loop: the unchanged scan of 200 traits took 1.81 s with it and 0.09 s without, at 64 workers. The build now leaves the
agent out when `TASSEL_BENCHMARK=1`. Earlier multi-worker figures from `GlmBenchmarkTest` and the other `jvmTest`
benchmarks may include it.

In [`bench-284/`](bench-284/): `runs.tsv` (every timed scan), `ab.tsv` (the three builds), `layouts.tsv`, and
`environment.tsv` with the commits and input hashes.

## FastAssociation scheduling (#285)

A run is the markers the workers share before they wait for each other. It used to be one chunk of results: with 2,000
traits and 64 workers, one marker a worker. Now a run holds two tiles of 32 markers for every worker, and results still go
to the sink in chunks of at most `max(chunkRecords, workers x traits)` records, in the same order. The kernel is unchanged,
so the default was still `FastKernel.Reference` until #287 (below).

### Result

`base` is `05284e8`, before this change, and `branch` is `af0727e`. "Reference" is the change of schedule alone, and "Tiled"
the kernel of #284 under each schedule. About 1,000 taxa, compute only, median wall time (range).

| Traits x markers | `maxP` | Workers | Reference, base | Reference, branch | Tiled, base | Tiled, branch |
|---|---:|---:|---:|---:|---:|---:|
| 2,000 x 4,096 | 1e-5 | 64 | 4.01 s (2.69 to 4.64) | 2.84 s (1.86 to 3.27) | 4.02 s (2.57 to 4.90) | **0.33 s** (0.28 to 0.38) |
| | 1 | 64 | 3.42 s (2.87 to 4.30) | 2.61 s (1.90 to 3.70) | 3.71 s (3.25 to 4.33) | **0.89 s** (0.79 to 1.35) |
| | 1e-5 | 4 | 5.10 s (5.04 to 5.27) | 4.99 s (4.99 to 5.22) | 1.48 s (1.46 to 1.67) | 1.52 s (1.48 to 1.78) |
| | 1e-5 | 1 | 19.96 s (19.61 to 20.49) | 16.40 s (16.36 to 17.66) | 4.58 s (4.51 to 5.03) | 4.68 s (4.43 to 5.08) |
| 200 x 10,000 (`traits-check`) | 1e-5 | 64 | 0.195 s (0.164 to 0.207) | 0.167 s (0.154 to 0.184) | 0.126 s (0.117 to 0.137) | 0.125 s (0.108 to 0.134) |
| | 1 | 64 | 0.353 s (0.316 to 0.376) | 0.287 s (0.273 to 0.325) | 0.272 s (0.236 to 0.293) | 0.239 s (0.230 to 0.272) |
| | 1e-5 | 4 | 1.47 s (1.25 to 1.52) | 1.31 s (1.29 to 1.40) | 0.73 s (0.45 to 0.76) | 0.45 s (0.43 to 0.65) |
| | 1 | 4 | 2.50 s (2.46 to 2.57) | 2.50 s (2.42 to 2.56) | 1.61 s (1.57 to 1.65) | 1.57 s (1.56 to 1.72) |
| | 1e-5 | 1 | 4.87 s (4.77 to 5.02) | 4.14 s (3.77 to 4.16) | 1.39 s (1.29 to 1.64) | 1.45 s (1.28 to 1.77) |
| | 1 | 1 | 9.37 s (9.22 to 9.67) | 7.53 s (7.36 to 7.72) | 4.89 s (4.70 to 5.04) | 4.87 s (4.70 to 5.19) |
| 3 x 100,000 (control) | 1e-5 | 64 | 0.411 s (0.354 to 0.459) | 0.393 s (0.367 to 0.501) | 0.421 s (0.395 to 0.500) | 0.404 s (0.382 to 0.488) |
| | 1e-5 | 4 | 1.28 s (1.27 to 1.29) | 1.27 s (1.26 to 1.28) | 1.02 s (1.02 to 1.05) | 1.02 s (1.02 to 1.02) |
| | 1e-5 | 1 | 4.84 s (4.78 to 5.18) | 4.25 s (4.24 to 4.26) | 3.34 s (3.34 to 3.36) | 3.45 s (3.45 to 3.46) |

Every arm of a cell reports the same number of pairs. With 64 workers: 3 processes of 3 runs an arm at 2,000 traits and 4
of 9 at the others, in rounds. With 1 and 4 workers: one process of 3 runs.

- **The tiled kernel needed this.** With 2,000 traits and 64 workers it is 12x as fast as before on sparse output and 4x
  with every pair reported. Under the old schedule it was no faster than the reference.
- **The schedule alone helps the shipped kernel less**: 1.2x to 1.4x at 64 workers and 200 traits or more, with ranges
  that overlap at 2,000. #282 predicted little.
- **Few workers and few traits are unchanged**, as intended. The largest slowdowns are 5% for Tiled with 200 traits and one
  worker, inside its range, and 3% for Tiled with 3 traits and one worker, which repeats. The reference is 1.1x to 1.2x
  faster on one worker, where there is nothing to schedule. Its loop no longer builds records, so it may compile better;
  that was not looked into.

### Full size

`traits100k` (1,000 taxa x 100,000 markers x 2,000 traits), 64 workers, `maxP` 1e-5, 18,133 pairs from each. One process of
three runs an arm without a warm-up, so the range includes a first scan.

| Scan | Wall |
|---|---:|
| Reference, base | 73.2 s (66.4 to 77.8) |
| Reference, branch | 44.1 s (34.4 to 61.8) |
| Tiled, branch | 5.21 s (5.06 to 8.12) |
| TASSEL 5, 64 testers, from #282 | 29.4 s (28.4 to 31.6) |

So the kernel a user gets is still slower than TASSEL 5 on this panel, and the tiled one is 5.6x as fast. (Since #287 users get the
tiled one here; [#288](#fastassociations-scaling-and-agreement-288) times it.) Tiled on the base
was not run at this size.

### Hand-offs and idle workers

64 workers, with the scan profile on (3 runs, one process an arm). A hand-off gives work to more than one worker and waits
for all of them. Percentages are of 64 workers times the wall time.

| Traits x markers, `maxP` | Arm | Hand-offs | Idle | of it, waiting for the last worker |
|---|---|---:|---:|---:|
| 2,000 x 4,096, 1e-5 | Reference, base | 64 | 36% | 31% |
| | Reference, branch | 2 | 25% | 23% |
| | Tiled, base | 64 | 45% | 38% |
| | Tiled, branch | 2 | 30% | 13% |
| 2,000 x 4,096, 1 | Reference, base | 64 | 44% | 39% |
| | Reference, branch | 65 | 18% | 13% |
| | Tiled, base | 64 | 33% | 26% |
| | Tiled, branch | 65 | 25% | 10% |
| 200 x 10,000, 1 | Reference, base | 32 | 51% | 31% |
| | Reference, branch | 34 | 33% | 10% |
| | Tiled, base | 32 | 51% | 27% |
| | Tiled, branch | 34 | 42% | 9% |
| 3 x 100,000, 1e-5 | Reference, base | 25 | 82% | 10% |
| | Reference, branch | 25 | 83% | 5% |

With every pair reported there are as many hand-offs as before, one for each chunk of records, but each is short. With 3
traits the workers mostly wait for one coroutine to copy the genotype blocks (cause 5 of #282), which this does not change.

### Whole command, and the first scan of a process

`fast-association --write-to-file --max-p 1`, 64 threads, default kernel, 5 runs an arm in alternating order after one
discarded:

| Input | base | branch | Peak RSS, base | Peak RSS, branch | Report |
|---|---:|---:|---:|---:|---|
| `traits-check` | 5.97 s (5.89 to 6.05) | 5.48 s (5.46 to 5.68) | 0.96 GiB | 0.92 GiB | 121,950,224 bytes, identical |
| 2,000 x 4,096 | 16.03 s (14.95 to 16.16) | 15.88 s (15.01 to 16.22) | 3.00 GiB | 2.79 GiB | 512,385,393 bytes, identical |

A command is one cold scan, and warm timings hid a problem there. With long runs from the start, a trial build scanned
`traits-check` 1.3x as fast in a warm process, and its complete command was 16% **slower** (6.51 s against 5.59 s, 5 runs):
records were made only after a run of 4,096 markers was tested, so the code for them was compiled after the code for the
tests instead of along with it. Hence two rules: a run that is sure to fit one chunk makes each marker's records right after its tests, and the runs of the first
site block are that short where that still gives each worker a full pass. First scans of `traits-check`, `maxP` 1, 64
workers, reference kernel:

| Schedule | First scan |
|---|---:|
| base | 2.26 s (2.02 to 3.75), 27 processes |
| Long runs from the start | 3.68 s (3.17 to 3.90), 3 |
| One short run, then long ones | 3.03 s (2.74 to 4.09), 21 |
| A first block of short runs, records made with the tests | 2.54 s (2.48 to 2.62), 6 |
| The same, one record loop for both kinds of run (**shipped**) | 2.14 s (2.05 to 2.36), 6 |

### Memory

A run's hits wait as 12 bytes a pair, so the scan holds at most `12 x run x traits` bytes of them and one chunk of records
(two with the overlapped writer of #280). For 2,000 traits and 64 workers that is 98 MB when every pair is reported, and
nearly nothing at a usual `maxP`. Smallest `-Xmx` of 128, 192, 256, 320, 384, and 1,024 MB that finished 2,000 x 4,096 at
`maxP` 1 with a sink that drops its records:

| | base | branch |
|---|---:|---:|
| Reference | 128 MB | 256 MB |
| Tiled | 128 MB | 320 MB |

**So complete output of many traits on many workers needs up to about 200 MB more heap.** Peak RSS of the whole command at
16 GB of heap does not show it.

### Tiles per worker

Tiled, `maxP` 1e-5, 2,000 traits, from trial builds before the schedule was settled:

| Schedule | 64 workers, 100,000 markers | Waiting for the last | 16 workers, 4,096 markers |
|---|---:|---:|---:|
| 1 tile a worker, fixed shares | 5.60 s (5.55 to 5.64) | 17% to 18% | |
| 1 tile a worker, taken in turn | 5.39 s (5.38 to 5.41) | 17% | 0.58 s (0.56 to 0.66) |
| **2 tiles** | 5.04 s (5.01 to 5.06) | 12% | 0.54 s (0.48 to 0.61) |
| 4 tiles | | | 0.52 s (0.44 to 0.56) |
| 8 tiles | | | 0.55 s (0.50 to 0.58) |

Two timed runs at full size and five at 16 workers. Two to eight tiles are within noise of each other, and the hits a run
may hold grow with it, so it is two.

### Uncertainty

- **64-worker cells are noisy**, above all the reference at 2,000 traits, as in #282: its ranges span up to 2x. Use its
  ratios as rough.
- **1- and 4-worker cells are one process each.** Tiled on `traits-check` with 4 workers is bimodal (0.45 or 0.75 s) in
  both builds, so its 1.6x is not a gain.
- **The first-scan table is from trial builds**, a few processes each. The commands above are the shipped build.
- **One machine**, the Opteron of #282. Wasm and Native are tested, not timed.

### Protocol and data

Same node, inputs, JDK, and pinning as #282, heap 16 GB (32 GB at full size), and the JVM's default collector; the first-scan
and memory tables are from single processes with the parallel one. Each campaign process discards 1 to 5 warm-up scans, except at full size. Cells of 1 and 4 workers ran at
the same time on NUMA nodes of their own; 64-worker cells ran alone. `BASE` is a checkout of `05284e8`.

```bash
./gradlew -Ptassel.spikes=true :tassel-cli:installDist :spikes:glm-bench:writeClasspath   # in both checkouts
CP=BASE/spikes/glm-bench/build/glm-bench/classpath.txt; DATA=build/bench/association/data
SPECS="2000:4096:1e-5 2000:4096:1" scripts/bench/fast-scaling.sh --data $DATA --base $CP --out OUT-MANY \
  --workers 64 --runs 3 --warmup 1 --rounds 3 schedule
SPECS="3:100000:1e-5 200:check:1e-5 200:check:1" scripts/bench/fast-scaling.sh --data $DATA --base $CP --out OUT-FEW \
  --workers 64 --runs 9 --warmup 5 --rounds 4 schedule
PROFILE=1 scripts/bench/fast-scaling.sh --data $DATA --base $CP --out OUT-PROFILE --workers 64 --runs 3 --warmup 1 schedule
python3 -I scripts/bench/fast-scaling-report.py OUT-MANY
scripts/bench/association-ab.sh --base BASE/tassel-cli/build/install/tassel \
  --candidate tassel-cli/build/install/tassel --data $DATA/traits-check --out OUT-E2E --mode e2e --rounds 5 \
  --methods fast --max-p 1 --threads 64 --heap 16g --pin
```

In [`bench-285/`](bench-285/): `runs.tsv` (every scan of the campaign, warm-ups included), `profile.tsv` (one row per profiled
scan), `e2e.tsv`, `memory.tsv`, `first-scans.tsv` and `tiles-per-worker*.tsv` (trial builds), and `environment.tsv` with the
commits and input hashes.

## FastAssociation's additive plus dominance model in tiles (#286)

`FastKernel.Tiled` now tests the additive plus dominance model in tiles too. A marker tested with 2 df has two columns, its
dosage and its heterozygote indicator, and one pass takes both against four traits. A marker whose indicator adds nothing
(1 df) has one column, and two of those share a pass, as under the additive model. Its records are the scalar scan's
**bit for bit** under both models. The default was still `FastKernel.Reference` until #287 (below).

### Result

`base` is `9ad2cd0`, before this change, where `Tiled` ran the scalar loop under this model, and `branch` is `6a24424`. About
1,000 taxa with 3.4% heterozygous calls, so nearly every marker has 2 df. Compute only, median wall time (range).

| Traits x markers | `maxP` | Workers | Reference, base | Reference, branch | Tiled, branch | Tiled against base | Tiled, tests/s |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2,000 x 4,096 | 1e-5 | 1 | 18.83 s (18.83 to 19.64) | 19.91 s (18.82 to 21.40) | 9.56 s (9.03 to 10.01) | 1.97x | 0.86 M |
| | 1e-5 | 4 | 6.09 s (6.02 to 6.16) | 5.96 s (5.93 to 6.16) | 3.00 s (2.98 to 3.08) | 2.03x | 2.73 M |
| | 1e-5 | 64 | 2.94 s (2.03 to 3.58) | 3.06 s (1.69 to 3.57) | **0.46 s** (0.43 to 1.25) | 6.4x | 17.7 M |
| | 1 | 64 | 3.63 s (1.87 to 4.00) | 2.20 s (1.72 to 3.01) | **0.88 s** (0.72 to 1.33) | 4.1x | 9.3 M |
| 200 x 10,000 (`traits-check`) | 1e-5 | 1 | 4.80 s (4.43 to 5.31) | 4.63 s (4.42 to 5.19) | 2.83 s (2.76 to 3.17) | 1.70x | 0.71 M |
| | 1e-5 | 4 | 1.56 s (1.50 to 1.61) | 1.52 s (1.46 to 1.56) | 0.90 s (0.87 to 0.94) | 1.75x | 2.24 M |
| | 1e-5 | 64 | 0.178 s (0.164 to 0.195) | 0.182 s (0.158 to 0.193) | 0.175 s (0.160 to 0.195) | 1.02x | 11.4 M |
| | 1 | 1 | 6.62 s (6.57 to 6.68) | 6.60 s (6.56 to 6.85) | 4.96 s (4.95 to 4.99) | 1.33x | 0.40 M |
| | 1 | 4 | 2.25 s (2.23 to 2.26) | 2.22 s (2.21 to 2.32) | 1.73 s (1.72 to 1.76) | 1.30x | 1.15 M |
| | 1 | 64 | 0.268 s (0.251 to 0.308) | 0.274 s (0.259 to 0.321) | 0.255 s (0.245 to 0.288) | 1.05x | 7.8 M |
| 3 x 100,000 | 1e-5 | 1 | 5.96 s (5.86 to 6.04) | 6.21 s (6.08 to 6.43) | 5.18 s (5.12 to 5.24) | 1.15x | 0.06 M |
| | 1e-5 | 4 | 1.86 s (1.84 to 1.91) | 1.94 s (1.90 to 1.96) | 1.61 s (1.55 to 1.68) | 1.16x | 0.19 M |
| | 1e-5 | 64 | 0.455 s (0.429 to 0.506) | 0.459 s (0.416 to 0.516) | 0.470 s (0.454 to 0.527) | 0.97x | 0.64 M |

Every arm of a cell reports the same number of pairs. Each cell has 3 processes an arm in rounds: of 1 or 2 runs at 1 and 4
workers, and at 64 of 3 runs with 2,000 traits and 9 with fewer.

- **With 2,000 traits it is 2.0x as fast on 1 and 4 workers, and 4x to 6x on 64.** There the trait matrix no longer fits in
  cache, which is what tiles are for (#282). The gain is less than the additive model's, which tests one column instead
  of two in each half of a pass and in #285 was up to 12x as fast.
- **On 64 workers with 200 traits or fewer it gains nothing.** With 3 traits it is slower on short scans (below). #287
  should keep the scalar route there.
- **The default loop is 2% to 4% slower with 3 traits on 1 and 4 workers**, in all three campaigns that timed it. Its coding
  and orthogonalization are functions now, which both kernels call. Reading the dosage once instead of twice in the coding
  did not win it back. With 2,000 traits on one worker its medians were 4% and 6% slower in two campaigns, inside a range of
  14%. Elsewhere it is level or too noisy to tell.
- **The additive model's tiles are unchanged**: within 3% of base in every cell timed, which are 200 and 2,000 traits on 1 and
  4 workers, and 3, 200, and 2,000 on 64.

### Full size

`traits100k` (1,000 taxa x 100,000 markers x 2,000 traits), 64 workers, `maxP` 1e-5, 17,516 pairs from each. One process of
three runs, without a warm-up:

| Scan | Wall |
|---|---:|
| Reference | 42.1 s (38.4 to 42.7) |
| Tiled | 10.8 s (10.5 to 12.9) |

A second campaign had the reference at 54.9 s (48.8 to 67.3), so the gain is 3.9x to 4.9x. The additive model's tiled scan
took 5.2 s in #285. TASSEL 5's `EqtlAssociationPlugin` was not timed.

### Whole command

`fast-association --write-to-file --max-p 1`, 64 threads, after one discarded round. `tiled` is the branch with the default
switched, a build that exists only for this table.

| Input and model | Runs | base | branch | tiled | Report |
|---|---:|---:|---:|---:|---|
| `traits-check`, additive plus dominance | 5 | 6.86 s (6.43 to 7.43) | 6.45 s (5.75 to 6.55) | 5.24 s (4.90 to 5.79) | 121,943,901 bytes, identical |
| `traits-check`, additive | 5 | 5.58 s (5.38 to 5.68) | 5.70 s (5.46 to 5.78) | 5.36 s (5.15 to 5.52) | 121,950,224 bytes, identical |
| 2,000 x 4,096, additive plus dominance | 3 | 16.19 s (16.14 to 16.73) | 16.14 s (16.08 to 16.34) | 13.83 s (12.94 to 14.14) | 512,360,171 bytes, identical |

What a user gets is unchanged within noise. The tiled build is 1.2x to 1.3x as fast under this model: most of such a command
is reading, making records, and writing.

Peak RSS of the same runs in MiB, median (range), with a fixed 16 GB heap:

| Input and model | base | branch | tiled |
|---|---:|---:|---:|
| `traits-check`, additive plus dominance | 940 (938 to 961) | 944 (937 to 954) | 992 (986 to 1,000) |
| `traits-check`, additive | 944 (938 to 948) | 940 (935 to 945) | 965 (954 to 968) |
| 2,000 x 4,096, additive plus dominance | 3,283 (2,906 to 3,304) | 2,113 (2,012 to 2,286) | 2,729 (2,149 to 3,113) |

With so large a heap this shows how much of it was touched between collections, not what a scan needs. `base` and `branch` run
the same scalar loop, so the gap between them on the last row is probably the collector's timing; that was not checked.

### Microbenchmark, and 1-df markers

`FastAssociationBenchmarkTest`, in-memory synthetic panels of 1,000 taxa, 3 runs after a warm-up. Under the dominance model it
now has a panel with 5% heterozygotes, where every marker has 2 df, and an inbred one, where every marker has 1. It fails
unless the records are equal, which they were. Speedup of `Tiled` over `Reference`, with its median wall time:

| Traits | Workers | Additive | Dominance, 2 df | Dominance, 1 df |
|---:|---:|---:|---:|---:|
| 3 | 1 | 1.32x (0.270 s) | 1.25x (0.443 s) | 1.34x (0.366 s) |
| 3 | 64 | 0.98x (0.058 s) | **0.71x** (0.076 s) | **0.76x** (0.065 s) |
| 200 | 1 | 3.12x (0.491 s) | 1.79x (0.934 s) | 3.03x (0.547 s) |
| 200 | 64 | 1.50x (0.058 s) | 0.96x (0.083 s) | 1.12x (0.069 s) |
| 2,000 | 1 | 4.35x (2.172 s) | 2.58x (4.061 s) | 4.37x (2.119 s) |
| 2,000 | 64 | 10.77x (0.180 s) | 6.57x (0.280 s) | 10.97x (0.181 s) |

On one worker, and with 2,000 traits on 64, an inbred panel gains as much as the additive model: a 1-df marker skips its empty
column, which the scalar loop still multiplies out.

### What was tried

- **Tiles made by the workers.** The scan makes all tiles before it starts, 512 KB for each worker under this model, on one
  thread. That is why short scans of 3 traits lose on 64 workers. Making each for its worker's first markers cut a scan of
  3 x 4,096 from 45 to 35 ms (the reference takes 26), and 200 traits from 0.170 to 0.164 s. But 2,000 x 4,096 went from
  0.41 s (0.39 to 0.50) to 0.50 s (0.39 to 0.78), 20 runs each. Why was not looked into. Tiles are for many traits, so it was
  dropped.
- **Tiles of 16 markers**, which have as many columns as 32 additive ones: within 3% of 32 on 1 and 4 workers and at full size
  (11.4 s against 11.1 s). On 64 workers 200 traits took 0.177 s against 0.184 s, and 2,000 x 4,096 took 0.45 s against 0.51 s,
  the latter from one slow process of three. Not enough to give the models tiles of their own, so it stays 32.
- **Tiles of one marker**, which the additive model leaves to the scalar loop. Under this one a 2-df marker fills a pass by
  itself: 1.1x to 1.95x as fast on one worker, 0.94x to 1.16x on 64. So they go through the passes.

### Why no recheck at the threshold

As in #284, each product is a sum of its own in the reference's order. The coding and orthogonalization are one piece of code
for both kernels, and `Q'` gives a column the same bits in any company. `FastTiledKernelTest` compares whole records for
equality under both models.

### Uncertainty

- **The reference at 2,000 traits and 64 workers is noisy**, as in #282 and #285: up to 2x between runs. In a second campaign,
  on the build with tiles made by the workers, the sparse cell gave 2.10 s against 0.54 s, so 3.9x. Use 4x to 6x.
- **One tiled run of nine** there took 1.25 s; the others took 0.43 to 0.56 s.
- **One machine**, the Opteron of #282. Wasm and Native are tested, not timed.

### Protocol and data

Same node, inputs, JDK, and pinning as #282, heap 16 GB (32 GB at full size), one warm-up scan discarded (five at 64 workers
with 200 traits or fewer). Cells of 1 and 4 workers ran at the same time on NUMA nodes of their own; 64-worker cells ran
alone. `BASE` is a checkout of `9ad2cd0`.

```bash
./gradlew -Ptassel.spikes=true :tassel-cli:installDist :spikes:glm-bench:writeClasspath   # in both checkouts
CP=BASE/spikes/glm-bench/build/glm-bench/classpath.txt; DATA=build/bench/association/data; D=additiveDominance
export KERNELS="base:reference branch:reference branch:tiled"
SPECS="2000:4096:1e-5:$D 2000:4096:1:$D" scripts/bench/fast-scaling.sh --data $DATA --base $CP --out OUT-MANY \
  --workers 64 --runs 3 --warmup 1 --rounds 3 schedule
SPECS="3:100000:1e-5:$D 200:check:1e-5:$D 200:check:1:$D" scripts/bench/fast-scaling.sh --data $DATA --base $CP \
  --out OUT-FEW --workers 64 --runs 9 --warmup 5 --rounds 3 schedule
SPECS="2000:4096:1e-5:$D" scripts/bench/fast-scaling.sh --data $DATA --base $CP --out OUT-4 --workers 4 --runs 1 \
  --warmup 1 --rounds 3 --first-cpu 32 schedule   # and so on for each cell of 1 and 4 workers
python3 -I scripts/bench/fast-scaling-report.py OUT-MANY
scripts/bench/association-ab.sh --base BASE/tassel-cli/build/install/tassel \
  --candidate tassel-cli/build/install/tassel --data $DATA/traits-check --out OUT-E2E --mode e2e --rounds 5 \
  --methods fast-dominance,fast --max-p 1 --threads 64 --heap 16g --pin
TASSEL_BENCHMARK=1 ./gradlew :tassel-core:jvmTest --tests '*FastAssociationBenchmarkTest*' --rerun -i
```

In [`bench-286/`](bench-286/): `runs.tsv` (every scan of the campaign, warm-ups included), `e2e.tsv`, `microbenchmark.tsv`,
`trials.tsv` (the builds that were tried and the second campaign, by build), and `environment.tsv` with the commits, the trial
builds, and the input hashes.

## FastAssociation's choice of kernel (#287)

`fastAssociation` now picks its kernel when the caller names none, and `fast-association` never names one. There is no new
flag. The kernels give the same records bit for bit, so the choice decides only time and memory.

### The rule

`chooseFastKernel` takes `FastKernel.Tiled` unless one of these holds, and then `FastKernel.Reference`:

- **Few traits for the workers:** fewer than `workers^2 x columns / 400`, rounded up. `columns` is 1 under the additive model
  and 2 under additive plus dominance. One thread makes every worker's tile before the scan, which costs time in proportion
  to workers x columns, and what tiles save is divided among the workers. So the crossover grows with the square of the
  workers.
- **Few traits on wasm:** fewer than 16 / `columns`, for its one worker.
- **No room:** the workers' tiles, `8 x observations x columns x 32` bytes each, need more than an eighth of the JVM's
  maximum heap or of the machine's memory on Native, or 64 MB on wasm.

| Fewest traits for tiles | 1 to 14 workers | 20 | 32 | 64 | wasm |
|---|---:|---:|---:|---:|---:|
| Additive | 1 | 1 | 3 | 11 | 16 |
| Additive plus dominance | 1 | 2 | 6 | 21 | 8 |

### Result

`base` is `228ff8a`, which always ran the reference. Compute only on the JVM, about 1,000 taxa, median wall time (range).
`Chosen` is what users get.

| Traits x markers | Model | `maxP` | Workers | Reference, base | Chosen, branch | Reference, branch | Tiled, branch | Chosen kernel | Chosen against base |
|---|---|---:|---:|---:|---:|---:|---:|---|---:|
| 3 x 16,384 | additive | 1e-5 | 1 | 0.755 s (0.720 to 0.765) | 0.685 s (0.592 to 0.853) | 0.744 s (0.726 to 0.771) | 0.689 s (0.597 to 0.903) | Tiled | 1.10x |
| 3 x 16,384 | additive | 1e-5 | 4 | 0.226 s (0.220 to 0.236) | 0.195 s (0.180 to 0.562) | 0.227 s (0.218 to 0.569) | 0.189 s (0.181 to 0.546) | Tiled | 1.16x |
| 3 x 16,384 | additive | 1e-5 | 64 | 0.075 s (0.067 to 0.084) | 0.075 s (0.069 to 0.091) | 0.074 s (0.067 to 0.090) | 0.081 s (0.074 to 0.097) | Reference | 1.00x |
| 3 x 16,384 | dominance | 1e-5 | 1 | 1.06 s (1.04 to 1.08) | 0.901 s (0.861 to 0.955) | 1.06 s (1.03 to 1.08) | 0.913 s (0.877 to 0.975) | Tiled | 1.18x |
| 3 x 16,384 | dominance | 1e-5 | 4 | 0.328 s (0.323 to 0.332) | 0.273 s (0.264 to 0.292) | 0.328 s (0.321 to 0.335) | 0.272 s (0.267 to 0.276) | Tiled | 1.20x |
| 3 x 16,384 | dominance | 1e-5 | 64 | 0.082 s (0.078 to 0.091) | 0.080 s (0.077 to 0.088) | 0.082 s (0.077 to 0.097) | 0.095 s (0.092 to 0.105) | Reference | 1.02x |
| 200 x 10,000 | additive | 1e-5 | 1 | 4.25 s (4.15 to 4.34) | 1.54 s (1.52 to 1.56) | 4.07 s (4.01 to 4.13) | 1.52 s (1.52 to 1.53) | Tiled | 2.76x |
| 200 x 10,000 | additive | 1e-5 | 4 | 1.44 s (1.30 to 1.53) | 0.740 s (0.509 to 0.878) | 1.42 s (1.30 to 1.51) | 0.566 s (0.447 to 0.891) | Tiled | 1.95x |
| 200 x 10,000 | additive | 1e-5 | 64 | 0.178 s (0.169 to 0.807) | 0.127 s (0.120 to 1.076) | 0.176 s (0.162 to 0.891) | 0.126 s (0.121 to 0.622) | Tiled | 1.40x |
| 200 x 10,000 | additive | 1 | 64 | 0.298 s (0.277 to 1.535) | 0.249 s (0.237 to 0.602) | 0.305 s (0.285 to 1.393) | 0.242 s (0.233 to 1.096) | Tiled | 1.20x |
| 200 x 10,000 | dominance | 1e-5 | 1 | 4.36 s (4.36 to 4.37) | 2.71 s (2.66 to 2.76) | 4.48 s (4.39 to 4.57) | 2.76 s (2.76 to 2.77) | Tiled | 1.61x |
| 200 x 10,000 | dominance | 1e-5 | 4 | 1.52 s (1.38 to 1.68) | 0.873 s (0.776 to 0.939) | 1.55 s (1.43 to 1.67) | 0.876 s (0.784 to 1.137) | Tiled | 1.74x |
| 200 x 10,000 | dominance | 1e-5 | 64 | 0.194 s (0.171 to 0.712) | 0.176 s (0.163 to 0.220) | 0.196 s (0.180 to 0.235) | 0.183 s (0.165 to 0.917) | Tiled | 1.10x |
| 2,000 x 4,096 | additive | 1e-5 | 64 | 2.69 s (1.90 to 3.51) | 0.336 s (0.297 to 0.391) | 1.90 s (1.72 to 3.23) | 0.312 s (0.286 to 0.324) | Tiled | 8.00x |
| 2,000 x 4,096 | dominance | 1e-5 | 64 | 2.21 s (1.40 to 3.32) | 0.451 s (0.413 to 0.521) | 2.20 s (1.55 to 3.00) | 0.551 s (0.464 to 0.813) | Tiled | 4.90x |

Every arm of a cell reports the same number of pairs.

- **No cell is slower than before**, and the gain grows with the traits: 1.1x to 1.2x with 3 traits on 1 or 4 workers, 1.6x to
  2.8x with 200 there and 1.1x to 1.4x on 64, and 4.9x to 8.0x with 2,000 on 64.
- **With 3 traits on 64 workers it stays with the reference**, where tiles took 1.09x and 1.16x as long.
- **The chosen kernel and the same kernel named differ only by noise.** The largest gap, 0.74 s against 0.57 s with 200 traits
  on 4 workers, is between two arms that run the same code.

### Where the kernels cross

Speedup of `Tiled` over `Reference` at `228ff8a`, one process a cell, `maxP` 1e-5, 16,384 markers. The rule's choice is in bold:
bold numbers ran in tiles, and the others stay with the reference.

| Model | Workers | 1 trait | 3 | 10 | 30 | 100 |
|---|---:|---:|---:|---:|---:|---:|
| Additive | 1 | **1.11x** | **1.21x** | **1.42x** | | |
| | 4 | **1.11x** | **1.12x** | **1.42x** | **1.81x** | |
| | 16 | **1.09x** | **1.13x** | **1.18x** | **1.58x** | |
| | 32 | 1.02x | **1.08x** | **1.17x** | | |
| | 64 | 0.97x | 0.90x | 0.94x | **1.07x** | **1.32x** |
| Additive plus dominance | 1 | **1.11x** | **1.25x** | **0.96x** | | |
| | 4 | **1.15x** | **1.23x** | **1.38x** | **1.25x** | |
| | 16 | 1.14x | **1.14x** | **1.16x** | **1.33x** | |
| | 32 | 0.98x | 1.05x | **1.05x** | | |
| | 64 | 0.84x | 0.85x | 0.87x | **0.94x** | **1.08x** |

With 100,000 markers on 64 workers the tiles' fixed cost matters less: 1.03x with 10 traits and 1.14x with 30 (additive), 1.00x
with 30 and 1.14x with 100 (dominance). The choice does not look at the number of markers. Near the line it is wrong by a few
milliseconds either way.

### Wasm and Native

One worker, optimized builds, microseconds a marker (median), `Reference` / `Tiled`, and the speedup. Each shape is one process of 5 to 15 runs
after a warm-up. Dominance is on markers with 2 df.

| Taxa x traits | Wasm, additive | Wasm, dominance | Native, additive | Native, dominance |
|---|---:|---:|---:|---:|
| 48 x 3 | 10.3 / 13.5, 0.76x | 15.6 / 17.6, 0.88x | 7.5 / 6.4, 1.18x | 13.8 / 12.1, 1.14x |
| 281 x 1 | 42 / 62, 0.68x | 65 / 101, 0.65x | 39 / 39, 1.01x | 49 / 43, 1.15x |
| 281 x 3 | 45 / 60, 0.76x | 78 / 100, 0.78x | 38 / 35, 1.08x | 54 / 47, 1.15x |
| 281 x 10 | 55 / 67, 0.82x | 131 / 110, 1.20x | 48 / 36, 1.35x | 62 / 53, 1.17x |
| 281 x 30 | 82 / 72, 1.14x | 252 / 125, 2.01x | 62 / 42, 1.47x | 81 / 63, 1.29x |
| 281 x 200 | 325 / 168, 1.94x | 1,360 / 308, 4.41x | 221 / 103, 2.14x | 277 / 193, 1.44x |
| 281 x 2,000 | 2,990 / 1,267, 2.36x | 14,000 / 2,290, 6.11x |  |  |
| 1,000 x 1 | 191 / 196, 0.97x | 329 / 326, 1.01x | 108 / 111, 0.97x | 154 / 126, 1.22x |
| 1,000 x 3 | 199 / 197, 1.01x | 378 / 326, 1.16x | 115 / 109, 1.06x | 151 / 133, 1.13x |
| 1,000 x 30 | 357 / 254, 1.41x | 1,065 / 442, 2.41x | 221 / 133, 1.66x | 299 / 218, 1.37x |
| 1,000 x 200 | 1,252 / 607, 2.06x | 5,336 / 1,092, 4.88x | 770 / 375, 2.05x | 1,132 / 698, 1.62x |
| 1,000 x 2,000 |  |  | 8,676 / 3,056, 2.84x | 9,935 / 5,160, 1.93x |
| 5,000 x 1 | 939 / 986, 0.95x | 1,672 / 1,660, 1.01x |  |  |
| 5,000 x 3 | 990 / 975, 1.02x | 1,945 / 1,643, 1.18x |  |  |

- **Wasm needs a floor of its own.** At the tutorial's 281 taxa, tiles took 1.3x to 1.6x as long with 1 or 3 traits, which is what
  people run in a browser. From 30 traits they win under both models.
- **On Native one worker gains with every trait count**, except one trait of 1,000 taxa under the additive model, which is
  level (0.97x). So it has the JVM's floor.
- **On 64 workers Native crosses about where the JVM does.** `FastAssociationBenchmarkTest`, 1,000 taxa, 5 runs, additive and
  dominance: tiles are at 0.98x and 0.96x with 1 trait, 0.98x and 0.96x with 10, 1.03x and 0.98x with 30, and 1.21x and 1.12x
  with 200. The rule picks tiles from 11 and 21 traits.

### The page stays responsive

A block of markers is one turn of the browser's event loop. `fast-association` had the default block of 4,096 markers there
whatever its cost. It now sizes blocks by work, as `glm` and `mlm` do (#242, #269), with `fastWorkPerMarker` fitted to the
timings above. Production build of the web app in Firefox 153 on software rendering, `fast-association` on the tutorial
genotypes and population structure (281 taxa x 3,093 sites), longest gap between two frames from clicking Run to the result,
median (range):

| Phenotype | Runs each | base | branch | Rows |
|---|---:|---:|---:|---:|
| Tutorial, 3 traits | 6 | 396 ms (364 to 411) | 343 ms (310 to 361) | 81, both |
| Synthetic, 500 traits | 4 | 3,278 ms (3,259 to 3,656) | **346 ms** (340 to 374) | 1,452, both |

With 3 traits both builds scan every site in one block with the same kernel, about 140 ms on Node. So neither the choice nor the
block size explains the small difference in that row, and its cause was not looked for. This host is slow: `glm`'s own blocks here take about 107 to 330 ms, against 17 to 28 ms on the M2 Max of
#242. The tutorial's `mdp_traits.txt` has missing values,
which `fast-association` refuses, so the test served `testdata/phenotype/mdp_traits_nomissing.txt` in its place.

### Whole command

`fast-association --write-to-file`, 64 threads, four rounds after one discarded, median (range). Report bytes are identical in
every run.

| Input | Model | `maxP` | base | branch | Rounds won | Peak RSS, base | Peak RSS, branch |
|---|---|---:|---:|---:|---:|---:|---:|
| `traits-check`, 200 x 10,000 | additive | 1 | 5.70 s (5.57 to 5.83) | **5.27 s** (5.23 to 5.41) | 4 of 4 | 942 MiB | 962 MiB |
| | dominance | 1 | 6.43 s (6.36 to 6.73) | **5.28 s** (5.07 to 5.41) | 4 of 4 | 942 MiB | 988 MiB |
| `medium`, 3 x 100,000 | additive | 1e-3 | 5.71 s (4.79 to 6.99) | 5.55 s (5.04 to 6.44) | 2 of 4 | 1,297 MiB | 1,294 MiB |
| | dominance | 1e-3 | 5.44 s (5.06 to 6.38) | 5.52 s (5.36 to 5.91) | 2 of 4 | 1,296 MiB | 1,295 MiB |

With 200 traits the command takes 8% less time under the additive model and 18% less with dominance. With 3 traits the choice is
the reference, so nothing changes. Most of such a command is reading, making records, and writing.

### Memory

The scratch formula is in `fastAssociation`'s KDoc. For `n` observations, `T` traits, `R` markers a run, `W` workers, and
`c` columns: the residuals take `8nT` bytes, and each worker `8nc` for a marker and `8nc x min(32, R/W)` for its tile under
`Tiled`. For 1,000 taxa and 64 workers, tiles are 16 MB under the additive model and 33 MB with dominance. Nothing grows
with the number of markers. `FastAssociationMemoryTest` runs 6 taxa x 110,000 markers x 20,000 traits, 2.2 billion tests, in a JVM
with `-Xmx128m`, and the count comes back exact.

### Uncertainty

- **One machine**, the Opteron of #282, and the rule is fitted to it. The `400` depends on how fast one thread touches memory
  against how fast the workers compute.
- **The reference at 2,000 traits and 64 workers is noisy**, as before. The same loop took a median of 2.69 s in `base` and 1.90 s
  in `branch` under the additive model, so its 8.0x could as well be 5.6x.
- **Between 3 and 200 traits only the crossover campaign has timings**, one process a cell.
- **The browser runs shared the machine**, up to six pages at a time, each on a NUMA node of its own.

### Protocol and data

Same node, inputs, JDK, and pinning as #282, heap 8 GB. Cells of 1 and 4 workers ran at the same time on NUMA nodes of their own;
64-worker cells ran alone. In each round every arm is a new process, in turn. `BASE` is a checkout of `228ff8a`.

```bash
./gradlew -Ptassel.spikes=true :tassel-cli:installDist :spikes:glm-bench:writeClasspath   # in both checkouts
CP=BASE/spikes/glm-bench/build/glm-bench/classpath.txt; DATA=build/bench/association/data; D=additiveDominance
export KERNELS="base:reference branch:shipped branch:reference branch:tiled"
SPECS="3:16384:1e-5 3:16384:1e-5:$D 200:check:1e-5 200:check:1e-5:$D 200:check:1" scripts/bench/fast-scaling.sh \
  --data $DATA --base $CP --out OUT-64 --workers 64 --warmup 4 --runs 5 --rounds 3 --heap 8g schedule
SPECS="2000:4096:1e-5 2000:4096:1e-5:$D" scripts/bench/fast-scaling.sh --data $DATA --base $CP --out OUT-MANY \
  --workers 64 --warmup 1 --runs 2 --rounds 2 --heap 8g schedule
SPECS="3:16384:1e-5" scripts/bench/fast-scaling.sh --data $DATA --base $CP --out OUT-4 --workers 4 --first-cpu 0 \
  --warmup 2 --runs 3 --rounds 3 --heap 8g schedule   # and so on for each cell of 1 and 4 workers
scripts/bench/association-ab.sh --base BASE/tassel-cli/build/install/tassel \
  --candidate tassel-cli/build/install/tassel --data $DATA/traits-check --out OUT-E2E --mode e2e --rounds 4 \
  --methods fast,fast-dominance --max-p 1 --threads 64 --heap 16g --pin
```

Gradle's Wasm and Native tests run unoptimized binaries. To time optimized ones with `FastAssociationBenchmarkTest`:

```bash
export TASSEL_BENCHMARK=1 TASSEL_TESTDATA_DIR=$PWD/testdata TASSEL_LONG_VALIDATION=false
export TASSEL_BENCHMARK_TAXA=281 TASSEL_BENCHMARK_SHAPES=3x3093,30x2048
# Wasm, on Node. startUnitTests reads the filter from the command line.
./gradlew :tassel-core:wasmJsTestTestProductionExecutableCompileSync
cat > run.mjs <<'JS'
const [directory] = process.argv.splice(2, 1);
(await import(directory + "/tassel-6-tassel-core-test.mjs")).startUnitTests();
JS
node run.mjs $PWD/build/wasm/packages/tassel-6-tassel-core-test/kotlin --include '*FastAssociationBenchmarkTest*'
# Native. In tassel-core/build.gradle.kts, for the timing only:
#   linuxX64 { binaries.test(listOf(org.jetbrains.kotlin.gradle.plugin.mpp.NativeBuildType.RELEASE)) }
./gradlew :tassel-core:linkReleaseTestLinuxX64   # about 10 minutes
tassel-core/build/bin/linuxX64/releaseTest/test.kexe --ktest_filter='*FastAssociationBenchmarkTest.*'
```

In [`bench-287/`](bench-287/): `runs.tsv` (every scan of both JVM campaigns, warm-ups included), `targets.tsv` (Wasm and Native
on one worker, from a test that also timed `glm` and is not in the repository), `native64.tsv`, `browser.tsv`, `e2e.tsv`,
and `environment.tsv`.

## FastAssociation's scaling and agreement (#288)

#206 found TASSEL 6's FastAssociation 2.5x slower than TASSEL 5 with 2,000 traits on 64 threads. Epic #274 changed the scan
(#282 to #287). This section measures the finished scan against TASSEL 5 and against TASSEL 6 before the epic, on the same
panels, and compares their reports pair by pair.

### The #274 targets

| Target | Verdict | Evidence |
|---|---|---|
| The chosen kernel passes scalar, TASSEL 5 and independent OLS comparisons | **Met** | On every panel its report is byte-identical to the scalar kernel's, holds the same pairs as TASSEL 5's within 7.3e-12 in log10 p, and never crosses 1e-5 or 1e-3 ([below](#agreement-with-tassel-5-and-the-glm)). `FastAssociationParityTest` holds every kernel to the scalar one and to a fit of its own for each pair, `FastTiledKernelTest` to the scalar one bit for bit, and `FastAssociationTest` and `FastAssociationDominanceTest` to TASSEL 5's goldens and R's `lm()` |
| A documented memory bound | **Met** | The table in `fastAssociation`'s KDoc and [#287's section](#memory-1). `FastAssociationMemoryTest` runs 2.2 billion tests in 128 MB |
| At least 2x the compute throughput on `traits100k` | **Met** | 11.3x on 64 workers: 76.5 s to 6.76 s. The slowest new run against the fastest old one is still 10.5x |
| No repeatable slowdown over 5% with three traits | **Met** | On 64 workers the median ratio to base, round by round, is 0.99 (`large`), 0.97 (`medium`) and 0.98 (`large`, whole command). On 1 and 4 workers it is 0.72 and 0.86, so faster |
| The remaining gap to TASSEL 5 is reported | **One gap left** | The whole command on a small three-trait panel: 5.42 s against 4.77 s on `medium-missing` ([below](#the-remaining-gap-to-tassel-5)). Everywhere else measured, TASSEL 6 is faster, by 1.2x to 6.3x |

### Builds

| Arm | What it is |
|---|---|
| TASSEL 5 | v5.2.98, `FastMultithreadedAssociationPlugin` (`EqtlAssociationPlugin` for dominance) |
| Base | `bc0c8e7`, the last merge before the epic changed the scan |
| Reference | `8784fe0` with one line changed so that it always runs the scalar `FastKernel.Reference` |
| Selected | `8784fe0`, `develop` after #287, as shipped: `chooseFastKernel` picks the kernel |

The report writer is the same code in all three TASSEL 6 arms. Base to Reference is therefore mostly the new schedule
(#285), and Reference to Selected the tiles (#284, #287).

### Result

64 workers, median wall time (range). **Compute** runs the operation on inputs already in memory, up to its in-memory report,
after one discarded run in the same process. **Command** is the whole process, from files to a closed report. Three processes
an arm unless marked. `!` marks a spread above 10% of the median.

| Panel, traits x markers | `maxP` | Mode | TASSEL 5 | Base | Reference | Selected | Base / Selected | TASSEL 5 / Selected |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| `large`, 3 x 1,000,000 | 1 | compute | 17.54 s (17.12 to 18.39) | 8.00 s (7.34 to 8.21) ! | 7.60 s (7.29 to 7.82) | 7.84 s (7.50 to 8.08) | 1.0x | 2.2x |
| | | command | 31.55 s (30.04 to 31.78) | 23.01 s (22.93 to 23.92) | 22.13 s (22.10 to 23.25) | 22.75 s (22.36 to 23.34) | 1.0x | 1.4x |
| `medium-missing`, 3 x 100,000 | 1 | compute | 1.67 s (1.35 to 2.51) ! | 0.857 s (0.773 to 0.879) ! | 0.827 s (0.759 to 0.914) ! | 0.843 s (0.737 to 0.903) ! | 1.0x | 2.0x |
| | | command | 4.77 s (4.76 to 5.21) | 6.30 s (6.16 to 6.37) | 5.87 s (5.14 to 6.07) ! | 5.42 s (5.11 to 5.44) | 1.2x | **0.88x** |
| `traits-check`, 200 x 10,000 | 1 | compute | 6.39 s (5.10 to 6.93) ! | 2.30 s (2.14 to 2.85) ! | 2.29 s (2.18 to 2.71) ! | 2.26 s (1.89 to 2.85) ! | 1.0x | 2.8x |
| | | command | 7.92 s (7.76 to 8.05) | 5.51 s (5.22 to 5.74) | 5.31 s (5.24 to 5.62) | 5.31 s (5.28 to 5.38) | 1.0x | 1.5x |
| `traits100k`, 2,000 x 100,000 | 1e-5 | compute | 34.17 s (33.29 to 35.53) | 76.54 s (71.71 to 85.96) ! | 68.23 s (54.25 to 70.70) ! | **6.76 s** (6.41 to 6.80) | **11.3x** | 5.1x |
| | | command | 39.89 s (38.29 to 41.58) | 73.80 s (72.99 to 87.62) ! | 65.26 s (60.73 to 67.78) ! | **14.35 s** (13.75 to 14.96) | 5.1x | 2.8x |
| | 0.01 | command, 1 run | 43.55 s | 89.17 s | 66.35 s | 17.82 s | 5.0x | 2.4x |
| `traits1m`, 2,000 x 1,000,000 | 1e-5 | command | 316 s (305 to 365) ! | 657 s (1 run) | 326 s (1 run) | **75.86 s** (74.16 to 76.78) | 8.7x | 4.2x |
| | 0.01 | command, 1 run | 387 s | not run | not run | 94.30 s | | 4.1x |

- **The gain is in panels with many traits.** With 2,000, the tiles give most of it: in compute on `traits100k`, Base to
  Reference is 1.1x and Reference to Selected 10.1x.
- **With every pair reported, the kernel hardly shows.** On `traits-check` at `maxP` 1 all three TASSEL 6 arms take 2.3 s,
  since most of that is the two million rows of the report. The bare scan of the same panel gained 1.2x in #287, and 1.4x at
  `maxP` 1e-5.
- **`traits100k` runs 29.6 million tests a second** in compute, against 5.9 million in TASSEL 5 and 2.6 million before.

The additive GLM, which fits every pair by QR, takes 14.58 s in compute and 29.21 s as a command on `large`, 6.99 s and 13.53
s on `traits-check`, and 1,029 s on `traits100k` at `maxP` 0.01 (1 run). It is here to check the numbers, not as a
competitor.

### Workers

2,000 traits x 16,384 markers, `maxP` 1e-5, compute, median of three, and the speedup over one worker.

| Workers | TASSEL 5 | Base | Reference | Selected | Base / Selected | TASSEL 5 / Selected |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 79.51 s ! | 76.91 s | 75.76 s | 17.77 s | 4.3x | 4.5x |
| 2 | 40.13 s, 2.0x ! | 33.88 s, 2.3x | 33.52 s, 2.3x | 9.39 s, 1.9x | 3.6x | 4.3x |
| 4 | 20.33 s, 3.9x ! | 20.85 s, 3.7x | 20.34 s, 3.7x | 5.87 s, 3.0x ! | 3.6x | 3.5x |
| 8 | 18.34 s, 4.3x | 19.13 s, 4.0x | 18.76 s, 4.0x | 4.19 s, 4.2x ! | 4.6x | 4.4x |
| 16 | 17.03 s, 4.7x ! | 23.62 s, 3.3x | 22.10 s, 3.4x ! | 5.14 s, 3.5x | 4.6x | 3.3x |
| 32 | 9.93 s, 8.0x ! | 22.79 s, 3.4x | 15.04 s, 5.0x ! | 1.57 s, 11.3x ! | 14.6x | 6.3x |
| 64 | 5.06 s, 15.7x ! | 14.40 s, 5.3x ! | 9.13 s, 8.3x ! | 1.42 s, 12.5x ! | 10.2x | 3.6x |

**Selected is slower on 16 workers than on 8, and most of that is a fixed cost in the first 4,096 markers.**
`fastFirstBlockRun` (#285) cuts the first site block into runs of one chunk of records, 32 markers here, as long as each
worker gets two. That holds up to 16 workers, which then meet 128 times for two markers each. With one worker more, the block
is two long runs:

| Panel, 2,000 traits | 16 workers | 17 workers |
|---|---:|---:|
| First 4,096 markers | 3.31 s (3.22 to 3.56) | 0.627 s (0.568 to 0.728) |
| First 16,384 markers | 6.69 s (5.07 to 6.89) ! | 2.24 s (1.90 to 2.63) ! |
| All 100,000 markers | 13.2 s (12.8 to 13.5) | 11.3 s (11.0 to 11.6) |

One process a cell, 5 warm scans each (6 in the first cell, 2 in the last row). Placement matters too: 16 workers took 5.63 s
on NUMA nodes 0 to 3 in another process, 6.15 s on nodes 4 to 7, 5.31 s spread over all eight, and 3.98 s with memory
interleaved (6 scans each). So on up to 16 workers with thousands of traits the scan pays seconds it need not. Changing the
schedule is outside #288.

On three traits (`large`, compute), Selected takes 34.36 s, 15.99 s and 7.84 s on 1, 4 and 64 workers. That is 1.4x, 1.2x and
1.0x as fast as Base, and 2.5x, 1.2x and 2.2x as fast as TASSEL 5.

### The three-trait control

The time of each arm over Base's in the same round. Above 1 is slower.

| Panel | Mode | Workers | Rounds | Reference, median (range) | Selected, median (range) | Selected's rounds over 1.05 |
|---|---|---:|---:|---:|---:|---:|
| `large` | compute | 64 | 3 | 0.977 (0.934 to 0.983) | 0.994 (0.972 to 1.021) | 0 |
| `large` | command | 64 | 3 | 0.962 (0.924 to 1.014) | 0.975 (0.951 to 1.014) | 0 |
| `medium` | compute | 64 | 8 | 0.976 (0.910 to 1.021) | 0.972 (0.919 to 1.063) | 1 |
| `large` | compute | 4 | 3 | 1.003 (0.993 to 1.021) | 0.860 (0.840 to 0.881) | 0 |
| `large` | compute | 1 | 1 | 1.010 | 0.720 | 0 |

One of eight `medium` rounds was 6.3% slower and the other seven were not, so no slowdown repeats. On 64 workers Selected
runs the scalar kernel here, so it differs from Reference only by noise.

### The remaining gap to TASSEL 5

- **The whole command on a small panel with few traits.** On `medium-missing` TASSEL 6 takes 5.42 s and TASSEL 5 4.77 s. Base
  took 6.30 s. Warm, TASSEL 6's scan is twice as fast (0.843 s against 1.67 s), but a command runs one cold scan, and the
  first scan of a process takes 3.38 s in TASSEL 6 and 2.34 s in TASSEL 5 (medians of three). That second is more than the
  gap. On `large` the scan is long enough to win it back.
- **Scaling.** From 1 to 64 workers TASSEL 5 gains 15.7x and Selected 12.5x, from a start 4.5x as fast.

### The additive plus dominance model

`--encoding additive-dominance`, whole command. `EqtlAssociationPlugin` tests on one thread, so its fair comparison is one
worker.

| Panel | `maxP` | Workers | TASSEL 5 | Base | Reference | Selected | Base / Selected | TASSEL 5 / Selected |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 2,000 x 16,384 | 1e-5 | 1 | 137 s (137 to 138) | 82.35 s (81.94 to 83.94) | 81.24 s (81.21 to 82.01) | 42.40 s (42.15 to 42.93) | 1.9x | 3.2x |
| 2,000 x 16,384 | 1e-5 | 64 | | 21.90 s (21.34 to 23.57) ! | 16.13 s (15.25 to 16.55) | 7.24 s (7.07 to 7.52) | 3.0x | |
| `traits-check`, 1 run | 1 | 8 | 15.87 s | 6.65 s | 5.87 s | 5.45 s | 1.2x | 2.9x |

### Agreement with TASSEL 5 and the GLM

Selected's report against each other arm's, joined by trait and marker at full precision. `maxP` 1 is unfiltered. At `maxP`
0.01 both thresholds are still inside the report.

| Panel | `maxP` | Against | Pairs in both | In one only | Largest abs(Δlog10 p) | Crossings at 1e-5 / 1e-3 |
|---|---:|---|---:|---:|---:|---:|
| `large` | 1 | TASSEL 5 | 2,999,607 | 0 | 4.06e-12 | 0 / 0 |
| | | GLM additive | 2,999,607 | 0 | 7.19e-12 | 0 / 0 |
| `medium-missing` | 1 | TASSEL 5 | 299,952 | 0 | 1.61e-12 | 0 / 0 |
| `traits-check` | 1 | TASSEL 5 | 1,999,800 | 0 | 7.28e-12 | 0 / 0 |
| | | GLM additive | 1,999,800 | 0 | 1.39e-11 | 0 / 0 |
| `traits-check`, dominance | 1 | TASSEL 5 | 1,999,800 | 0 | 2.98e-13 | 0 / 0 |
| `traits100k` | 0.01 | TASSEL 5 | 2,022,016 | 0 | 3.91e-13 | 0 / 0 |
| | | GLM additive | 2,022,016 | 0 | 1.52e-12 | 0 / 0 |
| `traits1m` | 0.01 | TASSEL 5 | 20,036,786 | 0 | 3.55e-13 | 0 / 0 |
| | 1e-5 | TASSEL 5 | 36,343 | 0 | 3.55e-13 | 0 / not in the report |

- **Base, Reference and Selected write the same bytes** wherever they ran as a command, on 1, 8 and 64 workers, so their rows
  would all be zeros. In the sweep, which writes no report, every arm finds the same 2,933 pairs.
- **There is no discrepancy to explain beyond rounding.** The largest difference in `r2`, relative, is 7.0e-9, on pairs whose
  `r2` is about 0 (on `traits-check`, below 1e-12 wherever `r2` is at least 1e-6). The median difference in log10 p is at
  most 2.5e-14.
- **Three known differences are not in the table.** The GLM reports 393 more rows on `large` and 200 more on `traits-check`:
  markers with one genotype, which FastAssociation does not test. TASSEL 5 writes rows in the order its threads finish them,
  so its files are compared by key and not by bytes. Under dominance it writes `df` 1 on every row (departure F1 in the
  porting ledger).
- **The GLM is not a control for `medium-missing`.** It drops a taxon with a missing call, where FastAssociation puts in the
  mean.

### Memory

Peak resident memory of the whole command, median. The heap was fixed at 16 to 64 GB, so this shows what each program touched
and not the least it needs.

| Panel | `maxP` | TASSEL 5 | Base | Selected |
|---|---:|---:|---:|---:|
| `large` | 1 | 16.5 GiB | 3.8 GiB | 3.8 GiB |
| `medium-missing` | 1 | 1.5 GiB | 1.3 GiB | 1.3 GiB |
| `traits-check` | 1 | 1.0 GiB | 1.0 GiB | 0.9 GiB |
| `traits100k` | 1e-5 | 2.0 GiB | 2.1 GiB | 2.1 GiB |
| `traits1m` | 1e-5 | 21.1 GiB | 5.5 GiB | 5.2 GiB |
| `traits1m` | 0.01 | 34.6 GiB | not run | 5.2 GiB |

The tiles add nothing visible. At `maxP` 0.01 `traits1m` reports 20 million pairs and Selected stays at 5.2 GiB, since it
streams.

### Uncertainty, and what was not run

- **One machine**, with CPUs from 2011 and eight NUMA nodes. The ratios will differ elsewhere, those at 64 workers most.
- **Single runs**: `traits100k` at `maxP` 0.01, Base and Reference on `traits1m`, `traits1m` at `maxP` 0.01, dominance on
  `traits-check`, and the GLM on `traits100k`. Three runs of one process, not three processes: the sweep on 1, 2 and 4 workers, `large` on 1,
  and the GLM in compute.
- **Noisy**: Base and Reference with 2,000 traits on 64 workers, by up to 37% of the median. The 2x verdict holds at either
  end.
- **The sweep uses the first 16,384 markers** of `traits100k`. Only 16, 17 and 64 workers were timed at full size.
- **Not run**: `traits1m` in compute mode, and the GLM on `traits1m` (9,088 s in #206).
- **No run failed or timed out.** The limit was 90 minutes a process.

### Protocol and reproduction

The node, JDK and CPU order of #281 and #282. Nothing else ran but a terminal monitor. In each round every arm is a new
process, starting one arm later than the round before. Heaps are the same for every arm of a cell. Cells of 1 to 8 workers
ran their arms at once, each on NUMA nodes of its own; larger cells ran alone. TASSEL 5 gets `-maxThreads` N+1, since one of
its threads only reads.

```bash
# BASE, REFERENCE and SELECTED are :tassel-cli:installDist builds of the three commits (tassel-cli/build/install/tassel).
# scripts/bench/association.sh writes the panels, and scripts/bench/fast-scaling.sh cuts traits100k-first16384.
export JAVA_HOME=...   # a JDK 25
scripts/bench/fast-results.sh --data build/bench/association/data --out OUT --tassel5 build/bench/tassel-5-standalone-v5.2.98 \
  --base BASE --reference REFERENCE --selected SELECTED   # about three hours; name steps to run only those
python3 -I scripts/bench/fast-results-report.py OUT --runs-tsv runs.tsv
python3 -I scripts/bench/association-agree.py --reports --max-p 0.01 \
  selected=OUT/permissive/e2e/runs/e2e/fast/selected/fast.txt t5=OUT/permissive/e2e/runs/e2e/fast/t5/fast.txt
```

In [`bench-288/`](bench-288/): `runs.tsv` (every run, warm-ups included), `report.md` (every table the scripts print),
`workers16.tsv` (the 16- and 17-worker scans), and `environment.tsv` (commits, input hashes, heaps, and host settings).

## What is not here

- **1,000 x 1,000,000 sites.** Behind `--million`. TASSEL 5's PCA will not fit in a reasonable heap
  at that size, so the row would compare TASSEL 6 against a failure.
- **Native targets.** `linuxX64` and `macosArm64` compile the same `commonMain` code. There is no
  native CLI yet to time (Phase 1). `linuxX64Test` does not run on a Mac, and linking
  `macosArm64Test` on this machine failed in `xcrun xcodebuild -version` (exit 72), so native
  timings are in [kinship-native-fast-path.md](kinship-native-fast-path.md).
- **5,000 taxa and 1,000,000 sites.** The kinship-kernel commands are above. They were not run for
  this table.
