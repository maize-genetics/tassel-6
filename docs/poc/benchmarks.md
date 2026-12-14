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

## What is not here

- **1,000 x 1,000,000 sites.** Behind `--million`. TASSEL 5's PCA will not fit in a reasonable heap
  at that size, so the row would compare TASSEL 6 against a failure.
- **Native targets.** `linuxX64` and `macosArm64` compile the same `commonMain` code. There is no
  native CLI yet to time (Phase 1). `linuxX64Test` does not run on a Mac, and linking
  `macosArm64Test` on this machine failed in `xcrun xcodebuild -version` (exit 72), so native
  timings are in [kinship-native-fast-path.md](kinship-native-fast-path.md).
- **5,000 taxa and 1,000,000 sites.** The kinship-kernel commands are above. They were not run for
  this table.
