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

**With 2,000 traits, TASSEL 6 FastAssociation is 2.5x slower than TASSEL 5 at 64 threads.** It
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
  end to end for 7.7 s of compute. The commands are under Reproduce.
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
  `large`'s inputs, `--heap 32g`, and `--threads 64` are the node's.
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
  `large`'s inputs, `--heap 32g`, and `--threads 64` are the node's.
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
  FastAssociation separates there, and how the overlap behaves at 64 workers.
- **wasmJs and Native.** They write synchronously. Their tests run both paths' code, but neither
  was timed, and async writing there is out of this issue's scope.
- **The writer-only replay.** `tassel dev association-report-bench` replays the reports with no
  scan, so there is nothing for the writer to overlap. It stays synchronous and was not rerun.

## What is not here

- **1,000 x 1,000,000 sites.** Behind `--million`. TASSEL 5's PCA will not fit in a reasonable heap
  at that size, so the row would compare TASSEL 6 against a failure.
- **Native targets.** `linuxX64` and `macosArm64` compile the same `commonMain` code. There is no
  native CLI yet to time (Phase 1). `linuxX64Test` does not run on a Mac, and linking
  `macosArm64Test` on this machine failed in `xcrun xcodebuild -version` (exit 72), so native
  timings are in [kinship-native-fast-path.md](kinship-native-fast-path.md).
- **5,000 taxa and 1,000,000 sites.** The kinship-kernel commands are above. They were not run for
  this table.
