## Medians

| Dataset | Analysis | Method | Mode | Threads | maxP | Median | Min | Max | Spread | Model | Test | tests/s | Peak RSS | Rows | Bytes | Report |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| large | fast-association | t5-fast | compute | 64 | 1 | 18.1 s | 17.2 s | 18.3 s | 6.5% | - | - | 165,916 | 20,916 MiB | 2999607 | NA | in-memory TableReport |
| large | fast-association | t5-fast | e2e | 64 | 1 | 31.4 s | 30.9 s | 32.5 s | 5.1% | - | - | 95,441 | 16,016 MiB | 2999607 | 190540046 | fast association (writeToFile) |
| large | fast-association | t6-fast | compute | 64 | 1 | 7.624 s | 7.239 s | 8.090 s | 11.2% ! | 0.011 s | 7.613 s | 393,513 | 7,972 MiB | 2999607 | NA | in-memory AssociationTable |
| large | fast-association | t6-fast | e2e | 64 | 1 | 23.0 s | 22.4 s | 23.1 s | 3.2% | - | - | 130,514 | 3,898 MiB | 2999607 | 190538923 | fast association (writeToFile) |
| large | fast-association | t6-fast | stages | 64 | 1 | 23.8 s | 22.1 s | 24.2 s | 8.9% | - | - | 125,818 | 4,220 MiB | 2999607 | 190538923 | fast association (writeToFile) |
| large | fast-association | t6-fast | writer | 64 | 1 | 2.506 s | 2.493 s | 2.560 s | 2.7% | - | - | 1,197,090 | 5,211 MiB | 2999607 | 190538923 | writer-only replay of the writeToFile report |
| large | glm | plink2-glm | e2e | 64 | 1 | 2.600 s | 2.576 s | 2.609 s | 1.3% | - | - | 1,153,846 | 133 MiB | 2999604 | 221199565 | glm.linear (one file per trait) |
| large | glm | t5-glm | compute | 64 | 1 | 863.9 s | 863.4 s | 865.5 s | 0.2% | - | - | 3,473 | 25,730 MiB | 2999607 | NA | in-memory TableReports |
| large | glm | t5-glm | e2e | 64 | 1 | 925.4 s | 916.4 s | 935.9 s | 2.1% | - | - | 3,242 | 22,249 MiB | 3000000 | 1065700074 | glm_stats + glm_genotypes (saveToFile) |
| large | glm | t6-glm | compute | 64 | 1 | 27.5 s | 27.2 s | 27.5 s | 1.2% | 0.013 s | 27.5 s | 109,019 | 31,379 MiB | 3000000 | NA | in-memory AssociationTable |
| large | glm | t6-glm | e2e | 64 | 1 | 41.6 s | 41.2 s | 41.7 s | 1.0% | - | - | 72,036 | 21,641 MiB | 3000000 | 1065701549 | glm_stats + glm_genotypes (saveToFile) |
| large | glm | t6-glm | stages | 64 | 1 | 43.8 s | 41.5 s | 43.8 s | 5.3% | - | - | 68,517 | 21,640 MiB | 3000000 | 1065701549 | glm_stats + glm_genotypes (saveToFile) |
| large | glm | t6-glm | writer | 64 | 1 | 18.0 s | 17.7 s | 18.3 s | 3.3% | - | - | 166,476 | 25,782 MiB | 3000000 | 1065701549 | writer-only replay of the saveToFile reports |
| large | glm | t6-glm-bh | compute | 64 | 1 | 38.8 s | 38.6 s | 40.9 s | 5.9% | 0.013 s | 38.8 s | 77,328 | 32,242 MiB | 3000000 | NA | in-memory AssociationTable |
| large | glm | t6-glm-bh | e2e | 64 | 1 | 82.0 s | 79.4 s | 82.4 s | 3.6% | - | - | 36,576 | 21,851 MiB | 8999214 | 2619425299 | association + association_effects, modern with BH (saveToFile) |
| large | glm | t6-glm-bh | stages | 64 | 1 | 81.4 s | 79.9 s | 83.1 s | 3.9% | - | - | 36,852 | 21,844 MiB | 8999214 | 2619425299 | association + association_effects, modern with BH (saveToFile) |
| large | glm | t6-glm-bh | writer | 64 | 1 | 54.6 s | 52.9 s | 56.2 s | 6.0% | - | - | 54,931 | 26,121 MiB | 8999214 | 2619425311 | writer-only replay of the saveToFile reports |
| medium | fast-association | t5-fast | compute | 64 | 1 | 1.660 s | 1.556 s | 2.101 s | 32.8% ! | - | - | 180,772 | 2,621 MiB | 299952 | NA | in-memory TableReport |
| medium | fast-association | t5-fast | e2e | 64 | 1 | 5.045 s | 5.041 s | 5.913 s | 17.3% ! | - | - | 59,465 | 1,525 MiB | 299952 | 18454094 | fast association (writeToFile) |
| medium | fast-association | t6-fast | compute | 64 | 1 | 0.907 s | 0.799 s | 0.960 s | 17.8% ! | 0.012 s | 0.895 s | 330,634 | 1,414 MiB | 299952 | NA | in-memory AssociationTable |
| medium | fast-association | t6-fast | e2e | 64 | 1 | 6.205 s | 5.905 s | 6.598 s | 11.2% ! | - | - | 48,348 | 1,297 MiB | 299952 | 18453642 | fast association (writeToFile) |
| medium | fast-association | t6-fast | stages | 64 | 1 | 6.464 s | 5.352 s | 6.946 s | 24.7% ! | - | - | 46,411 | 1,295 MiB | 299952 | 18453642 | fast association (writeToFile) |
| medium | fast-association | t6-glm-add | compute | 64 | 1 | 1.618 s | 1.528 s | 1.803 s | 17.0% ! | 0.015 s | 1.603 s | 185,389 | 10,582 MiB | 300000 | NA | in-memory AssociationTable |
| medium | fast-association | t6-glm-add | e2e | 64 | 1 | 5.849 s | 5.650 s | 6.079 s | 7.3% | - | - | 51,291 | 4,256 MiB | 300000 | 50541024 | glm_stats + glm_genotypes (saveToFile) |
| medium | glm | plink2-glm | e2e | 64 | 1 | 0.328 s | 0.318 s | 0.329 s | 3.4% | - | - | 914,634 | 64 MiB | 299949 | 21495515 | glm.linear (one file per trait) |
| medium | glm | t5-glm | compute | 64 | 1 | 86.9 s | 86.9 s | 87.6 s | 0.8% | - | - | 3,451 | 10,726 MiB | 299952 | NA | in-memory TableReports |
| medium | glm | t5-glm | e2e | 64 | 1 | 95.6 s | 93.8 s | 100.9 s | 7.4% | - | - | 3,137 | 10,239 MiB | 300000 | 104085997 | glm_stats + glm_genotypes (saveToFile) |
| medium | glm | t6-glm | compute | 64 | 1 | 2.706 s | 2.640 s | 2.927 s | 10.6% ! | 0.013 s | 2.693 s | 110,876 | 11,050 MiB | 300000 | NA | in-memory AssociationTable |
| medium | glm | t6-glm | e2e | 64 | 1 | 9.728 s | 9.003 s | 11.2 s | 22.6% ! | - | - | 30,839 | 9,672 MiB | 300000 | 104083411 | glm_stats + glm_genotypes (saveToFile) |
| medium | glm | t6-glm-add | compute | 64 | 1 | 1.581 s | 1.477 s | 1.837 s | 22.8% ! | 0.015 s | 1.566 s | 189,752 | 10,574 MiB | 300000 | NA | in-memory AssociationTable |
| medium | glm | t6-glm-add | e2e | 64 | 1 | 5.725 s | 5.688 s | 6.375 s | 12.0% ! | - | - | 52,402 | 4,388 MiB | 300000 | 50541024 | glm_stats + glm_genotypes (saveToFile) |
| medium | mlm | gemma-lmm | e2e | 64 | 1 | 915.7 s | 909.8 s | 921.2 s | 1.2% | - | - | 328 | 509 MiB | 299952 | 25464557 | assoc.txt (one file per trait) |
| medium | mlm | kinship | compute | 64 | 1 | 6.336 s | 6.336 s | 6.336 s | 0.0% | - | - | 47,345 | 1,653 MiB | NA | NA | none |
| medium | mlm | kinship | e2e | 64 | 1 | 11.1 s | 11.1 s | 11.1 s | 0.4% | - | - | 26,964 | 1,352 MiB | NA | 12369477 | Centered IBS square matrix |
| medium | mlm | t5-mlm | e2e | 64 | 1 | 9572.5 s | 9572.5 s | 9572.5 s | 0.0% | - | - | 31 | 11,591 MiB | 300003 | 114552916 | mlm statistics + effects (mlmOutputFile) |
| medium | mlm | t6-mlm | compute | 64 | 1 | 74.8 s | 72.0 s | 82.1 s | 13.4% ! | 15.2 s | 59.7 s | 4,009 | 11,777 MiB | 300003 | NA | in-memory AssociationTable |
| medium | mlm | t6-mlm | e2e | 64 | 1 | 82.3 s | 81.8 s | 86.0 s | 5.2% | - | - | 3,643 | 10,643 MiB | 300003 | 114169564 | mlm statistics + effects (outputFile) |
| medium | mlm | t6-mlm-add | compute | 64 | 1 | 69.4 s | 67.6 s | 69.9 s | 3.5% | 14.8 s | 54.6 s | 4,322 | 10,829 MiB | 300003 | NA | in-memory AssociationTable |
| medium | mlm | t6-mlm-add | e2e | 64 | 1 | 77.5 s | 74.1 s | 80.3 s | 8.0% | - | - | 3,873 | 10,505 MiB | 300003 | 64732371 | mlm statistics + effects (outputFile) |
| medium | mlm | t6-mlm-em-add | compute | 64 | 1 | 432.4 s | 423.5 s | 436.9 s | 3.1% | 18.6 s | 413.8 s | 694 | 10,962 MiB | 300003 | NA | in-memory AssociationTable |
| medium | mlm | t6-mlm-em-add | e2e | 64 | 1 | 441.2 s | 436.9 s | 445.0 s | 1.8% | - | - | 680 | 10,535 MiB | 300003 | 64756524 | mlm statistics + effects (outputFile) |
| small | fast-association | t5-fast | compute | 64 | 1 | 0.083 s | 0.054 s | 0.410 s | 428.9% ! | - | - | 108,581 | 352 MiB | 8994 | NA | in-memory TableReport |
| small | fast-association | t5-fast | e2e | 64 | 1 | 1.963 s | 1.961 s | 2.065 s | 5.3% | - | - | 4,585 | 271 MiB | 8994 | 529873 | fast association (writeToFile) |
| small | fast-association | t6-fast | compute | 64 | 1 | 0.050 s | 0.045 s | 0.054 s | 18.1% ! | 0.004 s | 0.045 s | 181,811 | 240 MiB | 8994 | NA | in-memory AssociationTable |
| small | fast-association | t6-fast | e2e | 64 | 1 | 1.653 s | 1.649 s | 1.667 s | 1.1% | - | - | 5,445 | 210 MiB | 8994 | 529905 | fast association (writeToFile) |
| small | fast-association | t6-glm-add | compute | 64 | 1 | 0.134 s | 0.066 s | 0.177 s | 82.8% ! | 0.008 s | 0.126 s | 67,348 | 367 MiB | 9000 | NA | in-memory AssociationTable |
| small | fast-association | t6-glm-add | e2e | 64 | 1 | 1.832 s | 1.761 s | 1.841 s | 4.4% | - | - | 4,913 | 274 MiB | 9000 | 1494826 | glm_stats + glm_genotypes (saveToFile) |
| small | glm | plink2-glm | e2e | 64 | 1 | 0.074 s | 0.064 s | 0.074 s | 13.5% ! | - | - | 121,622 | 20 MiB | 8991 | 621840 | glm.linear (one file per trait) |
| small | glm | t5-glm | compute | 64 | 1 | 0.928 s | 0.915 s | 1.040 s | 13.5% ! | - | - | 9,703 | 661 MiB | 8994 | NA | in-memory TableReports |
| small | glm | t5-glm | e2e | 64 | 1 | 3.015 s | 2.898 s | 3.017 s | 3.9% | - | - | 2,985 | 422 MiB | 9000 | 3007343 | glm_stats + glm_genotypes (saveToFile) |
| small | glm | t6-glm | compute | 64 | 1 | 0.344 s | 0.095 s | 0.636 s | 157.3% ! | 0.006 s | 0.338 s | 26,185 | 699 MiB | 9000 | NA | in-memory AssociationTable |
| small | glm | t6-glm | e2e | 64 | 1 | 2.023 s | 1.986 s | 2.147 s | 8.0% | - | - | 4,449 | 364 MiB | 9000 | 3007277 | glm_stats + glm_genotypes (saveToFile) |
| small | glm | t6-glm-add | compute | 64 | 1 | 0.090 s | 0.068 s | 0.337 s | 299.3% ! | 0.006 s | 0.083 s | 100,185 | 369 MiB | 9000 | NA | in-memory AssociationTable |
| small | glm | t6-glm-add | e2e | 64 | 1 | 1.782 s | 1.768 s | 1.813 s | 2.5% | - | - | 5,051 | 273 MiB | 9000 | 1494826 | glm_stats + glm_genotypes (saveToFile) |
| small | mlm | gcta-mlma | e2e | 64 | 1 | 16.2 s | 15.3 s | 19.2 s | 24.4% ! | - | - | 556 | 11 MiB | 8994 | 495684 | mlma (one file per trait) |
| small | mlm | gemma-lmm | e2e | 64 | 1 | 12.2 s | 12.1 s | 12.4 s | 2.4% | - | - | 738 | 229 MiB | 8994 | 830358 | assoc.txt (one file per trait) |
| small | mlm | kinship | compute | 64 | 1 | 0.121 s | 0.121 s | 0.121 s | 0.0% | - | - | 74,094 | 248 MiB | NA | NA | none |
| small | mlm | kinship | e2e | 64 | 1 | 1.899 s | 1.806 s | 1.911 s | 5.5% | - | - | 4,739 | 240 MiB | NA | 1102927 | Centered IBS square matrix |
| small | mlm | t5-mlm | e2e | 64 | 1 | 23.2 s | 23.2 s | 23.5 s | 1.5% | - | - | 388 | 2,661 MiB | 9003 | 3302476 | mlm statistics + effects (mlmOutputFile) |
| small | mlm | t6-mlm | compute | 64 | 1 | 0.649 s | 0.626 s | 0.757 s | 20.1% ! | 0.423 s | 0.226 s | 13,861 | 1,237 MiB | 9003 | NA | in-memory AssociationTable |
| small | mlm | t6-mlm | e2e | 64 | 1 | 4.541 s | 3.858 s | 4.720 s | 19.0% ! | - | - | 1,982 | 732 MiB | 9003 | 3305453 | mlm statistics + effects (outputFile) |
| small | mlm | t6-mlm-add | compute | 64 | 1 | 0.599 s | 0.573 s | 0.680 s | 17.9% ! | 0.415 s | 0.184 s | 15,025 | 1,306 MiB | 9003 | NA | in-memory AssociationTable |
| small | mlm | t6-mlm-add | e2e | 64 | 1 | 3.701 s | 3.579 s | 4.147 s | 15.3% ! | - | - | 2,432 | 449 MiB | 9003 | 1890924 | mlm statistics + effects (outputFile) |
| small | mlm | t6-mlm-em-add | compute | 64 | 1 | 3.609 s | 3.509 s | 3.669 s | 4.4% | 0.406 s | 3.204 s | 2,493 | 2,748 MiB | 9003 | NA | in-memory AssociationTable |
| small | mlm | t6-mlm-em-add | e2e | 64 | 1 | 7.707 s | 7.573 s | 7.763 s | 2.5% | - | - | 1,168 | 2,659 MiB | 9003 | 1888778 | mlm statistics + effects (outputFile) |

## Scaling against one thread

| Dataset | Method | Mode | maxP | Threads | Median | Speedup | Efficiency |
|---|---|---|---:|---:|---:|---:|---:|

## Matched methods

| Dataset | Mode | Threads | maxP | Faster? | Baseline | Candidate | Baseline / candidate |
|---|---|---:|---:|---|---:|---:|---:|
| large | compute | 64 | 1 | t6-fast vs t5-fast | 18.1 s | 7.624 s | 2.37x |
| large | compute | 64 | 1 | t6-glm vs t5-glm | 863.9 s | 27.5 s | 31.39x |
| large | e2e | 64 | 1 | t6-fast vs t5-fast | 31.4 s | 23.0 s | 1.37x |
| large | e2e | 64 | 1 | t6-glm vs t5-glm | 925.4 s | 41.6 s | 22.22x |
| medium | compute | 64 | 1 | t6-fast vs t5-fast | 1.660 s | 0.907 s | 1.83x |
| medium | compute | 64 | 1 | t6-glm-add vs t5-fast | 1.660 s | 1.618 s | 1.03x |
| medium | compute | 64 | 1 | t6-glm-add vs t6-fast | 0.907 s | 1.618 s | 0.56x |
| medium | compute | 64 | 1 | t6-glm vs t5-glm | 86.9 s | 2.706 s | 32.13x |
| medium | e2e | 64 | 1 | t6-fast vs t5-fast | 5.045 s | 6.205 s | 0.81x |
| medium | e2e | 64 | 1 | t6-glm-add vs t5-fast | 5.045 s | 5.849 s | 0.86x |
| medium | e2e | 64 | 1 | t6-glm-add vs t6-fast | 6.205 s | 5.849 s | 1.06x |
| medium | e2e | 64 | 1 | t6-glm vs t5-glm | 95.6 s | 9.728 s | 9.83x |
| medium | e2e | 64 | 1 | t6-glm-add vs plink2-glm | 0.328 s | 5.849 s | 0.06x |
| medium | e2e | 64 | 1 | t6-mlm vs t5-mlm | 9572.5 s | 82.3 s | 116.25x |
| medium | e2e | 64 | 1 | t6-mlm-em-add vs gemma-lmm | 915.7 s | 441.2 s | 2.08x |
| small | compute | 64 | 1 | t6-fast vs t5-fast | 0.083 s | 0.050 s | 1.67x |
| small | compute | 64 | 1 | t6-glm-add vs t5-fast | 0.083 s | 0.134 s | 0.62x |
| small | compute | 64 | 1 | t6-glm-add vs t6-fast | 0.050 s | 0.134 s | 0.37x |
| small | compute | 64 | 1 | t6-glm vs t5-glm | 0.928 s | 0.344 s | 2.70x |
| small | e2e | 64 | 1 | t6-fast vs t5-fast | 1.963 s | 1.653 s | 1.19x |
| small | e2e | 64 | 1 | t6-glm-add vs t5-fast | 1.963 s | 1.832 s | 1.07x |
| small | e2e | 64 | 1 | t6-glm-add vs t6-fast | 1.653 s | 1.832 s | 0.90x |
| small | e2e | 64 | 1 | t6-glm vs t5-glm | 3.015 s | 2.023 s | 1.49x |
| small | e2e | 64 | 1 | t6-glm-add vs plink2-glm | 0.074 s | 1.832 s | 0.04x |
| small | e2e | 64 | 1 | t6-mlm vs t5-mlm | 23.2 s | 4.541 s | 5.11x |
| small | e2e | 64 | 1 | t6-mlm-add vs gcta-mlma | 16.2 s | 3.701 s | 4.38x |
| small | e2e | 64 | 1 | t6-mlm-em-add vs gemma-lmm | 12.2 s | 7.707 s | 1.58x |

## Skipped, failed, or timed out

| Dataset | Analysis | Method | Mode | Threads | Run | Status | Wall |
|---|---|---|---|---:|---|---|---:|
| large | glm | t5-glm | stages | 64 | - | skipped: stage profiles are for TASSEL 6's association runs | NA |
| large | glm | t5-glm | writer | 64 | - | skipped: the writer-only replay is for TASSEL 6's streamed association reports | NA |
| large | glm | plink2-glm | compute | 64 | - | skipped: no in-process harness; end to end only | NA |
| large | glm | plink2-glm | stages | 64 | - | skipped: stage profiles are for TASSEL 6's association runs | NA |
| large | glm | plink2-glm | writer | 64 | - | skipped: the writer-only replay is for TASSEL 6's streamed association reports | NA |
| large | fast-association | t5-fast | stages | 64 | - | skipped: stage profiles are for TASSEL 6's association runs | NA |
| large | fast-association | t5-fast | writer | 64 | - | skipped: the writer-only replay is for TASSEL 6's streamed association reports | NA |
| small | glm | plink2-glm | compute | 64 | - | skipped: no in-process harness; end to end only | NA |
| small | mlm | t5-mlm | compute | 64 | - | skipped: no in-process harness; end to end only | NA |
| small | mlm | gcta-mlma | compute | 64 | - | skipped: no in-process harness; end to end only | NA |
| small | mlm | gemma-lmm | compute | 64 | - | skipped: no in-process harness; end to end only | NA |
| medium | glm | plink2-glm | compute | 64 | - | skipped: no in-process harness; end to end only | NA |
| medium | mlm | gcta-mlma | compute | 64 | - | skipped: no in-process harness; end to end only | NA |
| medium | mlm | gcta-mlma | e2e | 64 | warmup | exit-1 | 1181.508 |
| medium | mlm | gemma-lmm | compute | 64 | - | skipped: no in-process harness; end to end only | NA |

## Stages

Median seconds per stage over the measured runs, and its share of the median total. Stages are exclusive and add up to each run's total; report_io and spill_io are the operating system's writes, which overlap write, spill, replay, close, and output. The stages mode leaves out JVM startup, which its e2e wall time includes; the writer mode is the replay alone.

| Dataset | Analysis | Method | Threads | maxP | Mode | Runs | Total | Spread | read | align | analysis | collect | wait | adjust | table | format | write | spill | replay | close | output | other | report_io | spill_io |
|---|---|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| large | fast-association | t6-fast | 64 | 1 | stages | 3 | 23.3 s | 9.1% | 11.756 (51%) | 0.014 (0%) | 7.925 (34%) | 0.247 (1%) | 0 | 0 | 0.003 (0%) | 2.083 (9%) | 1.028 (4%) | 0 | 0 | 0.003 (0%) | 0.005 (0%) | 0.049 (0%) | 0.598 (3%) | 0 |
| large | fast-association | t6-fast | 64 | 1 | writer | 3 | 2.506 s | 2.7% | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.967 (78%) | 0.537 (21%) | 0 | 0 | 0 | 0 | 0.002 (0%) | 0.293 (12%) | 0 |
| large | glm | t6-glm | 64 | 1 | stages | 3 | 42.4 s | 5.4% | 11.321 (27%) | 0.012 (0%) | 18.546 (44%) | 0.814 (2%) | 9.554 (23%) | 1.576 (4%) | 0.002 (0%) | 0 | 0 | 0 | 0 | 0 | 0.010 (0%) | 0.050 (0%) | 2.517 (6%) | 2.146 (5%) |
| large | glm | t6-glm | 64 | 1 | writer | 3 | 18.0 s | 3.3% | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 13.138 (73%) | 1.030 (6%) | 2.081 (12%) | 1.384 (8%) | 0.174 (1%) | 0 | 0.005 (0%) | 1.554 (9%) | 1.114 (6%) |
| large | glm | t6-glm-bh | 64 | 1 | stages | 3 | 80.7 s | 3.9% | 11.206 (14%) | 0.012 (0%) | 18.371 (23%) | 0.784 (1%) | 46.363 (57%) | 3.896 (5%) | 0.004 (0%) | 0 | 0 | 0 | 0 | 0 | 0.010 (0%) | 0.050 (0%) | 3.936 (5%) | 4.402 (5%) |
| large | glm | t6-glm-bh | 64 | 1 | writer | 3 | 54.6 s | 6.0% | 0 | 0 | 0 | 0 | 0 | 0.902 (2%) | 0 | 25.212 (46%) | 1.576 (3%) | 5.005 (9%) | 21.525 (39%) | 0.388 (1%) | 0 | 0.007 (0%) | 3.835 (7%) | 2.776 (5%) |
| medium | fast-association | t6-fast | 64 | 1 | stages | 3 | 5.921 s | 27.1% ! | 1.763 (30%) | 0.013 (0%) | 3.659 (62%) | 0.049 (1%) | 0 | 0 | 0.002 (0%) | 0.216 (4%) | 0.170 (3%) | 0 | 0 | 0.002 (0%) | 0.004 (0%) | 0.048 (1%) | 0.048 (1%) | 0 |

## Writer-only replay

The replay with the median wall time. Allocation is the replaying thread's; the heap peak is the heap pools' (an upper bound, with the captured results in it); spill bytes are the temporary files'; peak RSS is the whole process's, run and capture included.

| Dataset | Analysis | Method | Threads | maxP | Replays | Median | Spread | Rows | Bytes | Rows/s | MiB/s | Alloc MiB | GCs | GC time | Heap peak MiB | Spill bytes | Peak RSS |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| large | fast-association | t6-fast | 64 | 1 | 3 | 2.506 s | 2.7% | 2999607 | 190538923 | 1196933.0 | 72.5 | 640.7 | 0 | 0.000000 s | 2880.1 | 0 | 5211 MiB |
| large | glm | t6-glm | 64 | 1 | 3 | 18.0 s | 3.3% | 11993067 | 1065701549 | 665519.6 | 56.4 | 4911.3 | 0 | 0.000000 s | 9707.3 | 710617082 | 25782 MiB |
| large | glm | t6-glm-bh | 64 | 1 | 3 | 54.6 s | 6.0% | 17992281 | 2619425311 | 329442.0 | 45.7 | 9778.9 | 0 | 0.000000 s | 14734.7 | 1712732759 | 26121 MiB |

## Reports with the stage profile on and off

Every measured run's SHA-256 of each report file: e2e (no profile) against stages (--stage-profile, the same paths), and the writer's run against its last replay. One hash per file means byte-identical.

| Dataset | Analysis | Method | Threads | maxP | Files | e2e = stages | Writer replay = run |
|---|---|---|---:|---:|---:|---|---|
| large | fast-association | t6-fast | 64 | 1 | 1 | yes | yes |
| large | glm | t6-glm | 64 | 1 | 2 | yes | yes |
| large | glm | t6-glm-bh | 64 | 1 | 2 | yes | yes |
| medium | fast-association | t6-fast | 64 | 1 | 1 | yes | - |
| medium | fast-association | t6-glm-add | 64 | 1 | 2 | - | - |
| medium | glm | t6-glm | 64 | 1 | 2 | - | - |
| medium | glm | t6-glm-add | 64 | 1 | 2 | - | - |
| medium | mlm | t6-mlm | 64 | 1 | 5 | - | - |
| medium | mlm | t6-mlm-add | 64 | 1 | 5 | - | - |
| medium | mlm | t6-mlm-em-add | 64 | 1 | 5 | - | - |
| small | fast-association | t6-fast | 64 | 1 | 1 | - | - |
| small | fast-association | t6-glm-add | 64 | 1 | 2 | - | - |
| small | glm | t6-glm | 64 | 1 | 2 | - | - |
| small | glm | t6-glm-add | 64 | 1 | 2 | - | - |
| small | mlm | t6-mlm | 64 | 1 | 5 | - | - |
| small | mlm | t6-mlm-add | 64 | 1 | 5 | - | - |
| small | mlm | t6-mlm-em-add | 64 | 1 | 5 | - | - |
