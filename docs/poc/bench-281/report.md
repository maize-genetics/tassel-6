# tassel-6#281 campaigns: generated summaries

Each section is `python3 -I scripts/bench/association-ab-report.py OUT` for one campaign directory.

## large-e2e-full

### End to end (CLI from files to finished reports), measured rounds only

Each cell is the median wall time, with the range; `!` marks a spread above 10% of the median. Ratios are of medians, against the first arm (reference) and the arm above (previous). p is an exact two-sided Mann-Whitney test against the arm above, and rounds won counts the rounds this arm beat it in. Same bytes means every run of the arm, warm-up included, wrote the reference arm's report hash.

| Report | Arm | Runs | Wall | vs reference | vs previous | p vs previous | Rounds won vs previous | Peak RSS | Bytes | Same bytes |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| FastAssociation | pre | 3 | 55.19 s (54.55 to 55.52) |  |  |  | 17,392 MiB | 190,538,923 | yes |
| FastAssociation | base | 3 | 53.61 s (52.29 to 55.06) | 0.97 | 0.97 | 0.2 | 2 of 3 | 17,211 MiB | 190,538,923 | yes |
| FastAssociation | fmt | 3 | 24.24 s (23.09 to 26.21) ! | 0.44 | 0.45 | 0.1 | 3 of 3 | 5,044 MiB | 190,538,923 | yes |
| FastAssociation | buf | 3 | 22.92 s (22.54 to 23.13) | 0.42 | 0.95 | 0.2 | 3 of 3 | 3,881 MiB | 190,538,923 | yes |
| FastAssociation | sync | 3 | 23.05 s (22.92 to 24.72) | 0.42 | 1.01 | 0.5 | 0 of 3 | 3,966 MiB | 190,538,923 | yes |
| FastAssociation | ovl | 3 | 20.00 s (19.65 to 21.08) | 0.36 | 0.87 | 0.1 | 3 of 3 | 3,745 MiB | 190,538,923 | yes |
| GLM legacy | pre | 3 | 226.15 s (217.96 to 228.67) |  |  |  | 21,667 MiB | 1,065,701,549 | yes |
| GLM legacy | base | 3 | 220.74 s (217.18 to 221.65) | 0.98 | 0.98 | 0.4 | 2 of 3 | 21,709 MiB | 1,065,701,549 | yes |
| GLM legacy | fmt | 3 | 59.54 s (59.42 to 59.67) | 0.26 | 0.27 | 0.1 | 3 of 3 | 21,640 MiB | 1,065,701,549 | yes |
| GLM legacy | buf | 3 | 54.17 s (52.90 to 54.32) | 0.24 | 0.91 | 0.1 | 3 of 3 | 21,650 MiB | 1,065,701,549 | yes |
| GLM legacy | sync | 3 | 54.16 s (52.70 to 55.30) | 0.24 | 1.00 | 1 | 2 of 3 | 21,643 MiB | 1,065,701,549 | yes |
| GLM legacy | ovl | 3 | 43.14 s (42.24 to 43.70) | 0.19 | 0.80 | 0.1 | 3 of 3 | 21,658 MiB | 1,065,701,549 | yes |
| GLM modern + BH | pre | 3 | 439.53 s (430.35 to 449.84) |  |  |  | 21,942 MiB | 2,619,424,983 | yes |
| GLM modern + BH | base | 3 | 429.63 s (429.24 to 452.61) | 0.98 | 0.98 | 0.7 | 2 of 3 | 21,943 MiB | 2,619,424,983 | yes |
| GLM modern + BH | fmt | 3 | 126.68 s (123.03 to 127.83) | 0.29 | 0.29 | 0.1 | 3 of 3 | 22,076 MiB | 2,619,424,983 | yes |
| GLM modern + BH | buf | 3 | 94.03 s (93.01 to 95.52) | 0.21 | 0.74 | 0.1 | 3 of 3 | 21,842 MiB | 2,619,424,983 | yes |
| GLM modern + BH | sync | 3 | 96.44 s (93.37 to 98.12) | 0.22 | 1.03 | 0.4 | 1 of 3 | 21,816 MiB | 2,619,424,983 | yes |
| GLM modern + BH | ovl | 3 | 83.12 s (80.84 to 86.19) | 0.19 | 0.86 | 0.1 | 3 of 3 | 21,847 MiB | 2,619,424,983 | yes |

#### Report files (e2e), every run

| Report | File | Bytes | SHA-256 (first 16) | Arms | Runs |
|---|---|---:|---|---|---:|
| FastAssociation | `fast.txt` | 190,538,923 | `0c8d1e95fae33f3c` | all | 24 |
| GLM legacy | `genotypes.txt` | 371,231,951 | `3c58eaa39504766f` | all | 24 |
| GLM legacy | `stats.txt` | 694,469,598 | `d1ae4a3e2fa703db` | all | 24 |
| GLM modern + BH | `genotypes.tsv` | 553,158,583 | `0de6b2827d883147` | all | 24 |
| GLM modern + BH | `stats.tsv` | 2,066,266,400 | `139e4fbd2b5e973b` | all | 24 |


## large-writer

### Writer-only replay (`tassel dev association-report-bench`), measured rounds only

Each replay rewrites the run's reports from its captured chunks, after a discarded in-process warm-up. Ratios and p as end to end, over every replay.

| Report | Arm | Replays | Wall | vs reference | vs previous | p vs previous | format | Allocated | GCs |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| FastAssociation | base | 6 | 29.509 s (28.942 to 32.371) ! |  |  |  | 28.332 s | 22,576 MiB | 1 |
| FastAssociation | fmt | 6 | 3.575 s (3.528 to 3.590) | 0.12 | 0.12 | 0.0022 | 2.391 s | 2,151 MiB | 0 |
| FastAssociation | buf | 6 | 2.534 s (2.415 to 2.634) | 0.09 | 0.71 | 0.0022 | 1.939 s | 641 MiB | 0 |
| FastAssociation | dev | 6 | 2.554 s (2.473 to 2.586) | 0.09 | 1.01 | 1 | 1.999 s | 641 MiB | 0 |
| GLM legacy | base | 6 | 175.047 s (172.380 to 177.307) |  |  |  | 167.179 s | 136,927 MiB | 6 |
| GLM legacy | fmt | 6 | 25.038 s (24.268 to 26.133) | 0.14 | 0.14 | 0.0022 | 17.171 s | 12,297 MiB | 0 |
| GLM legacy | buf | 6 | 18.877 s (17.853 to 19.405) | 0.11 | 0.75 | 0.0022 | 14.042 s | 4,911 MiB | 0 |
| GLM legacy | dev | 6 | 18.931 s (18.192 to 20.342) ! | 0.11 | 1.00 | 0.7 | 13.942 s | 4,911 MiB | 0 |
| GLM modern + BH | base | 6 | 377.142 s (370.566 to 386.707) |  |  |  | 254.360 s | 288,422 MiB | 14 |
| GLM modern + BH | fmt | 6 | 76.062 s (73.258 to 80.041) | 0.20 | 0.20 | 0.0022 | 34.227 s | 41,903 MiB | 2 |
| GLM modern + BH | buf | 6 | 56.782 s (53.319 to 58.378) | 0.15 | 0.75 | 0.0022 | 25.489 s | 9,779 MiB | 0 |
| GLM modern + BH | dev | 6 | 56.854 s (53.790 to 57.224) | 0.15 | 1.00 | 0.59 | 24.861 s | 9,779 MiB | 0 |

Median replay stages, seconds:

| Report | Arm | Rows (all reports) | Bytes | format | write | spill | replay | close | adjust | Rows/s |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| FastAssociation | base | 2,999,607 | 190,538,923 | 28.332 | 1.010 | 0.000 | 0.000 | 0.002 | 0.000 | 101,652 |
| FastAssociation | fmt | 2,999,607 | 190,538,923 | 2.391 | 0.988 | 0.000 | 0.000 | 0.000 | 0.000 | 839,082 |
| FastAssociation | buf | 2,999,607 | 190,538,923 | 1.939 | 0.527 | 0.000 | 0.000 | 0.000 | 0.000 | 1,184,208 |
| FastAssociation | dev | 2,999,607 | 190,538,923 | 1.999 | 0.544 | 0.000 | 0.000 | 0.001 | 0.000 | 1,174,554 |
| GLM legacy | base | 11,993,067 | 1,065,701,549 | 167.179 | 2.140 | 3.219 | 1.396 | 0.157 | 0.000 | 68,519 |
| GLM legacy | fmt | 11,993,067 | 1,065,701,549 | 17.171 | 1.872 | 3.316 | 1.390 | 0.169 | 0.000 | 479,234 |
| GLM legacy | buf | 11,993,067 | 1,065,701,549 | 14.042 | 1.051 | 2.104 | 1.403 | 0.175 | 0.000 | 635,343 |
| GLM legacy | dev | 11,993,067 | 1,065,701,549 | 13.942 | 1.060 | 2.107 | 1.421 | 0.177 | 0.000 | 634,120 |
| GLM modern + BH | base | 17,992,281 | 2,619,424,983 | 254.360 | 1.882 | 5.321 | 112.182 | 0.397 | 0.882 | 47,715 |
| GLM modern + BH | fmt | 17,992,281 | 2,619,424,983 | 34.227 | 1.841 | 5.489 | 30.953 | 0.392 | 0.961 | 236,547 |
| GLM modern + BH | buf | 17,992,281 | 2,619,424,983 | 25.489 | 1.602 | 5.150 | 22.076 | 0.388 | 1.101 | 316,891 |
| GLM modern + BH | dev | 17,992,281 | 2,619,424,983 | 24.861 | 1.618 | 5.009 | 22.655 | 0.401 | 1.093 | 316,466 |

Median per replay: bytes allocated per row written and per byte written, temporary (spill) bytes, files opened, and the most open at once. NA where a build's replay does not report it:

| Report | Arm | Rows | Alloc per row | Alloc per byte | Spill bytes | Opens | Peak open |
|---|---|---:|---:|---:|---:|---:|---:|
| FastAssociation | base | 2,999,607 | NA | 124.2 | 0 | NA | NA |
| FastAssociation | fmt | 2,999,607 | NA | 11.8 | 0 | NA | NA |
| FastAssociation | buf | 2,999,607 | 224 | 3.5 | 0 | 1 | 1 |
| FastAssociation | dev | 2,999,607 | 224 | 3.5 | 0 | 1 | 1 |
| GLM legacy | base | 11,993,067 | NA | 134.7 | 710,617,082 | NA | NA |
| GLM legacy | fmt | 11,993,067 | NA | 12.1 | 710,617,082 | NA | NA |
| GLM legacy | buf | 11,993,067 | 429 | 4.8 | 710,617,082 | 986 | 3 |
| GLM legacy | dev | 11,993,067 | 429 | 4.8 | 710,617,082 | 986 | 3 |
| GLM modern + BH | base | 17,992,281 | NA | 115.5 | 1,712,732,759 | NA | NA |
| GLM modern + BH | fmt | 17,992,281 | NA | 16.8 | 1,712,732,759 | NA | NA |
| GLM modern + BH | buf | 17,992,281 | 570 | 3.9 | 1,712,732,759 | 248 | 3 |
| GLM modern + BH | dev | 17,992,281 | 570 | 3.9 | 1,712,732,759 | 248 | 3 |

#### Report files (writer), every run

| Report | File | Bytes | SHA-256 (first 16) | Arms | Runs |
|---|---|---:|---|---|---:|
| FastAssociation | `fast.txt` | 190,538,923 | `0c8d1e95fae33f3c` | all | 8 |
| GLM legacy | `genotypes.txt` | 371,231,951 | `3c58eaa39504766f` | all | 8 |
| GLM legacy | `stats.txt` | 694,469,598 | `d1ae4a3e2fa703db` | all | 8 |
| GLM modern + BH | `genotypes.tsv` | 553,158,583 | `0de6b2827d883147` | all | 8 |
| GLM modern + BH | `stats.tsv` | 2,066,266,400 | `139e4fbd2b5e973b` | all | 8 |


## large-profile

### End to end (CLI from files to finished reports), measured rounds only

Each cell is the median wall time, with the range; `!` marks a spread above 10% of the median. Ratios are of medians, against the first arm (reference) and the arm above (previous). p is an exact two-sided Mann-Whitney test against the arm above, and rounds won counts the rounds this arm beat it in. Same bytes means every run of the arm, warm-up included, wrote the reference arm's report hash.

| Report | Arm | Runs | Wall | vs reference | vs previous | p vs previous | Rounds won vs previous | Peak RSS | Bytes | Same bytes |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| FastAssociation | base | 2 | 54.03 s (53.33 to 54.73) |  |  |  | 18,857 MiB | 190,538,923 | yes |
| FastAssociation | fmt | 2 | 24.10 s (23.70 to 24.50) | 0.45 | 0.45 | 0.33 | 2 of 2 | 5,051 MiB | 190,538,923 | yes |
| FastAssociation | buf | 2 | 23.25 s (22.95 to 23.55) | 0.43 | 0.96 | 0.33 | 2 of 2 | 3,853 MiB | 190,538,923 | yes |
| FastAssociation | sync | 2 | 22.84 s (22.80 to 22.89) | 0.42 | 0.98 | 0.33 | 2 of 2 | 3,905 MiB | 190,538,923 | yes |
| FastAssociation | ovl | 2 | 20.02 s (19.70 to 20.34) | 0.37 | 0.88 | 0.33 | 2 of 2 | 3,994 MiB | 190,538,923 | yes |
| GLM legacy | base | 2 | 225.50 s (221.35 to 229.65) |  |  |  | 21,693 MiB | 1,065,701,549 | yes |
| GLM legacy | fmt | 2 | 61.08 s (58.80 to 63.37) | 0.27 | 0.27 | 0.33 | 2 of 2 | 21,630 MiB | 1,065,701,549 | yes |
| GLM legacy | buf | 2 | 53.69 s (52.35 to 55.02) | 0.24 | 0.88 | 0.33 | 2 of 2 | 21,639 MiB | 1,065,701,549 | yes |
| GLM legacy | sync | 2 | 53.69 s (53.09 to 54.29) | 0.24 | 1.00 | 1 | 1 of 2 | 21,715 MiB | 1,065,701,549 | yes |
| GLM legacy | ovl | 2 | 43.41 s (43.30 to 43.53) | 0.19 | 0.81 | 0.33 | 2 of 2 | 21,692 MiB | 1,065,701,549 | yes |
| GLM modern + BH | base | 2 | 439.25 s (437.58 to 440.92) |  |  |  | 21,939 MiB | 2,619,424,983 | yes |
| GLM modern + BH | fmt | 2 | 127.47 s (126.19 to 128.75) | 0.29 | 0.29 | 0.33 | 2 of 2 | 22,070 MiB | 2,619,424,983 | yes |
| GLM modern + BH | buf | 2 | 95.75 s (94.78 to 96.73) | 0.22 | 0.75 | 0.33 | 2 of 2 | 21,901 MiB | 2,619,424,983 | yes |
| GLM modern + BH | sync | 2 | 96.06 s (95.73 to 96.39) | 0.22 | 1.00 | 1 | 1 of 2 | 21,854 MiB | 2,619,424,983 | yes |
| GLM modern + BH | ovl | 2 | 81.22 s (79.99 to 82.44) | 0.18 | 0.85 | 0.33 | 2 of 2 | 21,848 MiB | 2,619,424,983 | yes |

#### Report files (e2e), every run

| Report | File | Bytes | SHA-256 (first 16) | Arms | Runs |
|---|---|---:|---|---|---:|
| FastAssociation | `fast.txt` | 190,538,923 | `0c8d1e95fae33f3c` | all | 10 |
| GLM legacy | `genotypes.txt` | 371,231,951 | `3c58eaa39504766f` | all | 10 |
| GLM legacy | `stats.txt` | 694,469,598 | `d1ae4a3e2fa703db` | all | 10 |
| GLM modern + BH | `genotypes.tsv` | 553,158,583 | `0de6b2827d883147` | all | 10 |
| GLM modern + BH | `stats.tsv` | 2,066,266,400 | `139e4fbd2b5e973b` | all | 10 |

### Stages end to end (`--stage-profile`), measured rounds only

Median seconds. The run's stages are exclusive and add up to its total; `wait` is the run waiting for a report writer beside it, whose own stages (`writer_*`) overlap the run's.

| Report | Arm | Runs | total | read | analysis | collect | wait | adjust | table | format | write | spill | replay | close | writer_adjust | writer_format | writer_write | writer_spill | writer_replay | writer_close |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| FastAssociation | base | 2 | 53.348 | 11.327 | 8.353 | 0.464 | 0.000 | 0.000 | 0.003 | 31.703 | 1.428 | 0.000 | 0.000 | 0.003 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| FastAssociation | fmt | 2 | 23.532 | 11.372 | 7.291 | 0.459 | 0.000 | 0.000 | 0.003 | 2.909 | 1.425 | 0.000 | 0.000 | 0.003 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| FastAssociation | buf | 2 | 22.695 | 11.927 | 7.448 | 0.239 | 0.000 | 0.000 | 0.002 | 2.013 | 0.994 | 0.000 | 0.000 | 0.003 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| FastAssociation | sync | 2 | 22.287 | 11.487 | 7.404 | 0.246 | 0.000 | 0.000 | 0.003 | 2.050 | 1.027 | 0.000 | 0.000 | 0.003 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| FastAssociation | ovl | 2 | 19.460 | 11.298 | 7.773 | 0.238 | 0.080 | 0.000 | 0.002 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 2.378 | 1.145 | 0.000 | 0.000 | 0.003 |
| GLM legacy | base | 2 | 224.820 | 11.156 | 24.103 | 1.943 | 0.000 | 1.696 | 0.002 | 178.109 | 2.476 | 3.449 | 1.622 | 0.192 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| GLM legacy | fmt | 2 | 60.390 | 11.681 | 18.087 | 1.876 | 0.000 | 1.525 | 0.003 | 19.329 | 2.396 | 3.448 | 1.760 | 0.214 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| GLM legacy | buf | 2 | 52.983 | 11.326 | 17.419 | 0.822 | 0.000 | 1.513 | 0.003 | 15.336 | 1.486 | 2.242 | 1.597 | 1.167 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| GLM legacy | sync | 2 | 52.990 | 11.236 | 18.108 | 0.785 | 0.000 | 1.533 | 0.005 | 15.415 | 1.743 | 2.251 | 1.642 | 0.200 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| GLM legacy | ovl | 2 | 42.717 | 11.206 | 18.970 | 0.854 | 10.058 | 1.554 | 0.002 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 20.311 | 2.362 | 3.426 | 1.619 | 0.795 |
| GLM modern + BH | base | 2 | 438.560 | 11.458 | 25.471 | 3.071 | 0.000 | 6.228 | 0.003 | 262.710 | 3.120 | 8.694 | 117.300 | 0.437 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| GLM modern + BH | fmt | 2 | 126.782 | 11.146 | 17.947 | 3.009 | 0.000 | 6.204 | 0.004 | 39.541 | 3.021 | 8.723 | 36.677 | 0.439 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| GLM modern + BH | buf | 2 | 95.053 | 11.706 | 16.805 | 0.777 | 0.000 | 5.793 | 0.005 | 25.843 | 1.827 | 6.285 | 25.500 | 0.437 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| GLM modern + BH | sync | 2 | 95.354 | 12.037 | 17.545 | 0.806 | 0.000 | 5.758 | 0.002 | 25.341 | 1.800 | 5.955 | 25.614 | 0.424 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| GLM modern + BH | ovl | 2 | 80.515 | 11.323 | 18.269 | 0.782 | 46.195 | 3.869 | 0.005 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 1.962 | 29.160 | 1.704 | 7.615 | 24.557 | 0.412 |


## large-e2e-sparse

### End to end (CLI from files to finished reports), measured rounds only

Each cell is the median wall time, with the range; `!` marks a spread above 10% of the median. Ratios are of medians, against the first arm (reference) and the arm above (previous). p is an exact two-sided Mann-Whitney test against the arm above, and rounds won counts the rounds this arm beat it in. Same bytes means every run of the arm, warm-up included, wrote the reference arm's report hash.

| Report | Arm | Runs | Wall | vs reference | vs previous | p vs previous | Rounds won vs previous | Peak RSS | Bytes | Same bytes |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| FastAssociation | base | 3 | 20.14 s (19.24 to 20.88) |  |  |  | 3,641 MiB | 196,259 | yes |
| FastAssociation | dev | 3 | 19.17 s (18.17 to 20.20) ! | 0.95 | 0.95 | 0.4 | 3 of 3 | 3,631 MiB | 196,259 | yes |
| GLM legacy | base | 3 | 35.46 s (35.14 to 35.68) |  |  |  | 21,637 MiB | 1,084,926 | yes |
| GLM legacy | dev | 3 | 33.73 s (33.15 to 35.67) | 0.95 | 0.95 | 0.4 | 3 of 3 | 21,634 MiB | 1,084,926 | yes |
| GLM modern + BH | base | 3 | 38.70 s (36.43 to 39.14) |  |  |  | 21,790 MiB | 2,654,517 | yes |
| GLM modern + BH | dev | 3 | 36.83 s (36.14 to 37.98) | 0.95 | 0.95 | 0.4 | 2 of 3 | 21,725 MiB | 2,654,517 | yes |

#### Report files (e2e), every run

| Report | File | Bytes | SHA-256 (first 16) | Arms | Runs |
|---|---|---:|---|---|---:|
| FastAssociation | `fast.txt` | 196,259 | `54cd225a1d632953` | all | 8 |
| GLM legacy | `genotypes.txt` | 373,978 | `5d0b3ed6769d4d8b` | all | 8 |
| GLM legacy | `stats.txt` | 710,948 | `1641b178ca8be119` | all | 8 |
| GLM modern + BH | `genotypes.tsv` | 559,827 | `8678366f4fc22586` | all | 8 |
| GLM modern + BH | `stats.tsv` | 2,094,690 | `16a2fe31ea6deb3f` | all | 8 |


## large-compute

### Compute only (`tassel dev association-bench`: inputs read once, no reports), measured rounds only

Each process reads the inputs, then times a discarded warm-up and its runs. Ratios and p as end to end, over every timed run. `model` is the designs and null models, `test` the marker scans and the in-memory table.

| Report | Arm | Runs | Total | vs reference | vs previous | p vs previous | model | test | Read | Rows | Peak RSS |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| FastAssociation | pre | 6 | 7.878 s (7.506 to 8.375) ! |  |  |  | 0.012 s | 7.867 s | 11.36 s | 2,999,607 | 7,605 MiB |
| FastAssociation | base | 6 | 7.793 s (7.598 to 8.272) | 0.99 | 0.99 | 1 | 0.013 s | 7.780 s | 11.56 s | 2,999,607 | 7,868 MiB |
| FastAssociation | fmt | 6 | 7.789 s (7.466 to 8.001) | 0.99 | 1.00 | 0.59 | 0.012 s | 7.777 s | 12.52 s | 2,999,607 | 7,730 MiB |
| FastAssociation | buf | 6 | 7.739 s (7.514 to 8.277) | 0.98 | 0.99 | 0.94 | 0.013 s | 7.726 s | 11.45 s | 2,999,607 | 8,303 MiB |
| FastAssociation | dev | 6 | 7.688 s (7.367 to 8.140) ! | 0.98 | 0.99 | 0.82 | 0.012 s | 7.676 s | 11.34 s | 2,999,607 | 7,455 MiB |
| GLM legacy | pre | 6 | 27.119 s (26.484 to 27.551) |  |  |  | 0.016 s | 27.103 s | 11.78 s | 3,000,000 | 31,464 MiB |
| GLM legacy | base | 6 | 27.337 s (27.085 to 28.109) | 1.01 | 1.01 | 0.24 | 0.015 s | 27.320 s | 11.76 s | 3,000,000 | 31,536 MiB |
| GLM legacy | fmt | 6 | 27.688 s (26.835 to 28.197) | 1.02 | 1.01 | 0.82 | 0.014 s | 27.673 s | 12.21 s | 3,000,000 | 31,382 MiB |
| GLM legacy | buf | 6 | 27.895 s (27.106 to 28.914) | 1.03 | 1.01 | 0.48 | 0.014 s | 27.882 s | 11.51 s | 3,000,000 | 31,444 MiB |
| GLM legacy | dev | 6 | 26.940 s (26.533 to 27.477) | 0.99 | 0.97 | 0.0087 | 0.015 s | 26.925 s | 11.24 s | 3,000,000 | 31,720 MiB |
| GLM modern + BH | pre | 6 | 40.761 s (39.923 to 41.381) |  |  |  | 0.015 s | 40.747 s | 11.51 s | 3,000,000 | 31,902 MiB |
| GLM modern + BH | base | 6 | 39.491 s (38.726 to 41.180) | 0.97 | 0.97 | 0.065 | 0.014 s | 39.477 s | 11.26 s | 3,000,000 | 31,963 MiB |
| GLM modern + BH | fmt | 6 | 40.518 s (40.047 to 41.375) | 0.99 | 1.03 | 0.065 | 0.014 s | 40.505 s | 11.65 s | 3,000,000 | 31,903 MiB |
| GLM modern + BH | buf | 6 | 40.413 s (38.942 to 40.909) | 0.99 | 1.00 | 0.48 | 0.015 s | 40.398 s | 11.26 s | 3,000,000 | 32,016 MiB |
| GLM modern + BH | dev | 6 | 40.090 s (38.537 to 41.726) | 0.98 | 0.99 | 0.7 | 0.015 s | 40.076 s | 11.30 s | 3,000,000 | 32,132 MiB |


## large-e2e-overlap-t16

### End to end (CLI from files to finished reports), measured rounds only

Each cell is the median wall time, with the range; `!` marks a spread above 10% of the median. Ratios are of medians, against the first arm (reference) and the arm above (previous). p is an exact two-sided Mann-Whitney test against the arm above, and rounds won counts the rounds this arm beat it in. Same bytes means every run of the arm, warm-up included, wrote the reference arm's report hash.

| Report | Arm | Runs | Wall | vs reference | vs previous | p vs previous | Rounds won vs previous | Peak RSS | Bytes | Same bytes |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| FastAssociation | sync | 5 | 22.85 s (22.71 to 23.27) |  |  |  | 3,822 MiB | 190,538,923 | yes |
| FastAssociation | ovl | 5 | 20.44 s (20.09 to 22.32) ! | 0.89 | 0.89 | 0.0079 | 5 of 5 | 3,637 MiB | 190,538,923 | yes |
| GLM legacy | sync | 5 | 59.42 s (58.76 to 64.75) ! |  |  |  | 21,622 MiB | 1,065,701,549 | yes |
| GLM legacy | ovl | 5 | 47.00 s (46.24 to 47.25) | 0.79 | 0.79 | 0.0079 | 5 of 5 | 21,634 MiB | 1,065,701,549 | yes |

#### Report files (e2e), every run

| Report | File | Bytes | SHA-256 (first 16) | Arms | Runs |
|---|---|---:|---|---|---:|
| FastAssociation | `fast.txt` | 190,538,923 | `0c8d1e95fae33f3c` | all | 12 |
| GLM legacy | `genotypes.txt` | 371,231,951 | `3c58eaa39504766f` | all | 12 |
| GLM legacy | `stats.txt` | 694,469,598 | `d1ae4a3e2fa703db` | all | 12 |


## large-e2e-overlap-t32

### End to end (CLI from files to finished reports), measured rounds only

Each cell is the median wall time, with the range; `!` marks a spread above 10% of the median. Ratios are of medians, against the first arm (reference) and the arm above (previous). p is an exact two-sided Mann-Whitney test against the arm above, and rounds won counts the rounds this arm beat it in. Same bytes means every run of the arm, warm-up included, wrote the reference arm's report hash.

| Report | Arm | Runs | Wall | vs reference | vs previous | p vs previous | Rounds won vs previous | Peak RSS | Bytes | Same bytes |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| FastAssociation | sync | 5 | 22.54 s (21.83 to 22.68) |  |  |  | 3,971 MiB | 190,538,923 | yes |
| FastAssociation | ovl | 5 | 19.78 s (19.20 to 20.24) | 0.88 | 0.88 | 0.0079 | 5 of 5 | 3,909 MiB | 190,538,923 | yes |
| GLM legacy | sync | 5 | 54.21 s (53.50 to 55.13) |  |  |  | 21,692 MiB | 1,065,701,549 | yes |
| GLM legacy | ovl | 5 | 40.79 s (39.46 to 42.22) | 0.75 | 0.75 | 0.0079 | 5 of 5 | 21,641 MiB | 1,065,701,549 | yes |

#### Report files (e2e), every run

| Report | File | Bytes | SHA-256 (first 16) | Arms | Runs |
|---|---|---:|---|---|---:|
| FastAssociation | `fast.txt` | 190,538,923 | `0c8d1e95fae33f3c` | all | 12 |
| GLM legacy | `genotypes.txt` | 371,231,951 | `3c58eaa39504766f` | all | 12 |
| GLM legacy | `stats.txt` | 694,469,598 | `d1ae4a3e2fa703db` | all | 12 |


## large-e2e-full-more

### End to end (CLI from files to finished reports), measured rounds only

Each cell is the median wall time, with the range; `!` marks a spread above 10% of the median. Ratios are of medians, against the first arm (reference) and the arm above (previous). p is an exact two-sided Mann-Whitney test against the arm above, and rounds won counts the rounds this arm beat it in. Same bytes means every run of the arm, warm-up included, wrote the reference arm's report hash.

| Report | Arm | Runs | Wall | vs reference | vs previous | p vs previous | Rounds won vs previous | Peak RSS | Bytes | Same bytes |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| FastAssociation | buf | 5 | 23.26 s (22.78 to 23.41) |  |  |  | 3,836 MiB | 190,538,923 | yes |
| FastAssociation | sync | 5 | 22.82 s (22.49 to 22.87) | 0.98 | 0.98 | 0.056 | 5 of 5 | 3,957 MiB | 190,538,923 | yes |
| FastAssociation | ovl | 5 | 20.21 s (18.92 to 20.67) | 0.87 | 0.89 | 0.0079 | 5 of 5 | 3,825 MiB | 190,538,923 | yes |
| GLM legacy | buf | 5 | 53.12 s (52.04 to 53.29) |  |  |  | 21,640 MiB | 1,065,701,549 | yes |
| GLM legacy | sync | 5 | 52.15 s (51.70 to 53.58) | 0.98 | 0.98 | 0.55 | 4 of 5 | 21,654 MiB | 1,065,701,549 | yes |
| GLM legacy | ovl | 5 | 42.52 s (41.06 to 43.68) | 0.80 | 0.82 | 0.0079 | 5 of 5 | 21,649 MiB | 1,065,701,549 | yes |
| GLM modern + BH | buf | 5 | 95.05 s (94.53 to 95.34) |  |  |  | 21,829 MiB | 2,619,424,983 | yes |
| GLM modern + BH | sync | 5 | 94.49 s (94.01 to 98.02) | 0.99 | 0.99 | 0.69 | 3 of 5 | 21,831 MiB | 2,619,424,983 | yes |
| GLM modern + BH | ovl | 5 | 81.55 s (81.49 to 84.26) | 0.86 | 0.86 | 0.0079 | 5 of 5 | 21,856 MiB | 2,619,424,983 | yes |

#### Report files (e2e), every run

| Report | File | Bytes | SHA-256 (first 16) | Arms | Runs |
|---|---|---:|---|---|---:|
| FastAssociation | `fast.txt` | 190,538,923 | `0c8d1e95fae33f3c` | all | 18 |
| GLM legacy | `genotypes.txt` | 371,231,951 | `3c58eaa39504766f` | all | 18 |
| GLM legacy | `stats.txt` | 694,469,598 | `d1ae4a3e2fa703db` | all | 18 |
| GLM modern + BH | `genotypes.tsv` | 553,158,583 | `0de6b2827d883147` | all | 18 |
| GLM modern + BH | `stats.tsv` | 2,066,266,400 | `139e4fbd2b5e973b` | all | 18 |


## large-e2e-full-mlm

### End to end (CLI from files to finished reports), measured rounds only

Each cell is the median wall time, with the range; `!` marks a spread above 10% of the median. Ratios are of medians, against the first arm (reference) and the arm above (previous). p is an exact two-sided Mann-Whitney test against the arm above, and rounds won counts the rounds this arm beat it in. Same bytes means every run of the arm, warm-up included, wrote the reference arm's report hash.

| Report | Arm | Runs | Wall | vs reference | vs previous | p vs previous | Rounds won vs previous | Peak RSS | Bytes | Same bytes |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| MLM legacy | base | 3 | 751.82 s (678.07 to 756.87) ! |  |  |  | 22,339 MiB | 1,166,813,374 | yes |
| MLM legacy | fmt | 3 | 550.42 s (545.40 to 560.07) | 0.73 | 0.73 | 0.1 | 3 of 3 | 22,397 MiB | 1,166,813,374 | yes |
| MLM legacy | sync | 3 | 536.81 s (524.06 to 544.94) | 0.71 | 0.98 | 0.1 | 3 of 3 | 22,357 MiB | 1,166,813,374 | yes |
| MLM legacy | ovl | 3 | 533.99 s (478.93 to 543.49) ! | 0.71 | 0.99 | 0.7 | 2 of 3 | 22,644 MiB | 1,166,813,374 | yes |
| MLM modern + BH | base | 3 | 1164.49 s (1147.90 to 1168.88) |  |  |  | 23,065 MiB | 3,650,288,586 | yes |
| MLM modern + BH | fmt | 3 | 673.86 s (626.30 to 679.35) | 0.58 | 0.58 | 0.1 | 3 of 3 | 23,011 MiB | 3,650,288,586 | yes |
| MLM modern + BH | sync | 3 | 642.20 s (634.97 to 653.24) | 0.55 | 0.95 | 0.7 | 2 of 3 | 22,767 MiB | 3,650,288,586 | yes |
| MLM modern + BH | ovl | 3 | 524.74 s (502.45 to 600.02) ! | 0.45 | 0.82 | 0.1 | 3 of 3 | 22,976 MiB | 3,650,288,586 | yes |

#### Report files (e2e), every run

| Report | File | Bytes | SHA-256 (first 16) | Arms | Runs |
|---|---|---:|---|---|---:|
| MLM legacy | `mlm.mlm_effects.txt` | 371,233,605 | `ceb783b6ff59c603` | all | 12 |
| MLM legacy | `mlm.mlm_statistics.txt` | 795,523,850 | `42c7f6ff495dfdaa` | all | 12 |
| MLM legacy | `mlm.residuals_y1.txt` | 20,179 | `23a2697b0d9b7fc6` | all | 12 |
| MLM legacy | `mlm.residuals_y2.txt` | 17,921 | `467cb60e9df0d856` | all | 12 |
| MLM legacy | `mlm.residuals_y3.txt` | 17,819 | `891aa4409ff31e5c` | all | 12 |
| MLM modern + BH | `mlm.association.tsv` | 3,097,128,499 | `a7f36099ad80416d` | all | 12 |
| MLM modern + BH | `mlm.association_effects.tsv` | 553,160,087 | `0eb9ae4e5d5ad1c3` | all | 12 |


## large-profile-mlm

### End to end (CLI from files to finished reports), measured rounds only

Each cell is the median wall time, with the range; `!` marks a spread above 10% of the median. Ratios are of medians, against the first arm (reference) and the arm above (previous). p is an exact two-sided Mann-Whitney test against the arm above, and rounds won counts the rounds this arm beat it in. Same bytes means every run of the arm, warm-up included, wrote the reference arm's report hash.

| Report | Arm | Runs | Wall | vs reference | vs previous | p vs previous | Rounds won vs previous | Peak RSS | Bytes | Same bytes |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| MLM legacy | base | 1 | 735.04 s (735.04 to 735.04) |  |  |  | 22,173 MiB | 1,166,813,374 | yes |
| MLM legacy | fmt | 1 | 568.36 s (568.36 to 568.36) | 0.77 | 0.77 | 1 | 1 of 1 | 22,165 MiB | 1,166,813,374 | yes |
| MLM legacy | sync | 1 | 518.49 s (518.49 to 518.49) | 0.71 | 0.91 | 1 | 1 of 1 | 22,348 MiB | 1,166,813,374 | yes |
| MLM legacy | ovl | 1 | 554.68 s (554.68 to 554.68) | 0.75 | 1.07 | 1 | 0 of 1 | 22,898 MiB | 1,166,813,374 | yes |
| MLM modern + BH | base | 1 | 1156.45 s (1156.45 to 1156.45) |  |  |  | 22,523 MiB | 3,650,288,586 | yes |
| MLM modern + BH | fmt | 1 | 704.74 s (704.74 to 704.74) | 0.61 | 0.61 | 1 | 1 of 1 | 22,732 MiB | 3,650,288,586 | yes |
| MLM modern + BH | sync | 1 | 614.27 s (614.27 to 614.27) | 0.53 | 0.87 | 1 | 1 of 1 | 22,710 MiB | 3,650,288,586 | yes |
| MLM modern + BH | ovl | 1 | 556.63 s (556.63 to 556.63) | 0.48 | 0.91 | 1 | 1 of 1 | 22,845 MiB | 3,650,288,586 | yes |

#### Report files (e2e), every run

| Report | File | Bytes | SHA-256 (first 16) | Arms | Runs |
|---|---|---:|---|---|---:|
| MLM legacy | `mlm.mlm_effects.txt` | 371,233,605 | `ceb783b6ff59c603` | all | 4 |
| MLM legacy | `mlm.mlm_statistics.txt` | 795,523,850 | `42c7f6ff495dfdaa` | all | 4 |
| MLM legacy | `mlm.residuals_y1.txt` | 20,179 | `23a2697b0d9b7fc6` | all | 4 |
| MLM legacy | `mlm.residuals_y2.txt` | 17,921 | `467cb60e9df0d856` | all | 4 |
| MLM legacy | `mlm.residuals_y3.txt` | 17,819 | `891aa4409ff31e5c` | all | 4 |
| MLM modern + BH | `mlm.association.tsv` | 3,097,128,499 | `a7f36099ad80416d` | all | 4 |
| MLM modern + BH | `mlm.association_effects.tsv` | 553,160,087 | `0eb9ae4e5d5ad1c3` | all | 4 |

### Stages end to end (`--stage-profile`), measured rounds only

Median seconds. The run's stages are exclusive and add up to its total; `wait` is the run waiting for a report writer beside it, whose own stages (`writer_*`) overlap the run's.

| Report | Arm | Runs | total | read | analysis | collect | wait | adjust | table | format | write | spill | replay | close | writer_adjust | writer_format | writer_write | writer_spill | writer_replay | writer_close |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| MLM legacy | base | 1 | 734.190 | 16.738 | 472.308 | 2.179 | 0.000 | 1.638 | 0.004 | 232.490 | 8.741 | 0.000 | 0.000 | 0.004 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| MLM legacy | fmt | 1 | 567.578 | 12.618 | 514.341 | 2.790 | 0.000 | 1.846 | 0.003 | 24.836 | 11.072 | 0.000 | 0.000 | 0.002 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| MLM legacy | sync | 1 | 517.672 | 13.559 | 470.138 | 0.913 | 0.000 | 1.991 | 0.002 | 22.332 | 8.647 | 0.000 | 0.000 | 0.002 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| MLM legacy | ovl | 1 | 553.998 | 12.535 | 538.424 | 0.939 | 0.134 | 1.892 | 0.003 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.001 | 40.729 | 17.909 | 0.000 | 0.000 | 0.002 |
| MLM modern + BH | base | 1 | 1155.739 | 12.142 | 483.309 | 4.055 | 0.000 | 6.589 | 0.005 | 504.305 | 0.011 | 17.725 | 126.712 | 0.815 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| MLM modern + BH | fmt | 1 | 704.049 | 12.222 | 542.474 | 5.309 | 0.000 | 7.932 | 0.006 | 69.037 | 0.014 | 23.129 | 43.059 | 0.796 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| MLM modern + BH | sync | 1 | 613.549 | 12.180 | 491.370 | 0.919 | 0.000 | 7.082 | 0.003 | 54.612 | 0.013 | 17.650 | 28.834 | 0.813 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| MLM modern + BH | ovl | 1 | 555.929 | 12.100 | 508.306 | 1.007 | 29.871 | 4.569 | 0.003 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 10.406 | 112.962 | 0.029 | 50.087 | 28.922 | 0.832 |


## large-e2e-sparse-mlm

### End to end (CLI from files to finished reports), measured rounds only

Each cell is the median wall time, with the range; `!` marks a spread above 10% of the median. Ratios are of medians, against the first arm (reference) and the arm above (previous). p is an exact two-sided Mann-Whitney test against the arm above, and rounds won counts the rounds this arm beat it in. Same bytes means every run of the arm, warm-up included, wrote the reference arm's report hash.

| Report | Arm | Runs | Wall | vs reference | vs previous | p vs previous | Rounds won vs previous | Peak RSS | Bytes | Same bytes |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| MLM legacy | base | 3 | 512.54 s (488.84 to 523.56) |  |  |  | 22,720 MiB | 1,188,603 | yes |
| MLM legacy | dev | 3 | 534.04 s (485.78 to 559.31) ! | 1.04 | 1.04 | 0.7 | 1 of 3 | 22,728 MiB | 1,188,603 | yes |
| MLM modern + BH | base | 3 | 521.73 s (452.24 to 560.15) ! |  |  |  | 22,869 MiB | 3,471,216 | yes |
| MLM modern + BH | dev | 3 | 546.54 s (511.81 to 549.91) | 1.05 | 1.05 | 1 | 2 of 3 | 22,307 MiB | 3,471,216 | yes |

#### Report files (e2e), every run

| Report | File | Bytes | SHA-256 (first 16) | Arms | Runs |
|---|---|---:|---|---|---:|
| MLM legacy | `mlm.mlm_effects.txt` | 342,310 | `24499acaa6250fd9` | all | 6 |
| MLM legacy | `mlm.mlm_statistics.txt` | 790,374 | `10e5cabffd5a10d8` | all | 6 |
| MLM legacy | `mlm.residuals_y1.txt` | 20,179 | `23a2697b0d9b7fc6` | all | 6 |
| MLM legacy | `mlm.residuals_y2.txt` | 17,921 | `467cb60e9df0d856` | all | 6 |
| MLM legacy | `mlm.residuals_y3.txt` | 17,819 | `891aa4409ff31e5c` | all | 6 |
| MLM modern + BH | `mlm.association.tsv` | 2,958,804 | `8c8d54f9f6d7fade` | all | 6 |
| MLM modern + BH | `mlm.association_effects.tsv` | 512,412 | `077430f6fcf146d1` | all | 6 |


## large-compute-mlm

### Compute only (`tassel dev association-bench`: inputs read once, no reports), measured rounds only

Each process reads the inputs, then times a discarded warm-up and its runs. Ratios and p as end to end, over every timed run. `model` is the designs and null models, `test` the marker scans and the in-memory table.

| Report | Arm | Runs | Total | vs reference | vs previous | p vs previous | model | test | Read | Rows | Peak RSS |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| MLM legacy | base | 1 | 530.303 s (530.303 to 530.303) |  |  |  | 18.978 s | 511.325 s | 18.00 s | 3,000,003 | 27,663 MiB |
| MLM legacy | dev | 1 | 492.024 s (492.024 to 492.024) | 0.93 | 0.93 | 1 | 15.040 s | 476.984 s | 16.08 s | 3,000,003 | 27,984 MiB |


## large-e2e-base-dev

### End to end (CLI from files to finished reports), measured rounds only

Each cell is the median wall time, with the range; `!` marks a spread above 10% of the median. Ratios are of medians, against the first arm (reference) and the arm above (previous). p is an exact two-sided Mann-Whitney test against the arm above, and rounds won counts the rounds this arm beat it in. Same bytes means every run of the arm, warm-up included, wrote the reference arm's report hash.

| Report | Arm | Runs | Wall | vs reference | vs previous | p vs previous | Rounds won vs previous | Peak RSS | Bytes | Same bytes |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| FastAssociation | base | 5 | 54.85 s (54.41 to 55.65) |  |  |  | 16,619 MiB | 190,538,923 | yes |
| FastAssociation | dev | 5 | 23.33 s (21.30 to 23.59) | 0.43 | 0.43 | 0.0079 | 5 of 5 | 4,064 MiB | 190,538,923 | yes |
| GLM legacy | base | 5 | 226.34 s (216.22 to 227.54) |  |  |  | 21,686 MiB | 1,065,701,549 | yes |
| GLM legacy | dev | 5 | 42.64 s (41.32 to 43.08) | 0.19 | 0.19 | 0.0079 | 5 of 5 | 21,655 MiB | 1,065,701,549 | yes |
| GLM modern + BH | base | 5 | 437.92 s (428.46 to 449.74) |  |  |  | 21,961 MiB | 2,619,424,983 | yes |
| GLM modern + BH | dev | 5 | 84.18 s (80.51 to 86.19) | 0.19 | 0.19 | 0.0079 | 5 of 5 | 21,855 MiB | 2,619,424,983 | yes |

#### Report files (e2e), every run

| Report | File | Bytes | SHA-256 (first 16) | Arms | Runs |
|---|---|---:|---|---|---:|
| FastAssociation | `fast.txt` | 190,538,923 | `0c8d1e95fae33f3c` | all | 10 |
| GLM legacy | `genotypes.txt` | 371,231,951 | `3c58eaa39504766f` | all | 10 |
| GLM legacy | `stats.txt` | 694,469,598 | `d1ae4a3e2fa703db` | all | 10 |
| GLM modern + BH | `genotypes.tsv` | 553,158,583 | `0de6b2827d883147` | all | 10 |
| GLM modern + BH | `stats.tsv` | 2,066,266,400 | `139e4fbd2b5e973b` | all | 10 |


## large-compute-mlm-more

### Compute only (`tassel dev association-bench`: inputs read once, no reports), measured rounds only

Each process reads the inputs, then times a discarded warm-up and its runs. Ratios and p as end to end, over every timed run. `model` is the designs and null models, `test` the marker scans and the in-memory table.

| Report | Arm | Runs | Total | vs reference | vs previous | p vs previous | model | test | Read | Rows | Peak RSS |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| MLM legacy | base | 4 | 535.745 s (514.587 to 555.132) |  |  |  | 16.505 s | 519.851 s | 17.15 s | 3,000,003 | 30,038 MiB |
| MLM legacy | dev | 4 | 539.867 s (481.695 to 579.371) ! | 1.01 | 1.01 | 1 | 16.178 s | 523.690 s | 12.73 s | 3,000,003 | 30,273 MiB |


## large-writer-mlm

### Writer-only replay (`tassel dev association-report-bench`), measured rounds only

Each replay rewrites the run's reports from its captured chunks, after a discarded in-process warm-up. Ratios and p as end to end, over every replay.

| Report | Arm | Replays | Wall | vs reference | vs previous | p vs previous | format | Allocated | GCs |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| MLM legacy | base | 3 | 201.991 s (200.334 to 203.349) |  |  |  | 193.657 s | 158,466 MiB | 8 |
| MLM legacy | fmt | 3 | 24.742 s (23.903 to 25.808) | 0.12 | 0.12 | 0.1 | 16.489 s | 12,823 MiB | 0 |
| MLM legacy | dev | 3 | 15.069 s (14.930 to 15.149) | 0.07 | 0.61 | 0.1 | 11.646 s | 4,986 MiB | 0 |
| MLM modern + BH | base | 3 | 664.059 s (654.581 to 665.915) |  |  |  | 510.517 s | 474,563 MiB | 24 |
| MLM modern + BH | fmt | 3 | 110.532 s (106.994 to 114.227) | 0.17 | 0.17 | 0.1 | 48.017 s | 55,434 MiB | 2 |
| MLM modern + BH | dev | 3 | 74.531 s (73.073 to 74.567) | 0.11 | 0.67 | 0.1 | 33.466 s | 14,961 MiB | 0 |

Median replay stages, seconds:

| Report | Arm | Rows (all reports) | Bytes | format | write | spill | replay | close | adjust | Rows/s |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| MLM legacy | base | 11,993,070 | 1,166,813,374 | 193.657 | 6.087 | 0.000 | 0.000 | 0.001 | 0.000 | 59,374 |
| MLM legacy | fmt | 11,993,070 | 1,166,813,374 | 16.489 | 6.077 | 0.000 | 0.000 | 0.001 | 0.000 | 484,735 |
| MLM legacy | dev | 11,993,070 | 1,166,813,374 | 11.646 | 3.401 | 0.000 | 0.000 | 0.001 | 0.000 | 795,890 |
| MLM modern + BH | base | 17,980,773 | 3,650,288,586 | 510.517 | 0.003 | 10.384 | 132.919 | 0.747 | 1.290 | 27,077 |
| MLM modern + BH | fmt | 17,980,773 | 3,650,288,586 | 48.017 | 0.004 | 9.810 | 43.778 | 0.755 | 1.214 | 162,675 |
| MLM modern + BH | dev | 17,980,773 | 3,650,288,586 | 33.466 | 0.002 | 9.743 | 29.254 | 0.751 | 1.123 | 241,253 |

Median per replay: bytes allocated per row written and per byte written, temporary (spill) bytes, files opened, and the most open at once. NA where a build's replay does not report it:

| Report | Arm | Rows | Alloc per row | Alloc per byte | Spill bytes | Opens | Peak open |
|---|---|---:|---:|---:|---:|---:|---:|
| MLM legacy | base | 11,993,070 | NA | 142.4 | 0 | NA | NA |
| MLM legacy | fmt | 11,993,070 | NA | 11.5 | 0 | NA | NA |
| MLM legacy | dev | 11,993,070 | 436 | 4.5 | 0 | 5 | 3 |
| MLM modern + BH | base | 17,980,773 | NA | 136.3 | 3,297,707,222 | NA | NA |
| MLM modern + BH | fmt | 17,980,773 | NA | 15.9 | 3,297,707,222 | NA | NA |
| MLM modern + BH | dev | 17,980,773 | 872 | 4.3 | 3,297,707,222 | 1,474 | 3 |

#### Report files (writer), every run

| Report | File | Bytes | SHA-256 (first 16) | Arms | Runs |
|---|---|---:|---|---|---:|
| MLM legacy | `mlm.mlm_effects.txt` | 371,233,605 | `ceb783b6ff59c603` | all | 3 |
| MLM legacy | `mlm.mlm_statistics.txt` | 795,523,850 | `42c7f6ff495dfdaa` | all | 3 |
| MLM legacy | `mlm.residuals_y1.txt` | 20,179 | `23a2697b0d9b7fc6` | all | 3 |
| MLM legacy | `mlm.residuals_y2.txt` | 17,921 | `467cb60e9df0d856` | all | 3 |
| MLM legacy | `mlm.residuals_y3.txt` | 17,819 | `891aa4409ff31e5c` | all | 3 |
| MLM modern + BH | `mlm.association.tsv` | 3,097,128,499 | `a7f36099ad80416d` | all | 3 |
| MLM modern + BH | `mlm.association_effects.tsv` | 553,160,087 | `0eb9ae4e5d5ad1c3` | all | 3 |
