## End to end (CLI from files to finished reports), measured rounds only

| Report | Runs each | Baseline | Candidate | Candidate / baseline | Mann-Whitney p | Peak RSS base / cand | Bytes | Same bytes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| FastAssociation | 5 | 0.99 s (0.93-1.02) | 0.93 s (0.86-1.04) ! | 0.94 | 0.45 | 1,283 / 1,276 MiB | 18,453,825 | yes |
| GLM legacy | 5 | 2.70 s (2.58-2.89) ! | 2.66 s (2.46-3.06) ! | 0.99 | 0.55 | 10,309 / 10,294 MiB | 104,083,701 | yes |
| GLM modern + BH | 5 | 3.68 s (3.64-3.91) | 3.41 s (3.34-3.55) | 0.93 | 0.0079 | 10,486 / 10,324 MiB | 256,415,655 | yes |
| MLM legacy | 3 | 29.02 s (28.99-29.34) | 29.34 s (29.21-30.27) | 1.01 | 0.3 | 12,884 / 12,950 MiB | 114,169,401 | yes |
| MLM modern + BH | 3 | 31.30 s (31.20-31.43) | 30.91 s (30.52-31.03) | 0.99 | 0.1 | 12,877 / 12,900 MiB | 358,028,893 | yes |

## Writer-only replay (`tassel dev association-report-bench --runs 3`), measured rounds only

| Report | Replays each | Baseline wall | Candidate wall | Ratio | Mann-Whitney p | format base | format cand | Alloc base | Alloc cand | GCs base / cand |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| FastAssociation | 9 | 0.059 s (0.052-0.065) ! | 0.048 s (0.045-0.055) ! | 0.82 | 0.00016 | 0.042 s | 0.034 s | 200 MiB | 60 MiB | 0 / 0 |
| GLM legacy | 9 | 0.410 s (0.400-0.437) | 0.350 s (0.340-0.370) | 0.85 | 4.1e-05 | 0.275 s | 0.238 s | 1,079 MiB | 454 MiB | 0 / 0 |
| GLM modern + BH | 9 | 1.404 s (1.388-1.457) | 1.037 s (1.016-1.048) | 0.74 | 4.1e-05 | 0.644 s | 0.438 s | 3,815 MiB | 903 MiB | 0 / 0 |
| MLM legacy | 9 | 0.373 s (0.358-0.439) ! | 0.305 s (0.294-0.322) | 0.82 | 4.1e-05 | 0.266 s | 0.222 s | 1,176 MiB | 461 MiB | 0 / 0 |
| MLM modern + BH | 9 | 1.717 s (1.694-1.897) ! | 1.300 s (1.262-1.367) | 0.76 | 4.1e-05 | 0.783 s | 0.562 s | 5,138 MiB | 1,383 MiB | 0 / 0 |

Median replay stages, seconds (base -> cand):

| Report | rows (all reports) | bytes | format | write | spill | replay | close | adjust | rows/s base -> cand |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| FastAssociation | 299,952 | 18,453,825 | 0.042 -> 0.034 | 0.013 -> 0.014 | 0.000 -> 0.000 | 0.000 -> 0.000 | 0.000 -> 0.000 | 0.000 -> 0.000 | 5,077,600 -> 6,218,620 |
| GLM legacy | 1,199,253 | 104,083,701 | 0.275 -> 0.238 | 0.025 -> 0.023 | 0.048 -> 0.051 | 0.035 -> 0.034 | 0.001 -> 0.001 | 0.000 -> 0.000 | 2,925,424 -> 3,424,088 |
| GLM modern + BH | 1,799,157 | 256,415,655 | 0.644 -> 0.438 | 0.035 -> 0.034 | 0.107 -> 0.112 | 0.560 -> 0.435 | 0.001 -> 0.001 | 0.014 -> 0.014 | 1,281,516 -> 1,734,272 |
| MLM legacy | 1,199,256 | 114,169,401 | 0.266 -> 0.222 | 0.084 -> 0.081 | 0.000 -> 0.000 | 0.000 -> 0.000 | 0.001 -> 0.001 | 0.000 -> 0.000 | 3,218,358 -> 3,931,638 |
| MLM modern + BH | 1,797,951 | 358,028,893 | 0.783 -> 0.562 | 0.000 -> 0.000 | 0.206 -> 0.223 | 0.651 -> 0.494 | 0.003 -> 0.003 | 0.014 -> 0.013 | 1,046,956 -> 1,382,787 |

Median per replay (base -> cand): bytes allocated per row written and per byte written, temporary (spill) bytes, files opened, and the most open at once:

| Report | Rows | Alloc per row | Alloc per byte | Spill bytes | Opens | Peak open |
|---|---:|---:|---:|---:|---:|---:|
| FastAssociation | 299,952 | 699 -> 208 | 11.4 -> 3.4 | 0 -> 0 | 1 -> 1 | 1 -> 1 |
| GLM legacy | 1,199,253 | 943 -> 397 | 10.9 -> 4.6 | 69,379,696 -> 69,379,696 | 106 -> 106 | 3 -> 3 |
| GLM modern + BH | 1,799,157 | 2,224 -> 526 | 15.6 -> 3.7 | 168,514,922 -> 168,514,922 | 28 -> 28 | 3 -> 3 |
| MLM legacy | 1,199,256 | 1,028 -> 403 | 10.8 -> 4.2 | 0 -> 0 | 5 -> 5 | 3 -> 3 |
| MLM modern + BH | 1,797,951 | 2,996 -> 807 | 15.0 -> 4.1 | 322,942,052 -> 322,942,052 | 154 -> 154 | 3 -> 3 |

