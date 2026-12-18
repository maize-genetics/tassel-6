
### Cumulative ablation, median seconds

| step | gmiss0 | medium | struct0.05-p16 |
|---|---|---|---|
| TASSEL 5 GLM (G2 sweep) | 7.04 | 34.9 | 6.74 |
| Reference: QR of [X0 | M] per trait and marker | 7.43 | 38.2 | 7.45 |
| + FWL: base QR once, marker block residualized | 2.64 | 22.8 | 4.45 |
| + base QR cached per missingness pattern | 2.65 |   23 | 2.59 |
| + dropped rows in closed form (indicator columns) | 2.64 | 13.8 | 2.68 |
| + traits batched by observation set | 1.17 | 7.18 |  1.4 |
| + 12 workers | 0.163 | 0.987 | 0.19 |

### Leave-one-out from the optimized kernel, median seconds

| what | gmiss0 | medium | struct0.05-p16 |
|---|---|---|---|
| marker encoding alone (scan + load, no fit) | 0.179 | 0.94 | 0.178 |
| t6-fast (all on, 1 worker) | 1.17 | 7.18 |  1.4 |
| without closed form (pattern base for every dropped-row marker) | 1.17 | 10.3 | 1.15 |
| without the pattern cache | 1.17 | 7.18 | 1.38 |

### Kernel time vs taxa at 100,000 markers, median seconds

| taxa | TASSEL 5 GLM | TASSEL 6 optimized, 1 worker | TASSEL 6 optimized, 12 workers | TASSEL 6 reference |
|---|---|---|---|---|
|  300 | 11.2 | 2.67 | 0.423 |   12 |
| 1,000 |   35 | 7.13 | 0.985 | 38.3 |
| 3,000 |  104 |   20 |  2.5 |  111 |
| 5,000 |  175 | 33.6 | 4.11 |  186 |

### Kernel time across dataset sizes (median)

| Dataset | TASSEL 5 GLM | TASSEL 6 optimized, 1 worker | TASSEL 6 optimized, 12 workers | TASSEL 6 reference |
|---|---|---|---|---|
| 300 x 10k | 1.1 s | 267 ms | 44 ms | 1.2 s |
| 1,000 x 100k | 35.0 s | 7.1 s | 985 ms | 38.3 s |
| 1,000 x 1M | 6 min | 1.2 min | 9.8 s | 6.4 min |
| 3,000 x 1M | 17.3 min | 3.4 min | 25.6 s | not run |
| 5,000 x 1M | 29.1 min | 5.6 min | 41.1 s | not run |

### Speedup over TASSEL 5 GLM

| Dataset | TASSEL 6 optimized, 1 worker | TASSEL 6 optimized, 12 workers | TASSEL 6 reference |
|---|---|---|---|
| 300 x 10k | 4.2x | 25.2x | 0.9x |
| 1,000 x 100k | 4.9x | 35.6x | 0.9x |
| 1,000 x 1M | 5.0x | 36.3x | 0.9x |
| 3,000 x 1M | 5.2x | 40.7x |  |
| 5,000 x 1M | 5.2x | 42.6x |  |

### 1,000 x 1M: production reader vs the spike's chunked reader (median seconds)

| variant | size | size-chunked |
|---|---|---|
| t6-fast | 70.9 | 71.4 |
| t6-fast@12 | 9.85 | 9.57 |

### Random genotype missingness: median seconds by variant (columns: fraction missing)

| variant | 0 | 0.01 | 0.02 | 0.05 | 0.1 | 0.2 |
|---|---|---|---|---|---|---|
| t5-glm | 7.04 | 7.08 | 7.22 |  7.1 |  6.9 | 6.38 |
| t6-fast | 1.18 | 1.45 | 1.44 | 1.42 | 1.38 | 1.33 |
| t6-fast-pattern | 1.17 |  2.1 | 2.05 | 2.03 | 1.94 | 1.78 |
| t6-fast@12 | 0.169 | 0.197 | 0.203 | 0.196 | 0.191 | 0.193 |
| t6-fwl | 2.64 | 4.69 | 4.63 | 4.52 | 4.35 | 4.05 |
| t6-fwl-cache | 2.65 | 4.71 | 4.65 | 4.54 | 4.37 | 4.06 |
| t6-fwl-closed | 2.64 | 2.79 | 2.76 | 2.74 |  2.7 | 2.68 |
| t6-ref | 7.43 | 7.84 | 7.76 | 7.55 | 7.21 | 6.54 |

### Paths taken by the optimized kernel (per observation set and marker)

| missing | full | indicators | pattern_hit | pattern_miss |
|---|---|---|---|---|
| 0 | 20000 | 0 | 0 | 0 |
| 0.01 | 1 | 19999 | 0 | 0 |
| 0.02 | 0 | 20000 | 0 | 0 |
| 0.05 | 0 | 20000 | 0 | 0 |
| 0.1 | 0 | 20000 | 0 | 0 |
| 0.2 | 0 | 19988 | 0 | 12 |

### Structured genotype missingness: median seconds (columns: fraction missing _ number of patterns)

| variant | 0.02_16 | 0.02_256 | 0.05_16 | 0.05_256 | 0.2_16 | 0.2_256 |
|---|---|---|---|---|---|---|
| t5-glm | 6.97 | 6.99 | 6.74 |  6.9 | 6.25 | 6.33 |
| t6-fast | 1.43 |  1.4 | 1.39 |  1.4 | 1.27 | 1.32 |
| t6-fast-nocache | 1.42 | 1.41 | 1.39 |  1.4 | 1.27 | 1.32 |
| t6-fast-pattern | 1.18 | 1.18 | 1.15 | 1.18 | 1.02 | 1.08 |
| t6-fast-pattern@12 | 0.178 | 0.26 | 0.16 | 0.261 | 0.16 | 0.215 |
| t6-fast@12 | 0.191 | 0.189 | 0.192 | 0.193 | 0.173 | 0.175 |
| t6-fwl | 4.57 | 4.51 | 4.43 | 4.47 | 3.87 | 4.04 |
| t6-fwl-cache | 2.64 | 2.67 | 2.58 | 2.65 | 2.28 | 2.47 |
| t6-fwl-closed | 2.74 | 2.73 | 2.69 | 2.71 |  2.5 | 2.66 |
| t6-ref | 7.61 | 7.52 | 7.32 | 7.49 | 6.36 | 6.52 |

### Structured missingness: paths taken

| variant | missing | patterns | full | indicators | pattern_hit | pattern_miss |
|---|---|---|---|---|---|---|
| t6-fast | 0.02 |  16 | 0 | 20000 |     0 |     0 |
| t6-fast | 0.02 | 256 | 0 | 20000 |     0 |     0 |
| t6-fast | 0.05 |  16 | 0 | 20000 |     0 |     0 |
| t6-fast | 0.05 | 256 | 0 | 20000 |     0 |     0 |
| t6-fast | 0.20 |  16 | 0 | 20000 |     0 |     0 |
| t6-fast | 0.20 | 256 | 0 | 20000 |     0 |     0 |
| t6-fast-pattern | 0.02 |  16 | 0 |     0 | 19984 |    16 |
| t6-fast-pattern | 0.02 | 256 | 0 |     0 | 19744 |   256 |
| t6-fast-pattern | 0.05 |  16 | 0 |     0 | 19984 |    16 |
| t6-fast-pattern | 0.05 | 256 | 0 |     0 | 19744 |   256 |
| t6-fast-pattern | 0.20 |  16 | 0 |     0 | 19984 |    16 |
| t6-fast-pattern | 0.20 | 256 | 0 |     0 | 19744 |   256 |
| t6-fast-pattern@12 | 0.02 |  16 | 0 |     0 | 19808 |   192 |
| t6-fast-pattern@12 | 0.02 | 256 | 0 |     0 |  3687 | 16313 |
| t6-fast-pattern@12 | 0.05 |  16 | 0 |     0 | 19808 |   192 |
| t6-fast-pattern@12 | 0.05 | 256 | 0 |     0 |  3835 | 16165 |
| t6-fast-pattern@12 | 0.20 |  16 | 0 |     0 | 19808 |   192 |
| t6-fast-pattern@12 | 0.20 | 256 | 0 |     0 |  4497 | 15503 |

### Milliseconds per trait (shared observation set; columns: traits)

| variant | 1 | 3 | 10 | 25 | 50 |
|---|---|---|---|---|---|
| t5-glm | 2,334 | 2,328 | 2,339 | 2,409 | 2,340 |
| t6-fast |  913 |  474 |  322 |  282 |  270 |
| t6-fast@12 |  145 | 66.4 | 41.7 | 34.7 | 34.9 |
| t6-fwl-closed |  915 |  914 |  917 |  917 |  916 |
| t6-ref | 2,541 | 2,526 | 2,574 | 2,575 | 2,551 |

### Shared vs distinct observation sets (5% phenotype missing): median seconds (columns: traits)

| dataset | variant | 3 | 10 | 25 |
|---|---|---|---|---|
| pmiss0.05-distinct-t25 | t6-fast | 2.45 | 7.94 | 19.8 |
| pmiss0.05-distinct-t25 | t6-fast@12 | 0.298 | 0.925 | 2.32 |
| pmiss0.05-distinct-t25 | t6-fwl-closed | 2.63 | 8.76 |   22 |
| pmiss0.05-shared-t25 | t6-fast | 1.38 | 3.11 | 6.76 |
| pmiss0.05-shared-t25 | t6-fast@12 | 0.189 | 0.395 | 0.839 |
| pmiss0.05-shared-t25 | t6-fwl-closed | 2.65 | 8.81 |   22 |

### covariates: median seconds

| variant | 0 | 3 | 10 | 25 |
|---|---|---|---|---|
| t5-glm | 4.11 | 7.18 | 17.8 | 56.8 |
| t6-fast |  1.2 | 1.43 | 1.96 | 3.27 |
| t6-fast@12 | 0.177 | 0.197 | 0.25 | 0.409 |
| t6-ref | 3.57 | 7.73 | 22.6 | 77.1 |

### phenomissing: median seconds

| variant | pmiss0.05-distinct | pmiss0.05-shared | pmiss0.1-distinct | pmiss0.1-shared |
|---|---|---|---|---|
| t5-glm | 6.84 | 6.74 | 6.37 | 6.57 |
| t6-fast | 2.47 | 1.36 | 2.31 |  1.3 |
| t6-fast@12 | 0.307 | 0.181 | 0.295 | 0.184 |
| t6-fwl-closed | 2.67 |  2.6 | 2.49 |  2.5 |
| t6-ref | 7.37 | 7.26 | 6.91 | 6.95 |

### collinearity: median seconds

| variant | collin0.9 | collin0.99 | collin0.9999 |
|---|---|---|---|
| t5-glm | 17.1 | 17.1 | 17.1 |
| t6-fast | 1.95 | 1.96 | 1.96 |
| t6-fast@12 | 0.27 | 0.26 | 0.258 |
| t6-ref | 21.6 | 22.1 | 22.1 |

### Worker scaling (median)

| panel | workers | seconds | speedup | efficiency | cpu_util |
|---|---|---|---|---|---|
| TASSEL 5 Fast Association (testers), 1,000 x 100k complete |  1 | 1.56 | 1.00 | 1.00 | 1.6 |
| TASSEL 5 Fast Association (testers), 1,000 x 100k complete |  2 | 0.838 | 1.86 | 0.93 | 2.7 |
| TASSEL 5 Fast Association (testers), 1,000 x 100k complete |  4 | 0.388 | 4.02 | 1.01 | 4.8 |
| TASSEL 5 Fast Association (testers), 1,000 x 100k complete |  8 | 0.315 | 4.96 | 0.62 | 6.6 |
| TASSEL 5 Fast Association (testers), 1,000 x 100k complete | 11 | 0.315 | 4.95 | 0.45 | 6.6 |
| TASSEL 6 optimized, additive, 1,000 x 100k complete |  1 | 5.07 | 1.00 | 1.00 | 1.0 |
| TASSEL 6 optimized, additive, 1,000 x 100k complete |  2 | 2.61 | 1.95 | 0.97 | 1.9 |
| TASSEL 6 optimized, additive, 1,000 x 100k complete |  4 | 1.38 | 3.67 | 0.92 | 3.7 |
| TASSEL 6 optimized, additive, 1,000 x 100k complete |  8 | 0.752 | 6.75 | 0.84 | 6.9 |
| TASSEL 6 optimized, additive, 1,000 x 100k complete | 12 | 0.767 | 6.62 | 0.55 | 7.6 |
| TASSEL 6 optimized, genotype classes, 1,000 x 100k |  1 | 7.14 | 1.00 | 1.00 | 1.0 |
| TASSEL 6 optimized, genotype classes, 1,000 x 100k |  2 | 3.68 | 1.94 | 0.97 | 2.0 |
| TASSEL 6 optimized, genotype classes, 1,000 x 100k |  4 | 1.94 | 3.67 | 0.92 | 3.8 |
| TASSEL 6 optimized, genotype classes, 1,000 x 100k |  8 | 1.06 | 6.74 | 0.84 | 7.0 |
| TASSEL 6 optimized, genotype classes, 1,000 x 100k | 12 | 0.953 | 7.49 | 0.62 | 8.8 |
| TASSEL 6 optimized, genotype classes, 1,000 x 1M |  1 | 71.4 | 1.00 | 1.00 | 1.0 |
| TASSEL 6 optimized, genotype classes, 1,000 x 1M |  2 | 36.4 | 1.96 | 0.98 | 1.9 |
| TASSEL 6 optimized, genotype classes, 1,000 x 1M |  4 | 19.4 | 3.69 | 0.92 | 3.8 |
| TASSEL 6 optimized, genotype classes, 1,000 x 1M |  8 | 10.4 | 6.84 | 0.86 | 7.0 |
| TASSEL 6 optimized, genotype classes, 1,000 x 1M | 12 | 9.87 | 7.23 | 0.60 | 8.3 |

### Fast Association vs TASSEL 6 (median)

| suite | dataset | variant | encoding | seconds | fits_per_s | ok |
|---|---|---|---|---|---|---|
| fastassoc | complete-large | t5-fast@1 | majorDosageImputed | 16.8 | 178,693 | 2999607 |
| fastassoc | complete-large | t5-fast@11 | majorDosageImputed | 3.21 | 933,344 | 2999607 |
| fastassoc | complete-large | t6-fast | additive | 49.3 | 60,801 | 2999607 |
| fastassoc | complete-large | t6-fast@12 | additive | 7.15 | 419,813 | 2999607 |
| fastassoc | complete-medium | t5-fast@1 | majorDosageImputed | 1.59 | 188,247 |  299952 |
| fastassoc | complete-medium | t5-fast@11 | majorDosageImputed | 0.308 | 973,800 |  299952 |
| fastassoc | complete-medium | t5-glm | genotype | 36.2 | 8,276 |  299952 |
| fastassoc | complete-medium | t6-fast | additive | 4.94 | 60,740 |  299952 |
| fastassoc | complete-medium | t6-fast@12 | additive | 0.731 | 410,290 |  299952 |
| fastassoc | complete-medium | t6-ref | additive | 22.7 | 13,198 |  299952 |
| fastassoc | gmiss0 | t5-fast@1 | majorDosageImputed | 0.311 | 192,722 |   59994 |
| fastassoc | gmiss0 | t5-fast@11 | majorDosageImputed | 0.0645 | 930,292 |   59994 |
| fastassoc | gmiss0 | t5-glm | genotype | 7.09 | 8,459 |   59994 |
| fastassoc | gmiss0 | t6-fast | additive | 0.986 | 60,825 |   59994 |
| fastassoc | gmiss0 | t6-fast@12 | additive | 0.151 | 398,045 |   59994 |
| fastassoc | gmiss0 | t6-ref | additive | 4.52 | 13,272 |   59994 |
| fastassoc-missing | medium | t5-fast@1 | majorDosageImputed | 1.61 | 186,573 |  299952 |
| fastassoc-missing | medium | t5-fast@11 | majorDosageImputed | 0.305 | 985,187 |  299952 |
| fastassoc-missing | medium | t6-fast | additive | 7.19 | 41,704 |  299952 |
| fastassoc-missing | medium | t6-fast@12 | additive | 0.991 | 302,632 |  299952 |

### Kernel time with and without the result table (median)

| dataset | kernel | workers | output | seconds | alloc_gb |
|---|---|---|---|---|---|
| base | TASSEL 5 GLM |  1 | table | 7.21 | 7.0 |
| base | optimized |  1 | counting sink | 1.44 | 3.3 |
| base | optimized |  1 | table | 1.49 | 3.4 |
| base | optimized | 12 | counting sink | 0.197 | 3.3 |
| base | optimized | 12 | table | 0.249 | 3.4 |
| base | reference |  1 | counting sink | 7.76 | 22.3 |
| base | reference |  1 | table | 7.61 | 22.4 |
| medium | optimized |  1 | counting sink | 7.16 | 16.6 |
| medium | optimized |  1 | table | 7.48 | 17.1 |
| medium | optimized | 12 | counting sink | 0.993 | 16.7 |
| medium | optimized | 12 | table | 1.29 | 17.1 |

### Peak RSS (GiB), median over runs

| ds | TASSEL 5 command line | TASSEL 5 GLM | TASSEL 6 optimized, 1 worker | TASSEL 6 optimized, 12 workers |
|---|---|---|---|---|
| 300 x 10k | 0.96 | 1.05 | 0.61 | 0.62 |
| 1,000 x 100k | 5.36 | 5.47 | 5.42 | 5.42 |
| 1,000 x 1M | 14.34 | 13.72 | 13.54 | 13.53 |
| 3,000 x 1M | not run | 31.28 | not run | not run |
| 5,000 x 1M | not run | 38.44 | not run | not run |

### Process wall time, files to reports (median)

| ds | TASSEL 5 command line | TASSEL 5 GLM | TASSEL 6 optimized, 1 worker | TASSEL 6 optimized, 12 workers |
|---|---|---|---|---|
| 300 x 10k | 6.9 s | 6.9 s | 1.0 s | 960 ms |
| 1,000 x 100k | 43.3 s | 42.6 s | 10.2 s | 4.4 s |
| 1,000 x 1M | 6.2 min | 6.3 min | 1.5 min | 31.3 s |
| 3,000 x 1M | not run | 17.8 min | not run | not run |
| 5,000 x 1M | not run | 29.7 min | not run | not run |

### Smallest heap that completes files to reports (-Xms = -Xmx; fails at the first, completes at the second)

| ds | TASSEL 5 GLM | TASSEL 6, 1 worker | TASSEL 6, 12 workers |
|---|---|---|---|
| 300 x 10k | 40 to 42 MB | 40 to 42 MB | 40 to 42 MB |
| 1,000 x 100k | 394 to 424 MB | 338 to 364 MB | 364 to 394 MB |

### End-to-end stages, median seconds

| dataset | label | read_genotype | read_phenotype | align | analysis | write | total | runs |
|---|---|---|---|---|---|---|---|---|
| diversity | TASSEL 5 GLM | 9.45 | 0.0367 | 0.0267 | 1,040 | 11.5 | 1,062 | 1 |
| large | TASSEL 5 GLM | 2.72 | 0.0195 | 0.00939 |  357 | 11.5 |  372 | 1 |
| large | TASSEL 6, 1 worker | 2.76 | 0.0304 | 0.0129 | 73.8 | 15.9 | 92.7 | 1 |
| large | TASSEL 6, 12 workers | 2.74 | 0.03 | 0.0132 | 12.3 | 15.9 | 31.2 | 1 |
| medium | TASSEL 5 GLM | 0.442 | 0.0188 | 0.00888 | 35.5 | 1.29 | 37.3 | 3 |
| medium | TASSEL 6, 1 worker | 0.39 | 0.031 | 0.0124 | 7.67 | 1.97 | 10.1 | 3 |
| medium | TASSEL 6, 12 workers | 0.384 | 0.0308 | 0.0123 | 1.85 | 1.97 | 4.26 | 3 |
| small | TASSEL 5 GLM | 0.104 | 0.0143 | 0.0052 | 1.26 | 0.215 | 1.63 | 5 |
| small | TASSEL 6, 1 worker | 0.0955 | 0.0235 | 0.0113 | 0.523 | 0.275 | 0.972 | 5 |
| small | TASSEL 6, 12 workers | 0.109 | 0.0235 | 0.0117 | 0.463 | 0.268 | 0.899 | 5 |
| stress | TASSEL 5 GLM | 15.4 | 0.0435 | 0.0532 | 1,749 | 11.6 | 1,776 | 1 |

### Householder QR column-norm ablation (median)

| benchmark | shape | norms computed (a812743) | norms skipped (d110258) | change |
|---|---|---|---|---|
| glm-reference | base | 10.4 s | 9.06 s | -12.6% |
| glm-reference | small | 1.63 s | 1.43 s | -11.9% |
| qr | 1000x15 |  187 us |  156 us | -16.9% |
| qr | 1000x30 |  652 us |  585 us | -10.3% |
| qr | 1000x6 | 41.4 us | 29.3 us | -29.1% |
| qr | 300x6 | 12.5 us | 8.72 us | -30.4% |
| qr | 5000x6 |  203 us |  144 us | -29.0% |

### Accuracy against the 100-digit refit

| panel | impl | tested | df_mismatch | max_err_F | median_err_F | max_err_error_ss | max_err_log10p | p_underflow |
|---|---|---|---|---|---|---|---|---|
| Exactly aliased covariates | r-lm |  5967 | 0 | 5.0e-13 | 4.5e-15 | 4.0e-15 | 5.0e-13 |  0 |
| Exactly aliased covariates | t5-glm |  5967 | 0 | 2.2e-10 | 3.7e-12 | 5.4e-12 | 2.0e-10 |  0 |
| Exactly aliased covariates | t6-fast |  5967 | 0 | 1.3e-13 | 1.2e-15 | 2.0e-15 | 1.4e-13 |  0 |
| Exactly aliased covariates | t6-fast-pattern |  5967 | 0 | 1.0e-11 | 1.1e-14 | 9.3e-15 | 5.1e-12 |  0 |
| Exactly aliased covariates | t6-fast@max |  5967 | 0 | 1.3e-13 | 1.2e-15 | 2.0e-15 | 1.4e-13 |  0 |
| Exactly aliased covariates | t6-ref |  5967 | 0 | 1.0e-11 | 1.1e-14 | 9.3e-15 | 5.1e-12 |  0 |
| Baseline | r-lm |  5967 | 0 | 5.0e-13 | 4.5e-15 | 4.0e-15 | 5.0e-13 |  0 |
| Baseline | t5-glm |  5967 | 0 | 2.2e-10 | 3.7e-12 | 5.4e-12 | 2.0e-10 |  0 |
| Baseline | t6-fast |  5967 | 0 | 1.3e-13 | 1.2e-15 | 2.0e-15 | 1.4e-13 |  0 |
| Baseline | t6-fast-pattern |  5967 | 0 | 1.0e-11 | 1.1e-14 | 9.3e-15 | 5.1e-12 |  0 |
| Baseline | t6-fast@max |  5967 | 0 | 1.3e-13 | 1.2e-15 | 2.0e-15 | 1.4e-13 |  0 |
| Baseline | t6-ref |  5967 | 0 | 1.0e-11 | 1.1e-14 | 9.3e-15 | 5.1e-12 |  0 |
| Collinear (rho 0.999999) | r-lm |  5967 | 0 | 2.2e-11 | 4.4e-14 | 2.2e-14 | 2.2e-11 |  0 |
| Collinear (rho 0.999999) | t5-glm |  5967 | 0 | 8.7e-07 | 4.7e-10 | 1.1e-10 | 4.3e-07 |  0 |
| Collinear (rho 0.999999) | t6-fast |  5967 | 0 | 2.4e-11 | 4.7e-14 | 9.8e-15 | 1.2e-11 |  0 |
| Collinear (rho 0.999999) | t6-fast-pattern |  5967 | 0 | 1.1e-10 | 7.2e-14 | 3.5e-14 | 5.6e-11 |  0 |
| Collinear (rho 0.999999) | t6-fast@max |  5967 | 0 | 2.4e-11 | 4.7e-14 | 9.8e-15 | 1.2e-11 |  0 |
| Collinear (rho 0.999999) | t6-ref |  5967 | 0 | 1.1e-10 | 7.2e-14 | 3.5e-14 | 5.6e-11 |  0 |
| No missing calls | r-lm |  5967 | 0 | 6.1e-13 | 3.1e-15 | 1.8e-15 | 6.1e-13 |  0 |
| No missing calls | t5-fast |  5967 | 0 | 9.0e-12 | 1.3e-15 |    -Inf | 3.7e-06 |  0 |
| No missing calls | t5-glm |  5967 | 0 | 1.1e-10 | 3.8e-12 | 4.4e-12 | 1.6e-10 |  0 |
| No missing calls | t6-fast |  5967 | 0 | 3.3e-12 | 8.4e-15 | 3.4e-15 | 3.0e-12 |  0 |
| No missing calls | t6-fast-additive |  5967 | 0 | 2.5e-10 | 1.2e-14 | 2.5e-15 | 1.3e-10 |  0 |
| No missing calls | t6-fast-pattern |  5967 | 0 | 3.3e-12 | 8.4e-15 | 3.4e-15 | 3.0e-12 |  0 |
| No missing calls | t6-fast@max |  5967 | 0 | 3.3e-12 | 8.4e-15 | 3.4e-15 | 3.0e-12 |  0 |
| No missing calls | t6-ref |  5967 | 0 | 3.3e-12 | 8.4e-15 | 3.4e-15 | 3.0e-12 |  0 |
| No missing calls | t6-ref-additive |  5967 | 0 | 2.5e-10 | 1.2e-14 | 2.5e-15 | 1.3e-10 |  0 |
| Ill-conditioned (rho 1 - 1e-10) | r-lm |  5967 | 0 | 2.3e-09 | 4.5e-12 | 1.9e-12 | 2.3e-09 |  0 |
| Ill-conditioned (rho 1 - 1e-10) | t5-glm |  5967 | 0 | 6.0e-03 | 3.2e-06 | 9.5e-07 | 3.0e-03 |  0 |
| Ill-conditioned (rho 1 - 1e-10) | t6-fast |  5967 | 0 | 1.2e-08 | 6.8e-12 | 3.2e-12 | 6.1e-09 |  0 |
| Ill-conditioned (rho 1 - 1e-10) | t6-fast-pattern |  5967 | 0 | 1.2e-08 | 6.8e-12 | 3.2e-12 | 6.1e-09 |  0 |
| Ill-conditioned (rho 1 - 1e-10) | t6-fast@max |  5967 | 0 | 1.2e-08 | 6.8e-12 | 3.2e-12 | 6.1e-09 |  0 |
| Ill-conditioned (rho 1 - 1e-10) | t6-ref |  5967 | 0 | 1.2e-08 | 6.8e-12 | 3.2e-12 | 6.1e-09 |  0 |
| Mean 1e5, small noise | r-lm |  5967 | 0 | 2.0e-08 | 1.0e-10 | 1.3e-10 | 2.0e-08 |  0 |
| Mean 1e5, small noise | t5-glm |  5967 | 0 | 8.4e-03 | 6.1e-03 | 8.4e-03 | 8.3e-03 |  0 |
| Mean 1e5, small noise | t6-fast |  5967 | 0 | 3.6e-08 | 1.2e-15 | 8.1e-10 | 3.6e-08 |  0 |
| Mean 1e5, small noise | t6-fast-pattern |  5967 | 0 | 7.1e-08 | 4.9e-10 | 8.1e-10 | 7.1e-08 |  0 |
| Mean 1e5, small noise | t6-fast@max |  5967 | 0 | 3.6e-08 | 1.2e-15 | 8.1e-10 | 3.6e-08 |  0 |
| Mean 1e5, small noise | t6-ref |  5967 | 0 | 7.1e-08 | 4.9e-10 | 8.1e-10 | 7.1e-08 |  0 |
| Structured missing | r-lm |  5961 | 0 | 1.8e-12 | 4.3e-15 | 2.4e-15 | 9.0e-13 |  0 |
| Structured missing | t5-glm |  5961 | 0 | 2.3e-10 | 3.2e-12 | 4.1e-12 | 3.6e-10 |  0 |
| Structured missing | t6-fast |  5961 | 0 | 1.7e-13 | 1.1e-15 | 1.7e-15 | 8.9e-14 |  0 |
| Structured missing | t6-fast-pattern |  5961 | 0 | 3.9e-12 | 1.2e-14 | 5.0e-15 | 2.0e-12 |  0 |
| Structured missing | t6-fast@max |  5961 | 0 | 1.7e-13 | 1.1e-15 | 1.7e-15 | 8.9e-14 |  0 |
| Structured missing | t6-ref |  5961 | 0 | 3.9e-12 | 1.2e-14 | 5.0e-15 | 2.0e-12 |  0 |
| p below 1e-300 | r-lm | 19890 | 0 | 3.6e-12 | 1.6e-14 | 1.6e-12 | 3.6e-12 |  0 |
| p below 1e-300 | t5-glm | 19890 | 0 | 8.6e-06 | 9.9e-11 | 8.6e-06 | 5.4e-10 | 10 |
| p below 1e-300 | t6-fast | 19890 | 0 | 7.1e-13 | 1.5e-15 | 6.2e-14 | 7.0e-13 |  0 |
| p below 1e-300 | t6-fast-pattern | 19890 | 0 | 2.3e-11 | 4.8e-14 | 5.2e-12 | 2.3e-11 |  0 |
| p below 1e-300 | t6-fast@max | 19890 | 0 | 7.1e-13 | 1.5e-15 | 6.2e-14 | 7.0e-13 |  0 |
| p below 1e-300 | t6-ref | 19890 | 0 | 2.3e-11 | 4.8e-14 | 5.2e-12 | 2.3e-11 |  0 |
| TASSEL tutorial (281 x 3,093) | r-lm |  8839 | 0 | 3.5e-12 | 2.8e-15 | 2.6e-15 | 1.8e-12 |  0 |
| TASSEL tutorial (281 x 3,093) | t5-glm |  8839 | 0 | 9.8e-08 | 8.9e-14 | 3.2e-13 | 4.5e-08 |  0 |
| TASSEL tutorial (281 x 3,093) | t6-fast |  8839 | 0 | 2.4e-12 | 1.4e-15 | 2.0e-15 | 1.2e-12 |  0 |
| TASSEL tutorial (281 x 3,093) | t6-fast-pattern |  8839 | 0 | 1.8e-11 | 6.1e-15 | 4.1e-15 | 9.2e-12 |  0 |
| TASSEL tutorial (281 x 3,093) | t6-fast@max |  8839 | 0 | 2.4e-12 | 1.4e-15 | 2.0e-15 | 1.2e-12 |  0 |
| TASSEL tutorial (281 x 3,093) | t6-ref |  8839 | 0 | 1.8e-11 | 6.1e-15 | 4.1e-15 | 9.2e-12 |  0 |
