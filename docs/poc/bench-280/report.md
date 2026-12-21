# Overlapped report writing (#280): generated summaries

Made by `scripts/bench/association-ab-report.py` from the A/B runs on `medium` at `maxP` 1. The baseline
arm is `tassel --report-writer sync` and the candidate `tassel --report-writer overlapped`, of one install. See
[`environment.tsv`](environment.tsv) and the #280 section of [`../benchmarks.md`](../benchmarks.md).

## 10 workers (`-XX:ActiveProcessorCount=10`), end to end

Raw rows: [`e2e.workers-10.tsv`](e2e.workers-10.tsv).

### End to end (CLI from files to finished reports), measured rounds only

| Report | Runs each | Baseline | Candidate | Candidate / baseline | Mann-Whitney p | Peak RSS base / cand | Bytes | Same bytes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| FastAssociation | 5 | 1.30 s (1.26-1.31) | 1.18 s (1.16-1.24) | 0.91 | 0.0079 | 1,275 / 1,286 MiB | 18,453,825 | yes |
| GLM legacy | 5 | 2.98 s (2.90-3.15) | 2.47 s (2.44-2.52) | 0.83 | 0.0079 | 10,318 / 10,224 MiB | 104,083,701 | yes |
| GLM modern + BH | 5 | 4.30 s (4.24-4.34) | 3.37 s (3.27-3.47) | 0.78 | 0.0079 | 10,330 / 9,263 MiB | 256,415,655 | yes |
| MLM legacy | 3 | 21.95 s (21.72-21.98) | 21.55 s (21.32-21.79) | 0.98 | 0.2 | 13,003 / 13,004 MiB | 114,169,401 | yes |
| MLM modern + BH | 3 | 23.50 s (23.28-23.60) | 22.40 s (22.29-22.46) | 0.95 | 0.1 | 12,920 / 12,923 MiB | 358,028,893 | yes |


## 10 workers, with `--stage-profile`

Raw rows: [`stages.workers-10.tsv`](stages.workers-10.tsv).

### End to end (CLI from files to finished reports), measured rounds only

| Report | Runs each | Baseline | Candidate | Candidate / baseline | Mann-Whitney p | Peak RSS base / cand | Bytes | Same bytes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| FastAssociation | 3 | 1.21 s (1.19-1.22) | 1.14 s (1.13-1.18) | 0.94 | 0.1 | 1,269 / 1,278 MiB | 18,453,825 | yes |
| GLM legacy | 3 | 2.92 s (2.91-2.95) | 2.43 s (2.40-2.45) | 0.83 | 0.1 | 10,303 / 10,171 MiB | 104,083,701 | yes |
| GLM modern + BH | 3 | 4.15 s (4.14-4.19) | 3.31 s (3.31-3.41) | 0.80 | 0.1 | 10,315 / 9,983 MiB | 256,415,655 | yes |
| MLM legacy | 3 | 22.18 s (22.18-22.43) | 21.64 s (21.38-22.09) | 0.98 | 0.1 | 13,013 / 12,976 MiB | 114,169,401 | yes |
| MLM modern + BH | 3 | 23.51 s (23.49-23.81) | 22.58 s (22.37-22.71) | 0.96 | 0.1 | 12,908 / 12,905 MiB | 358,028,893 | yes |

### Stages end to end (`--stage-profile`), measured rounds only

Median seconds. The run's stages are exclusive and add up to its total; `wait` is the run waiting for a report writer beside it, whose own stages (`writer_*`) overlap the run's.

| Report | Build | Runs | total | read | analysis | collect | wait | adjust | table | format | write | spill | replay | close | writer_adjust | writer_format | writer_write | writer_spill | writer_replay | writer_close |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| FastAssociation | base | 3 | 1.061 | 0.418 | 0.510 | 0.008 | 0.000 | 0.000 | 0.000 | 0.060 | 0.047 | 0.000 | 0.000 | 0.001 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| FastAssociation | cand | 3 | 0.984 | 0.423 | 0.536 | 0.009 | 0.002 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.072 | 0.051 | 0.000 | 0.000 | 0.001 |
| GLM legacy | base | 3 | 2.682 | 0.427 | 1.507 | 0.033 | 0.000 | 0.045 | 0.001 | 0.455 | 0.064 | 0.085 | 0.041 | 0.005 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| GLM legacy | cand | 3 | 2.203 | 0.431 | 1.623 | 0.029 | 0.066 | 0.046 | 0.001 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.709 | 0.089 | 0.181 | 0.041 | 0.005 |
| GLM modern + BH | base | 3 | 3.915 | 0.426 | 1.494 | 0.033 | 0.000 | 0.241 | 0.001 | 0.804 | 0.058 | 0.198 | 0.636 | 0.009 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| GLM modern + BH | cand | 3 | 3.091 | 0.433 | 1.585 | 0.031 | 0.849 | 0.182 | 0.001 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.077 | 1.061 | 0.065 | 0.363 | 0.666 | 0.010 |
| MLM legacy | base | 3 | 21.939 | 0.679 | 20.587 | 0.055 | 0.000 | 0.049 | 0.000 | 0.400 | 0.153 | 0.000 | 0.000 | 0.001 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| MLM legacy | cand | 3 | 21.395 | 0.663 | 20.610 | 0.052 | 0.005 | 0.048 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.529 | 0.230 | 0.000 | 0.000 | 0.001 |
| MLM modern + BH | base | 3 | 23.263 | 0.650 | 20.277 | 0.050 | 0.000 | 0.221 | 0.001 | 0.940 | 0.003 | 0.344 | 0.753 | 0.016 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| MLM modern + BH | cand | 3 | 22.330 | 0.656 | 20.631 | 0.052 | 0.836 | 0.174 | 0.001 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.107 | 1.221 | 0.003 | 0.520 | 0.818 | 0.009 |


## 12 workers (`-XX:ActiveProcessorCount=12`, the whole machine), end to end

Raw rows: [`e2e.workers-12.tsv`](e2e.workers-12.tsv).

### End to end (CLI from files to finished reports), measured rounds only

| Report | Runs each | Baseline | Candidate | Candidate / baseline | Mann-Whitney p | Peak RSS base / cand | Bytes | Same bytes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| FastAssociation | 5 | 1.28 s (1.19-1.33) ! | 1.22 s (1.16-1.41) ! | 0.95 | 0.42 | 1,262 / 1,274 MiB | 18,453,825 | yes |
| GLM legacy | 5 | 2.94 s (2.88-2.97) | 2.40 s (2.37-2.48) | 0.82 | 0.0079 | 10,300 / 10,298 MiB | 104,083,701 | yes |
| GLM modern + BH | 5 | 4.20 s (4.12-4.23) | 3.40 s (3.32-3.52) | 0.81 | 0.0079 | 10,329 / 9,496 MiB | 256,415,655 | yes |
| MLM legacy | 5 | 21.16 s (21.00-21.77) | 20.57 s (20.30-21.30) | 0.97 | 0.095 | 13,016 / 13,022 MiB | 114,169,401 | yes |
| MLM modern + BH | 5 | 22.74 s (22.63-23.29) | 21.92 s (21.84-22.39) | 0.96 | 0.0079 | 12,935 / 12,941 MiB | 358,028,893 | yes |


## 12 workers, 8 more rounds for FastAssociation and MLM legacy

Raw rows: [`e2e.workers-12-more.tsv`](e2e.workers-12-more.tsv).

### End to end (CLI from files to finished reports), measured rounds only

| Report | Runs each | Baseline | Candidate | Candidate / baseline | Mann-Whitney p | Peak RSS base / cand | Bytes | Same bytes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| FastAssociation | 8 | 1.25 s (1.22-1.35) ! | 1.16 s (1.10-1.32) ! | 0.93 | 0.034 | 1,273 / 1,277 MiB | 18,453,825 | yes |
| MLM legacy | 8 | 20.68 s (20.57-20.92) | 20.25 s (20.05-20.46) | 0.98 | 0.00016 | 13,013 / 12,912 MiB | 114,169,401 | yes |


## 12 workers, with `--stage-profile`

Raw rows: [`stages.workers-12.tsv`](stages.workers-12.tsv).

### End to end (CLI from files to finished reports), measured rounds only

| Report | Runs each | Baseline | Candidate | Candidate / baseline | Mann-Whitney p | Peak RSS base / cand | Bytes | Same bytes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| FastAssociation | 2 | 1.33 s (1.28-1.38) | 1.12 s (1.10-1.15) | 0.85 | 0.33 | 1,258 / 1,271 MiB | 18,453,825 | yes |
| GLM legacy | 2 | 2.88 s (2.81-2.96) | 2.45 s (2.43-2.47) | 0.85 | 0.33 | 10,304 / 10,312 MiB | 104,083,701 | yes |
| GLM modern + BH | 2 | 4.10 s (4.04-4.15) | 3.37 s (3.35-3.38) | 0.82 | 0.33 | 10,322 / 10,334 MiB | 256,415,655 | yes |
| MLM legacy | 2 | 21.07 s (20.67-21.46) | 20.44 s (20.38-20.50) | 0.97 | 0.33 | 13,042 / 12,989 MiB | 114,169,401 | yes |
| MLM modern + BH | 2 | 22.70 s (22.63-22.76) | 21.60 s (21.50-21.70) | 0.95 | 0.33 | 13,002 / 12,980 MiB | 358,028,893 | yes |

### Stages end to end (`--stage-profile`), measured rounds only

Median seconds. The run's stages are exclusive and add up to its total; `wait` is the run waiting for a report writer beside it, whose own stages (`writer_*`) overlap the run's.

| Report | Build | Runs | total | read | analysis | collect | wait | adjust | table | format | write | spill | replay | close | writer_adjust | writer_format | writer_write | writer_spill | writer_replay | writer_close |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| FastAssociation | base | 2 | 1.172 | 0.411 | 0.629 | 0.009 | 0.000 | 0.000 | 0.000 | 0.059 | 0.044 | 0.000 | 0.000 | 0.001 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| FastAssociation | cand | 2 | 0.973 | 0.410 | 0.534 | 0.009 | 0.002 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.084 | 0.059 | 0.000 | 0.000 | 0.001 |
| GLM legacy | base | 2 | 2.660 | 0.409 | 1.504 | 0.031 | 0.000 | 0.044 | 0.001 | 0.457 | 0.064 | 0.086 | 0.043 | 0.005 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| GLM legacy | cand | 2 | 2.230 | 0.410 | 1.660 | 0.028 | 0.069 | 0.045 | 0.001 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.786 | 0.102 | 0.204 | 0.042 | 0.006 |
| GLM modern + BH | base | 2 | 3.875 | 0.412 | 1.508 | 0.031 | 0.000 | 0.228 | 0.001 | 0.779 | 0.057 | 0.202 | 0.631 | 0.008 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| GLM modern + BH | cand | 2 | 3.142 | 0.414 | 1.637 | 0.030 | 0.863 | 0.179 | 0.001 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.070 | 1.134 | 0.061 | 0.326 | 0.633 | 0.009 |
| MLM legacy | base | 2 | 20.823 | 0.643 | 19.519 | 0.051 | 0.000 | 0.048 | 0.000 | 0.393 | 0.149 | 0.000 | 0.000 | 0.001 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| MLM legacy | cand | 2 | 20.199 | 0.652 | 19.430 | 0.046 | 0.004 | 0.048 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.615 | 0.236 | 0.000 | 0.000 | 0.001 |
| MLM modern + BH | base | 2 | 22.454 | 0.643 | 19.481 | 0.047 | 0.000 | 0.224 | 0.001 | 0.946 | 0.003 | 0.357 | 0.730 | 0.005 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| MLM modern + BH | cand | 2 | 21.355 | 0.646 | 19.701 | 0.046 | 0.768 | 0.175 | 0.001 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.139 | 1.457 | 0.003 | 0.698 | 0.758 | 0.006 |

