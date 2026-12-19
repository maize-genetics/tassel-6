## Medians

| Dataset | Analysis | Method | Mode | Threads | maxP | Median | Min | Max | Spread | Model | Test | tests/s | Peak RSS | Rows | Bytes | Report |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| medium | fast-association | t6-fast | compute | 10 | 1 | 0.345 s | 0.334 s | 0.381 s | 13.7% ! | 0.003 s | 0.342 s | 869,858 | 1,580 MiB | 299952 | NA | in-memory AssociationTable |
| medium | fast-association | t6-fast | compute | 10 | 1e-3 | 0.221 s | 0.217 s | 0.234 s | 7.4% | 0.003 s | 0.218 s | 1,360,230 | 1,274 MiB | 327 | NA | in-memory AssociationTable |
| medium | fast-association | t6-fast | compute | 10 | 1e-300 | 0.224 s | 0.209 s | 0.237 s | 12.3% ! | 0.002 s | 0.222 s | 1,337,852 | 1,276 MiB | 0 | NA | in-memory AssociationTable |
| medium | fast-association | t6-fast | e2e | 10 | 1 | 1.650 s | 1.545 s | 1.701 s | 9.5% | - | - | 181,818 | 1,869 MiB | 299952 | 18453825 | fast association (writeToFile) |
| medium | fast-association | t6-fast | e2e | 10 | 1e-3 | 0.890 s | 0.881 s | 0.900 s | 2.1% | - | - | 337,079 | 1,268 MiB | 327 | 20599 | fast association (writeToFile) |
| medium | fast-association | t6-fast | e2e | 10 | 1e-300 | 0.796 s | 0.787 s | 0.841 s | 6.8% | - | - | 376,884 | 1,266 MiB | 0 | 29 | fast association (writeToFile) |
| medium | fast-association | t6-fast | stages | 10 | 1 | 1.610 s | 1.606 s | 1.690 s | 5.2% | - | - | 186,335 | 1,854 MiB | 299952 | 18453825 | fast association (writeToFile) |
| medium | fast-association | t6-fast | stages | 10 | 1e-3 | 0.913 s | 0.857 s | 0.935 s | 8.5% | - | - | 328,587 | 1,266 MiB | 327 | 20599 | fast association (writeToFile) |
| medium | fast-association | t6-fast | stages | 10 | 1e-300 | 0.862 s | 0.851 s | 0.872 s | 2.4% | - | - | 348,028 | 1,264 MiB | 0 | 29 | fast association (writeToFile) |
| medium | fast-association | t6-fast | writer | 10 | 1 | 0.462 s | 0.458 s | 0.532 s | 16.0% ! | - | - | 649,056 | 2,909 MiB | 299952 | 18453825 | writer-only replay of the writeToFile report |
| medium | fast-association | t6-fast | writer | 10 | 1e-3 | 0.004 s | 0.003 s | 0.005 s | 49.8% ! | - | - | 81,234,768 | 1,544 MiB | 327 | 20599 | writer-only replay of the writeToFile report |
| medium | fast-association | t6-fast | writer | 10 | 1e-300 | 0.000 s | 0.000 s | 0.000 s | 17.1% ! | - | - | 800,000,000 | 1,532 MiB | 0 | 29 | writer-only replay of the writeToFile report |
| medium | glm | t6-glm | compute | 10 | 1 | 2.280 s | 1.010 s | 2.397 s | 60.8% ! | 0.003 s | 2.276 s | 131,602 | 10,455 MiB | 300000 | NA | in-memory AssociationTable |
| medium | glm | t6-glm | compute | 10 | 1e-3 | 1.113 s | 1.052 s | 2.039 s | 88.7% ! | 0.005 s | 1.108 s | 269,586 | 10,336 MiB | 356 | NA | in-memory AssociationTable |
| medium | glm | t6-glm | compute | 10 | 1e-300 | 1.004 s | 0.997 s | 1.074 s | 7.6% | 0.004 s | 1.000 s | 298,818 | 10,334 MiB | 0 | NA | in-memory AssociationTable |
| medium | glm | t6-glm | e2e | 10 | 1 | 5.634 s | 5.609 s | 6.142 s | 9.5% | - | - | 53,248 | 10,233 MiB | 300000 | 104083701 | glm_stats + glm_genotypes (saveToFile) |
| medium | glm | t6-glm | e2e | 10 | 1e-3 | 2.362 s | 2.328 s | 2.471 s | 6.1% | - | - | 127,011 | 10,298 MiB | 356 | 123659 | glm_stats + glm_genotypes (saveToFile) |
| medium | glm | t6-glm | e2e | 10 | 1e-300 | 2.169 s | 2.159 s | 2.227 s | 3.1% | - | - | 138,313 | 10,299 MiB | 0 | 173 | glm_stats + glm_genotypes (saveToFile) |
| medium | glm | t6-glm | stages | 10 | 1 | 5.759 s | 5.488 s | 6.036 s | 9.5% | - | - | 52,092 | 10,211 MiB | 300000 | 104083701 | glm_stats + glm_genotypes (saveToFile) |
| medium | glm | t6-glm | stages | 10 | 1e-3 | 2.297 s | 2.285 s | 2.353 s | 3.0% | - | - | 130,605 | 10,320 MiB | 356 | 123659 | glm_stats + glm_genotypes (saveToFile) |
| medium | glm | t6-glm | stages | 10 | 1e-300 | 2.172 s | 2.165 s | 2.249 s | 3.9% | - | - | 138,122 | 10,313 MiB | 0 | 173 | glm_stats + glm_genotypes (saveToFile) |
| medium | glm | t6-glm | writer | 10 | 1 | 3.958 s | 3.818 s | 4.016 s | 5.0% | - | - | 75,790 | 10,144 MiB | 300000 | 104083701 | writer-only replay of the saveToFile reports |
| medium | glm | t6-glm | writer | 10 | 1e-3 | 0.015 s | 0.015 s | 0.017 s | 16.9% ! | - | - | 20,024,029 | 10,608 MiB | 356 | 123659 | writer-only replay of the saveToFile reports |
| medium | glm | t6-glm | writer | 10 | 1e-300 | 0.001 s | 0.001 s | 0.001 s | 27.9% ! | - | - | 491,803,279 | 10,550 MiB | 0 | 173 | writer-only replay of the saveToFile reports |
| medium | glm | t6-glm-bh | compute | 10 | 1 | 1.748 s | 1.463 s | 2.754 s | 73.9% ! | 0.003 s | 1.745 s | 171,647 | 10,245 MiB | 300000 | NA | in-memory AssociationTable |
| medium | glm | t6-glm-bh | compute | 10 | 1e-3 | 1.218 s | 1.170 s | 1.386 s | 17.8% ! | 0.004 s | 1.214 s | 246,271 | 10,349 MiB | 356 | NA | in-memory AssociationTable |
| medium | glm | t6-glm-bh | compute | 10 | 1e-300 | 1.077 s | 1.059 s | 1.133 s | 6.8% | 0.004 s | 1.073 s | 278,506 | 10,345 MiB | 0 | NA | in-memory AssociationTable |
| medium | glm | t6-glm-bh | e2e | 10 | 1 | 9.970 s | 9.938 s | 10.1 s | 1.7% | - | - | 30,090 | 10,147 MiB | 899904 | 256416035 | association + association_effects, modern with BH (saveToFile) |
| medium | glm | t6-glm-bh | e2e | 10 | 1e-3 | 2.642 s | 2.633 s | 2.656 s | 0.9% | - | - | 113,550 | 10,324 MiB | 1068 | 304373 | association + association_effects, modern with BH (saveToFile) |
| medium | glm | t6-glm-bh | e2e | 10 | 1e-300 | 2.293 s | 2.248 s | 2.364 s | 5.1% | - | - | 130,833 | 10,310 MiB | 0 | 2423 | association + association_effects, modern with BH (saveToFile) |
| medium | glm | t6-glm-bh | stages | 10 | 1 | 9.376 s | 8.861 s | 10.0 s | 12.2% ! | - | - | 31,997 | 10,359 MiB | 899904 | 256416035 | association + association_effects, modern with BH (saveToFile) |
| medium | glm | t6-glm-bh | stages | 10 | 1e-3 | 2.693 s | 2.586 s | 2.743 s | 5.8% | - | - | 111,400 | 10,319 MiB | 1068 | 304373 | association + association_effects, modern with BH (saveToFile) |
| medium | glm | t6-glm-bh | stages | 10 | 1e-300 | 2.268 s | 2.255 s | 2.296 s | 1.8% | - | - | 132,275 | 10,296 MiB | 0 | 2423 | association + association_effects, modern with BH (saveToFile) |
| medium | glm | t6-glm-bh | writer | 10 | 1 | 8.613 s | 7.891 s | 8.785 s | 10.4% ! | - | - | 34,833 | 10,465 MiB | 899904 | 256416047 | writer-only replay of the saveToFile reports |
| medium | glm | t6-glm-bh | writer | 10 | 1e-3 | 0.018 s | 0.016 s | 0.018 s | 13.8% ! | - | - | 17,030,940 | 10,453 MiB | 1068 | 304385 | writer-only replay of the saveToFile reports |
| medium | glm | t6-glm-bh | writer | 10 | 1e-300 | 0.001 s | 0.001 s | 0.001 s | 13.2% ! | - | - | 310,237,849 | 10,567 MiB | 0 | 2435 | writer-only replay of the saveToFile reports |
| medium | mlm | t6-mlm | compute | 10 | 1 | 29.1 s | 28.3 s | 29.4 s | 3.9% | 2.876 s | 26.2 s | 10,305 | 9,903 MiB | 300003 | NA | in-memory AssociationTable |
| medium | mlm | t6-mlm | compute | 10 | 1e-3 | 36.9 s | 36.2 s | 37.3 s | 3.1% | 3.011 s | 33.9 s | 8,121 | 10,707 MiB | 369 | NA | in-memory AssociationTable |
| medium | mlm | t6-mlm | compute | 10 | 1e-300 | 28.2 s | 27.1 s | 28.5 s | 5.0% | 2.794 s | 25.4 s | 10,645 | 9,423 MiB | 51 | NA | in-memory AssociationTable |
| medium | mlm | t6-mlm | e2e | 10 | 1 | 35.1 s | 34.8 s | 36.3 s | 4.4% | - | - | 8,541 | 10,734 MiB | 300003 | 114169401 | mlm statistics + effects (outputFile) |
| medium | mlm | t6-mlm | e2e | 10 | 1e-3 | 35.9 s | 34.5 s | 36.5 s | 5.6% | - | - | 8,368 | 11,293 MiB | 369 | 185032 | mlm statistics + effects (outputFile) |
| medium | mlm | t6-mlm | e2e | 10 | 1e-300 | 27.1 s | 26.5 s | 27.4 s | 3.4% | - | - | 11,050 | 10,314 MiB | 51 | 64698 | mlm statistics + effects (outputFile) |
| medium | mlm | t6-mlm | stages | 10 | 1 | 40.1 s | 38.2 s | 41.9 s | 9.3% | - | - | 7,486 | 10,023 MiB | 300003 | 114169401 | mlm statistics + effects (outputFile) |
| medium | mlm | t6-mlm | stages | 10 | 1e-3 | 32.6 s | 32.1 s | 35.1 s | 9.0% | - | - | 9,207 | 11,777 MiB | 369 | 185032 | mlm statistics + effects (outputFile) |
| medium | mlm | t6-mlm | stages | 10 | 1e-300 | 29.2 s | 29.1 s | 29.3 s | 0.7% | - | - | 10,260 | 10,465 MiB | 51 | 64698 | mlm statistics + effects (outputFile) |
| medium | mlm | t6-mlm | writer | 10 | 1 | 5.879 s | 5.767 s | 5.950 s | 3.1% | - | - | 51,031 | 10,338 MiB | 300003 | 114169401 | writer-only replay of the outputFile reports |
| medium | mlm | t6-mlm | writer | 10 | 1e-3 | 0.011 s | 0.010 s | 0.014 s | 42.7% ! | - | - | 27,036,770 | 11,784 MiB | 369 | 185032 | writer-only replay of the outputFile reports |
| medium | mlm | t6-mlm | writer | 10 | 1e-300 | 0.007 s | 0.007 s | 0.008 s | 22.2% ! | - | - | 44,444,444 | 10,666 MiB | 51 | 64698 | writer-only replay of the outputFile reports |
| medium | mlm | t6-mlm-bh | compute | 10 | 1 | 35.2 s | 34.0 s | 35.2 s | 3.3% | 2.903 s | 32.3 s | 8,524 | 10,467 MiB | 300003 | NA | in-memory AssociationTable |
| medium | mlm | t6-mlm-bh | compute | 10 | 1e-3 | 34.0 s | 33.7 s | 34.1 s | 1.0% | 2.843 s | 31.2 s | 8,815 | 11,876 MiB | 369 | NA | in-memory AssociationTable |
| medium | mlm | t6-mlm-bh | compute | 10 | 1e-300 | 34.3 s | 33.2 s | 34.4 s | 3.3% | 2.866 s | 31.4 s | 8,754 | 10,261 MiB | 51 | NA | in-memory AssociationTable |
| medium | mlm | t6-mlm-bh | e2e | 10 | 1 | 55.9 s | 55.5 s | 56.9 s | 2.6% | - | - | 5,367 | 10,611 MiB | 898698 | 358029083 | association + association_effects, modern with BH (outputFile) |
| medium | mlm | t6-mlm-bh | e2e | 10 | 1e-3 | 32.1 s | 31.7 s | 32.7 s | 3.2% | - | - | 9,337 | 12,073 MiB | 996 | 387855 | association + association_effects, modern with BH (outputFile) |
| medium | mlm | t6-mlm-bh | e2e | 10 | 1e-300 | 32.9 s | 32.6 s | 34.3 s | 5.3% | - | - | 9,114 | 10,252 MiB | 48 | 12126 | association + association_effects, modern with BH (outputFile) |
| medium | mlm | t6-mlm-bh | stages | 10 | 1 | 57.3 s | 57.0 s | 59.6 s | 4.4% | - | - | 5,238 | 10,094 MiB | 898698 | 358029083 | association + association_effects, modern with BH (outputFile) |
| medium | mlm | t6-mlm-bh | stages | 10 | 1e-3 | 31.2 s | 30.7 s | 31.4 s | 2.1% | - | - | 9,618 | 12,259 MiB | 996 | 387855 | association + association_effects, modern with BH (outputFile) |
| medium | mlm | t6-mlm-bh | stages | 10 | 1e-300 | 33.5 s | 32.1 s | 33.7 s | 4.8% | - | - | 8,949 | 10,493 MiB | 48 | 12126 | association + association_effects, modern with BH (outputFile) |
| medium | mlm | t6-mlm-bh | writer | 10 | 1 | 20.6 s | 20.2 s | 21.6 s | 6.9% | - | - | 14,544 | 9,671 MiB | 898698 | 358029089 | writer-only replay of the outputFile reports |
| medium | mlm | t6-mlm-bh | writer | 10 | 1e-3 | 0.031 s | 0.028 s | 0.032 s | 15.7% ! | - | - | 9,666,817 | 12,240 MiB | 996 | 387861 | writer-only replay of the outputFile reports |
| medium | mlm | t6-mlm-bh | writer | 10 | 1e-300 | 0.004 s | 0.003 s | 0.005 s | 28.3% ! | - | - | 78,968,150 | 10,169 MiB | 48 | 12132 | writer-only replay of the outputFile reports |
| small | fast-association | t6-fast | compute | 10 | 1 | 0.038 s | 0.008 s | 0.039 s | 82.6% ! | 0.001 s | 0.037 s | 238,790 | 177 MiB | 8994 | NA | in-memory AssociationTable |
| small | fast-association | t6-fast | compute | 10 | 1e-3 | 0.013 s | 0.004 s | 0.037 s | 265.8% ! | 0.001 s | 0.012 s | 708,661 | 155 MiB | 28 | NA | in-memory AssociationTable |
| small | fast-association | t6-fast | compute | 10 | 1e-300 | 0.011 s | 0.008 s | 0.011 s | 30.9% ! | 0.001 s | 0.010 s | 824,176 | 139 MiB | 0 | NA | in-memory AssociationTable |
| small | fast-association | t6-fast | e2e | 10 | 1 | 0.312 s | 0.308 s | 0.319 s | 3.5% | - | - | 28,846 | 204 MiB | 8994 | 529897 | fast association (writeToFile) |
| small | fast-association | t6-fast | e2e | 10 | 1e-3 | 0.251 s | 0.247 s | 0.284 s | 14.7% ! | - | - | 35,857 | 124 MiB | 28 | 1701 | fast association (writeToFile) |
| small | fast-association | t6-fast | e2e | 10 | 1e-300 | 0.241 s | 0.236 s | 0.251 s | 6.2% | - | - | 37,344 | 122 MiB | 0 | 29 | fast association (writeToFile) |
| small | fast-association | t6-fast | stages | 10 | 1 | 0.321 s | 0.319 s | 0.321 s | 0.6% | - | - | 28,037 | 208 MiB | 8994 | 529897 | fast association (writeToFile) |
| small | fast-association | t6-fast | stages | 10 | 1e-3 | 0.258 s | 0.255 s | 0.261 s | 2.3% | - | - | 34,884 | 124 MiB | 28 | 1701 | fast association (writeToFile) |
| small | fast-association | t6-fast | stages | 10 | 1e-300 | 0.232 s | 0.227 s | 0.241 s | 6.0% | - | - | 38,793 | 125 MiB | 0 | 29 | fast association (writeToFile) |
| small | fast-association | t6-fast | writer | 10 | 1 | 0.017 s | 0.017 s | 0.021 s | 21.3% ! | - | - | 518,045 | 315 MiB | 8994 | 529897 | writer-only replay of the writeToFile report |
| small | fast-association | t6-fast | writer | 10 | 1e-3 | 0.001 s | 0.001 s | 0.001 s | 17.4% ! | - | - | 9,127,789 | 204 MiB | 28 | 1701 | writer-only replay of the writeToFile report |
| small | fast-association | t6-fast | writer | 10 | 1e-300 | 0.000 s | 0.000 s | 0.000 s | 24.3% ! | - | - | 44,554,455 | 203 MiB | 0 | 29 | writer-only replay of the writeToFile report |
| small | glm | t6-glm | compute | 10 | 1 | 0.032 s | 0.029 s | 0.110 s | 255.0% ! | 0.001 s | 0.031 s | 283,777 | 606 MiB | 9000 | NA | in-memory AssociationTable |
| small | glm | t6-glm | compute | 10 | 1e-3 | 0.051 s | 0.047 s | 0.116 s | 135.5% ! | 0.001 s | 0.050 s | 176,935 | 544 MiB | 26 | NA | in-memory AssociationTable |
| small | glm | t6-glm | compute | 10 | 1e-300 | 0.022 s | 0.019 s | 0.131 s | 516.5% ! | 0.001 s | 0.021 s | 415,551 | 537 MiB | 0 | NA | in-memory AssociationTable |
| small | glm | t6-glm | e2e | 10 | 1 | 0.566 s | 0.555 s | 0.583 s | 4.9% | - | - | 15,901 | 525 MiB | 9000 | 3007220 | glm_stats + glm_genotypes (saveToFile) |
| small | glm | t6-glm | e2e | 10 | 1e-3 | 0.399 s | 0.387 s | 0.400 s | 3.3% | - | - | 22,556 | 285 MiB | 26 | 8910 | glm_stats + glm_genotypes (saveToFile) |
| small | glm | t6-glm | e2e | 10 | 1e-300 | 0.396 s | 0.396 s | 0.427 s | 7.8% | - | - | 22,727 | 279 MiB | 0 | 173 | glm_stats + glm_genotypes (saveToFile) |
| small | glm | t6-glm | stages | 10 | 1 | 0.595 s | 0.582 s | 0.611 s | 4.9% | - | - | 15,126 | 528 MiB | 9000 | 3007220 | glm_stats + glm_genotypes (saveToFile) |
| small | glm | t6-glm | stages | 10 | 1e-3 | 0.401 s | 0.399 s | 0.409 s | 2.5% | - | - | 22,444 | 286 MiB | 26 | 8910 | glm_stats + glm_genotypes (saveToFile) |
| small | glm | t6-glm | stages | 10 | 1e-300 | 0.391 s | 0.391 s | 0.429 s | 9.7% | - | - | 23,018 | 282 MiB | 0 | 173 | glm_stats + glm_genotypes (saveToFile) |
| small | glm | t6-glm | writer | 10 | 1 | 0.094 s | 0.092 s | 0.098 s | 6.6% | - | - | 95,946 | 622 MiB | 9000 | 3007220 | writer-only replay of the saveToFile reports |
| small | glm | t6-glm | writer | 10 | 1e-3 | 0.003 s | 0.003 s | 0.004 s | 44.8% ! | - | - | 3,032,345 | 366 MiB | 26 | 8910 | writer-only replay of the saveToFile reports |
| small | glm | t6-glm | writer | 10 | 1e-300 | 0.000 s | 0.000 s | 0.000 s | 19.3% ! | - | - | 24,128,686 | 365 MiB | 0 | 173 | writer-only replay of the saveToFile reports |
| small | glm | t6-glm-bh | compute | 10 | 1 | 0.028 s | 0.027 s | 0.143 s | 415.2% ! | 0.001 s | 0.027 s | 321,062 | 609 MiB | 9000 | NA | in-memory AssociationTable |
| small | glm | t6-glm-bh | compute | 10 | 1e-3 | 0.023 s | 0.022 s | 0.139 s | 502.1% ! | 0.001 s | 0.022 s | 387,831 | 556 MiB | 26 | NA | in-memory AssociationTable |
| small | glm | t6-glm-bh | compute | 10 | 1e-300 | 0.026 s | 0.022 s | 0.086 s | 242.0% ! | 0.001 s | 0.025 s | 339,853 | 547 MiB | 0 | NA | in-memory AssociationTable |
| small | glm | t6-glm-bh | e2e | 10 | 1 | 0.720 s | 0.699 s | 0.743 s | 6.1% | - | - | 12,500 | 871 MiB | 26988 | 7368280 | association + association_effects, modern with BH (saveToFile) |
| small | glm | t6-glm-bh | e2e | 10 | 1e-3 | 0.417 s | 0.384 s | 0.423 s | 9.4% | - | - | 21,583 | 287 MiB | 78 | 23684 | association + association_effects, modern with BH (saveToFile) |
| small | glm | t6-glm-bh | e2e | 10 | 1e-300 | 0.407 s | 0.398 s | 0.427 s | 7.1% | - | - | 22,113 | 279 MiB | 0 | 2409 | association + association_effects, modern with BH (saveToFile) |
| small | glm | t6-glm-bh | stages | 10 | 1 | 0.742 s | 0.718 s | 0.752 s | 4.6% | - | - | 12,129 | 878 MiB | 26988 | 7368280 | association + association_effects, modern with BH (saveToFile) |
| small | glm | t6-glm-bh | stages | 10 | 1e-3 | 0.430 s | 0.412 s | 0.444 s | 7.4% | - | - | 20,930 | 285 MiB | 78 | 23684 | association + association_effects, modern with BH (saveToFile) |
| small | glm | t6-glm-bh | stages | 10 | 1e-300 | 0.414 s | 0.384 s | 0.420 s | 8.7% | - | - | 21,739 | 285 MiB | 0 | 2409 | association + association_effects, modern with BH (saveToFile) |
| small | glm | t6-glm-bh | writer | 10 | 1 | 0.167 s | 0.167 s | 0.189 s | 13.7% ! | - | - | 53,922 | 1,003 MiB | 26988 | 7368292 | writer-only replay of the saveToFile reports |
| small | glm | t6-glm-bh | writer | 10 | 1e-3 | 0.004 s | 0.003 s | 0.004 s | 33.1% ! | - | - | 2,266,432 | 385 MiB | 78 | 23696 | writer-only replay of the saveToFile reports |
| small | glm | t6-glm-bh | writer | 10 | 1e-300 | 0.001 s | 0.001 s | 0.001 s | 20.0% ! | - | - | 14,195,584 | 363 MiB | 0 | 2421 | writer-only replay of the saveToFile reports |
| small | mlm | t6-mlm | compute | 10 | 1 | 0.188 s | 0.183 s | 0.229 s | 24.6% ! | 0.088 s | 0.100 s | 47,889 | 1,634 MiB | 9003 | NA | in-memory AssociationTable |
| small | mlm | t6-mlm | compute | 10 | 1e-3 | 0.176 s | 0.169 s | 0.194 s | 14.7% ! | 0.087 s | 0.089 s | 51,036 | 1,507 MiB | 32 | NA | in-memory AssociationTable |
| small | mlm | t6-mlm | compute | 10 | 1e-300 | 0.176 s | 0.167 s | 0.199 s | 18.0% ! | 0.088 s | 0.087 s | 51,273 | 1,628 MiB | 9 | NA | in-memory AssociationTable |
| small | mlm | t6-mlm | e2e | 10 | 1 | 0.976 s | 0.965 s | 1.057 s | 9.4% | - | - | 9,221 | 930 MiB | 9003 | 3305402 | mlm statistics + effects (outputFile) |
| small | mlm | t6-mlm | e2e | 10 | 1e-3 | 0.766 s | 0.750 s | 0.782 s | 4.2% | - | - | 11,749 | 474 MiB | 32 | 25966 | mlm statistics + effects (outputFile) |
| small | mlm | t6-mlm | e2e | 10 | 1e-300 | 0.810 s | 0.735 s | 0.843 s | 13.3% ! | - | - | 11,111 | 473 MiB | 9 | 17480 | mlm statistics + effects (outputFile) |
| small | mlm | t6-mlm | stages | 10 | 1 | 0.940 s | 0.925 s | 1.014 s | 9.5% | - | - | 9,574 | 932 MiB | 9003 | 3305402 | mlm statistics + effects (outputFile) |
| small | mlm | t6-mlm | stages | 10 | 1e-3 | 0.839 s | 0.776 s | 0.884 s | 12.9% ! | - | - | 10,727 | 480 MiB | 32 | 25966 | mlm statistics + effects (outputFile) |
| small | mlm | t6-mlm | stages | 10 | 1e-300 | 0.809 s | 0.790 s | 0.843 s | 6.6% | - | - | 11,125 | 473 MiB | 9 | 17480 | mlm statistics + effects (outputFile) |
| small | mlm | t6-mlm | writer | 10 | 1 | 0.095 s | 0.094 s | 0.098 s | 4.4% | - | - | 94,466 | 1,020 MiB | 9003 | 3305402 | writer-only replay of the outputFile reports |
| small | mlm | t6-mlm | writer | 10 | 1e-3 | 0.003 s | 0.003 s | 0.004 s | 56.5% ! | - | - | 2,906,038 | 544 MiB | 32 | 25966 | writer-only replay of the outputFile reports |
| small | mlm | t6-mlm | writer | 10 | 1e-300 | 0.003 s | 0.002 s | 0.003 s | 32.8% ! | - | - | 2,946,955 | 559 MiB | 9 | 17480 | writer-only replay of the outputFile reports |
| small | mlm | t6-mlm-bh | compute | 10 | 1 | 0.186 s | 0.175 s | 0.218 s | 23.0% ! | 0.087 s | 0.099 s | 48,444 | 1,569 MiB | 9003 | NA | in-memory AssociationTable |
| small | mlm | t6-mlm-bh | compute | 10 | 1e-3 | 0.175 s | 0.167 s | 0.212 s | 25.4% ! | 0.086 s | 0.089 s | 51,417 | 1,480 MiB | 32 | NA | in-memory AssociationTable |
| small | mlm | t6-mlm-bh | compute | 10 | 1e-300 | 0.187 s | 0.176 s | 0.227 s | 27.4% ! | 0.093 s | 0.095 s | 48,084 | 1,543 MiB | 9 | NA | in-memory AssociationTable |
| small | mlm | t6-mlm-bh | e2e | 10 | 1 | 1.176 s | 1.163 s | 1.226 s | 5.4% | - | - | 7,653 | 1,332 MiB | 26718 | 10096454 | association + association_effects, modern with BH (outputFile) |
| small | mlm | t6-mlm-bh | e2e | 10 | 1e-3 | 0.759 s | 0.758 s | 0.778 s | 2.6% | - | - | 11,858 | 485 MiB | 75 | 29506 | association + association_effects, modern with BH (outputFile) |
| small | mlm | t6-mlm-bh | e2e | 10 | 1e-300 | 0.819 s | 0.761 s | 0.911 s | 18.3% ! | - | - | 10,989 | 476 MiB | 6 | 3452 | association + association_effects, modern with BH (outputFile) |
| small | mlm | t6-mlm-bh | stages | 10 | 1 | 1.210 s | 1.187 s | 1.358 s | 14.1% ! | - | - | 7,438 | 1,360 MiB | 26718 | 10096454 | association + association_effects, modern with BH (outputFile) |
| small | mlm | t6-mlm-bh | stages | 10 | 1e-3 | 0.783 s | 0.742 s | 0.877 s | 17.2% ! | - | - | 11,494 | 490 MiB | 75 | 29506 | association + association_effects, modern with BH (outputFile) |
| small | mlm | t6-mlm-bh | stages | 10 | 1e-300 | 0.753 s | 0.736 s | 0.934 s | 26.3% ! | - | - | 11,952 | 488 MiB | 6 | 3452 | association + association_effects, modern with BH (outputFile) |
| small | mlm | t6-mlm-bh | writer | 10 | 1 | 0.293 s | 0.288 s | 0.307 s | 6.6% | - | - | 30,719 | 1,592 MiB | 26718 | 10096460 | writer-only replay of the outputFile reports |
| small | mlm | t6-mlm-bh | writer | 10 | 1e-3 | 0.005 s | 0.004 s | 0.005 s | 34.0% ! | - | - | 1,832,994 | 569 MiB | 75 | 29512 | writer-only replay of the outputFile reports |
| small | mlm | t6-mlm-bh | writer | 10 | 1e-300 | 0.002 s | 0.002 s | 0.002 s | 15.4% ! | - | - | 5,253,940 | 556 MiB | 6 | 3458 | writer-only replay of the outputFile reports |

## Scaling against one thread

| Dataset | Method | Mode | maxP | Threads | Median | Speedup | Efficiency |
|---|---|---|---:|---:|---:|---:|---:|

## Matched methods

| Dataset | Mode | Threads | maxP | Faster? | Baseline | Candidate | Baseline / candidate |
|---|---|---:|---:|---|---:|---:|---:|

## Stages

Median seconds per stage over the measured runs, and its share of the median total. Stages are exclusive and add up to each run's total; report_io and spill_io are the operating system's writes, which overlap write, spill, replay, close, and output. The stages mode leaves out JVM startup, which its e2e wall time includes; the writer mode is the replay alone.

| Dataset | Analysis | Method | Threads | maxP | Mode | Runs | Total | Spread | read | align | analysis | collect | adjust | table | format | write | spill | replay | close | output | other | report_io | spill_io |
|---|---|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| medium | fast-association | t6-fast | 10 | 1 | stages | 3 | 1.477 s | 5.8% | 0.315 (21%) | 0.002 (0%) | 0.495 (34%) | 0.019 (1%) | 0 | 0 | 0.637 (43%) | 0.033 (2%) | 0 | 0 | 0 | 0.001 (0%) | 0.011 (1%) | 0.011 (1%) | 0 |
| medium | fast-association | t6-fast | 10 | 1 | writer | 3 | 0.462 s | 16.0% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0.445 (96%) | 0.013 (3%) | 0 | 0 | 0 | 0 | 0.004 (1%) | 0.009 (2%) | 0 |
| medium | fast-association | t6-fast | 10 | 1e-3 | stages | 3 | 0.774 s | 9.9% | 0.315 (41%) | 0.002 (0%) | 0.430 (56%) | 0.001 (0%) | 0 | 0.001 (0%) | 0.010 (1%) | 0.003 (0%) | 0 | 0 | 0 | 0.001 (0%) | 0.011 (1%) | 0.001 (0%) | 0 |
| medium | fast-association | t6-fast | 10 | 1e-3 | writer | 3 | 0.004 s | 49.8% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0.002 (49%) | 0.001 (38%) | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| medium | fast-association | t6-fast | 10 | 1e-300 | stages | 3 | 0.730 s | 4.0% | 0.307 (42%) | 0.003 (0%) | 0.406 (56%) | 0.001 (0%) | 0 | 0 | 0 | 0.001 (0%) | 0 | 0 | 0 | 0.001 (0%) | 0.011 (2%) | 0 | 0 |
| medium | fast-association | t6-fast | 10 | 1e-300 | writer | 3 | 0.000 s | 17.1% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| medium | glm | t6-glm | 10 | 1 | stages | 3 | 5.570 s | 9.3% | 0.296 (5%) | 0.002 (0%) | 1.324 (24%) | 0.047 (1%) | 0.031 (1%) | 0.001 (0%) | 3.696 (66%) | 0.040 (1%) | 0.055 (1%) | 0.034 (1%) | 0.002 (0%) | 0.002 (0%) | 0.011 (0%) | 0.033 (1%) | 0.029 (1%) |
| medium | glm | t6-glm | 10 | 1 | writer | 3 | 3.958 s | 5.0% | 0 | 0 | 0 | 0 | 0 | 0 | 3.818 (96%) | 0.025 (1%) | 0.056 (1%) | 0.030 (1%) | 0.001 (0%) | 0 | 0.022 (1%) | 0.033 (1%) | 0.029 (1%) |
| medium | glm | t6-glm | 10 | 1e-3 | stages | 3 | 2.071 s | 3.0% | 0.336 (16%) | 0.002 (0%) | 1.528 (74%) | 0.093 (5%) | 0.042 (2%) | 0.001 (0%) | 0.030 (1%) | 0.004 (0%) | 0.015 (1%) | 0 | 0.001 (0%) | 0.003 (0%) | 0.012 (1%) | 0.001 (0%) | 0.004 (0%) |
| medium | glm | t6-glm | 10 | 1e-3 | writer | 3 | 0.015 s | 16.9% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0.008 (55%) | 0.001 (5%) | 0.005 (32%) | 0 | 0.001 (4%) | 0 | 0 | 0.001 (5%) | 0.002 (16%) |
| medium | glm | t6-glm | 10 | 1e-300 | stages | 3 | 1.954 s | 4.4% | 0.321 (16%) | 0.002 (0%) | 1.484 (76%) | 0.090 (5%) | 0.039 (2%) | 0.001 (0%) | 0.001 (0%) | 0.001 (0%) | 0 | 0 | 0 | 0.003 (0%) | 0.011 (1%) | 0 | 0 |
| medium | glm | t6-glm | 10 | 1e-300 | writer | 3 | 0.001 s | 27.9% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| medium | glm | t6-glm-bh | 10 | 1 | stages | 3 | 9.187 s | 12.5% ! | 0.298 (3%) | 0.002 (0%) | 1.440 (16%) | 0.067 (1%) | 0.166 (2%) | 0.001 (0%) | 4.989 (54%) | 0.037 (0%) | 0.143 (2%) | 2.027 (22%) | 0.003 (0%) | 0.002 (0%) | 0.011 (0%) | 0.140 (2%) | 0.068 (1%) |
| medium | glm | t6-glm-bh | 10 | 1 | writer | 3 | 8.613 s | 10.4% ! | 0 | 0 | 0 | 0 | 0.020 (0%) | 0 | 5.626 (65%) | 0.034 (0%) | 0.117 (1%) | 2.558 (30%) | 0.002 (0%) | 0 | 0.041 (0%) | 0.116 (1%) | 0.078 (1%) |
| medium | glm | t6-glm-bh | 10 | 1e-3 | stages | 3 | 2.467 s | 6.4% | 0.340 (14%) | 0.002 (0%) | 1.760 (71%) | 0.098 (4%) | 0.174 (7%) | 0.001 (0%) | 0.032 (1%) | 0.003 (0%) | 0.013 (1%) | 0.010 (0%) | 0.003 (0%) | 0.002 (0%) | 0.012 (1%) | 0.003 (0%) | 0.003 (0%) |
| medium | glm | t6-glm-bh | 10 | 1e-3 | writer | 3 | 0.018 s | 13.8% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0.009 (53%) | 0.001 (3%) | 0.002 (11%) | 0.004 (21%) | 0 | 0 | 0 | 0.001 (5%) | 0.001 (7%) |
| medium | glm | t6-glm-bh | 10 | 1e-300 | stages | 3 | 2.070 s | 2.1% | 0.320 (15%) | 0.002 (0%) | 1.489 (72%) | 0.086 (4%) | 0.164 (8%) | 0.001 (0%) | 0 | 0.001 (0%) | 0 | 0 | 0 | 0.002 (0%) | 0.011 (1%) | 0 | 0 |
| medium | glm | t6-glm-bh | 10 | 1e-300 | writer | 3 | 0.001 s | 13.2% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| medium | mlm | t6-mlm | 10 | 1 | stages | 3 | 39.7 s | 9.3% | 0.444 (1%) | 0.002 (0%) | 30.093 (76%) | 0.096 (0%) | 0.046 (0%) | 0.001 (0%) | 8.819 (22%) | 0.171 (0%) | 0 | 0 | 0.001 (0%) | 0.003 (0%) | 0.011 (0%) | 0.074 (0%) | 0 |
| medium | mlm | t6-mlm | 10 | 1 | writer | 3 | 5.879 s | 3.1% | 0 | 0 | 0 | 0 | 0 | 0 | 5.745 (98%) | 0.108 (2%) | 0 | 0 | 0.004 (0%) | 0 | 0.022 (0%) | 0.064 (1%) | 0 |
| medium | mlm | t6-mlm | 10 | 1e-3 | stages | 3 | 32.2 s | 9.0% | 0.456 (1%) | 0.002 (0%) | 31.511 (98%) | 0.138 (0%) | 0.053 (0%) | 0.001 (0%) | 0.045 (0%) | 0.024 (0%) | 0 | 0 | 0 | 0.003 (0%) | 0.012 (0%) | 0.008 (0%) | 0 |
| medium | mlm | t6-mlm | 10 | 1e-3 | writer | 3 | 0.011 s | 42.7% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0.007 (59%) | 0.004 (33%) | 0 | 0 | 0.001 (5%) | 0 | 0 | 0.001 (13%) | 0 |
| medium | mlm | t6-mlm | 10 | 1e-300 | stages | 3 | 28.7 s | 0.7% | 0.469 (2%) | 0.002 (0%) | 28.082 (98%) | 0.107 (0%) | 0.040 (0%) | 0.001 (0%) | 0.012 (0%) | 0.017 (0%) | 0 | 0 | 0 | 0.003 (0%) | 0.012 (0%) | 0.003 (0%) | 0 |
| medium | mlm | t6-mlm | 10 | 1e-300 | writer | 3 | 0.007 s | 22.2% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0.001 (15%) | 0.006 (82%) | 0 | 0 | 0 | 0 | 0 | 0.001 (15%) | 0 |
| medium | mlm | t6-mlm-bh | 10 | 1 | stages | 3 | 56.9 s | 4.4% | 0.437 (1%) | 0.002 (0%) | 30.322 (53%) | 0.129 (0%) | 0.257 (0%) | 0.001 (0%) | 21.383 (38%) | 0.001 (0%) | 0.339 (1%) | 3.919 (7%) | 0.021 (0%) | 0.002 (0%) | 0.011 (0%) | 0.157 (0%) | 0.180 (0%) |
| medium | mlm | t6-mlm-bh | 10 | 1 | writer | 3 | 20.6 s | 6.9% | 0 | 0 | 0 | 0 | 0.024 (0%) | 0 | 16.038 (78%) | 0 | 0.216 (1%) | 3.979 (19%) | 0.006 (0%) | 0 | 0.061 (0%) | 0.132 (1%) | 0.137 (1%) |
| medium | mlm | t6-mlm-bh | 10 | 1e-3 | stages | 3 | 30.9 s | 2.1% | 0.453 (1%) | 0.002 (0%) | 29.997 (97%) | 0.116 (0%) | 0.198 (1%) | 0.001 (0%) | 0.056 (0%) | 0.001 (0%) | 0.045 (0%) | 0.015 (0%) | 0.001 (0%) | 0.003 (0%) | 0.012 (0%) | 0.001 (0%) | 0.022 (0%) |
| medium | mlm | t6-mlm-bh | 10 | 1e-3 | writer | 3 | 0.031 s | 15.7% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0.018 (58%) | 0 | 0.007 (21%) | 0.004 (11%) | 0.001 (4%) | 0 | 0 | 0.001 (3%) | 0.004 (13%) |
| medium | mlm | t6-mlm-bh | 10 | 1e-300 | stages | 3 | 33.1 s | 4.9% | 0.451 (1%) | 0.002 (0%) | 32.255 (97%) | 0.140 (0%) | 0.189 (1%) | 0.001 (0%) | 0.017 (0%) | 0.001 (0%) | 0.012 (0%) | 0.001 (0%) | 0.001 (0%) | 0.002 (0%) | 0.011 (0%) | 0 | 0.004 (0%) |
| medium | mlm | t6-mlm-bh | 10 | 1e-300 | writer | 3 | 0.004 s | 28.3% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0.001 (22%) | 0 | 0.002 (46%) | 0 | 0 | 0 | 0 | 0 | 0 |
| small | fast-association | t6-fast | 10 | 1 | stages | 3 | 0.196 s | 2.2% | 0.052 (27%) | 0.001 (1%) | 0.067 (34%) | 0.005 (2%) | 0 | 0 | 0.051 (26%) | 0.011 (6%) | 0 | 0 | 0 | 0.001 (0%) | 0.011 (6%) | 0.001 (0%) | 0 |
| small | fast-association | t6-fast | 10 | 1 | writer | 3 | 0.017 s | 21.3% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0.016 (95%) | 0.001 (4%) | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| small | fast-association | t6-fast | 10 | 1e-3 | stages | 3 | 0.141 s | 3.8% | 0.051 (37%) | 0.001 (1%) | 0.071 (51%) | 0 | 0 | 0 | 0.004 (3%) | 0.001 (1%) | 0 | 0 | 0 | 0.001 (1%) | 0.011 (8%) | 0 | 0 |
| small | fast-association | t6-fast | 10 | 1e-3 | writer | 3 | 0.001 s | 17.4% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0.001 (66%) | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| small | fast-association | t6-fast | 10 | 1e-300 | stages | 3 | 0.114 s | 11.4% ! | 0.050 (44%) | 0.001 (1%) | 0.049 (43%) | 0 | 0 | 0 | 0 | 0.001 (1%) | 0 | 0 | 0 | 0.001 (1%) | 0.010 (9%) | 0 | 0 |
| small | fast-association | t6-fast | 10 | 1e-300 | writer | 3 | 0.000 s | 24.3% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| small | glm | t6-glm | 10 | 1 | stages | 3 | 0.472 s | 6.4% | 0.052 (11%) | 0.001 (0%) | 0.185 (39%) | 0.008 (2%) | 0.005 (1%) | 0 | 0.178 (38%) | 0.012 (3%) | 0.006 (1%) | 0.002 (0%) | 0 | 0.002 (0%) | 0.010 (2%) | 0.002 (0%) | 0.001 (0%) |
| small | glm | t6-glm | 10 | 1 | writer | 3 | 0.094 s | 6.6% | 0 | 0 | 0 | 0 | 0 | 0 | 0.089 (94%) | 0.001 (1%) | 0.002 (2%) | 0.001 (1%) | 0 | 0 | 0.001 (1%) | 0.001 (2%) | 0.001 (1%) |
| small | glm | t6-glm | 10 | 1e-3 | stages | 3 | 0.282 s | 2.8% | 0.051 (18%) | 0.001 (0%) | 0.191 (68%) | 0.010 (4%) | 0.005 (2%) | 0 | 0.010 (3%) | 0.001 (0%) | 0.001 (1%) | 0 | 0 | 0.002 (1%) | 0.011 (4%) | 0 | 0 |
| small | glm | t6-glm | 10 | 1e-3 | writer | 3 | 0.003 s | 44.8% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0.001 (40%) | 0 | 0.001 (22%) | 0 | 0 | 0 | 0 | 0 | 0 |
| small | glm | t6-glm | 10 | 1e-300 | stages | 3 | 0.269 s | 15.2% ! | 0.052 (19%) | 0.001 (0%) | 0.185 (68%) | 0.009 (3%) | 0.005 (2%) | 0 | 0 | 0.002 (1%) | 0 | 0 | 0 | 0.002 (1%) | 0.011 (4%) | 0.001 (0%) | 0 |
| small | glm | t6-glm | 10 | 1e-300 | writer | 3 | 0.000 s | 19.3% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| small | glm | t6-glm-bh | 10 | 1 | stages | 3 | 0.614 s | 5.6% | 0.049 (8%) | 0.001 (0%) | 0.186 (30%) | 0.010 (2%) | 0.017 (3%) | 0 | 0.227 (37%) | 0.003 (0%) | 0.020 (3%) | 0.075 (12%) | 0.001 (0%) | 0.002 (0%) | 0.010 (2%) | 0.005 (1%) | 0.003 (0%) |
| small | glm | t6-glm-bh | 10 | 1 | writer | 3 | 0.167 s | 13.7% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0.114 (68%) | 0.001 (1%) | 0.003 (2%) | 0.047 (28%) | 0 | 0 | 0.001 (1%) | 0.004 (2%) | 0.002 (1%) |
| small | glm | t6-glm-bh | 10 | 1e-3 | stages | 3 | 0.305 s | 9.0% | 0.052 (17%) | 0.001 (0%) | 0.200 (66%) | 0.010 (3%) | 0.014 (4%) | 0 | 0.009 (3%) | 0.001 (0%) | 0.002 (1%) | 0.002 (1%) | 0 | 0.002 (1%) | 0.011 (4%) | 0 | 0 |
| small | glm | t6-glm-bh | 10 | 1e-3 | writer | 3 | 0.004 s | 33.1% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0.001 (38%) | 0 | 0 | 0.001 (20%) | 0 | 0 | 0.001 (13%) | 0 | 0 |
| small | glm | t6-glm-bh | 10 | 1e-300 | stages | 3 | 0.293 s | 12.7% ! | 0.051 (17%) | 0.001 (0%) | 0.201 (69%) | 0.009 (3%) | 0.014 (5%) | 0 | 0 | 0.001 (0%) | 0 | 0 | 0 | 0.002 (1%) | 0.010 (4%) | 0 | 0 |
| small | glm | t6-glm-bh | 10 | 1e-300 | writer | 3 | 0.001 s | 20.0% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| small | mlm | t6-mlm | 10 | 1 | stages | 3 | 0.811 s | 11.1% ! | 0.085 (10%) | 0.001 (0%) | 0.501 (62%) | 0.009 (1%) | 0.005 (1%) | 0 | 0.180 (22%) | 0.021 (3%) | 0 | 0 | 0 | 0.002 (0%) | 0.011 (1%) | 0.003 (0%) | 0 |
| small | mlm | t6-mlm | 10 | 1 | writer | 3 | 0.095 s | 4.4% | 0 | 0 | 0 | 0 | 0 | 0 | 0.090 (95%) | 0.004 (4%) | 0 | 0 | 0 | 0 | 0.001 (1%) | 0.002 (2%) | 0 |
| small | mlm | t6-mlm | 10 | 1e-3 | stages | 3 | 0.711 s | 15.6% ! | 0.084 (12%) | 0.001 (0%) | 0.583 (82%) | 0.009 (1%) | 0.005 (1%) | 0 | 0.008 (1%) | 0.006 (1%) | 0 | 0 | 0 | 0.002 (0%) | 0.011 (2%) | 0.001 (0%) | 0 |
| small | mlm | t6-mlm | 10 | 1e-3 | writer | 3 | 0.003 s | 56.5% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0.001 (32%) | 0.002 (56%) | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| small | mlm | t6-mlm | 10 | 1e-300 | stages | 3 | 0.673 s | 8.0% | 0.094 (14%) | 0.001 (0%) | 0.532 (79%) | 0.009 (1%) | 0.005 (1%) | 0 | 0.003 (1%) | 0.008 (1%) | 0 | 0 | 0 | 0.002 (0%) | 0.011 (2%) | 0.001 (0%) | 0 |
| small | mlm | t6-mlm | 10 | 1e-300 | writer | 3 | 0.003 s | 32.8% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0.001 (19%) | 0.002 (73%) | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| small | mlm | t6-mlm-bh | 10 | 1 | stages | 3 | 1.082 s | 15.6% ! | 0.083 (8%) | 0.001 (0%) | 0.503 (47%) | 0.010 (1%) | 0.017 (2%) | 0 | 0.355 (33%) | 0.001 (0%) | 0.027 (3%) | 0.071 (7%) | 0.001 (0%) | 0.002 (0%) | 0.011 (1%) | 0.006 (1%) | 0.005 (0%) |
| small | mlm | t6-mlm-bh | 10 | 1 | writer | 3 | 0.293 s | 6.6% | 0 | 0 | 0 | 0 | 0 | 0 | 0.227 (77%) | 0 | 0.007 (2%) | 0.056 (19%) | 0 | 0 | 0.002 (1%) | 0.005 (2%) | 0.004 (1%) |
| small | mlm | t6-mlm-bh | 10 | 1e-3 | stages | 3 | 0.652 s | 20.6% ! | 0.086 (13%) | 0.001 (0%) | 0.515 (79%) | 0.010 (1%) | 0.014 (2%) | 0 | 0.011 (2%) | 0.001 (0%) | 0.003 (0%) | 0.002 (0%) | 0 | 0.002 (0%) | 0.011 (2%) | 0 | 0 |
| small | mlm | t6-mlm-bh | 10 | 1e-3 | writer | 3 | 0.005 s | 34.0% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0.002 (44%) | 0 | 0.001 (15%) | 0.001 (16%) | 0 | 0 | 0 | 0 | 0 |
| small | mlm | t6-mlm-bh | 10 | 1e-300 | stages | 3 | 0.620 s | 32.3% ! | 0.086 (14%) | 0.001 (0%) | 0.492 (79%) | 0.009 (1%) | 0.014 (2%) | 0 | 0.003 (0%) | 0.001 (0%) | 0.001 (0%) | 0 | 0 | 0.002 (0%) | 0.011 (2%) | 0 | 0 |
| small | mlm | t6-mlm-bh | 10 | 1e-300 | writer | 3 | 0.002 s | 15.4% ! | 0 | 0 | 0 | 0 | 0 | 0 | 0.001 (30%) | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

## Writer-only replay

The replay with the median wall time. Allocation is the replaying thread's; the heap peak is the heap pools' (an upper bound, with the captured results in it); spill bytes are the temporary files'; peak RSS is the whole process's, run and capture included.

| Dataset | Analysis | Method | Threads | maxP | Replays | Median | Spread | Rows | Bytes | Rows/s | MiB/s | Alloc MiB | GCs | GC time | Heap peak MiB | Spill bytes | Peak RSS |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| medium | fast-association | t6-fast | 10 | 1 | 3 | 0.462 s | 16.0% ! | 299952 | 18453825 | 648951.0 | 38.1 | 2129.0 | 0 | 0.000000 s | 2331.6 | 0 | 2909 MiB |
| medium | fast-association | t6-fast | 10 | 1e-3 | 3 | 0.004 s | 49.8% ! | 327 | 20599 | 88534.9 | 5.3 | 2.5 | 0 | 0.000000 s | 125.6 | 0 | 1544 MiB |
| medium | fast-association | t6-fast | 10 | 1e-300 | 3 | 0.000 s | 17.1% ! | 0 | 29 | 0.0 | 0.1 | 0.0 | 0 | 0.000000 s | 125.4 | 0 | 1532 MiB |
| medium | glm | t6-glm | 10 | 1 | 3 | 3.958 s | 5.0% | 1199253 | 104083701 | 302973.2 | 25.1 | 12887.5 | 1 | 0.002000 s | 10245.5 | 69379696 | 10144 MiB |
| medium | glm | t6-glm | 10 | 1e-3 | 3 | 0.015 s | 16.9% ! | 1422 | 123659 | 94908.1 | 7.9 | 16.1 | 0 | 0.000000 s | 145.4 | 79241 | 10608 MiB |
| medium | glm | t6-glm | 10 | 1e-300 | 3 | 0.001 s | 27.9% ! | 0 | 173 | 0.0 | 0.3 | 0.0 | 0 | 0.000000 s | 129.1 | 0 | 10550 MiB |
| medium | glm | t6-glm-bh | 10 | 1 | 3 | 8.613 s | 10.4% ! | 1799157 | 256416047 | 208898.7 | 28.4 | 26848.3 | 2 | 0.003000 s | 10670.6 | 168514922 | 10465 MiB |
| medium | glm | t6-glm-bh | 10 | 1e-3 | 3 | 0.018 s | 13.8% ! | 2134 | 304385 | 121143.3 | 16.5 | 32.6 | 0 | 0.000000 s | 175.0 | 199518 | 10453 MiB |
| medium | glm | t6-glm-bh | 10 | 1e-300 | 3 | 0.001 s | 13.2% ! | 0 | 2435 | 0.0 | 2.4 | 0.0 | 0 | 0.000000 s | 142.5 | 0 | 10567 MiB |
| medium | mlm | t6-mlm | 10 | 1 | 3 | 5.879 s | 3.1% | 1199256 | 114169401 | 203996.6 | 18.5 | 14960.3 | 1 | 0.002000 s | 10243.2 | 0 | 10338 MiB |
| medium | mlm | t6-mlm | 10 | 1e-3 | 3 | 0.011 s | 42.7% ! | 1320 | 185032 | 118960.9 | 15.9 | 18.8 | 0 | 0.000000 s | 147.2 | 0 | 11784 MiB |
| medium | mlm | t6-mlm | 10 | 1e-300 | 3 | 0.007 s | 22.2% ! | 51 | 64698 | 7554.9 | 9.1 | 2.4 | 0 | 0.000000 s | 130.9 | 0 | 10666 MiB |
| medium | mlm | t6-mlm-bh | 10 | 1 | 3 | 20.6 s | 6.9% | 1797951 | 358029089 | 87163.6 | 16.6 | 44905.8 | 4 | 0.028000 s | 10422.4 | 322942052 | 9671 MiB |
| medium | mlm | t6-mlm-bh | 10 | 1e-3 | 3 | 0.031 s | 15.7% ! | 1947 | 387861 | 62736.4 | 11.9 | 50.1 | 0 | 0.000000 s | 193.0 | 349050 | 12240 MiB |
| medium | mlm | t6-mlm-bh | 10 | 1e-300 | 3 | 0.004 s | 28.3% ! | 48 | 12132 | 12633.4 | 3.0 | 1.1 | 0 | 0.000000 s | 144.7 | 9805 | 10169 MiB |
| small | fast-association | t6-fast | 10 | 1 | 3 | 0.017 s | 21.3% ! | 8994 | 529897 | 517693.7 | 29.1 | 63.6 | 0 | 0.000000 s | 70.4 | 0 | 315 MiB |
| small | fast-association | t6-fast | 10 | 1e-3 | 3 | 0.001 s | 17.4% ! | 28 | 1701 | 28385.6 | 1.6 | 0.3 | 0 | 0.000000 s | 5.5 | 0 | 204 MiB |
| small | fast-association | t6-fast | 10 | 1e-300 | 3 | 0.000 s | 24.3% ! | 0 | 29 | 0.0 | 0.1 | 0.0 | 0 | 0.000000 s | 5.5 | 0 | 203 MiB |
| small | glm | t6-glm | 10 | 1 | 3 | 0.094 s | 6.6% | 35847 | 3007220 | 382149.2 | 30.6 | 388.5 | 0 | 0.000000 s | 404.9 | 2006373 | 622 MiB |
| small | glm | t6-glm | 10 | 1e-3 | 3 | 0.003 s | 44.8% ! | 104 | 8910 | 35035.5 | 2.9 | 1.2 | 0 | 0.000000 s | 5.8 | 5712 | 366 MiB |
| small | glm | t6-glm | 10 | 1e-300 | 3 | 0.000 s | 19.3% ! | 0 | 173 | 0.0 | 0.4 | 0.0 | 0 | 0.000000 s | 5.7 | 0 | 365 MiB |
| small | glm | t6-glm-bh | 10 | 1 | 3 | 0.167 s | 13.7% ! | 53835 | 7368292 | 322541.4 | 42.1 | 788.7 | 0 | 0.000000 s | 818.8 | 4878437 | 1003 MiB |
| small | glm | t6-glm-bh | 10 | 1e-3 | 3 | 0.004 s | 33.1% ! | 156 | 23696 | 39277.4 | 5.7 | 2.6 | 0 | 0.000000 s | 8.3 | 14093 | 385 MiB |
| small | glm | t6-glm-bh | 10 | 1e-300 | 3 | 0.001 s | 20.0% ! | 0 | 2421 | 0.0 | 3.6 | 0.0 | 0 | 0.000000 s | 6.1 | 0 | 363 MiB |
| small | mlm | t6-mlm | 10 | 1 | 3 | 0.095 s | 4.4% | 35850 | 3305402 | 376291.0 | 33.1 | 446.2 | 0 | 0.000000 s | 463.1 | 0 | 1020 MiB |
| small | mlm | t6-mlm | 10 | 1e-3 | 3 | 0.003 s | 56.5% ! | 101 | 25966 | 32604.8 | 8.0 | 1.8 | 0 | 0.000000 s | 6.0 | 0 | 544 MiB |
| small | mlm | t6-mlm | 10 | 1e-300 | 3 | 0.003 s | 32.8% ! | 9 | 17480 | 2946.5 | 5.5 | 0.6 | 0 | 0.000000 s | 6.0 | 0 | 559 MiB |
| small | mlm | t6-mlm-bh | 10 | 1 | 3 | 0.293 s | 6.6% | 53565 | 10096460 | 182827.6 | 32.9 | 1309.3 | 0 | 0.000000 s | 1343.3 | 9047392 | 1592 MiB |
| small | mlm | t6-mlm-bh | 10 | 1e-3 | 3 | 0.005 s | 34.0% ! | 144 | 29512 | 29322.4 | 5.7 | 3.8 | 0 | 0.000000 s | 8.4 | 24543 | 569 MiB |
| small | mlm | t6-mlm-bh | 10 | 1e-300 | 3 | 0.002 s | 15.4% ! | 6 | 3458 | 3501.5 | 1.9 | 0.3 | 0 | 0.000000 s | 6.4 | 1137 | 556 MiB |

## Reports with the stage profile on and off

Every measured run's SHA-256 of each report file: e2e (no profile) against stages (--stage-profile, the same paths), and the writer's run against its last replay. One hash per file means byte-identical.

| Dataset | Analysis | Method | Threads | maxP | Files | e2e = stages | Writer replay = run |
|---|---|---|---:|---:|---:|---|---|
| medium | fast-association | t6-fast | 10 | 1 | 1 | yes | yes |
| medium | fast-association | t6-fast | 10 | 1e-3 | 1 | yes | yes |
| medium | fast-association | t6-fast | 10 | 1e-300 | 1 | yes | yes |
| medium | glm | t6-glm | 10 | 1 | 2 | yes | yes |
| medium | glm | t6-glm | 10 | 1e-3 | 2 | yes | yes |
| medium | glm | t6-glm | 10 | 1e-300 | 2 | yes | yes |
| medium | glm | t6-glm-bh | 10 | 1 | 2 | yes | yes |
| medium | glm | t6-glm-bh | 10 | 1e-3 | 2 | yes | yes |
| medium | glm | t6-glm-bh | 10 | 1e-300 | 2 | yes | yes |
| medium | mlm | t6-mlm | 10 | 1 | 5 | yes | yes |
| medium | mlm | t6-mlm | 10 | 1e-3 | 5 | yes | yes |
| medium | mlm | t6-mlm | 10 | 1e-300 | 5 | yes | yes |
| medium | mlm | t6-mlm-bh | 10 | 1 | 2 | yes | yes |
| medium | mlm | t6-mlm-bh | 10 | 1e-3 | 2 | yes | yes |
| medium | mlm | t6-mlm-bh | 10 | 1e-300 | 2 | yes | yes |
| small | fast-association | t6-fast | 10 | 1 | 1 | yes | yes |
| small | fast-association | t6-fast | 10 | 1e-3 | 1 | yes | yes |
| small | fast-association | t6-fast | 10 | 1e-300 | 1 | yes | yes |
| small | glm | t6-glm | 10 | 1 | 2 | yes | yes |
| small | glm | t6-glm | 10 | 1e-3 | 2 | yes | yes |
| small | glm | t6-glm | 10 | 1e-300 | 2 | yes | yes |
| small | glm | t6-glm-bh | 10 | 1 | 2 | yes | yes |
| small | glm | t6-glm-bh | 10 | 1e-3 | 2 | yes | yes |
| small | glm | t6-glm-bh | 10 | 1e-300 | 2 | yes | yes |
| small | mlm | t6-mlm | 10 | 1 | 5 | yes | yes |
| small | mlm | t6-mlm | 10 | 1e-3 | 5 | yes | yes |
| small | mlm | t6-mlm | 10 | 1e-300 | 5 | yes | yes |
| small | mlm | t6-mlm-bh | 10 | 1 | 2 | yes | yes |
| small | mlm | t6-mlm-bh | 10 | 1e-3 | 2 | yes | yes |
| small | mlm | t6-mlm-bh | 10 | 1e-300 | 2 | yes | yes |
