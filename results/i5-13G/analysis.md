# Scaling results

## 256 x 256, 3000 steps (0.1 M cells, 0.20 G cell-updates)

Sequential baseline T1 = **0.1298 s** (1514.7 MLUP/s)

Run-to-run spread (max-min)/min: median 20%, worst 107%.  **The noise floor is larger than most of the differences below; treat the ordering as unreliable and re-measure on an idle machine.**

| version | procs | threads | cores | time (s) | compute (s) | comm (s) | comm % | speedup | efficiency | MLUP/s |
|---|---|---|---|---|---|---|---|---|---|---|
| seq | 1 | 1 | 1 | 0.1298 | 0.1298 | 0.0000 | 0.0% | 1.00x | 100% | 1514.7 |
| omp | 1 | 8 | 8 | 0.1671 | 0.1671 | 0.0000 | 0.0% | 0.78x | 10% | 1176.4 |
| mpi | 4 | 1 | 4 | 0.0737 | 0.0622 | 0.0460 | 62.3% | 1.76x | 44% | 2667.2 |
| hybrid | 2 | 4 | 8 | 0.2012 | 0.1876 | 0.0279 | 13.9% | 0.65x | 8% | 977.0 |

### Karp-Flatt serial fraction

`e = (1/S - 1/p) / (1 - 1/p)`. An *e* that stays flat as cores are
added means a genuinely serial section is the limit; an *e* that
**grows** with core count means the limit is overhead -- here, memory
bandwidth -- not serial code.

| version | cores | S | e |
|---|---|---|---|
| mpi | 4 | 1.76x | 0.4239 |
| omp | 8 | 0.78x | 1.3286 |

Final max change reported: 7.270915e-03  (one value: every version agreed)

## 512 x 512, 800 steps (0.3 M cells, 0.21 G cell-updates)

Sequential baseline T1 = **0.1651 s** (1270.4 MLUP/s)

Run-to-run spread (max-min)/min: median 28%, worst 85%.  **The noise floor is larger than most of the differences below; treat the ordering as unreliable and re-measure on an idle machine.**

| version | procs | threads | cores | time (s) | compute (s) | comm (s) | comm % | speedup | efficiency | MLUP/s |
|---|---|---|---|---|---|---|---|---|---|---|
| seq | 1 | 1 | 1 | 0.1651 | 0.1651 | 0.0000 | 0.0% | 1.00x | 100% | 1270.4 |
| omp | 1 | 8 | 8 | 0.1210 | 0.1210 | 0.0000 | 0.0% | 1.36x | 17% | 1733.4 |
| mpi | 4 | 1 | 4 | 0.0785 | 0.0696 | 0.0455 | 57.9% | 2.10x | 53% | 2672.1 |
| hybrid | 2 | 4 | 8 | 0.1458 | 0.1381 | 0.0129 | 8.8% | 1.13x | 14% | 1438.8 |

### Karp-Flatt serial fraction

`e = (1/S - 1/p) / (1 - 1/p)`. An *e* that stays flat as cores are
added means a genuinely serial section is the limit; an *e* that
**grows** with core count means the limit is overhead -- here, memory
bandwidth -- not serial code.

| version | cores | S | e |
|---|---|---|---|
| mpi | 4 | 2.10x | 0.3006 |
| omp | 8 | 1.36x | 0.6947 |

Final max change reported: 3.630240e-02  (one value: every version agreed)

## 1024 x 1024, 200 steps (1.0 M cells, 0.21 G cell-updates)

Sequential baseline T1 = **0.2444 s** (858.0 MLUP/s)

Run-to-run spread (max-min)/min: median 18%, worst 23%.  **The noise floor is larger than most of the differences below; treat the ordering as unreliable and re-measure on an idle machine.**

| version | procs | threads | cores | time (s) | compute (s) | comm (s) | comm % | speedup | efficiency | MLUP/s |
|---|---|---|---|---|---|---|---|---|---|---|
| seq | 1 | 1 | 1 | 0.2444 | 0.2444 | 0.0000 | 0.0% | 1.00x | 100% | 858.0 |
| omp | 1 | 8 | 8 | 0.2779 | 0.2779 | 0.0000 | 0.0% | 0.88x | 11% | 754.6 |
| mpi | 4 | 1 | 4 | 0.1080 | 0.1049 | 0.0520 | 48.1% | 2.26x | 57% | 1941.0 |
| hybrid | 2 | 4 | 8 | 0.2675 | 0.2613 | 0.0187 | 7.0% | 0.91x | 11% | 784.0 |

### Karp-Flatt serial fraction

`e = (1/S - 1/p) / (1 - 1/p)`. An *e* that stays flat as cores are
added means a genuinely serial section is the limit; an *e* that
**grows** with core count means the limit is overhead -- here, memory
bandwidth -- not serial code.

| version | cores | S | e |
|---|---|---|---|
| mpi | 4 | 2.26x | 0.2561 |
| omp | 8 | 0.88x | 1.1566 |

Final max change reported: 1.261774e-01  (one value: every version agreed)

## 2048 x 2048, 50 steps (4.2 M cells, 0.21 G cell-updates)

Sequential baseline T1 = **0.3000 s** (699.0 MLUP/s)

Run-to-run spread (max-min)/min: median 10%, worst 13%.  Differences smaller than this are not results.

| version | procs | threads | cores | time (s) | compute (s) | comm (s) | comm % | speedup | efficiency | MLUP/s |
|---|---|---|---|---|---|---|---|---|---|---|
| seq | 1 | 1 | 1 | 0.3000 | 0.3000 | 0.0000 | 0.0% | 1.00x | 100% | 699.0 |
| omp | 1 | 8 | 8 | 0.3292 | 0.3292 | 0.0000 | 0.0% | 0.91x | 11% | 637.0 |
| mpi | 4 | 1 | 4 | 0.2557 | 0.2516 | 0.0795 | 31.1% | 1.17x | 29% | 820.3 |
| hybrid | 2 | 4 | 8 | 0.2835 | 0.2805 | 0.0100 | 3.5% | 1.06x | 13% | 739.7 |

### Karp-Flatt serial fraction

`e = (1/S - 1/p) / (1 - 1/p)`. An *e* that stays flat as cores are
added means a genuinely serial section is the limit; an *e* that
**grows** with core count means the limit is overhead -- here, memory
bandwidth -- not serial code.

| version | cores | S | e |
|---|---|---|---|
| mpi | 4 | 1.17x | 0.8029 |
| omp | 8 | 0.91x | 1.1111 |

Final max change reported: 4.785961e-01  (one value: every version agreed)

## 2048 x 2048, 500 steps (4.2 M cells, 2.10 G cell-updates)

Sequential baseline T1 = **2.6509 s** (791.1 MLUP/s)

Run-to-run spread (max-min)/min: median 10%, worst 27%.  Differences smaller than this are not results.

| version | procs | threads | cores | time (s) | compute (s) | comm (s) | comm % | speedup | efficiency | MLUP/s |
|---|---|---|---|---|---|---|---|---|---|---|
| seq | 1 | 1 | 1 | 2.6509 | 2.6509 | 0.0000 | 0.0% | 1.00x | 100% | 791.1 |
| omp | 1 | 1 | 1 | 2.7175 | 2.7175 | 0.0000 | 0.0% | 0.98x | 98% | 771.7 |
| omp | 1 | 2 | 2 | 2.5774 | 2.5774 | 0.0000 | 0.0% | 1.03x | 51% | 813.7 |
| omp | 1 | 4 | 4 | 2.4861 | 2.4861 | 0.0000 | 0.0% | 1.07x | 27% | 843.6 |
| omp | 1 | 6 | 6 | 2.4352 | 2.4352 | 0.0000 | 0.0% | 1.09x | 18% | 861.2 |
| omp | 1 | 8 | 8 | 2.3596 | 2.3596 | 0.0000 | 0.0% | 1.12x | 14% | 888.8 |
| mpi | 1 | 1 | 1 | 2.6639 | 2.6631 | 0.0005 | 0.0% | 1.00x | 100% | 787.2 |
| mpi | 2 | 1 | 2 | 2.3095 | 2.2957 | 0.0313 | 1.4% | 1.15x | 57% | 908.0 |
| mpi | 4 | 1 | 4 | 2.4320 | 2.4020 | 0.8525 | 35.1% | 1.09x | 27% | 862.3 |
| mpi | 6 | 1 | 6 | 2.3828 | 2.3031 | 1.2823 | 53.8% | 1.11x | 19% | 880.1 |
| mpi | 8 | 1 | 8 | 2.3866 | 2.1667 | 1.4506 | 60.8% | 1.11x | 14% | 878.7 |
| hybrid | 1 | 8 | 8 | 2.3913 | 2.3903 | 0.0006 | 0.0% | 1.11x | 14% | 877.0 |
| hybrid | 2 | 4 | 8 | 2.3849 | 2.3522 | 0.0758 | 3.2% | 1.11x | 14% | 879.4 |
| hybrid | 4 | 2 | 8 | 2.4024 | 2.2987 | 0.8840 | 36.8% | 1.10x | 14% | 873.0 |
| hybrid | 8 | 1 | 8 | 2.3822 | 2.2736 | 1.4408 | 60.5% | 1.11x | 14% | 880.4 |

### OpenMP schedule comparison (all at full thread count)

Every row of this grid costs the same, so there is no imbalance for a
dynamic schedule to correct -- only overhead for it to add.

| schedule | time (s) | vs best |
|---|---|---|
| `dynamic,8` | 2.5255 | 1.00x |
| `guided` | 2.5287 | 1.00x |
| `static` | 2.6998 | 1.07x |
| `static,1` | 3.6512 | 1.45x |

### Karp-Flatt serial fraction

`e = (1/S - 1/p) / (1 - 1/p)`. An *e* that stays flat as cores are
added means a genuinely serial section is the limit; an *e* that
**grows** with core count means the limit is overhead -- here, memory
bandwidth -- not serial code.

| version | cores | S | e |
|---|---|---|---|
| mpi | 2 | 1.15x | 0.7424 |
| mpi | 4 | 1.09x | 0.8899 |
| mpi | 6 | 1.11x | 0.8786 |
| mpi | 8 | 1.11x | 0.8860 |
| omp | 2 | 1.03x | 0.9445 |
| omp | 4 | 1.07x | 0.9171 |
| omp | 6 | 1.09x | 0.9024 |
| omp | 8 | 1.12x | 0.8744 |

Final max change reported: 4.839310e-02  (one value: every version agreed)

