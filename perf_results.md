# Performance benchmark: runnable instantiations of the two claimed ETH refutations

`python3 perf_bench.py` — exact #3-SAT counting, mean of 3 seeded instances per size, pure Python, one core. All solvers are checked against DPLL on every instance (column ok).

| solver | what it is |
|---|---|
| bruteforce | bit-parallel enumeration of 2^n assignments (baseline) |
| dpll | DPLL counter with unit propagation (baseline) |
| anthropic_level0 | Anthropic Algorithm 1 as it executes on any storable formula: level 0, 64 clusters, sum over edge strings |
| openai_naive | OpenAI dial polynomial H(T) at deg+1 points, interpolated to T = 0 |
| openai_split | OpenAI single-point scheme: split at T = 1 + all Taylor terms by inclusion–exclusion |

## Family `threshold`: random 3-CNF, m = 4.26·n

| solver | n=4 | n=6 | n=8 | n=10 | n=12 | n=14 | n=16 | n=18 | n=20 | n=22 |
|---|---|---|---|---|---|---|---|---|---|---|
| bruteforce | 0.00 ms | 0.01 ms | 0.01 ms | 0.02 ms | 0.04 ms | 0.09 ms | 0.30 ms | 1.38 ms | 5.08 ms | 21.68 ms |
| dpll | 0.02 ms | 0.04 ms | 0.06 ms | 0.08 ms | 0.13 ms | 0.15 ms | 0.32 ms | 0.32 ms | 0.44 ms | 0.61 ms |
| anthropic_level0 | 0.11 ms | 0.23 ms | 0.58 ms | 1.96 ms | 8.12 ms | 30.17 ms | 125.76 ms | 483.21 ms | 1814.82 ms | 6698.00 ms |
| openai_naive | 0.98 ms | 4.58 ms | 19.65 ms | 91.30 ms | 475.78 ms | 1770.29 ms | 8104.08 ms | skip |  |  |
| openai_split | 2000.69 ms | skip |  |  |  |  |  |  |  |  |

Fitted growth base (time ≈ c·base^n, points ≥ 1 ms): bruteforce **1.99^n** (3 pts), dpll n/a (0 pts), anthropic_level0 **1.97^n** (7 pts), openai_naive **2.12^n** (6 pts), openai_split n/a (1 pts)

Stopped: openai_split at n=6 (predicted work 2^28.0 > 2^23); openai_naive at n=18 (predicted work 2^24.0 > 2^23)

## Family `sparse`: random 3-CNF, m = 1.0·n

| solver | n=4 | n=6 | n=8 | n=10 | n=12 | n=14 | n=16 | n=18 | n=20 | n=22 | n=24 | n=26 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| bruteforce | 0.00 ms | 0.00 ms | 0.01 ms | 0.01 ms | 0.02 ms | 0.04 ms | 0.12 ms | 0.52 ms | 2.02 ms | 8.13 ms | skip |  |
| dpll | 0.01 ms | 0.01 ms | 0.02 ms | 0.06 ms | 0.09 ms | 0.19 ms | 0.21 ms | 0.54 ms | 0.78 ms | 1.71 ms | 1.96 ms | 5.46 ms |
| anthropic_level0 | 0.04 ms | 0.07 ms | 0.17 ms | 1.45 ms | 3.39 ms | 14.02 ms | 23.91 ms | 61.07 ms | 146.52 ms | 866.57 ms | 2940.83 ms | 7328.32 ms |
| openai_naive | 0.09 ms | 0.38 ms | 2.27 ms | 11.05 ms | 53.64 ms | 281.09 ms | 1430.49 ms | 6551.43 ms | skip |  |  |  |
| openai_split | 0.13 ms | 0.83 ms | 9.95 ms | 47.11 ms | 359.63 ms | 3604.06 ms | 25888.10 ms |  |  |  |  |  |

Fitted growth base (time ≈ c·base^n, points ≥ 1 ms): bruteforce n/a (2 pts), dpll **1.34^n** (3 pts), anthropic_level0 **1.71^n** (9 pts), openai_naive **2.23^n** (6 pts), openai_split **2.73^n** (5 pts)

Stopped: openai_naive at n=20 (predicted work 2^24.2 > 2^23); bruteforce at n=24 (predicted work 2^24.0 > 2^23)

## Anthropic: one recursion level vs level 0 on a (4, 3)-clique

| trial | Z level 0 | Z level 1 | ok | level 0 (2^18 edge sums) | level 1 (2 terms × 2^9 edge sums) |
|---|---|---|---|---|---|
| 0 | 4255 | 4255 | True | 51.4 ms | 64.6 ms |
| 1 | -7125 | -7125 | True | 51.5 ms | 64.4 ms |
| 2 | -4972 | -4972 | True | 51.2 ms | 64.5 ms |

This instance is a recursion object with arbitrary integer tables, not a formula: the paper only reaches it from a formula once K_1 ≈ 7·10^29 clusters are available.
