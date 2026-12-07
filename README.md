# testETH — benchmarking the two claimed refutations of the Exponential Time Hypothesis

![tests](https://img.shields.io/badge/perf_tests-12%2F12_passing-2ea44f) ![python](https://img.shields.io/badge/python-3%2C_no_deps-blue) ![solvers](https://img.shields.io/badge/solvers-5-informational) ![openai](https://img.shields.io/badge/OpenAI_source-reconstructed-orange)

In October 2026 two preprints claimed that #3-SAT, and hence 3-SAT, can be solved in time 2^{o(n)},
which would make the Exponential Time Hypothesis (ETH) false:

* **Anthropic**: "A 2^o(n) Time Algorithm for 3-SAT" (Claude), github.com/anthropics/formal-math
* **OpenAI**: "The Exponential Time Hypothesis Is False" — reconstructed here from the critique
  by Dias & Lima, arXiv:2611.00517, because the preprint itself could not be loaded

This project runs the parts of each algorithm that can actually execute, times them as exact
#3-SAT solvers, and compares them with brute force and DPLL.

> **TL;DR.** Every runnable instantiation of both algorithms is exact, and every one is slower
> than brute force. On the hardest random 3-SAT (m = 4.26n), Anthropic's level 0 grows like
> **1.97^n** and is **~300× slower** than brute force at n = 22; OpenAI's naive form grows like
> **2.12^n**, and its split form cannot get past n = 4. Both papers' speed-ups only begin at
> astronomically large n (Anthropic: n > 10^10; OpenAI, per the critique: log₂(n+m) > 10^9),
> so no feasible benchmark can show them.

## Results

![Hard random 3-SAT](figures/fig1_threshold_times.svg)

![Sparse random 3-SAT](figures/fig2_sparse_times.svg)

![Fitted growth bases](figures/fig3_growth_bases.svg)

| family | solver | largest n | time | brute force at that n | growth |
|---|---|---|---|---|---|
| hard (4.26n) | DPLL | 22 | 0.6 ms | 21.7 ms | — |
| hard (4.26n) | Anthropic level 0 | 22 | 6.70 s | 21.7 ms | 1.97^n |
| hard (4.26n) | OpenAI naive | 16 | 8.10 s | 0.30 ms | 2.12^n |
| hard (4.26n) | OpenAI split | 4 | 2.00 s | <0.01 ms | — (2^R subsets, R ≈ 2.5n) |
| sparse (n) | Anthropic level 0 | 22 | 0.87 s | 8.1 ms | 1.71^n |
| sparse (n) | OpenAI naive | 18 | 6.55 s | 0.52 ms | 2.23^n |
| sparse (n) | OpenAI split | 16 | 25.9 s | 0.12 ms | 2.73^n |

### Anthropic: one recursion level

![One recursion level](figures/fig4_anthropic_one_level.svg)

The paper's eight-square step on the smallest grid gives the same value with half the edge bits
(18 → 9), but at this size it is slower (51 → 64 ms). Level 1 on a real formula needs
K₁ ≈ 7·10²⁹ clusters.

Full tables: [`perf_results.md`](perf_results.md).

## Solvers (`solvers.py`)

All are exact #3-SAT counters and are checked against DPLL on every instance.

| solver | source | what runs |
|---|---|---|
| `bruteforce` | baseline | bit-parallel enumeration of 2^n assignments |
| `dpll` | baseline | DPLL with unit propagation and free-variable counting |
| `anthropic_level0` | Anthropic §8, Algorithm 1 | what the algorithm executes on any storable formula: level 0, 64 clusters, sum over edge strings |
| `openai_naive` | OpenAI, via arXiv:2611.00517 | dial polynomial H(T) at deg+1 points, interpolated to T = 0 |
| `openai_split` | OpenAI, via arXiv:2611.00517 | split at T = 1, every Taylor term by inclusion–exclusion (no measurement design: not published) |

Instance families (`harness.py`): `threshold` (m = 4.26n, hardest random 3-SAT) and `sparse` (m = n),
3 seeded instances per size. A solver stops when its predicted work passes 2^23 or a size takes over 15 s.

## Tests (`test_perf.py`)

| group | checks |
|---|---|
| Exactness | every solver matches DPLL; Anthropic level 0 is exact for any cluster count |
| WorkModel | each solver does the enumeration its analysis predicts (edge bits, 2^R subsets, deg+1 sums) |
| Performance | each claimed instantiation is slower than brute force and fits a growth base > 1.3 |

A failing performance test would be a finding: a runnable instantiation beating the baseline.

## How to run

```
python3 -m unittest -v test_perf     # performance tests, ~15 s
python3 perf_bench.py --quick        # quick sweep, ~30 s
python3 perf_bench.py                # full sweep, a few minutes -> perf_results.md / .json
python3 make_figures.py              # figures/*.svg
python3 export_perf_data.py          # data for the results page
```

## Caveats

* Tiny sizes, pure Python, one core. This shows what runs today, not the papers' asymptotic claims,
  which are settled by checking the proofs and their Lean formalizations.
* The OpenAI solvers follow the critique's description; the preprint's headline bound uses a
  tensor-contraction proof that is not reproduced.
* Small-n growth fits are not asymptotic rates.

## Also in this folder

`PSEUDOCODE.md` (both algorithms), `bench.py`, `anthropic_tests.py`, `openai_tests.py`
(exact checks of the papers' algebraic identities).
