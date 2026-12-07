# Pseudocode for the two claimed ETH refutations

Both papers claim a deterministic algorithm that counts satisfying assignments of a k-CNF (#k-SAT)
in time 2^{O(n log log n / sqrt(log n))} = 2^{o(n)}. If correct, the Exponential Time Hypothesis is false.

| | Anthropic ("Claude") | OpenAI |
|---|---|---|
| Title | *A 2^{o(n)} Time Algorithm for 3-SAT* | *The Exponential Time Hypothesis Is False* |
| Source used here | the paper itself (github.com/anthropics/formal-math, `eth/paper.pdf`), §2, §8 Algorithm 1 | **secondary only**: reconstruction in Dias & Lima, arXiv:2611.00517, §3.10 (the preprint PDF could not be loaded) |
| Core idea | sum-of-products on a clause graph, the eight-square identity to trade pairs of equality edges for cheaper "hyperedges", recursive merge on a grid | deform clause inputs with a dial T so the formula splits at chosen T, then recover the count at T = 0 by Hermite interpolation |
| Paper's own crossover | no improvement over 2^n unless n > 10^10 (bound in n), n > 10^10000 (m = 5n) | none stated; critique: certified bound ≥ 2^n unless log2(n+m) > 1.03·10^9 |

Notation: `[P]` is 1 if P is true, else 0. `⊕` is XOR. `log = log2`.

---

## 1. Anthropic / Claude — transcribed from §2 and §8 (Algorithm 1)

### 1.1 Constants (eq. 38)

```
K_0 = 64,   e_0 = 1/2,   ρ = 11/12
g_ℓ   = 3 · K_ℓ^8
K_ℓ+1 = g_ℓ^2 = 9 · K_ℓ^16
e_ℓ+1 = (ρ + 2/K_ℓ) · e_ℓ + 2/K_ℓ          # e_ℓ → 0, which is what refutes ETH
```

So K_1 = 9·64^16 ≈ 7·10^29 nodes. Any formula you can store has ℓ = 0 (brute force at level 0).

### 1.2 Eight-square identity (eq. 12), the one new algebraic ingredient

```
σ(p, q) = (-1)^φ(p,q),  p, q ∈ {0,1}^3
φ(p, q) = Σ_{k ≤ k'} p_k q_k'  +  q1 p2 p3 + p1 q2 p3 + p1 p2 q3

for all x, y, u, v ∈ {0,1}^3:
  2 [x = v][y = u] = [x⊕y⊕u⊕v = 0] · ( σ(x,y)σ(v,u)  +  σ(x,u)σ(v,y) )
                                       ─── row choice R ─  ─ column choice C ─
```

For λ-bit strings split into t = ⌈λ/3⌉ blocks (eq. 19, 20):

```
2^t [x = v][y = u] = Π_j (R_j + C_j) = A_0 + A_1 + … + A_t
A_i = coefficient of τ^i in Π_j (R_j + τ·C_j)        # "exactly i column choices"
cost of A_i: t + 3(t−i) + 6i bits (rows merged),  t + 6(t−i) + 3i bits (columns merged)
→ the two costs sum to 11t, versus 12t for the two diagonals before: the factor ρ = 11/12
```

### 1.3 The formula → network (eq. 2)

```
nodes   = clauses; node a has local copies z_a of its ≤ 3 variables
W_a(z_a)        = [clause a satisfied by z_a]
Ψ_{a,b}(z_a,z_b) = [shared variables agree]      # chain consecutive occurrences only
Z = Σ_z Π_a W_a(z_a) · Π_{a,b} Ψ_{a,b}(z_a,z_b)   = #satisfying assignments of the occurring variables
```

### 1.4 Algorithm 1 (verbatim structure, §8)

```
procedure #Sat(φ)                        # φ: 3-CNF on n variables
  for each Φ in Sparsify(φ, ε)           # count-preserving sparsification (Lemma 4)
      N_Φ ← 2^{n'} · Count(Φ)            # n' = variables of φ not occurring in Φ
  return Σ_Φ N_Φ

procedure Count(Φ)                       # Φ: 3-CNF with m clauses
  if m = 0: return 1
  choose level ℓ                          # first ℓ with K_ℓ ≥ 72/δ' and e_ℓ ≤ δ'/12
  return Network(ℓ, network of Φ on g_ℓ clusters)

procedure Network(ℓ, network on g_ℓ nodes)
  try all groupings into K_ℓ groups until one is good   # (G1),(G2) of Lemma 1: groups ≤ 2g/K nodes,
                                                         # every pair of groups shares ≤ L bits
  pad every inter-group edge to L bits
  W~_γ ← lazily-evaluated tables: sum over the group's internal strings
  return Clique(ℓ, L, (W~_γ))

procedure Clique(ℓ, λ, tables (W_w)_w of a (K_ℓ, λ)-clique)
  if ℓ = 0: return Σ over one λ-bit string per edge of Π_w W_w   # brute force
  place the K_ℓ = g^2 nodes on a g×g grid (g = g_{ℓ−1}); sum ← 0
  for each ι : Rectangles → {0, …, ⌈λ/3⌉}:               # (t+1)^{|R|} terms, poly in λ
      replace both diagonals of each rectangle r by A_{ι(r)}
      form the row network and the column network of ι  # g nodes each, same value Z_ι
      sum ← sum + Network(ℓ−1, whichever has fewer total bits U)
  return sum / 2^{⌈λ/3⌉·|R|}
```

Claimed recurrence: T_ℓ(S) ≤ (t+1)^{g^4/4} · 2^{5S/K_{ℓ−1}} · poly(λ) · T_{ℓ−1}(S'),
with S' ≤ (11/12 + 2/K_{ℓ−1}) S. So e_ℓ ≤ 1.12 · (11/12)^ℓ → 0.

---

## 2. OpenAI — reconstructed from Dias & Lima §3.10 (SECONDARY SOURCE)

The preprint's exact design construction, Hermite recovery formula and dynamic program were not
available to us. This reconstruction is the interpolation ("clause-product") scheme only. Per the
critique, the headline bound is proved by a different tensor-contraction argument (Appendix D of the
preprint) that is not reconstructed here.

```
φ_e(x)  = 1 − Π_{literals ℓ in e} (1 − ℓ(x))         # clause satisfaction polynomial
#F      = Σ_{x ∈ {0,1}^n} Π_e φ_e(x)                  # (1)

choose for each occurrence (e,v) a vector of polynomials P_{e,v}(T), deg ≤ R, with P_{e,v}(0) = e_v
H(T)    = Σ_x Π_e φ_e( ⟨P_{e,v}(T), x⟩ )_{v ∈ e}      # (2): H(0) = #F, deg H ≤ 3nR

procedure CountByInterpolation(F)
  reduce F to ≤ 3 occurrences per variable            # sparsify, OR-split, Tovey cycles
  choose points X and an (r, ε, D)-design at each t ∈ X:
      r groups of ≤ 2n/r variables, each clause assigned a group,
      ≤ 2εn integer measurement rows with |coeffs|_1 ≤ D;
      at t, each clause reads other groups only through measurements
  for each t ∈ X:
      for each value of all measurements (≤ (2D+1)^{2εn} combinations):
          evaluate H at t as a product of independent per-group sums      # 2^{2n/r} each
      compute derivatives H^(j)(t), j < q ≈ 3nR/|X|,
          by inclusion–exclusion over ≤ q variables                        # Σ_{j≤q} 2^j C(n,j)
  return H(0) by Hermite interpolation from {H^(j)(t)}_{t∈X, j<q}

parameters: r ≈ sqrt(log n)/(log log n)^2, |X| ≈ log n / log log n, R ≈ sqrt(log n),
            ε ≈ 1/(r log n), D ≤ (2n)^{1/128}
log2 cost per point = O( n [ (R/|X|) log(|X|/R) + ε log D + 1/r ] ) = O(n (log log n)^2 / sqrt(log n))
```

Worked example (critique §3.6): F = (x1 ∨ x2) ∧ (x2 ∨ x3), rewire clause 2's read of x2 to
(1−T)x2 + T·x3. Then H(T) = 5 − 2T, H(1) = 3·1 splits, and H(0) = H(1) − H'(1) = 5.

---

## 3. What can and cannot be tested at small n

* **Testable exactly:** every algebraic identity above (eight-square, A_i grouping and its bit costs,
  network value Z = #SAT, H(0) = #F, Hermite/Taylor recovery). These are the correctness core.
* **Not testable by timing:** the asymptotic speed-up. For Anthropic, the first non-brute-force level
  needs K_1 ≈ 7·10^29 nodes. For OpenAI, the design parameters are below 1 (no splitting) for every
  n < 10^{10}. At every runnable size, both algorithms reduce to brute force plus overhead.
  `bench.py` therefore benchmarks real solvers and evaluates each paper's *cost model* at real n.
