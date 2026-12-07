"""Runnable #3-SAT counters for performance benchmarking.

Every solver has the signature  solve(n, clauses) -> (count, stats)  where stats is a dict of
work counters. All are exact; the harness checks them against each other.

Baselines
  bruteforce            bit-parallel enumeration of all 2^n assignments
  dpll                  DPLL with unit propagation and free-variable counting

Anthropic, "A 2^o(n) Time Algorithm for 3-SAT" (paper §2, §8 Algorithm 1)
  anthropic_level0(K)   what Algorithm 1 executes for any formula that fits in memory: the recursion
                        level is 0 (level 1 needs K_1 ~ 7e29 nodes), so Count() groups the clauses into
                        K clusters and Clique() at level 0 sums over the strings on the edges between
                        clusters. The paper's level-0 step count is 2^S, S = edge bits. This
                        implementation enumerates each shared variable once (2^B, B <= S), which is
                        never slower than the literal sum.
  (the one grid level, which needs a (K, lambda)-clique instance rather than a formula, is
   benchmarked separately in perf_bench.clique_level_benchmark)

OpenAI, "The Exponential Time Hypothesis Is False" — interpolation scheme as reconstructed in
Dias & Lima, arXiv:2611.00517 §3.10 (SECONDARY SOURCE; the design construction is not published)
  openai_naive          H(T) evaluated at deg+1 points by direct summation, then interpolated to T = 0
  openai_split          one evaluation point (T = 1) where the formula splits into 2 groups;
                        H(0) recovered from all Taylor coefficients at T = 1, each computed by
                        inclusion-exclusion over sets S of rewired occurrences, fixing the <= |S|
                        coupling variables and multiplying independent group sums. This is the
                        scheme's per-point structure with q = deg H (no measurement design).
"""
from fractions import Fraction
from itertools import product

from cnf import brute_force_count, dpll_count


# ---------------------------------------------------------------- baselines
def bruteforce(n, clauses):
    return brute_force_count(n, clauses), {"assignments": 1 << n}


def dpll(n, clauses):
    return dpll_count(n, clauses), {}


# ---------------------------------------------------------------- helpers
def _count_subformula(vars_, clauses, fixed):
    """#assignments of vars_ satisfying clauses, with other variables fixed by `fixed` (dict v->0/1).
    Bit-parallel over the 2^len(vars_) assignments."""
    k = len(vars_)
    size = 1 << k
    full = (1 << size) - 1
    pos = {v: i for i, v in enumerate(vars_)}
    masks = {}
    for v, i in pos.items():
        block = ((1 << (1 << i)) - 1) << (1 << i)
        m, width = block, 1 << (i + 1)
        while width < size:
            m |= m << width
            width *= 2
        masks[v] = m & full
    sat = full
    for cl in clauses:
        c = 0
        for lit in cl:
            v = abs(lit)
            if v in pos:
                c |= masks[v] if lit > 0 else full ^ masks[v]
            elif fixed[v] == (1 if lit > 0 else 0):
                c = full
                break
        sat &= c
        if not sat:
            return 0
    return sat.bit_count()


# ---------------------------------------------------------------- Anthropic level 0
def anthropic_level0(n, clauses, K=64):
    m = len(clauses)
    K = max(1, min(K, m))
    clusters = [clauses[i * m // K:(i + 1) * m // K] for i in range(K)]  # balanced, input order
    cvars = [sorted({abs(l) for c in cl for l in c}) for cl in clusters]
    where = {}
    for ci, vs in enumerate(cvars):
        for v in vs:
            where.setdefault(v, []).append(ci)
    shared = sorted(v for v, cs in where.items() if len(cs) > 1)
    edge_bits = sum(len(cs) - 1 for cs in where.values())  # chain edges, Fig. 1 of the paper
    sidx = {v: i for i, v in enumerate(shared)}
    # per cluster: table from its shared-variable values to its internal count (the W of the group)
    tables = []
    for ci in range(K):
        sh = [v for v in cvars[ci] if v in sidx]
        internal = [v for v in cvars[ci] if v not in sidx]
        tab = {}
        for vals in product((0, 1), repeat=len(sh)):
            tab[vals] = _count_subformula(internal, clusters[ci], dict(zip(sh, vals)))
        tables.append(([sidx[v] for v in sh], tab))
    total = 0
    for a in range(1 << len(shared)):
        p = 1
        for idxs, tab in tables:
            p *= tab[tuple((a >> i) & 1 for i in idxs)]
            if not p:
                break
        total += p
    occurring = len(where)
    return total << (n - occurring), {"clusters": K, "edge_bits_S": edge_bits, "shared_vars_B": len(shared),
                                      "paper_step_model_log2": edge_bits}


# ---------------------------------------------------------------- OpenAI scheme
def _rewiring(n, clauses):
    """Two variable groups; each clause joins the group with most of its variables; its other
    occurrences read (1-T) x_v + T x_w with w an own-group variable of the clause."""
    group = {v: 0 if v <= n // 2 else 1 for v in range(1, n + 1)}
    rew, cgroup = [], []
    for cl in clauses:
        gs = [group[abs(l)] for l in cl]
        g = max((0, 1), key=gs.count)
        w = next(abs(l) for l in cl if group[abs(l)] == g)
        rew.append({abs(l): w for l in cl if group[abs(l)] != g})
        cgroup.append(g)
    return group, rew, cgroup


def _H_at(n, clauses, rew, t):
    total = 0
    for bits in product((0, 1), repeat=n):
        x = (None,) + bits
        p = 1
        for cl, r in zip(clauses, rew):
            q = 1
            for lit in cl:
                v = abs(lit)
                val = x[v] if v not in r else (1 - t) * x[v] + t * x[r[v]]
                q *= val if lit < 0 else 1 - val
            p *= 1 - q
            if not p:
                break
        total += p
    return total


def openai_naive(n, clauses):
    _, rew, _ = _rewiring(n, clauses)
    deg = sum(len(r) for r in rew)  # deg H <= number of rewired occurrences
    pts = [(t, _H_at(n, clauses, rew, t)) for t in range(deg + 1)]
    # Lagrange value at T = 0 is just pts[0]; we still interpolate to mirror the scheme's work
    ts = [Fraction(t) for t, _ in pts]
    val = Fraction(0)
    for i, (ti, yi) in enumerate(pts):
        li = Fraction(1)
        for j, tj in enumerate(ts):
            if j != i:
                li *= (0 - tj) / (ti - tj)
        val += yi * li
    return int(val), {"points": deg + 1, "full_sums": deg + 1, "assignments": (deg + 1) << n}


def openai_split(n, clauses):
    """H(0) = sum over subsets S of rewired occurrences of
         sum_x prod_e term_e(S, x),
    term_e = [S∩e = ∅] - prod_{i in e} (i in S ? -beta_i : 1 - alpha_i),
    where occurrence i reads alpha_i + s*beta_i with s = 1 - T (s = 1 at T = 0).
    For fixed S only the variables v of occurrences in S couple the groups; fix them, then the
    two groups are summed independently (the split at T = 1)."""
    group, rew, cgroup = _rewiring(n, clauses)
    occ = [(e, v, w) for e, r in enumerate(rew) for v, w in r.items()]
    gvars = [[v for v in range(1, n + 1) if group[v] == g] for g in (0, 1)]
    gcl = [[e for e in range(len(clauses)) if cgroup[e] == g] for g in (0, 1)]
    terms = 0
    total = 0
    for smask in range(1 << len(occ)):
        S = {(occ[i][0], occ[i][1]) for i in range(len(occ)) if smask >> i & 1}
        V = sorted({v for _, v in S})
        for vvals in product((0, 1), repeat=len(V)):
            fixed = dict(zip(V, vvals))
            prod_groups = 1
            for g in (0, 1):
                free = [v for v in gvars[g] if v not in fixed]
                s = 0
                for bits in product((0, 1), repeat=len(free)):
                    x = dict(fixed)
                    x.update(zip(free, bits))
                    p = 1
                    for e in gcl[g]:
                        cl, r = clauses[e], rew[e]
                        any_s = False
                        q = 1
                        for lit in cl:
                            v = abs(lit)
                            if (e, v) in S:          # differentiated: reads beta, couples groups
                                any_s = True
                                xv, xw = x[v], x[r[v]]
                                q *= -((xv - xw) if lit > 0 else (xw - xv))
                            else:                    # reads alpha: own-group variable only
                                xi = x[r[v]] if v in r else x[v]
                                q *= 1 - (xi if lit > 0 else 1 - xi)
                        p *= (0 if any_s else 1) - q
                        if not p:
                            break
                    s += p
                prod_groups *= s
                if not prod_groups:
                    break
                terms += 1
            total += prod_groups
    return total, {"rewired_occurrences": len(occ), "subsets": 1 << len(occ), "group_sums": terms}


SOLVERS = {
    "bruteforce": bruteforce,
    "dpll": dpll,
    "anthropic_level0": anthropic_level0,
    "openai_naive": openai_naive,
    "openai_split": openai_split,
}


# ---------------------------------------------------------------- work prediction (to skip infeasible runs)
def predicted_log2_work(name, n, clauses):
    """log2 of the dominant enumeration each solver will do on this instance."""
    import math
    m = len(clauses)
    if name == "bruteforce":
        return n
    if name == "dpll":
        return 0.0  # no closed form; bounded by the harness's time budget instead
    if name == "anthropic_level0":
        K = max(1, min(64, m))
        clusters = [clauses[i * m // K:(i + 1) * m // K] for i in range(K)]
        where = {}
        for ci, cl in enumerate(clusters):
            for v in {abs(l) for c in cl for l in c}:
                where.setdefault(v, set()).add(ci)
        return sum(1 for cs in where.values() if len(cs) > 1)
    _, rew, _ = _rewiring(n, clauses)
    R = sum(len(r) for r in rew)
    if name == "openai_naive":
        return n + math.log2(R + 1)
    if name == "openai_split":
        return R + n / 2
    raise KeyError(name)
