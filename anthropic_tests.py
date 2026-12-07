"""Exact checks of the core of Anthropic's "A 2^o(n) Time Algorithm for 3-SAT".

A1  eight-square identity (eq. 12) at all 4096 settings
A2  block identity 2^t [x=v][y=u] = A_0 + ... + A_t  (eq. 19/20), t = 1, 2
A3  bit cost of A_i after merging (eq. 21): rank of A_i as a (top row) x (bottom row) matrix
A4  formula -> network value Z (eq. 2) equals #SAT
A5  one level of grid-and-merge on a 2x2 grid: the merged 2-node networks, which carry fewer
    bits on their edge, give the same Z
A6  the parameters (eq. 38): how large the first non-brute-force level is
"""
import itertools
import random
from fractions import Fraction

from cnf import brute_force_count, random_3cnf

B3 = list(itertools.product((0, 1), repeat=3))


def phi(p, q):
    s = sum(p[k] * q[kk] for k in range(3) for kk in range(3) if k <= kk)
    s += q[0] * p[1] * p[2] + p[0] * q[1] * p[2] + p[0] * p[1] * q[2]
    return s & 1


def sigma(p, q):
    return -1 if phi(p, q) else 1


def xor0(*blocks):
    return all((a ^ b ^ c ^ d) == 0 for a, b, c, d in zip(*blocks))


def R(x, y, u, v):  # row choice
    return xor0(x, y, u, v) * sigma(x, y) * sigma(v, u)


def C(x, y, u, v):  # column choice
    return xor0(x, y, u, v) * sigma(x, u) * sigma(v, y)


def A(i, xs, ys, us, vs):
    """A_i: coefficient of tau^i in prod_j (R_j + tau C_j), strings given as lists of 3-bit blocks."""
    poly = [1]
    for x, y, u, v in zip(xs, ys, us, vs):
        r, c = R(x, y, u, v), C(x, y, u, v)
        new = [0] * (len(poly) + 1)
        for k, a in enumerate(poly):
            new[k] += a * r
            new[k + 1] += a * c
        poly = new
    return poly[i]


def rank(rows):
    """Exact rank over Q by Fraction Gaussian elimination."""
    M = [[Fraction(v) for v in r] for r in rows]
    rk, cols = 0, len(M[0]) if M else 0
    for c in range(cols):
        piv = next((r for r in range(rk, len(M)) if M[r][c] != 0), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        for r in range(len(M)):
            if r != rk and M[r][c] != 0:
                f = M[r][c] / M[rk][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[rk])]
        rk += 1
    return rk


def a1_eight_square():
    bad = sum(2 * (x == v) * (y == u) != R(x, y, u, v) + C(x, y, u, v)
              for x, y, u, v in itertools.product(B3, repeat=4))
    return {"test": "A1 eight-square identity", "cases": 4096, "failures": bad, "pass": bad == 0}


def a2_block_identity(rng, samples=20000):
    out = []
    # t = 1: exhaustive. t = 2: exhaustive would be 2^24; use all equal-pairs plus random samples
    for t in (1, 2):
        bad = n = 0
        if t == 1:
            it = (([x], [y], [u], [v]) for x, y, u, v in itertools.product(B3, repeat=4))
        else:
            def gen():
                for _ in range(samples):
                    xs = [rng.choice(B3) for _ in range(t)]
                    ys = [rng.choice(B3) for _ in range(t)]
                    mode = rng.random()
                    vs = list(xs) if mode < 0.5 else [rng.choice(B3) for _ in range(t)]
                    us = list(ys) if mode < 0.75 else [rng.choice(B3) for _ in range(t)]
                    yield xs, ys, us, vs
            it = gen()
        for xs, ys, us, vs in it:
            n += 1
            lhs = 2 ** t * (xs == vs) * (ys == us)
            rhs = sum(A(i, xs, ys, us, vs) for i in range(t + 1))
            bad += lhs != rhs
        out.append({"test": f"A2 block identity t={t}", "cases": n, "failures": bad, "pass": bad == 0})
    return out


def a3_costs():
    """t = 1. Rows merged: top row holds (x, y), bottom row holds (u, v).
    Columns merged: left column holds (x, u), right column holds (y, v).
    Claimed cost (eq. 21, without the t index bits, which are 0 here since C(1,i) = 1):
    A_0 = R: 3 bits by rows, 6 by columns; A_1 = C: 6 by rows, 3 by columns. Sum 9 per block < 12."""
    res, measured = [], {}
    claimed = {(0, "rows"): 3, (0, "cols"): 6, (1, "rows"): 6, (1, "cols"): 3}
    for i in (0, 1):
        for merge in ("rows", "cols"):
            if merge == "rows":
                mat = [[A(i, [x], [y], [u], [v]) for u in B3 for v in B3] for x in B3 for y in B3]
            else:
                mat = [[A(i, [x], [y], [u], [v]) for y in B3 for v in B3] for x in B3 for u in B3]
            rk = rank(mat)
            bits = (rk - 1).bit_length()  # ceil(log2 rank)
            measured[(i, merge)] = bits
            res.append({"test": f"A3 cost of A_{i}, {merge} merged", "rank": rk,
                        "bits_needed>=": bits, "claimed_bits": claimed[(i, merge)],
                        "pass": bits <= claimed[(i, merge)]})
    for i in (0, 1):
        s = measured[(i, "rows")] + measured[(i, "cols")]
        res.append({"test": f"A3 rows-cost + cols-cost of A_{i} (claim <= 11t = 11; diagonals were 12)",
                    "measured_sum": s, "pass": s <= 11})
    return res


def network_value(n, clauses):
    """Z of eq. (2): one node per clause with local copies of its variables; consecutive
    occurrences of a variable are joined by an equality edge (chain, Fig. 1)."""
    m = len(clauses)
    occ = {}
    for a, cl in enumerate(clauses):
        for pos, lit in enumerate(cl):
            occ.setdefault(abs(lit), []).append((a, pos))
    edges = [(ch[i], ch[i + 1]) for ch in occ.values() for i in range(len(ch) - 1)]
    # Z = sum over all local copies z_a in {0,1}^3 of prod W_a prod Psi. Do it as a DP clause by
    # clause (still exponential): state = dict of open copies needed by later edges.
    total = 0
    for z in itertools.product(B3, repeat=m):
        if not all(any((z[a][p] == 1) == (lit > 0) for p, lit in enumerate(cl)) for a, cl in enumerate(clauses)):
            continue
        if all(z[a][p] == z[b][q] for (a, p), (b, q) in edges):
            total += 1
    return total, len(edges)


def a4_network(rng):
    out = []
    for n, m in ((5, 4), (6, 5), (7, 6)):
        f = random_3cnf(n, m, rng)
        occurring = sorted({abs(l) for c in f for l in c})
        # Z counts assignments of occurring variables only (paper §2.1); scale for comparison
        z, ne = network_value(n, f)
        bf = brute_force_count(n, f)
        out.append({"test": f"A4 network Z == #SAT (n={n}, m={m})", "Z*2^(n-occ)": z << (n - len(occurring)),
                    "bruteforce": bf, "edge_bits": ne, "pass": (z << (n - len(occurring))) == bf})
    return out


def a5_one_level(rng, trials=3):
    """2x2 grid, lambda = 3. Nodes a=(0,0), a'=(0,1), b=(1,0), b'=(1,1).
    Side edges: p=a-a', q=b-b' (rows), r=a-b, s=a'-b' (columns). Diagonals: a-b', a'-b,
    with copies x=z_a(b'), v=z_b'(a), y=z_a'(b), u=z_b(a').
    W tables are arbitrary integers (the recursion allows negative values)."""
    out = []
    for tr in range(trials):
        W = {k: {key: rng.randint(-3, 3) for key in itertools.product(B3, B3, B3)} for k in ("a", "a'", "b", "b'")}
        # W_a(p, r, x), W_a'(p, s, y), W_b(q, r, u), W_b'(q, s, v)
        def top(x, y, r, s):
            return sum(W["a"][(p, r, x)] * W["a'"][(p, s, y)] for p in B3)

        def bot(u, v, r, s):
            return sum(W["b"][(q, r, u)] * W["b'"][(q, s, v)] for q in B3)

        def left(x, u, p, q):
            return sum(W["a"][(p, r, x)] * W["b"][(q, r, u)] for r in B3)

        def right(y, v, p, q):
            return sum(W["a'"][(p, s, y)] * W["b'"][(q, s, v)] for s in B3)

        T = {(x, y, r, s): top(x, y, r, s) for x in B3 for y in B3 for r in B3 for s in B3}
        Bt = {(u, v, r, s): bot(u, v, r, s) for u in B3 for v in B3 for r in B3 for s in B3}
        # direct: diagonals are equality tests, x = v, y = u: 6 bits on diagonals + 6 on column edges
        Z = sum(T[(x, y, r, s)] * Bt[(y, x, r, s)] for x in B3 for y in B3 for r in B3 for s in B3)

        # row network for the R term: edge bits theta (3) + r, s (6) = 9 bits.
        xor = lambda a, b: tuple(i ^ j for i, j in zip(a, b))
        ZR = 0
        for th in B3:
            for r in B3:
                for s in B3:
                    f = sum(T[(x, y, r, s)] * sigma(x, y) for x in B3 for y in B3 if xor(x, y) == th)
                    fp = sum(Bt[(u, v, r, s)] * sigma(v, u) for u in B3 for v in B3 if xor(u, v) == th)
                    ZR += f * fp
        # column network for the C term: edge bits theta (3) + p, q (6) = 9 bits.
        L = {(x, u, p, q): left(x, u, p, q) for x in B3 for u in B3 for p in B3 for q in B3}
        Rt = {(y, v, p, q): right(y, v, p, q) for y in B3 for v in B3 for p in B3 for q in B3}
        ZC = 0
        for th in B3:
            for p in B3:
                for q in B3:
                    f = sum(L[(x, u, p, q)] * sigma(x, u) for x in B3 for u in B3 if xor(x, u) == th)
                    fp = sum(Rt[(y, v, p, q)] * sigma(v, y) for y in B3 for v in B3 if xor(y, v) == th)
                    ZC += f * fp
        ok = 2 * Z == ZR + ZC
        out.append({"test": f"A5 one grid level, 2x2, random integer W (trial {tr})", "Z_direct": Z,
                    "(Z_row+Z_col)/2": Fraction(ZR + ZC, 2), "bits_between_halves_before": 12,
                    "bits_after_merge": 9, "pass": ok})
    return out


def a6_parameters():
    import math
    lk, e, rho = math.log10(64), 0.5, 11 / 12   # track log10 K_l (K_l itself explodes)
    rows = []
    for l in range(6):
        rows.append({"level": l, "log10_K_l": round(lk, 1), "e_l": round(e, 4)})
        inv_k = 10 ** -lk
        e = (rho + 2 * inv_k) * e + 2 * inv_k
        lk = math.log10(9) + 16 * lk          # K_{l+1} = 9 K_l^16
    return rows


def run(seed=0):
    rng = random.Random(seed)
    results = [a1_eight_square()] + a2_block_identity(rng) + a3_costs() + a4_network(rng) + a5_one_level(rng)
    return results, a6_parameters()


if __name__ == "__main__":
    res, params = run()
    for r in res:
        print(("PASS " if r["pass"] else "FAIL ") + str(r))
    print("\nlevel parameters (eq. 38):")
    for p in params:
        print(p)
