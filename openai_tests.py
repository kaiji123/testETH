"""Exact checks of the interpolation ("clause-product") scheme of OpenAI's
"The Exponential Time Hypothesis Is False", as reconstructed by Dias & Lima (arXiv:2611.00517, §3.10).
SECONDARY SOURCE: the preprint itself was not available to us.

O1  worked example: H(T) = 5 - 2T for (x1 v x2) & (x2 v x3)
O2  H(0) = #F for a random 3-CNF with a 2-group rewiring
O3  at T = 1 the formula splits: H(1) = (group-1 sum) * (group-2 sum)
O4  Taylor/Hermite recovery of H(0) from derivatives at T = 1 needs all deg H of them;
    report deg H against n (the "Taylor data" cost of the scheme)
"""
import random
from fractions import Fraction
from itertools import product

from cnf import brute_force_count, random_3cnf


def clause_value(cl, reads, x, t):
    """phi_e = 1 - prod(1 - lit), where each input is a blend (1-t) x_v + t x_w."""
    prod_ = 1
    for lit in cl:
        v = abs(lit)
        w = reads.get(v)
        val = x[v] if w is None else (1 - t) * x[v] + t * x[w]
        lv = val if lit > 0 else 1 - val
        prod_ *= (1 - lv)
    return 1 - prod_


def H(n, clauses, rewire, t, assignments=None):
    """rewire[e] = {v: w}: clause e reads (1-T)x_v + T x_w instead of x_v."""
    total = 0
    for bits in assignments or product((0, 1), repeat=n):
        x = (None,) + bits
        p = 1
        for e, cl in enumerate(clauses):
            p *= clause_value(cl, rewire[e], x, t)
            if p == 0:
                break
        total += p
    return total


def interpolate(points):
    """Exact polynomial coefficients (low->high) through (t, y) points, via Newton divided differences."""
    ts = [Fraction(t) for t, _ in points]
    coef = [Fraction(y) for _, y in points]
    k = len(ts)
    for j in range(1, k):
        for i in range(k - 1, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) / (ts[i] - ts[i - j])
    poly = [Fraction(0)] * k
    for i in range(k - 1, -1, -1):  # Horner on Newton form
        new = [Fraction(0)] * k
        for d in range(k - 1):
            new[d + 1] += poly[d]
            new[d] -= ts[i] * poly[d]
        new[0] += coef[i]
        poly = new
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


def taylor_at(poly, a):
    """Coefficients c_j = H^(j)(a)/j!  (shift the polynomial to center a)."""
    c = list(poly)
    n = len(c)
    for i in range(n):
        for j in range(n - 2, i - 1, -1):
            c[j] += a * c[j + 1]
    return c


def o1_worked_example():
    cl = [(1, 2), (2, 3)]
    rew = [{}, {2: 3}]
    pts = [(t, H(3, cl, rew, t)) for t in range(3)]
    poly = interpolate(pts)
    return {"test": "O1 worked example H(T)", "H(T)_coeffs": [str(c) for c in poly],
            "expected": ["5", "-2"], "H(0)": pts[0][1], "pass": [int(c) for c in poly] == [5, -2]}


def make_rewiring(n, clauses):
    """Two groups of variables; each clause joins the group holding most of its variables and its
    out-of-group occurrences are rewired to a variable of its own group."""
    group = {v: 0 if v <= n // 2 else 1 for v in range(1, n + 1)}
    rewire, cgroup, nrew = [], [], 0
    for cl in clauses:
        gs = [group[abs(l)] for l in cl]
        g = max((0, 1), key=gs.count)
        anchor = next(abs(l) for l in cl if group[abs(l)] == g)
        r = {abs(l): anchor for l in cl if group[abs(l)] != g}
        nrew += len(r)
        rewire.append(r)
        cgroup.append(g)
    return group, rewire, cgroup, nrew


def split_value_at_1(n, clauses, group, cgroup):
    """At T = 1 every clause reads only its own group: product of two independent sums."""
    res = 1
    for g in (0, 1):
        vs = [v for v in range(1, n + 1) if group[v] == g]
        cls = [cl for cl, cg in zip(clauses, cgroup) if cg == g]
        s = 0
        for bits in product((0, 1), repeat=len(vs)):
            x = dict(zip(vs, bits))
            ok = 1
            for cl in cls:
                # inputs from the other group were rewired to the clause's anchor variable
                anchor = next(abs(l) for l in cl if abs(l) in x)
                if not any((x.get(abs(l), x[anchor]) == 1) == (l > 0) for l in cl):
                    ok = 0
                    break
            s += ok
        res *= s
    return res


def o2_o3_o4(rng, sizes=((6, 12), (8, 16), (10, 22), (12, 26))):
    out = []
    for n, m in sizes:
        f = random_3cnf(n, m, rng)
        group, rew, cgroup, nrew = make_rewiring(n, f)
        assigns = list(product((0, 1), repeat=n))
        pts = [(t, H(n, f, rew, t, assigns)) for t in range(nrew + 1)]  # deg H <= #rewired occurrences
        poly = interpolate(pts)
        bf = brute_force_count(n, f)
        h1 = split_value_at_1(n, f, group, cgroup)
        tay = taylor_at(poly, 1)                      # c_j = H^(j)(1)/j!
        deg = len(poly) - 1
        rec = lambda q: sum(c * (-1) ** j for j, c in enumerate(tay[:q + 1]))  # H(0) from q derivatives
        min_q = next(q for q in range(deg + 1) if all(rec(qq) == bf for qq in range(q, deg + 1)))
        out.append({"test": f"O2-O4 n={n} m={m}", "#F": bf, "H(0)": pts[0][1], "H(1)_direct": pts[1][1],
                    "H(1)_split_product": h1, "rewired_occurrences": nrew, "deg_H": deg,
                    "derivatives_needed_at_T=1": min_q,
                    "pass": pts[0][1] == bf and h1 == pts[1][1] and rec(deg) == bf})
    return out


def run(seed=0):
    rng = random.Random(seed)
    return [o1_worked_example()] + o2_o3_o4(rng)


if __name__ == "__main__":
    for r in run():
        print(("PASS " if r["pass"] else "FAIL ") + str(r))
