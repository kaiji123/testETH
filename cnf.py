"""Shared 3-CNF utilities: generator, brute-force counter, DPLL counter, Schöning.

A formula is a list of clauses; a clause is a tuple of nonzero ints (DIMACS style:
v means x_v, -v means NOT x_v), variables are 1..n.
"""
import random


def random_3cnf(n, m, rng):
    clauses = set()
    while len(clauses) < m:
        vs = rng.sample(range(1, n + 1), 3)
        clauses.add(tuple(sorted((v if rng.random() < 0.5 else -v) for v in vs)))
    return list(clauses)


def brute_force_count(n, clauses):
    """#SAT over all 2^n assignments, bit-parallel: bit i of a mask is assignment i."""
    full = (1 << (1 << n)) - 1
    var_mask = []
    for v in range(n):  # mask of assignments where x_{v+1} = 1
        block = (1 << (1 << v)) - 1          # 2^v zeros then 2^v ones, repeated
        pattern = block << (1 << v)
        period = 1 << (v + 1)
        m = pattern  # build by doubling
        width = period
        while width < (1 << n):
            m |= m << width
            width *= 2
        var_mask.append(m & full)
    sat = full
    for cl in clauses:
        c = 0
        for lit in cl:
            mk = var_mask[abs(lit) - 1]
            c |= mk if lit > 0 else full ^ mk
        sat &= c
        if not sat:
            return 0
    return sat.bit_count()


def dpll_count(n, clauses):
    """Exact #SAT by DPLL with unit propagation and free-variable counting."""
    def simplify(cls, lit):
        out = []
        for c in cls:
            if lit in c:
                continue
            if -lit in c:
                c = tuple(l for l in c if l != -lit)
                if not c:
                    return None
            out.append(c)
        return out

    def rec(cls, free):
        # unit propagation
        while True:
            unit = next((c[0] for c in cls if len(c) == 1), None)
            if unit is None:
                break
            cls = simplify(cls, unit)
            free.discard(abs(unit))
            if cls is None:
                return 0
        if not cls:
            return 1 << len(free)
        # branch on most frequent variable
        cnt = {}
        for c in cls:
            for l in c:
                cnt[abs(l)] = cnt.get(abs(l), 0) + 1
        v = max(cnt, key=cnt.get)
        total = 0
        for lit in (v, -v):
            s = simplify(cls, lit)
            if s is not None:
                total += rec(s, free - {v})
        return total

    return rec([tuple(c) for c in clauses], set(range(1, n + 1)))


def schoening(n, clauses, rng, max_tries=None):
    """Schöning's random walk (decision). Returns (satisfiable_found, tries)."""
    tries = 0
    limit = max_tries or int(20 * (4 / 3) ** n) + 10
    while tries < limit:
        tries += 1
        a = [None] + [rng.random() < 0.5 for _ in range(n)]
        for _ in range(3 * n):
            bad = [c for c in clauses if not any((a[abs(l)] if l > 0 else not a[abs(l)]) for l in c)]
            if not bad:
                return True, tries
            l = rng.choice(rng.choice(bad))
            a[abs(l)] = not a[abs(l)]
    return False, tries


if __name__ == "__main__":
    rng = random.Random(1)
    for n in range(4, 15):
        f = random_3cnf(n, int(4.26 * n), rng)
        a, b = brute_force_count(n, f), dpll_count(n, f)
        assert a == b, (n, a, b)
    print("cnf.py self-test OK: brute force == DPLL on n=4..14")
