"""Performance harness: same seeded instances for every solver, exactness cross-check,
work-based skipping, per-solver time budget, and growth-base fits."""
import math
import random
import time

from cnf import random_3cnf
from solvers import SOLVERS, predicted_log2_work

FAMILIES = {"threshold": 4.26, "sparse": 1.0}


def instances(family, n, reps, seed):
    rng = random.Random(f"{seed}-{family}-{n}")
    d = FAMILIES[family]
    return [random_3cnf(n, max(1, round(d * n)), rng) for _ in range(reps)]


def run_sweep(solvers, family, ns, reps=3, seed=0, max_log2_work=22.0, time_budget=10.0, reference="dpll"):
    """Returns rows {solver, family, n, mean_s, min_s, max_s, counts, ok, stats} plus skipped rows.
    A solver stops at the first n whose predicted work exceeds max_log2_work or whose mean time
    exceeds time_budget seconds."""
    rows, stopped = [], set()
    for n in ns:
        fs = instances(family, n, reps, seed)
        ref = [SOLVERS[reference](n, f)[0] for f in fs]
        for name in solvers:
            if name in stopped:
                continue
            work = max(predicted_log2_work(name, n, f) for f in fs)
            if work > max_log2_work:
                rows.append({"solver": name, "family": family, "n": n, "skipped": True,
                             "reason": f"predicted work 2^{work:.1f} > 2^{max_log2_work:g}"})
                stopped.add(name)
                continue
            times, counts, stats = [], [], None
            for f in fs:
                t0 = time.perf_counter()
                c, stats = SOLVERS[name](n, f)
                times.append(time.perf_counter() - t0)
                counts.append(c)
            mean = sum(times) / len(times)
            rows.append({"solver": name, "family": family, "n": n, "skipped": False, "mean_s": mean,
                         "min_s": min(times), "max_s": max(times), "counts": counts,
                         "ok": counts == ref, "log2_work": work, "stats": stats})
            if mean > time_budget:
                stopped.add(name)
    return rows


def fit_growth(rows, solver, family, min_seconds=1e-3):
    """Least-squares fit of log2(mean time) = a + b n over rows above the timer-noise floor.
    Returns (base = 2^b, number of points) or (None, k) with fewer than 3 points."""
    pts = [(r["n"], math.log2(r["mean_s"])) for r in rows
           if r["solver"] == solver and r["family"] == family and not r["skipped"] and r["mean_s"] >= min_seconds]
    if len(pts) < 3:
        return None, len(pts)
    mx = sum(x for x, _ in pts) / len(pts)
    my = sum(y for _, y in pts) / len(pts)
    b = sum((x - mx) * (y - my) for x, y in pts) / sum((x - mx) ** 2 for x, _ in pts)
    return 2 ** b, len(pts)
