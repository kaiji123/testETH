"""Performance benchmark of the runnable instantiations of both claimed algorithms against baselines.

    python3 perf_bench.py            # full sweep, writes perf_results.md / perf_results.json
    python3 perf_bench.py --quick    # small sweep (about 30 s)
"""
import itertools
import json
import random
import sys
import time

from anthropic_tests import B3, sigma
from harness import fit_growth, run_sweep

ALL = ["bruteforce", "dpll", "anthropic_level0", "openai_naive", "openai_split"]


def clique_level_benchmark(trials=3, seed=0):
    """Anthropic's one recursion level on the smallest grid (g = 2, K = 4 nodes, lambda = 3) with
    random integer node tables, versus level 0 (literal brute force over all 6 edge strings, 2^18)."""
    rng = random.Random(seed)
    xor = lambda a, b: tuple(i ^ j for i, j in zip(a, b))
    out = []
    for tr in range(trials):
        W = {k: {key: rng.randint(-3, 3) for key in itertools.product(B3, B3, B3)} for k in ("a", "a'", "b", "b'")}
        # level 0, literal: one 3-bit string per edge: p=a-a', q=b-b', r=a-b, s=a'-b', d1=a-b', d2=a'-b
        t0 = time.perf_counter()
        z0 = 0
        for p, q, r, s, d1, d2 in itertools.product(B3, repeat=6):
            z0 += W["a"][(p, r, d1)] * W["a'"][(p, s, d2)] * W["b"][(q, r, d2)] * W["b'"][(q, s, d1)]
        t_l0 = time.perf_counter() - t0
        # level 1: eight-square expansion (t = 1: terms A_0 = R, A_1 = C), each merged into 2 nodes
        t0 = time.perf_counter()
        T = {(x, y, r, s): sum(W["a"][(p, r, x)] * W["a'"][(p, s, y)] for p in B3)
             for x in B3 for y in B3 for r in B3 for s in B3}
        Bt = {(u, v, r, s): sum(W["b"][(q, r, u)] * W["b'"][(q, s, v)] for q in B3)
              for u in B3 for v in B3 for r in B3 for s in B3}
        L = {(x, u, p, q): sum(W["a"][(p, r, x)] * W["b"][(q, r, u)] for r in B3)
             for x in B3 for u in B3 for p in B3 for q in B3}
        Rt = {(y, v, p, q): sum(W["a'"][(p, s, y)] * W["b'"][(q, s, v)] for s in B3)
              for y in B3 for v in B3 for p in B3 for q in B3}
        zr = zc = 0
        for th, e1, e2 in itertools.product(B3, repeat=3):  # 9 edge bits per merged network
            zr += (sum(T[(x, y, e1, e2)] * sigma(x, y) for x in B3 for y in B3 if xor(x, y) == th) *
                   sum(Bt[(u, v, e1, e2)] * sigma(v, u) for u in B3 for v in B3 if xor(u, v) == th))
            zc += (sum(L[(x, u, e1, e2)] * sigma(x, u) for x in B3 for u in B3 if xor(x, u) == th) *
                   sum(Rt[(y, v, e1, e2)] * sigma(v, y) for y in B3 for v in B3 if xor(y, v) == th))
        z1 = (zr + zc) // 2
        t_l1 = time.perf_counter() - t0
        out.append({"trial": tr, "Z_level0": z0, "Z_level1": z1, "ok": z0 == z1 and (zr + zc) % 2 == 0,
                    "level0_s": t_l0, "level1_s": t_l1, "level0_edge_bits": 18, "level1_edge_bits": 9})
    return out


def main(quick=False):
    cfg = {
        "threshold": dict(ns=range(4, 23, 2) if not quick else range(4, 17, 2)),
        "sparse": dict(ns=range(4, 27, 2) if not quick else range(4, 19, 2)),
    }
    max_work = 20.0 if quick else 23.0
    budget = 3.0 if quick else 15.0
    rows = []
    for fam, c in cfg.items():
        print(f"family {fam}", file=sys.stderr)
        rows += run_sweep(ALL, fam, c["ns"], reps=3, max_log2_work=max_work, time_budget=budget)
        for r in rows:
            if r["family"] == fam and not r.get("_printed"):
                r["_printed"] = True
                print("  " + (f"{r['solver']:17s} n={r['n']:2d} SKIP {r['reason']}" if r["skipped"] else
                              f"{r['solver']:17s} n={r['n']:2d} {r['mean_s']:9.4f}s ok={r['ok']}"), file=sys.stderr)
    for r in rows:
        r.pop("_printed", None)
    fits = {fam: {s: fit_growth(rows, s, fam) for s in ALL} for fam in cfg}
    clique = clique_level_benchmark()
    out = {"rows": rows, "fits": fits, "clique_level": clique, "quick": quick}
    with open("perf_results.json", "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    write_md(out)
    print("wrote perf_results.md, perf_results.json", file=sys.stderr)
    return out


def write_md(o):
    L = ["# Performance benchmark: runnable instantiations of the two claimed ETH refutations", "",
         "`python3 perf_bench.py` — exact #3-SAT counting, mean of 3 seeded instances per size, pure Python, "
         "one core. All solvers are checked against DPLL on every instance (column ok).", "",
         "| solver | what it is |", "|---|---|",
         "| bruteforce | bit-parallel enumeration of 2^n assignments (baseline) |",
         "| dpll | DPLL counter with unit propagation (baseline) |",
         "| anthropic_level0 | Anthropic Algorithm 1 as it executes on any storable formula: level 0, 64 clusters, sum over edge strings |",
         "| openai_naive | OpenAI dial polynomial H(T) at deg+1 points, interpolated to T = 0 |",
         "| openai_split | OpenAI single-point scheme: split at T = 1 + all Taylor terms by inclusion–exclusion |", ""]
    for fam, dens in (("threshold", 4.26), ("sparse", 1.0)):
        L += [f"## Family `{fam}`: random 3-CNF, m = {dens}·n", "",
              "| solver | " + " | ".join(f"n={n}" for n in sorted({r['n'] for r in o['rows'] if r['family'] == fam})) + " |"]
        ns = sorted({r['n'] for r in o['rows'] if r['family'] == fam})
        L.append("|---|" + "---|" * len(ns))
        for s in ALL:
            cells = []
            for n in ns:
                r = next((r for r in o["rows"] if r["family"] == fam and r["solver"] == s and r["n"] == n), None)
                if r is None:
                    cells.append("")
                elif r["skipped"]:
                    cells.append("skip")
                else:
                    cells.append(f"{r['mean_s'] * 1000:.2f} ms" + ("" if r["ok"] else " ✗"))
            L.append(f"| {s} | " + " | ".join(cells) + " |")
        L += ["", "Fitted growth base (time ≈ c·base^n, points ≥ 1 ms): " + ", ".join(
            f"{s} **{b:.2f}^n** ({k} pts)" if b else f"{s} n/a ({k} pts)" for s, (b, k) in o["fits"][fam].items()), ""]
        sk = [r for r in o["rows"] if r["family"] == fam and r["skipped"]]
        if sk:
            L += ["Stopped: " + "; ".join(f"{r['solver']} at n={r['n']} ({r['reason']})" for r in sk), ""]
    L += ["## Anthropic: one recursion level vs level 0 on a (4, 3)-clique", "",
          "| trial | Z level 0 | Z level 1 | ok | level 0 (2^18 edge sums) | level 1 (2 terms × 2^9 edge sums) |",
          "|---|---|---|---|---|---|"]
    for c in o["clique_level"]:
        L.append(f"| {c['trial']} | {c['Z_level0']} | {c['Z_level1']} | {c['ok']} | {c['level0_s'] * 1000:.1f} ms | "
                 f"{c['level1_s'] * 1000:.1f} ms |")
    L += ["", "This instance is a recursion object with arbitrary integer tables, not a formula: the paper only "
          "reaches it from a formula once K_1 ≈ 7·10^29 clusters are available.", ""]
    with open("perf_results.md", "w") as fh:
        fh.write("\n".join(L))


if __name__ == "__main__":
    main(quick="--quick" in sys.argv)
