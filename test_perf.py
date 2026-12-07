"""Performance tests for the runnable instantiations of the two claimed ETH refutations.

    python3 -m unittest -v test_perf          # about 1 minute

Three kinds of test:
  * exactness     — a timing means nothing if the count is wrong
  * work model    — each solver does the enumeration its analysis says it does
  * performance   — measured time and growth at runnable sizes, against the baselines
A failing performance test is a finding, not a bug: it would mean a claimed algorithm's
runnable instantiation beat the baseline at these sizes.
"""
import random
import time
import unittest

from cnf import random_3cnf
from harness import fit_growth, instances, run_sweep
from perf_bench import clique_level_benchmark
from solvers import SOLVERS, _rewiring, predicted_log2_work


def timed(fn, *a, reps=3):
    best = float("inf")
    for _ in range(reps):
        t0 = time.perf_counter()
        r = fn(*a)
        best = min(best, time.perf_counter() - t0)
    return r, best


class Exactness(unittest.TestCase):
    def test_every_solver_matches_dpll(self):
        for fam, ns in (("threshold", (4, 6, 8, 10)), ("sparse", (4, 6, 8, 10, 12))):
            for n in ns:
                for f in instances(fam, n, 3, seed=11):
                    ref = SOLVERS["dpll"](n, f)[0]
                    for name, solve in SOLVERS.items():
                        if predicted_log2_work(name, n, f) > 18:
                            continue
                        with self.subTest(family=fam, n=n, solver=name):
                            self.assertEqual(solve(n, f)[0], ref)

    def test_anthropic_level0_any_cluster_count(self):
        rng = random.Random(5)
        for K in (1, 2, 4, 8, 64):
            f = random_3cnf(12, 40, rng)
            with self.subTest(K=K):
                self.assertEqual(SOLVERS["anthropic_level0"](12, f, K=K)[0], SOLVERS["dpll"](12, f)[0])


class WorkModel(unittest.TestCase):
    def test_anthropic_level0_enumerates_predicted_shared_vars(self):
        for f in instances("threshold", 14, 3, seed=2):
            _, st = SOLVERS["anthropic_level0"](14, f)
            self.assertEqual(st["shared_vars_B"], predicted_log2_work("anthropic_level0", 14, f))

    def test_anthropic_level0_edge_bits_at_least_n_at_threshold(self):
        """Paper's step model for level 0 is 2^S with S the edge bits; at density 4.26 with 64
        clusters, S >= n, so the paper's own level-0 cost is no better than brute force."""
        for n in (10, 12, 14):
            for f in instances("threshold", n, 3, seed=3):
                occurring = len({abs(l) for c in f for l in c})
                _, st = SOLVERS["anthropic_level0"](n, f)
                with self.subTest(n=n):
                    self.assertGreaterEqual(st["edge_bits_S"], occurring)

    def test_openai_split_enumerates_all_subsets_of_rewired_occurrences(self):
        for f in instances("sparse", 8, 3, seed=4):
            _, rew, _ = _rewiring(8, f)
            R = sum(len(r) for r in rew)
            _, st = SOLVERS["openai_split"](8, f)
            self.assertEqual(st["subsets"], 2 ** R)

    def test_openai_split_work_exceeds_bruteforce_at_threshold(self):
        """One split point needs every Taylor coefficient: 2^R subsets with R ~ 2.5 n rewired
        occurrences at density 4.26, far above the 2^n of brute force."""
        for n in (8, 12, 16, 20):
            for f in instances("threshold", n, 3, seed=5):
                with self.subTest(n=n):
                    self.assertGreater(predicted_log2_work("openai_split", n, f), n)

    def test_openai_naive_does_deg_plus_one_full_sums(self):
        for f in instances("sparse", 10, 3, seed=6):
            _, rew, _ = _rewiring(10, f)
            _, st = SOLVERS["openai_naive"](10, f)
            self.assertEqual(st["full_sums"], sum(len(r) for r in rew) + 1)
            self.assertGreaterEqual(st["full_sums"], 2)


class Performance(unittest.TestCase):
    def assertSlower(self, name, baseline, fam, n, seed=7):
        for f in instances(fam, n, 2, seed):
            (_, _), t = timed(SOLVERS[name], n, f)
            (_, _), tb = timed(SOLVERS[baseline], n, f)
            with self.subTest(solver=name, n=n):
                self.assertGreater(t, tb, f"{name} {t:.4f}s beat {baseline} {tb:.4f}s at n={n}")

    def test_anthropic_level0_slower_than_bruteforce(self):
        self.assertSlower("anthropic_level0", "bruteforce", "threshold", 14)
        self.assertSlower("anthropic_level0", "bruteforce", "sparse", 16)

    def test_openai_naive_slower_than_bruteforce(self):
        self.assertSlower("openai_naive", "bruteforce", "threshold", 10)
        self.assertSlower("openai_naive", "bruteforce", "sparse", 12)

    def test_openai_split_slower_than_bruteforce(self):
        self.assertSlower("openai_split", "bruteforce", "sparse", 10)

    def test_claimed_instantiations_grow_exponentially(self):
        """A sub-exponential algorithm would fit a base near 1 over a short range; these fit well
        above it. Sparse family, where every solver can run several sizes."""
        rows = run_sweep(["anthropic_level0", "openai_naive", "openai_split"], "sparse", range(6, 15, 2),
                         reps=2, max_log2_work=20, time_budget=5.0)
        self.assertTrue(all(r["ok"] for r in rows if not r["skipped"]))
        for s in ("anthropic_level0", "openai_naive", "openai_split"):
            base, k = fit_growth(rows, s, "sparse")
            with self.subTest(solver=s):
                self.assertIsNotNone(base, f"too few timed points for {s} ({k})")
                self.assertGreater(base, 1.3, f"{s} fitted {base:.2f}^n")

    def test_anthropic_one_level_is_exact_and_halves_edge_bits(self):
        for c in clique_level_benchmark(trials=2, seed=9):
            self.assertTrue(c["ok"])
            self.assertLess(c["level1_edge_bits"], c["level0_edge_bits"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
