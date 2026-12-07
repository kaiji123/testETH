"""Export perf_results.json and a fresh run of the performance tests as JSON files for the results page.
Each file is {rows, meta}; meta carries this script's text so readers can see how the rows were made.

    python3 export_perf_data.py      # writes dashboard_data/perf_*.json
"""
import json
import os
import time
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "dashboard_data")
CODE = open(os.path.abspath(__file__)).read()
R = json.load(open(os.path.join(HERE, "perf_results.json")))
LABEL = {"bruteforce": "Brute force", "dpll": "DPLL", "anthropic_level0": "Anthropic level 0",
         "openai_naive": "OpenAI naive", "openai_split": "OpenAI split"}


def dump(name, rows, inp):
    os.makedirs(OUT, exist_ok=True)
    meta = [{"label": "export_perf_data.py", "value": CODE, "type": "code", "lang": "python"},
            {"label": "Input", "value": inp}]
    with open(os.path.join(OUT, name), "w") as fh:
        json.dump({"rows": rows, "meta": meta}, fh, indent=1)


timings, stops = [], []
for r in R["rows"]:
    if r["skipped"]:
        stops.append({"key": f"{r['family']}-{r['solver']}", "family": r["family"], "solver": LABEL[r["solver"]],
                      "stopped_at_n": r["n"], "reason": r["reason"]})
    else:
        timings.append({"key": f"{r['family']}-{r['solver']}-{r['n']}", "family": r["family"],
                        "solver": LABEL[r["solver"]], "n": r["n"], "mean_ms": round(r["mean_s"] * 1000, 4),
                        "min_ms": round(r["min_s"] * 1000, 4), "max_ms": round(r["max_s"] * 1000, 4),
                        "exact": "yes" if r["ok"] else "no"})
dump("perf_timings.json", timings, "perf_results.json from perf_bench.py (full sweep, 3 instances per size)")
dump("perf_stops.json", stops, "perf_results.json from perf_bench.py")

fits = []
for fam, d in R["fits"].items():
    for s, (base, k) in d.items():
        fits.append({"key": f"{fam}-{s}", "family": fam, "solver": LABEL[s],
                     "base": round(base, 3) if base else None, "points": k})
dump("perf_fits.json", fits, "perf_results.json from perf_bench.py (least-squares fit of log2 time on n, points >= 1 ms)")

clique = [{"trial": c["trial"], "level0_ms": round(c["level0_s"] * 1000, 2), "level1_ms": round(c["level1_s"] * 1000, 2),
           "level0_edge_bits": c["level0_edge_bits"], "level1_edge_bits": c["level1_edge_bits"],
           "same_value": "yes" if c["ok"] else "no"} for c in R["clique_level"]]
dump("perf_clique.json", clique, "perf_results.json from perf_bench.py (clique_level_benchmark)")

# run the performance test suite and record each result
suite = unittest.defaultTestLoader.loadTestsFromName("test_perf")
tests = []


class Rec(unittest.TextTestResult):
    def startTest(self, test):
        self._t0 = time.perf_counter()
        super().startTest(test)

    def _rec(self, test, status):
        tid = test.id().split(".")
        doc = (test._testMethodDoc or "").strip().split("\n")[0]
        tests.append({"key": tid[-1], "group": tid[-2], "test": tid[-1].removeprefix("test_").replace("_", " "),
                      "status": status, "seconds": round(time.perf_counter() - self._t0, 2), "note": doc})

    def addSuccess(self, test):
        super().addSuccess(test)
        self._rec(test, "pass")

    def addFailure(self, test, err):
        super().addFailure(test, err)
        self._rec(test, "fail")

    def addError(self, test, err):
        super().addError(test, err)
        self._rec(test, "error")


unittest.TextTestRunner(resultclass=Rec, verbosity=0, stream=open(os.devnull, "w")).run(suite)
dump("perf_tests.json", tests, "python3 -m unittest test_perf (run by this script)")
print("wrote", sorted(f for f in os.listdir(OUT) if f.startswith("perf_")), "|",
      sum(t["status"] == "pass" for t in tests), "/", len(tests), "tests pass")
