"""Turn results.json (written by bench.py) into the JSON files the results dashboard reads.
Each file is {rows, meta}; meta carries this script's own text so readers can see how rows were made."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "dashboard_data")
CODE = open(os.path.abspath(__file__)).read()
R = json.load(open(os.path.join(HERE, "results.json")))


def dump(name, rows):
    os.makedirs(OUT, exist_ok=True)
    meta = [{"label": "export_dashboard_data.py", "value": CODE, "type": "code", "lang": "python"},
            {"label": "Input", "value": "results.json from bench.py (seed 0)"}]
    with open(os.path.join(OUT, name), "w") as fh:
        json.dump({"rows": rows, "meta": meta}, fh, indent=1)


checks = []
for r in R["anthropic_checks"]:
    checks.append({"id": r["test"].split()[0], "paper": "Anthropic", "check": " ".join(r["test"].split()[1:]),
                   "result": "PASS" if r["pass"] else "FAIL"})
for r in R["openai_checks"]:
    name = " ".join(r["test"].split()[1:])
    if "deg_H" in r:
        name += f" — #F={r['#F']}, H(0)={r['H(0)']}, H(1) split={r['H(1)_split_product']}, deg H={r['deg_H']}"
    checks.append({"id": r["test"].split()[0] + (" " + r["test"].split()[1] if "deg_H" in r else ""),
                   "paper": "OpenAI (reconstructed)", "check": name, "result": "PASS" if r["pass"] else "FAIL"})
for i, c in enumerate(checks):
    c["key"] = f"{i + 1:02d}"
dump("checks.json", checks)

timings = []
for method, label in (("bruteforce", "Brute force"), ("dpll", "DPLL")):
    for r in R["timings"][method]:
        timings.append({"method": label, "n": r["n"], "ms": round(r["sec"] * 1000, 4)})
dump("timings.json", timings)

oc = []
for r in R["openai_cost"]:
    oc.append({"log10_n": float(r["n"][3:]), "headline_C1": round(r["headline_ratio_C=1"], 4),
               "headline_C3": round(r["headline_ratio_C=3"], 4), "interpolation_C1": round(r["interp_ratio_C=1"], 4),
               "design_groups_r": round(r["design_groups_r"], 3)})
dump("openai_cost.json", oc)

al = [{"level": p["level"], "log10_K": p["log10_K_l"], "e_l": p["e_l"],
       "exponent_per_n": round(6 * p["e_l"] * 4.26, 3)} for p in R["anthropic_levels"]]
dump("anthropic_levels.json", al)

a = R["anthropic_cost"]
summary = [{"key": "summary",
            "bruteforce_base": round(R["fitted_base"]["bruteforce"], 3),
            "dpll_base": round(R["fitted_base"]["dpll"], 3),
            "counters_agree": "yes" if R["counters_agree"] else "no",
            "anthropic_first_level": a["first_level_beating_2^n"],
            "anthropic_log10_log10_clauses": round(a["log10_log10_min_clauses"], 1),
            "openai_interp_crossover_log10_n": 2390,
            "openai_certified_log2_n_plus_m": "1.03e9"}]
dump("summary.json", summary)
print("wrote", sorted(os.listdir(OUT)))
