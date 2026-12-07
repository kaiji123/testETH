"""Draw the performance figures from perf_results.json as standalone SVG files (no dependencies).

    python3 make_figures.py      # writes figures/*.svg
"""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "figures")
R = json.load(open(os.path.join(HERE, "perf_results.json")))

SOLVERS = ["bruteforce", "dpll", "anthropic_level0", "openai_naive", "openai_split"]
LABEL = {"bruteforce": "Brute force", "dpll": "DPLL", "anthropic_level0": "Anthropic level 0",
         "openai_naive": "OpenAI naive", "openai_split": "OpenAI split"}
COLOR = {"bruteforce": "#6b7280", "dpll": "#111827", "anthropic_level0": "#d97706",
         "openai_naive": "#2563eb", "openai_split": "#7c3aed"}
DASH = {"bruteforce": "6 4", "dpll": "2 3"}
FONT = "font-family='Helvetica, Arial, sans-serif'"


def esc(s):
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def svg_open(w, h, title):
    return [f"<svg xmlns='http://www.w3.org/2000/svg' width='{w}' height='{h}' viewBox='0 0 {w} {h}' {FONT}>",
            f"<rect width='{w}' height='{h}' fill='white'/>",
            f"<text x='20' y='28' font-size='17' font-weight='bold' fill='#111827'>{esc(title)}</text>"]


def time_chart(family, title, fname):
    W, H = 870, 460
    m = dict(l=78, r=270, t=60, b=55)
    rows = [r for r in R["rows"] if r["family"] == family and not r["skipped"]]
    ns = [r["n"] for r in rows]
    ms = [max(r["mean_s"] * 1000, 1e-3) for r in rows]
    x0, x1 = min(ns), max(ns)
    y0, y1 = math.floor(math.log10(min(ms))), math.ceil(math.log10(max(ms)))
    X = lambda n: m["l"] + (n - x0) / (x1 - x0) * (W - m["l"] - m["r"])
    Y = lambda v: H - m["b"] - (math.log10(v) - y0) / (y1 - y0) * (H - m["t"] - m["b"])
    s = svg_open(W, H, title)
    for k in range(y0, y1 + 1):
        y = Y(10 ** k)
        s.append(f"<line x1='{m['l']}' x2='{W - m['r']}' y1='{y:.1f}' y2='{y:.1f}' stroke='#e5e7eb'/>")
        lab = f"{10 ** k:g} ms"
        s.append(f"<text x='{m['l'] - 8}' y='{y + 4:.1f}' font-size='11' text-anchor='end' fill='#4b5563'>{lab}</text>")
    for n in range(x0, x1 + 1, 2):
        s.append(f"<text x='{X(n):.1f}' y='{H - m['b'] + 18}' font-size='11' text-anchor='middle' fill='#4b5563'>{n}</text>")
    s.append(f"<line x1='{m['l']}' x2='{W - m['r']}' y1='{H - m['b']}' y2='{H - m['b']}' stroke='#9ca3af'/>")
    s.append(f"<text x='{(m['l'] + W - m['r']) / 2}' y='{H - 12}' font-size='12' text-anchor='middle' fill='#374151'>variables n</text>")
    s.append(f"<text transform='translate(18,{(m['t'] + H - m['b']) / 2}) rotate(-90)' font-size='12' text-anchor='middle' fill='#374151'>mean time per instance (log scale)</text>")
    ly = m["t"] + 4
    for sv in SOLVERS:
        pts = [(r["n"], max(r["mean_s"] * 1000, 1e-3)) for r in rows if r["solver"] == sv]
        if not pts:
            continue
        d = " ".join(f"{'M' if i == 0 else 'L'}{X(n):.1f},{Y(v):.1f}" for i, (n, v) in enumerate(pts))
        dash = f" stroke-dasharray='{DASH[sv]}'" if sv in DASH else ""
        s.append(f"<path d='{d}' fill='none' stroke='{COLOR[sv]}' stroke-width='2.2'{dash}/>")
        for n, v in pts:
            s.append(f"<circle cx='{X(n):.1f}' cy='{Y(v):.1f}' r='3.2' fill='{COLOR[sv]}'><title>{LABEL[sv]} n={n}: {v:.3g} ms</title></circle>")
        base, _ = R["fits"][family][sv]
        lab = LABEL[sv] + (f"  ~{base:.2f}^n" if base else "")
        s.append(f"<line x1='{W - m['r'] + 16}' x2='{W - m['r'] + 40}' y1='{ly}' y2='{ly}' stroke='{COLOR[sv]}' stroke-width='3'{dash}/>")
        s.append(f"<text x='{W - m['r'] + 46}' y='{ly + 4}' font-size='12' fill='#111827'>{esc(lab)}</text>")
        ly += 22
    skips = [r for r in R["rows"] if r["family"] == family and r["skipped"]]
    for r in skips:
        s.append(f"<text x='{W - m['r'] + 16}' y='{ly + 10}' font-size='10' fill='#6b7280'>{esc(LABEL[r['solver']])}: stopped at n={r['n']}</text>")
        ly += 15
    s.append("</svg>")
    open(os.path.join(OUT, fname), "w").write("\n".join(s))


def growth_chart(fname):
    W, H = 760, 380
    m = dict(l=150, r=40, t=60, b=50)
    s = svg_open(W, H, "Fitted growth base (time ≈ c·base^n); lower is better")
    fams = [("threshold", "m = 4.26n", 0), ("sparse", "m = n", 1)]
    items = [(sv, fam) for sv in SOLVERS for fam, _, _ in fams]
    xmax = 3.0
    X = lambda v: m["l"] + v / xmax * (W - m["l"] - m["r"])
    band = (H - m["t"] - m["b"]) / len(SOLVERS)
    for v in (0, 1, 1.5, 2, 2.5, 3):
        s.append(f"<line x1='{X(v):.1f}' x2='{X(v):.1f}' y1='{m['t']}' y2='{H - m['b']}' stroke='#e5e7eb'/>")
        s.append(f"<text x='{X(v):.1f}' y='{H - m['b'] + 16}' font-size='11' text-anchor='middle' fill='#4b5563'>{v:g}</text>")
    s.append(f"<line x1='{X(2):.1f}' x2='{X(2):.1f}' y1='{m['t']}' y2='{H - m['b']}' stroke='#dc2626' stroke-dasharray='5 4'/>")
    s.append(f"<text x='{X(2) + 4:.1f}' y='{m['t'] - 6}' font-size='11' fill='#dc2626'>2^n = brute force in theory</text>")
    for i, sv in enumerate(SOLVERS):
        yb = m["t"] + i * band
        s.append(f"<text x='{m['l'] - 10}' y='{yb + band / 2 + 4:.1f}' font-size='12' text-anchor='end' fill='#111827'>{LABEL[sv]}</text>")
        for fam, flab, j in fams:
            base, k = R["fits"][fam][sv]
            y = yb + 6 + j * (band - 12) / 2
            h = (band - 16) / 2
            if base:
                s.append(f"<rect x='{X(0):.1f}' y='{y:.1f}' width='{X(base) - X(0):.1f}' height='{h:.1f}' fill='{COLOR[sv]}' opacity='{1 if j == 0 else 0.55}'/>")
                s.append(f"<text x='{X(base) + 5:.1f}' y='{y + h / 2 + 4:.1f}' font-size='11' fill='#111827'>{base:.2f}  ({flab})</text>")
            else:
                s.append(f"<text x='{X(0) + 5:.1f}' y='{y + h / 2 + 4:.1f}' font-size='11' fill='#6b7280'>not enough timed sizes ({flab})</text>")
    s.append(f"<text x='{(m['l'] + W - m['r']) / 2}' y='{H - 12}' font-size='12' text-anchor='middle' fill='#374151'>growth base per added variable</text>")
    s.append("</svg>")
    open(os.path.join(OUT, fname), "w").write("\n".join(s))


def clique_chart(fname):
    W, H = 760, 300
    s = svg_open(W, H, "Anthropic: one recursion level vs level 0 on a (4, 3)-clique")
    c = R["clique_level"]
    t0 = sum(x["level0_s"] for x in c) / len(c) * 1000
    t1 = sum(x["level1_s"] for x in c) / len(c) * 1000
    panels = [("Edge bits enumerated", 18, 9, "", 20), ("Mean time (ms)", t0, t1, " ms", max(t0, t1) * 1.15)]
    for p, (title, a, b, unit, top) in enumerate(panels):
        ox = 40 + p * 360
        s.append(f"<text x='{ox}' y='60' font-size='13' fill='#374151'>{title}</text>")
        base_y, hmax = 250, 160
        for i, (lab, v, col) in enumerate((("Level 0", a, "#9ca3af"), ("Level 1", b, "#d97706"))):
            h = v / top * hmax
            x = ox + 40 + i * 130
            s.append(f"<rect x='{x}' y='{base_y - h:.1f}' width='80' height='{h:.1f}' fill='{col}'/>")
            s.append(f"<text x='{x + 40}' y='{base_y - h - 6:.1f}' font-size='12' text-anchor='middle' fill='#111827'>{v:.3g}{unit}</text>")
            s.append(f"<text x='{x + 40}' y='{base_y + 18}' font-size='12' text-anchor='middle' fill='#374151'>{lab}</text>")
    ok = all(x["ok"] for x in c)
    s.append(f"<text x='40' y='292' font-size='11' fill='#6b7280'>Same Z on all {len(c)} trials: {ok}. Fewer bits, but more work per term at this tiny size.</text>")
    s.append("</svg>")
    open(os.path.join(OUT, fname), "w").write("\n".join(s))


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    time_chart("threshold", "Hard random 3-SAT (m = 4.26n): time to count all solutions", "fig1_threshold_times.svg")
    time_chart("sparse", "Sparse random 3-SAT (m = n): time to count all solutions", "fig2_sparse_times.svg")
    growth_chart("fig3_growth_bases.svg")
    clique_chart("fig4_anthropic_one_level.svg")
    print("wrote", sorted(os.listdir(OUT)))
