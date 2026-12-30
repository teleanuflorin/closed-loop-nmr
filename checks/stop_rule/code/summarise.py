"""Tables of the finished runs beside the paper's runs.   python summarise.py [results dir]     writes SUMMARY.md, summary.csv and tradeoff_snr100.json (input of the paper's Fig. 5 script)

right / wrong: constitution decided above 0.99, mean of the cases, %. Stereo: the same for the full structure. Median: geometric mean of the per-case medians, as in the paper. Mean time: mean of the cases.
Changes are against the arm "published" (the paper's runs where it was not run) on the same samples, with a 95 % paired bootstrap interval (samples within cases).
"""
import csv, glob, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); res = sys.argv[1] if len(sys.argv) > 1 else f"{HERE}/../results"; NCASES = 10; FIX = ("1", "2", "4", "8", "16")
RND = "random experiment, typical scans"; ARMS = ("published", "stop rule", "both"); LABEL = {"published": "published setting", "stop rule": "stop rule corrected", "both": "both corrections"}
SHOW = {"loop": "loop", **{x: f"fixed set, {x} times the loop's mean time" for x in FIX}, RND: "random experiment, same scans", "random experiment": "random experiment, best scans", "random experiment and scans": "random experiment and scans"}
G, END, sets = {}, {}, {}
for f in sorted(glob.glob(f"{res}/*/runs.jsonl")):
    for l in open(f):
        r = json.loads(l); arm = LABEL[r["arm"]] + (f", draw set {r['set'][3]}" if r["set"][3] else ""); k = (r["mode"], r["snr"], arm, r["policy"]); sets.setdefault((r["mode"], arm), set()).add(tuple(r["set"]))
        p, cls = np.array(r["p"]), np.array(r["cls"]); c = np.bincount(cls, p); d, ok = c.max() >= .99, c.argmax() == cls[r["truth"]]; s, so = p.max() >= .99, p.argmax() == r["truth"]
        G.setdefault(k, {}).setdefault(r["case"], {})[r["sample"]] = [d and ok, d and not ok, s and so, s and not so, r["min"]]
        if r["policy"] == "loop": END.setdefault(k[:3], {}).setdefault(r["case"], []).append((r["end"], min(r["ess"][r["n_tocsy"] - 1:r["n_tocsy"]] or [np.inf]) < 5))
if not G: sys.exit(f"no runs in {res}")
G = {k: {c: np.array([v[q] for q in sorted(v)], float) for c, v in x.items()} for k, x in G.items()}
cases = sorted({c for v in G.values() for c in v}); arms = sorted({k[2] for k in G}, key=lambda a: (next(i for i, x in enumerate(ARMS) if a.startswith(LABEL[x])), a)); rng = np.random.default_rng(0)
for o in json.load(open(f"{HERE}/../reference/paper_runs.json"))["runs"]:
    if o["case"] in cases: G.setdefault((o["mode"], o["snr"], "paper", o["policy"]), {})[o["case"]] = np.array(o["rows"], float)
mean = lambda F, i: 100 * np.mean([f[:, i].mean() for f in F.values()]); med = lambda F: np.exp(np.mean([np.log(max(np.median(f[:, 4]), .01)) for f in F.values()])); avg = lambda F: np.mean([f[:, 4].mean() for f in F.values()])
half = lambda F: 196 * np.sqrt(sum(f[:, 0].mean() * (1 - f[:, 0].mean()) / len(f) for f in F.values())) / len(F)


def change(F, B, i):
    if set(F) != set(B) or any(len(F[c]) != len(B[c]) for c in F): return ""
    D = [F[c][:, i] - B[c][:, i] for c in F]; b = 100 * np.mean([d[rng.integers(len(d), size=(2000, len(d)))].mean(1) for d in D], 0); lo, hi = np.percentile(b, [2.5, 97.5]); return f"{100 * np.mean([d.mean() for d in D]):+.1f} ({lo:+.1f} to {hi:+.1f})"


def reach(m, s, arm):
    """How many times the loop's mean time the fixed set needs for the loop's right share, interpolated on a log scale; only a bracket when it lies outside 1 to 16."""
    y = mean(G[m, s, arm, "loop"], 0); v = [(int(x), mean(G[m, s, arm, x], 0)) for x in FIX if (m, s, arm, x) in G]
    if len(v) < 5: return ""
    if v[0][1] >= y: return "1 or less"
    for (a, p), (b, q) in zip(v, v[1:]):
        if q >= y: return f"{np.exp(np.interp(y, [p, q], np.log([a, b]))):.1f} (between {a} and {b})"
    return "more than 16"


T = [f"# Ten cases: more parameter draws and the corrected stop rule\n\n{len(cases)} of {NCASES} cases: {', '.join(cases)}.", "Draws per hypothesis (TOCSY, NOESY): " + "; ".join(f"{a}, {m}: {' and '.join(f'{x[0]:,} / {x[1]:,}' for x in sorted(v))}" for (m, a), v in sorted(sets.items())) + "."]
if any(len(v) > 1 for v in sets.values()): T.append("\n**Warning: runs with different settings are mixed.**")
rows = []; full = {c: max(len(v[c]) for v in G.values() if c in v) for c in cases}
bad = sorted({c for k, v in G.items() if k[2] != "paper" for c in cases if c not in v or len(v[c]) < full[c]})
if len(cases) < NCASES or bad: T.append(f"\n**Not everything is finished{' (' + ', '.join(bad) + ')' if bad else ''}: do not compare these means with the paper.** The rows \"paper\" use the same cases.")
for m in ("known", "averaged", "ignored"):
    for s in sorted({k[1] for k in G if k[0] == m and k[2] != "paper"}, reverse=True):
        T.append(f"\n## 1H assignment {m}, SNR {s:g}\n\n| loop | cases | right | wrong | stereo right | stereo wrong | change in right | change in stereo right | median, min | mean, min |\n|---|---|---|---|---|---|---|---|---|---|")
        B = G.get((m, s, LABEL["published"], "loop"), G.get((m, s, "paper", "loop")))
        for a in ["paper"] + arms:
            F = G.get((m, s, a, "loop"))
            if F: T.append(f"| {a} | {len(F)} | " + " | ".join(f"{mean(F, i):.1f}" for i in range(4)) + f" | {change(F, B, 0) if B and a not in ('paper', LABEL['published']) else ''} | {change(F, B, 2) if B and a not in ('paper', LABEL['published']) else ''} | {med(F):.2f} | {avg(F):.2f} |")
        E = [(a, END[m, s, a]) for a in arms if (m, s, a) in END]
        if E:
            K = ("decided", "no gain left", "budget", "menu used up"); T.append("\n| how the loop ended, % of runs | " + " | ".join(K) + " | fewer than 5 effective draws after TOCSY |\n|---|---|---|---|---|---|")
            T += [f"| {a} | " + " | ".join(f"{100 * np.mean([np.mean([y[0] == k for y in v]) for v in e.values()]):.1f}" for k in K) + f" | {100 * np.mean([np.mean([y[1] for y in v]) for v in e.values()]):.1f} |" for a, e in E]
for m in ("known", "averaged"):
    for s in (1000., 100., 30.):
        A = [a for a in ["paper"] + arms if (m, s, a, "1") in G]
        if len(A) < 2: continue
        T.append(f"\n## Choice of experiments, assignment {m}, SNR {s:g}{' (Fig. 5)' if s == 100 else ''}\n\nright / wrong in %, median time in min\n\n| | " + " | ".join(A) + " |\n|" + "---|" * (len(A) + 1))
        for p, l in SHOW.items():
            if any((m, s, a, p) in G for a in A[1:]): T.append(f"| {l} | " + " | ".join(f"{mean(F, 0):.1f} / {mean(F, 1):.1f}, {med(F):.3g}" if (F := G.get((m, s, a, p))) else "" for a in A) + " |")
        T.append("| **fixed set reaches the loop's right share at, times the loop's mean time** | " + " | ".join(reach(m, s, a) for a in A) + " |")
        if any((m, s, a, RND) in G for a in A[1:]): T.append("| **random, same scans: median time over the loop's** | " + " | ".join(f"{med(G[m, s, a, RND]) / med(G[m, s, a, 'loop']):.2f}" if (m, s, a, RND) in G else "" for a in A) + " |")
for (m, s, a, p), F in sorted(G.items()): rows.append([m, s, a, p, len(F), *(round(mean(F, i), 2) for i in range(4)), round(half(F), 2), round(med(F), 3), round(avg(F), 3)])
open(f"{res}/SUMMARY.md", "w").write("\n".join(T) + "\n")
with open(f"{res}/summary.csv", "w", newline="") as h: w = csv.writer(h); w.writerow(["assignment", "snr", "arm", "choice", "cases", "right", "wrong", "stereo_right", "stereo_wrong", "right_95_half_width", "median_min", "mean_min"]); w.writerows(rows)
for a in arms:
    J = {f"{ {'known': 'known', 'averaged': 'aware'}[m] }|{ {'loop': 'adaptive'}.get(p, p) }": [med(F), mean(F, 0), half(F), mean(F, 1)] for (m, s, b, p), F in G.items() if b == a and s == 100 and m != "ignored"}
    json.dump(J, open(f"{res}/tradeoff_snr100_{a.replace(' ', '_').replace(',', '')}.json", "w"))
print("\n".join(T))
