"""TABLES.md and summary.csv from the runs.   python tables.py <runs dir with *.jsonl> <summary of the earlier tests, csv> <out dir>"""
import collections, csv, glob, json, sys
import numpy as np
KIND = {"as predicted": "as predicted", "shape, not included": "true shape removed"}
ORDER = ["old", "old shapes, 4000 draws", "more minima", "more minima and distorted"]; COND = [("known", 1000.0), ("known", 100.0), ("aware", 100.0)]; KINDS = ["as predicted", "true shape removed", "independent shape"]
runs, old, out = sys.argv[1:4]; T = {}; near = collections.defaultdict(list); G = collections.defaultdict(list)
for f in glob.glob(f"{runs}/*.jsonl"):
    for r in map(json.loads, open(f)):
        G[r["case"], r["sample_kind"], r["predictions"], r["mode"], r["snr"]].append(r)
        if r["sample_kind"] == "independent shape" and r["predictions"] == "old" and r["mode"] == "known" and r["snr"] == 1000: near[r["case"]].append((r["near_old"] < .4, r["near_new"] < .4, min(r["near_new"], r["near_distorted"]) < .4))
def score(R):
    p = np.array([r["p"] for r in R]); d = p.max(1) >= .99; ok = p.argmax(1) == [r["truth"] for r in R]; return len(R), int((d & ok).sum()), int((d & ~ok).sum()), float(np.median([r["min"] for r in R]))
for k, R in G.items(): T[k] = score(R)
for r in csv.DictReader(open(old)):
    if r["choice"] == "adaptive" and r["sample"] in KIND and (r["assignment"], float(r["snr"])) in COND: T[r["case"], KIND[r["sample"]], "old", r["assignment"], float(r["snr"])] = (int(r["n"]), int(r["full_right"]), int(r["full_wrong"]), None)
cases = sorted({k[0] for k in T}); w = csv.writer(open(f"{out}/summary.csv", "w")); w.writerow("case sample predictions assignment snr n configuration_right configuration_wrong median_min".split()); [w.writerow([*k, *v]) for k, v in sorted(T.items(), key=str)]
def cell(kind, name, m, s, cs=cases):
    v = [T.get((c, kind, name, m, s)) for c in cs]; return "-" if None in v else f"{100 * np.mean([x[1] / x[0] for x in v]):.1f} / {100 * np.mean([x[2] / x[0] for x in v]):.1f}"
L = ["# Several ring shapes per candidate: results", "", "Full configuration right / wrong at 99 %, in % (mean of the ten cases); the rest is undecided. Simulated samples."]
head = "| predictions | SNR 1000 | SNR 100 | SNR 100, assignment averaged |\n|---|---|---|---|"
for k in KINDS: L += ["", f"## Sample: {k}", "", head] + [f"| {n} | " + " | ".join(cell(k, n, m, s) for m, s in COND) + " |" for n in ORDER]
L += ["", "## By case, sample with the true shape removed", "", "Old predictions, then more minima and distorted.", "", "| case | SNR 1000 | SNR 100 | averaged, SNR 100 |\n|---|---|---|---|"]
L += [f"| {c} | " + " | ".join(cell("true shape removed", "old", m, s, [c]) + " → " + cell("true shape removed", ORDER[-1], m, s, [c]) for m, s in COND) + " |" for c in cases]
if near: a = np.array([np.mean(v, 0) for v in near.values()]).mean(0) * 100; L += ["", f"Independent shapes with a match within 0.4 A in the predictions: old {a[0]:.0f} %, more minima {a[1]:.0f} %, more minima and distorted {a[2]:.0f} %."]
# paired bootstrap over cases and samples: change in % wrong, main set minus the old shapes with the same number of draws
def boot(kind, m, s, a=ORDER[1], b=ORDER[3], which=1):
    r = np.random.default_rng(0); D = []
    for c in cases:
        x, y = (sorted(G.get((c, kind, n, m, s), []), key=lambda q: q["sample"]) for n in (a, b))
        if not x or len(x) != len(y): return None
        f = lambda R: np.array([(max(q["p"]) >= .99) and ((int(np.argmax(q["p"])) == q["truth"]) == (which == 0)) for q in R], float); D.append(f(y) - f(x))
    B = [np.mean([D[i][r.integers(len(D[i]), size=len(D[i]))].mean() for i in r.integers(len(D), size=len(D))]) for _ in range(4000)]; return 100 * np.mean([d.mean() for d in D]), *np.percentile(100 * np.array(B), [2.5, 97.5])
L += ["", "## Change from the old shapes (4000 draws) to more minima and distorted, points, 95 % interval (cases and samples resampled)", "", "| sample | assignment, SNR | wrong | right |\n|---|---|---|---|"]
for k in KINDS:
    for m, s in COND:
        x, y = boot(k, m, s), boot(k, m, s, which=0)
        if x: L.append(f"| {k} | {'known' if m == 'known' else 'averaged'}, {s:.0f} | {x[0]:+.1f} ({x[1]:+.1f} to {x[2]:+.1f}) | {y[0]:+.1f} ({y[1]:+.1f} to {y[2]:+.1f}) |")
open(f"{out}/TABLES.md", "w").write("\n".join(L) + "\n"); print("\n".join(L))
