"""Test 2 (none of these) with the old and the new baseline fit, same samples and seeds.   python compare_none.py <old none.jsonl> <new none.jsonl> <out.md>"""
import json, sys
import numpy as np
L = lambda f: {(r["case"], r["list"], r["snr"], r["sample"]): r for r in map(json.loads, open(f))}
A, B = L(sys.argv[1]), L(sys.argv[2]); TWO = ("NMRShiftDB2-289", "SpecTeach-190")
RULES = [("A, present (0.99)", None, "loop", .99), ("B, 0.999 after three more NOESY", None, "end", .999), ("C, N 0.25 in the list, 0.99", "N 0.25", "loop", .99), ("D, N 0.25, 0.999 after three more NOESY", "N 0.25", "end", .999)]
def verdict(r, prior, when, level):
    m = r["n_loop"] if when == "loop" else len(r["fit"]); h = r["odds"][prior or "without N"]
    if (r["stopped"] and when == "loop") or r["stopped"] or any(f <= .005 for f in r["fit"][:m]): return "misfit"
    if m == 0: q, none = [1.0] if r["n_structures"] == 1 and prior is None else [0.0] * r["n_structures"], 0.0
    else: q, none = h[m - 1][:-1], h[m - 1][-1]
    k = int(np.argmax(q)); return ("right" if k == r["truth"] else "wrong") if q[k] >= level else "none" if none >= .9 else "open"
O = ["| list, SNR | rule | baseline | right accepted | wrong accepted | N at least 0.9 | MISFIT or refused | undecided | runs |", "|---|---|---|---|---|---|---|---|---|"]; tot = {}
keep = lambda r: not (r["empty_peaks"] and isinstance(r["stopped"], str))
for lst in ("listed", "missing"):
    for snr in (1000.0, 100.0):
        for l, *q in RULES:
            for n, X in (("old", A), ("new", B)):
                R = [r for k, r in X.items() if k[1] == lst and k[2] == snr and keep(r) and k in A and k in B and (lst == "listed" or k[0] not in TWO)]; v = [verdict(r, *q) for r in R]; c = [v.count(x) for x in ("right", "wrong", "none", "misfit", "open")]
                O.append(f"| {lst}, {snr:g} | {l} | {n} | " + " | ".join(map(str, c)) + f" | {len(v)} |"); t = tot.setdefault((lst, l, n), np.zeros(6)); t += c + [len(v)]
O += ["", "Both SNR together, in %:", "", "| list | rule | right accepted, old / new | wrong accepted, old / new | MISFIT or refused, old / new | runs, old / new |", "|---|---|---|---|---|---|"]
for lst in ("listed", "missing"):
    for l, *q in RULES: a, b = tot[lst, l, "old"], tot[lst, l, "new"]; O.append(f"| {lst} | {l} | " + " | ".join(f"{100 * a[i] / a[5]:.0f} / {100 * b[i] / b[5]:.0f}" for i in (0, 1, 3)) + f" | {a[5]:.0f} / {b[5]:.0f} |")
open(sys.argv[3], "w").write("\n".join(O) + "\n"); print("\n".join(O))
