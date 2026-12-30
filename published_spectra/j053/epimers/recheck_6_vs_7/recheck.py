"""Original 6-OH / 7-OH update (../../bayes_update.py, ../../robustness.py) with two inputs corrected, one at a time and together:
J = CH2 protons labelled consistently between conformers (and xTB/Haasnoot models), N = NOE amplitudes from the t1 fit."""
import json, os, shutil, sys, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.join(HERE, ".."); sys.path[:0] = [UP, os.path.join(UP, "..")]
import numpy as np
import bayes_update as B, score as S
D = S.D; OLD = json.load(open(f"{UP}/../geometry.json")); O = json.load(open(f"{UP}/observed_noe.json"))["obs"]
def geo(n):
    c = D[n]; w = np.exp(-np.array(c["E"]) / .593); w /= w.sum(); j = w @ S.JC[n]; carb, y = ("H7", "H6") if n[0] == "7" else ("H6", "H7"); g = {"J_CH_Ha": j[0], "J_CH_Hb": j[1], "is_paper": n == "7-beta"}
    if n[0] == "6": g["J_H5_CH"] = j[2]
    else:
        from jcoup import garbisch, dih
        for s, k in (("p", "Ha"), ("m", "Hb")): g[f"J_H5_{k}"] = sum(wi * garbisch(dih(*(np.array(X)[i] for i in (H["H5"][0], c["ix"]["C5"], c["ix"]["C6"], H["H6" + s][0])))) for wi, X, H in zip(w, c["X"], c["H"]))
    r = lambda a, b: sum(wi * np.mean([np.linalg.norm(np.array(X)[i] - np.array(X)[k]) ** -6. for i in H[a] for k in H[b]]) for wi, X, H in zip(w, c["X"], c["H"])) ** (-1 / 6)
    for a, l in (("CH", carb), ("Ha", y + "p"), ("Hb", y + "m")):
        for p, q in (("H5", "H5"), ("H3", "H3"), ("Me19", "H19")): g[f"r6_{a}_{p}"] = r(l, q)
    g["r6_H3_H13"] = r("H3", "H13"); return {k: (float(v) if k != "is_paper" else v) for k, v in g.items()}
NEW = {"7-OH": [geo("7-alpha"), geo("7-beta")], "6-OH": [geo("6-OH e0"), geo("6-OH e1")]}
measure0 = B.measure
def measure1():
    o = measure0(); r = O["H13/H3"][0]; q = {"CH/H5": "X/H5", "CH2/H5": "Y/H5", "CH/H3": "X/H3", "CH/Me19": "X/Me19"}
    o["NOESY"] = {k: (max(O[v][0], O[v][1]) / r, O[v][1] / r, 0.0) for k, v in q.items()}; return o      # below the noise: read as the noise level, which the model also adds
if __name__ == "__main__":
    out = {}
    for lab, g, ms in (("as published", OLD, measure0), ("J corrected", NEW, measure0), ("NOE corrected", OLD, measure1), ("both corrected", NEW, measure1)):
        d = f"{HERE}/{lab.replace(' ', '_')}"; os.makedirs(d, exist_ok=True); json.dump(g, open(f"{d}/geometry.json", "w"), indent=1); B.HERE = d; B.measure = ms
        B.main(); src = open(f"{UP}/../robustness.py").read()
        with contextlib.redirect_stdout(io.StringIO()): exec(compile(src, "robustness", "exec"), {"__name__": "x"})
        q = json.load(open(f"{d}/robustness.json")); r = json.load(open(f"{d}/results.json")); out[lab] = dict(steps=q["steps"], alone=q["alone"], p7=q["p7"], observed=r["observed"]["NOESY"], perpeak=[s["ln_BF"] for s in r["steps"]], paper=q["obs_lo_med_hi"].get("7-OH epimer 1 (paper)"), pooled={k: v for k, v in r["predictive"].items() if "7-OH" in k})
        print(lab, "cumulative lnBF", np.round(q["steps"], 1), "alone", {k: round(v, 1) for k, v in q["alone"].items()}, "p7 .05:", np.round(q["p7"]["0.05"], 5), flush=True)
    json.dump(out, open(f"{HERE}/recheck.json", "w"), indent=1); print(json.dumps(out["both corrected"], indent=0))
