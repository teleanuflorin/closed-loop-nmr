"""Odds with the wider shape set: 50 % conformers, 25 % any minimum of the long search, 25 % one distorted shape (recipe of ../../ring_shape_test)."""
import json
import numpy as np
from multiprocessing import Pool
import score as S, relax as R
W = json.load(open(f"{R.HERE}/conformers_wide.json")); T = json.load(open(f"{R.HERE}/distorted.json"))
BASE = S.D; SRC = {}
for n in S.C4:
    b = dict(BASE[n]); SRC[n] = dict(b, X=b["X"] + W[n]["X"] + [t[1] for t in T[n]], H=b["H"] + W[n]["H"] + [t[2] for t in T[n]])
S.D = SRC; JW = {n: S.js(n) for n in S.C4}; NB = {n: (len(BASE[n]["E"]), len(W[n]["E"]), len(T[n])) for n in S.C4}

def particle(a):
    n, seed = a; r = np.random.default_rng(seed); a0, a1, a2 = NB[n]; w = np.zeros(a0 + a1 + a2); u = r.random()
    if u < .5: e = np.array(BASE[n]["E"]) + r.normal(0, 1, a0); w[:a0] = np.exp(-(e - e.min()) / .593)
    elif u < .75: w[a0 + r.integers(a1)] = 1
    else: w[a0 + a1 + r.integers(a2)] = 1
    w /= w.sum(); p = R.predict(SRC[n], "C7" if n[0] == "7" else "C6", w, np.exp(r.uniform(np.log(30e-12), np.log(150e-12))), r.uniform(0, .4), ("H9p", "H9m")[r.integers(2)])
    return w @ JW[n], r.uniform(2, 9), p, w

if __name__ == "__main__":
    with Pool(4) as pool: P = {n: pool.map(particle, [(n, 5000 + i) for i in range(1200)], chunksize=50) for n in S.C4}
    c = {n: np.array([S.like_c(p[0], p[1]) for p in P[n]]) for n in S.C4}; m = {n: np.array([S.like_n(p[2], S.KEYS) for p in P[n]]) for n in S.C4}; o = {}
    for lab, f in (("C", lambda n: c[n].mean()), ("N", lambda n: m[n].mean()), ("C+N", lambda n: (c[n] * m[n]).mean())):
        L = [f(n) for n in S.C4]; o[lab] = dict(posterior=S.post(L), lnBF_beta_alpha=float(np.log(L[0] / L[1]))); print(lab, o[lab])
    geo = {}
    for n in S.C4:
        h = "H7" if n[0] == "7" else "H6"; d = [min(np.linalg.norm(np.array(X)[H[h][0]] - np.array(X)[H["H3"][0]]) for _ in [0]) for X, H in zip(SRC[n]["X"], SRC[n]["H"])]
        big = JW[n][:, :2].max(1); geo[n] = dict(shapes=len(d), dmin=float(min(d)), dmax=float(max(d)), J_large_ge8=float(np.mean(big >= 8)), dmin_if_J_ge8=float(min([x for x, b in zip(d, big) if b >= 8], default=9)), both=int(sum((b >= 8) and (x < 3) for x, b in zip(d, big)))); print(n, geo[n])
    b = max(range(len(c["7-alpha"])), key=lambda i: c["7-alpha"][i] * m["7-alpha"][i]); o["ess"] = {n: float((c[n] * m[n]).sum() ** 2 / ((c[n] * m[n]) ** 2).sum()) for n in S.C4}; print(o["ess"], "best alpha", c["7-alpha"][b] * m["7-alpha"][b], "mean beta", (c["7-beta"] * m["7-beta"]).mean(), P["7-alpha"][b][0])
    json.dump(dict(odds=o, geometry=geo), open(f"{R.HERE}/scores_wide.json", "w"), indent=1)
