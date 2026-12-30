"""Posterior over 7-beta, 7-alpha and the two 6-OH epimers from the CHOH couplings (C), the NOEs (N) and both.  -> scores.json"""
import json, itertools, sys
import numpy as np
from multiprocessing import Pool
import relax as R
from jcoup import hla, garbisch, dih, neighbours

D = json.load(open(f"{R.HERE}/conformers.json")); OBS = json.load(open(f"{R.HERE}/observed_noe.json"))["obs"]
JOBS_OBS = [10.4, 5.4, 4.2]                       # Hz, two spectra agree within 0.13 Hz
C4 = ("7-beta", "7-alpha", "6-OH e0", "6-OH e1"); NP = 400
KEYS = [k for k in OBS]


def js(n):
    c = D[n]; Z = c["numbers"]; ix = c["ix"]; carb, ch2 = ("C7", "C6") if n[0] == "7" else ("C6", "C7"); out = []
    for X, H in zip(c["X"], c["H"]):
        X = np.array(X); nb = neighbours(Z, X); h = H[carb.replace("C", "H")][0]; k = ch2.replace("C", "H")
        J = [hla(X, Z, nb, h, ix[carb], ix[ch2], H[k + s][0]) for s in "pm"]
        J.append(garbisch(dih(X[H["H5"][0]], X[ix["C5"]], X[ix["C6"]], X[h])) if carb == "C6" else 0.0)
        out.append(J)
    return np.array(out)


JC = {n: js(n) for n in C4}


def like_c(j, joh, sJ=1.0, out=.05, fail=.05):
    """j = (J to CH2 a, b, J to H5); three resolved splittings are seen, a fourth must be small enough to hide in the 4 Hz lines."""
    p = [j[0], j[1], joh] + ([j[2]] if j[2] else []); o = JOBS_OBS + ([0.0] if j[2] else []); s = [sJ] * 3 + ([2.0] if j[2] else [])
    L = [np.prod([(1 - out) * np.exp(-((a - b) / t) ** 2 / 2) / (t * 2.5066) + out / 15 for a, b, t in zip(q, o, s)]) for q in itertools.permutations(p)]
    return (1 - fail) * np.mean(L) + fail * 15.0 ** -len(o)


def like_n(pred, keys, sN=.5, out=.05, fail=.05):
    L = 1.0
    for k in keys:
        s = np.hypot(OBS[k][1], sN * abs(pred[k])); L *= (1 - out) * np.exp(-((OBS[k][0] - pred[k]) / s) ** 2 / 2) / (s * 2.5066) + out / 15
    return (1 - fail) * L + fail * 15.0 ** -len(keys)


def particle(a):
    n, seed, sE, fixed = a; r = np.random.default_rng(seed); c = D[n]; E = np.array(c["E"])
    w = np.eye(len(E))[fixed] if fixed is not None else np.exp(-(E + r.normal(0, sE, len(E))) / .593); w = w / w.sum()
    tc = np.exp(r.uniform(np.log(30e-12), np.log(150e-12))); leak = r.uniform(0, .4)
    p = R.predict(c, "C7" if n[0] == "7" else "C6", w, tc, leak, ("H9p", "H9m")[r.integers(2)])
    j = w @ JC[n]; joh = r.uniform(2, 9)
    return j, joh, p, w


def post(L): L = np.array(L); return {n: float(x) for n, x in zip(C4, L / L.sum())}


def main():
    out = {"J_conformers": {n: np.round(JC[n], 1).tolist() for n in C4}, "E": {n: D[n]["E"] for n in C4}}
    with Pool(4) as pool:
        P = {(n, sE): pool.map(particle, [(n, 77 + i, sE, None) for i in range(NP)], chunksize=25) for n in C4 for sE in (1.0, 2.5)}
        F = {n: [pool.map(particle, [(n, 900 + i, 0, f) for i in range(100)], chunksize=25) for f in range(len(D[n]["E"]))] for n in C4}
    epi = [k for k in KEYS if k in ("X/H3", "X/Me19", "X/H9b")]
    def run(sE=1.0, sJ=1.0, sN=.5, out_=.05, fail=.05, keys=KEYS):
        c = {n: np.array([like_c(p[0], p[1], sJ, out_, fail) for p in P[n, sE]]) for n in C4}; m = {n: np.array([like_n(p[2], keys, sN, out_, fail) for p in P[n, sE]]) for n in C4}
        o = {}
        for lab, f in (("C", lambda n: c[n].mean()), ("N", lambda n: m[n].mean()), ("C+N", lambda n: (c[n] * m[n]).mean())):
            L = [f(n) for n in C4]; o[lab] = dict(posterior=post(L), lnBF_beta_alpha=float(np.log(L[0] / L[1])))
        return o
    out["main"] = run()
    out["sensitivity"] = {"energy error 2.5": run(sE=2.5), "J sigma 2": run(sJ=2.0), "NOE error x2 (ln 1.0)": run(sN=1.0), "outliers 20 %": run(out_=.2), "whole-set failure 20 %": run(fail=.2),
                          "without X/H3": run(keys=[k for k in KEYS if k != "X/H3"]), "without X/Me19": run(keys=[k for k in KEYS if k != "X/Me19"]),
                          "only shared + X/H3, X/Me19, X/H9b": run(keys=[k for k in KEYS if k[0] not in "XY"] + epi)}
    out["single_conformers"] = {n: [dict(E=D[n]["E"][f], J=np.round(JC[n][f], 1).tolist(), lnC=float(np.log(np.mean([like_c(p[0], p[1]) for p in F[n][f]]))), lnN=float(np.log(np.mean([like_n(p[2], KEYS) for p in F[n][f]])))) for f in range(len(D[n]["E"]))] for n in C4}
    out["pred_90"] = {n: {k: np.round(np.quantile([p[2][k] * np.exp(.5 * z) for p, z in zip(P[n, 1.0], np.random.default_rng(5).normal(size=NP))], [.05, .5, .95]), 2).tolist() for k in KEYS} for n in C4}
    out["J_90"] = {n: np.round(np.quantile([np.sort(p[0][:2])[::-1] for p in P[n, 1.0]], [.05, .5, .95], axis=0), 1).tolist() for n in C4}
    out["obs"] = OBS; out["J_obs"] = JOBS_OBS
    json.dump(out, open(f"{R.HERE}/scores.json", "w"), indent=1); return out


if __name__ == "__main__":
    o = main()
    f = lambda r: " | ".join(f"{k} lnBF(b/a) {v['lnBF_beta_alpha']:.1f} " + " ".join(f"{x:.4f}" for x in v["posterior"].values()) for k, v in r.items())
    print("order", C4); print("MAIN", f(o["main"]))
    for k, v in o["sensitivity"].items(): print(k, "::", f(v))
    for n in C4: print(n, "J90", o["J_90"][n]); [print("   ", x) for x in o["single_conformers"][n]]
    for k in KEYS: print(k, "obs", np.round(OBS[k][:2], 2), {n: o["pred_90"][n][k] for n in C4})
