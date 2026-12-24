"""Everything reported for AJK-070: planned and refined updates, checks, synthetic data -> results.json, synthetic.json.  ~3 min, 4 cores
python run_all.py            (python run_all.py synthetic: only the last part)"""
import json, os, sys
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hmbc, bayes_update as B

HERE = os.path.dirname(os.path.abspath(__file__)); ISO = B.isomers()


def summary(L, coup, **k):
    e = B.combine(L, ISO, coupling=coup, **k)
    return {"posterior": B.posterior(e), "lnBF_A_B": e["A"] - e["B"], "ln_ev_minus_A": {n: v - e["A"] for n, v in e.items()}}


def sensitivity(L, coup):
    out = {"main": summary(L, coup)}
    e = B.combine(L, ISO, coupling=coup)
    out["prior_A_0.05"] = B.posterior(e, 0.10, 0.05)
    for q in (.02, .5): out[f"prior_N_{q}"] = B.posterior(e, q)
    for o in (.01, .2): out[f"outlier_{o}"] = summary(L, coup, out=o)
    for c in L.cols: out[f"without_{c}"] = summary(L, coup, cols=[x for x in L.cols if x != c])
    out["ringH_only"] = summary(L, coup, cols=["ringH"])
    return out


def job(a):
    kind, kw = a
    data = hmbc.Data(kw.pop("which", ("04-HMBC", "07-HMBC")))
    if kind == "heights":
        L = B.Heights(data, **kw); r = {"plan": sensitivity(L, B.coupling), "observed": L.obs, "floor": L.floor}
        L.R = {**B.R, "4J": (0, 2.5)}; L.memo = {}; r["4J_to_2.5Hz"] = summary(L, B.coupling); L.R = B.R; L.sd *= 2; L.memo = {}; r["error_x2"] = summary(L, B.coupling)
        return r
    L = B.Coherent(data, **kw); r = {"plan_ranges": sensitivity(L, B.coupling)}
    L.memo, L.R = {}, B.R_DFT; r["dft"] = sensitivity(L, B.coupling_dft); r["amplitude"] = L.A
    r["evidence_by_column"] = {c: {h: [L(c, tuple(B.coupling_dft(ISO[h], c, x) for x in ("CO", *s))) for s in ([6, 2, 5] if h == "A" else [2, 4, 5],)][0] for h in "AB"} | {"flat": L(c, ("flat",) * 4)} for c in L.cols}
    r["J_uniform_prior"] = {}
    for c in L.cols:
        J, l, q = L.smp[c]; w = np.exp(l - q - (l - q).max()); w /= w.sum(); m = w @ J
        r["J_uniform_prior"][c] = {n: [float(m[i]), float(np.sqrt(w @ J[:, i] ** 2 - m[i] ** 2))] for i, n in enumerate(L.car)}
        r["J_uniform_prior"][c]["ess"] = float(1 / (w ** 2).sum())
    return r


# ------------------------------------------------ synthetic data: truths drawn from the DFT-range model, real noise level
def synth_init():
    global S, E
    S = B.Coherent(hmbc.Data(), n=5000, lws=(1.5,)); S.R = B.R_DFT; E = {}
    for c in S.cols:
        w, V = np.linalg.eigh(S.g[c, 1.5][1]); E[c] = V * np.sqrt(np.clip(w, 0, None))


def synth(a):
    truth, seed = a; r = np.random.default_rng(seed); S.rng = r; m = len(S.GRID)
    iso = ISO[truth] if truth in ISO else None
    if iso: o = B.orders(iso); sites = o[r.choice(len(o), p=[w for _, w in o])][0]
    keep = dict(S.g)
    for c in S.cols:
        cl = tuple(B.coupling_dft(iso, c, x) for x in ("CO", *sites)) if iso else ("flat",) * 4
        J = np.array([B.draw(k, 1, r, 1.0, B.R_DFT)[0] for k in cl]); ix = np.clip(np.rint(J / S.dJ).astype(int), 0, m - 1) + np.arange(4) * m
        cn = lambda n: (r.standard_normal(n) + 1j * r.standard_normal(n)) / np.sqrt(2)
        amp = S.A * np.exp(2j * np.pi * r.random()) * (1 + S.eps * cn(4)); G = keep[c, 1.5][1]
        S.g[c, 1.5] = (G[:, ix] @ amp + E[c] @ cn(E[c].shape[1]), G)
    S.smp, S.memo = {}, {}
    p = B.posterior(B.combine(S, ISO, coupling=B.coupling_dft)); S.g = keep
    return truth, p


if __name__ == "__main__":
    if "synthetic" not in sys.argv:
        J = {"heights": ("heights", {}), "coherent": ("coherent", {}), "coherent_seed1": ("coherent", {"seed": 1}), "coherent_04_only": ("coherent", {"which": ("04-HMBC",)}),
             "coherent_07_only": ("coherent", {"which": ("07-HMBC",)}), "coherent_eps0.2": ("coherent", {"eps": .2}), "coherent_eps0.8": ("coherent", {"eps": .8})}
        with Pool(4) as p: R = dict(zip(J, p.map(job, J.values(), chunksize=1)))
        json.dump(R, open(f"{HERE}/results.json", "w"), indent=1); print("updates done", flush=True)
    others = [k for k in ISO if k not in "AB"]
    T = [("A", 100 + i) for i in range(40)] + [("B", 200 + i) for i in range(40)] + [(others[i % 10] if i % 2 else "unstructured", 300 + i) for i in range(20)]
    with Pool(4, synth_init) as p: out = p.map(synth, T, chunksize=2)
    json.dump(out, open(f"{HERE}/synthetic.json", "w"), indent=1); print("synthetic done")
