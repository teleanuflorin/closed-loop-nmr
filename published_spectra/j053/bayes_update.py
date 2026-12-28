"""Bayesian updating of 6-OH vs 7-OH (J-053) on the measured COSY, HMBC and NOESY.

Particles = (candidate, epimer, one draw of the couplings and line widths). Each spectrum gives a few
log intensity ratios; the likelihood of a particle is a product over peaks of
    0.95 N(ln obs; ln pred, s^2) + 0.05 Uniform(ln range)          (5 %: peak is uninformative)
Run:  python bayes_update.py     -> results.json
"""
import json, os
from multiprocessing import Pool
import numpy as np
import spynach
import nmrproc as nm

HERE = os.path.dirname(os.path.abspath(__file__))
PPM = dict(H5=5.39, CH=3.43, Ha=2.13, Hb=2.05, OH=1.32, H3=3.31, Me19=0.90)
SPINS = ["H5", "CH", "Ha", "Hb", "OH", "H3"]
CH2 = (2.09, 0.09)                               # box centre / half width that covers both CH2 protons
B0 = 500.3e6 / 42.577478518e6
K = 200                                          # particles per epimer
LNRANGE = np.log(1e2 / 1e-4)
S_COSY, S_HMBC, S_NOE = 0.6, 0.5, 0.7            # model error of ln(ratio); 0.7 = a factor of 2


# ---------------------------------------------------------------- measured ratios
def measure():
    out = {}
    s, f1, f2, a, b = nm.proc_qf("series-01/02-COSY")
    bx = lambda c1, c2, w1, w2=0.03: nm.box(s, f1, f2, c1, c2, w1, w2)[0]
    fl = lambda c1, c2: float(np.median(s[np.ix_((abs(f1 - c1) > .2) & (abs(f1 - c1) < .5), abs(f2 - c2) < .03)]))
    ref = bx(CH2[0], PPM["CH"], CH2[1])
    out["COSY"] = {"H5/CHOH": (bx(PPM["CH"], PPM["H5"], .04) / ref, fl(PPM["CH"], PPM["H5"]) / ref),
                   "H5/CH2": (bx(*(CH2[0], PPM["H5"], CH2[1])) / ref, fl(PPM["CH"], PPM["H5"]) / ref)}
    s, f1, f2, a, b = nm.proc_qf("series-01/05-HMBC")
    v = {c: nm.box(s, f1, f2, d, PPM["Me19"], 1.0, .015)[0] for c, d in dict(CHOH=75.4, CH2=31.3, C8=42.5, C3=57.1, C9=36.2).items()}
    ref = np.exp(np.mean([np.log(v[c]) for c in ("C8", "C3", "C9")]))
    col = s[(f1 > 85) & (f1 < 125) | (f1 > 150) & (f1 < 200)][:, abs(f2 - PPM["Me19"]) < .015]
    n = float(np.median(col.max(1))) / ref
    out["HMBC"] = {"Me19/C-OH": (v["CHOH"] / ref, n), "Me19/CH2": (v["CH2"] / ref, n)}
    q, f1, f2 = nm.noesy_spectrum()
    H = dict(H5=(5.39, .03), CH=(3.43, .03), CH2=CH2, H3=(3.31, .03), H13=(4.35, .03), Me19=(.90, .02))
    rng = np.random.default_rng(0)
    noise = np.std([nm.volume(q, f1, f2, rng.uniform(5.75, 6.6), H[k][0], .055, .03) for k in ("H5", "H13", "CH", "H3") for _ in range(100)])
    both = lambda x, y: [-nm.volume(q, f1, f2, H[p][0], H[r][0], H[p][1] + .025, H[r][1]) for r, p in ((x, y), (y, x))]
    r = np.sqrt(np.prod(both("H13", "H3")))
    out["NOESY"], out["NOESY_unusable"] = {}, {}
    for x, y in (("CH", "H5"), ("CH2", "H5"), ("CH", "H3"), ("CH2", "H3"), ("CH", "Me19"), ("CH2", "Me19")):
        v = both(x, y)
        if min(v) <= 0:                          # the two sides of the diagonal disagree in sign: baseline artefact
            out["NOESY_unusable"][f"{x}/{y}"] = [t / r for t in v]; continue
        out["NOESY"][f"{x}/{y}"] = (float(np.sqrt(v[0] * v[1]) / r), float(noise / r), float(abs(np.log(v[0] / v[1])) / 2))
    return out


# ---------------------------------------------------------------- COSY forward model (Spynach operators)
def grid():
    x, a, b = nm.load("series-01/02-COSY")
    n2 = nm.undigital(x[:1], a).shape[1]
    return dict(sw=float(a["SW_h"]), n1=x.shape[0], n2=n2, o1=float(a["O1"]))


def cosy_boxes(J, lw, g, jme=1.5, order=-1, angle=np.pi / 4, raw=False):
    n = len(SPINS)
    ss = spynach.create({"isotopes": ["1H"] * n, "magnet": B0}, {"zeeman": {"scalar": [PPM[k] for k in SPINS]},
                        "coupling": {"scalar": [[float(J[i, j]) if j > i else 0 for j in range(n)] for i in range(n)]}})
    ss = spynach.basis(ss, {"formalism": "zeeman-hilb", "approximation": "none"})
    D = lambda A: A.toarray() if hasattr(A, "toarray") else np.asarray(A)
    bf = 500.3
    H = D(spynach.frqoffset(ss, spynach.hamiltonian(spynach.assume(ss, "nmr")), {"spins": ["1H"], "offset": g["o1"]}))
    E, V = np.linalg.eigh(H); T = lambda A: V.conj().T @ A @ V
    Lx = D(spynach.operator(ss, "Lx", "1H")); Lz = D(spynach.state(ss, "Lz", "1H")); mz = np.diag(Lz).real
    R = lambda th: D(spynach.propagator(ss, Lx, th))
    rho = R(np.pi / 2) @ Lz @ R(np.pi / 2).conj().T
    rho = rho * (np.abs(mz[:, None] - mz[None, :] - order * (mz.max() - mz.min()) / n) < 1e-6)
    rho, P = T(rho), T(R(angle))
    dt = 1 / g["sw"]; w = E[:, None] - E[None, :]
    t1, t2 = np.arange(g["n1"]) * dt, np.arange(g["n2"]) * dt
    Yt = P @ (rho * np.exp(-1j * w[None] * t1[:, None, None])) @ P.conj().T
    if raw:
        c = T(D(spynach.state(ss, "L+", "1H"))); k = np.abs(c) > 1e-10
        return (Yt[:, k] * c.conj()[k]) @ np.exp(-1j * np.outer(w[k], t2))
    f = np.arange(2048) / 2048 * g["sw"]; f = np.where(f >= g["sw"] / 2, f - g["sw"], f)
    F1 = np.arange(1024) / 1024 * g["sw"]; F1 = np.where(F1 >= g["sw"] / 2, F1 - g["sw"], F1)
    ppm = lambda fr: (g["o1"] + fr) / bf
    res = {}
    for spin in ("H5", "CH"):
        c = T(D(spynach.state(ss, ["L+"], [SPINS.index(spin)]))); k = np.abs(c) > 1e-10
        env = nm.sine(len(t2)) * np.exp(-np.pi * lw * t2) * (np.cos(np.pi * jme * t2) ** 3 if spin == "H5" else 1)
        fm = np.average(-w[k] / (2 * np.pi), weights=np.abs(c[k]) ** 2)      # sign convention of the detected frequency
        sg = 1 if abs(ppm(fm) - PPM[spin]) < abs(ppm(-fm) - PPM[spin]) else -1
        sel = np.abs(ppm(sg * f) - PPM[spin]) <= .03                      # F2 columns in the box
        B = np.exp(-1j * np.outer(w[k], t2)) * env
        G = B @ np.exp(-2j * np.pi * np.outer(t2, f[sel]))                 # element -> F2 column
        S = (Yt[:, k] * c.conj()[k]) @ G * (nm.sine(len(t1)) * np.exp(-np.pi * lw * t1))[:, None]
        S = np.abs(np.fft.fft(S, 1024, axis=0))
        res[spin] = (ppm(sg * order * F1), S)
    bx = lambda spin, c, w_: res[spin][1][np.abs(res[spin][0] - c) <= w_].max()
    ref = bx("CH", *CH2)
    return bx("H5", PPM["CH"], .04) / ref, bx("H5", *CH2) / ref


# ---------------------------------------------------------------- HMBC and NOE forward models
def hmbc_amp(J, lw, d6=0.0625, sw=4032.258, n=955):
    t = np.arange(n) / sw
    return abs(np.sin(np.pi * J * d6)) * np.abs(np.fft.fft(np.sin(np.pi * J * t) * nm.sine(n) * np.exp(-np.pi * lw * t), 4096)).max()


def particle(job):
    cand, ep, geo, seed, g = job
    r = np.random.default_rng(seed); N = r.normal; ix = {s: i for i, s in enumerate(SPINS)}
    J = np.zeros((6, 6))
    def put(a, b, v): i, j = sorted((ix[a], ix[b])); J[i, j] = v
    swap = r.random() < .5                       # which CH2 proton is the 2.13 one is not assumed
    A, B = ("Hb", "Ha") if swap else ("Ha", "Hb")
    pos = lambda m, s: max(0.0, N(m, s))
    put("CH", A, pos(geo["J_CH_Ha"], 1.5)); put("CH", B, pos(geo["J_CH_Hb"], 1.5))
    put("Ha", "Hb", N(-17, 2)); put("CH", "OH", pos(5, 2)); put("H5", "H3", N(-1.5, .7))
    if cand == "7-OH":
        put("H5", A, pos(geo["J_H5_Ha"], 1.5)); put("H5", B, pos(geo["J_H5_Hb"], 1.5)); put("H5", "CH", N(0, .5))
        put("H3", "Ha", N(1.5, 1)); put("H3", "Hb", N(1.5, 1)); put("CH", "H3", 0)
    else:
        put("H5", "CH", pos(geo["J_H5_CH"], 1.5)); put("H5", "Ha", N(0, .5)); put("H5", "Hb", N(0, .5))
        put("CH", "H3", N(1.5, 1)); put("H3", "Ha", N(0, .5)); put("H3", "Hb", N(0, .5))
    lw = r.uniform(1, 4)
    c1, c2 = cosy_boxes(J, lw, g)
    ref = np.exp(np.mean([np.log(hmbc_amp(r.uniform(1, 8), lw)) for _ in range(3)]))
    three, four = hmbc_amp(r.uniform(1, 8), lw) / ref, hmbc_amp(r.uniform(0, 1), lw) / ref
    pred = {"COSY": {"H5/CHOH": c1, "H5/CH2": c2},
            "HMBC": {"Me19/C-OH": three if cand == "7-OH" else four, "Me19/CH2": four if cand == "7-OH" else three}}
    r0 = geo["r6_H3_H13"] ** -6; pred["NOESY"] = {}
    for p in ("H5", "H3", "Me19"):
        k = 3 if p == "Me19" else 1
        pred["NOESY"][f"CH/{p}"] = k * geo[f"r6_CH_{p}"] ** -6 / r0
        pred["NOESY"][f"CH2/{p}"] = k * (geo[f"r6_Ha_{p}"] ** -6 + geo[f"r6_Hb_{p}"] ** -6) / r0
    return cand, ep, pred


def loglik(obs, pred, s, out=0.05):
    L = 0.0
    for k, o in obs.items():
        sd = np.hypot(s, o[2]) if len(o) > 2 else s
        z = (np.log(np.hypot(o[0], 0)) - np.log(np.hypot(pred[k], o[1]))) / sd
        L += np.log((1 - out) * np.exp(-z * z / 2) / (sd * np.sqrt(2 * np.pi)) + out / LNRANGE)
    return L


def main():
    obs = measure(); geo = json.load(open(f"{HERE}/geometry.json")); g = grid()
    jobs = [(c, e, geo[c][e], 1000 * (c == "6-OH") + 10000 * e + k, g) for c in ("6-OH", "7-OH") for e in range(2) for k in range(K)]
    with Pool(4) as p:
        parts = p.map(particle, jobs, chunksize=20)
    S = dict(COSY=S_COSY, HMBC=S_HMBC, NOESY=S_NOE); cand = np.array([q[0] for q in parts])
    ep = np.array([q[1] for q in parts])

    def evidence(specs, out=.05, scale=1.0):
        L = sum(np.array([loglik(obs[s], q[2][s], S[s] * scale, out) for q in parts]) for s in specs)
        L = L if len(specs) else np.zeros(len(parts))
        m = {c: float(np.log(np.mean(np.exp(L[cand == c] - L.max()))) + L.max()) for c in ("6-OH", "7-OH")}
        return m["7-OH"] - m["6-OH"], L

    post = lambda lnbf, prior: 1 / (1 + np.exp(-lnbf) * (1 - prior) / prior)
    ORDER = ["COSY", "HMBC", "NOESY"]
    R = {"observed": obs, "steps": [], "alone": {}, "leave_one_out": {}, "sensitivity": {}}
    for i in range(4):
        b = evidence(ORDER[:i])[0]
        R["steps"].append({"after": ORDER[:i], "ln_BF": b, "p7_prior0.5": post(b, .5), "p7_prior0.05": post(b, .05)})
    for s in ORDER:
        R["alone"][s] = evidence([s])[0]
        R["leave_one_out"][s] = evidence([t for t in ORDER if t != s])[0]
    for name, kw in {"outlier 1%": dict(out=.01), "outlier 20%": dict(out=.2), "model errors x2": dict(scale=2.0)}.items():
        R["sensitivity"][name] = evidence(ORDER, **kw)[0]
    _, L = evidence(ORDER)
    w = np.exp(L - L.max()); R["epimer_weights_7-OH"] = [float(w[(cand == "7-OH") & (ep == e)].sum() / w[cand == "7-OH"].sum()) for e in range(2)]
    R["epimer_is_paper_7-OH"] = [x["is_paper"] for x in geo["7-OH"]]
    # 'none of these' check: prior-predictive median and 90 % range of each peak under each candidate (NOE: per epimer spread)
    R["predictive"] = {}
    for s in ORDER:
        for k, o in obs[s].items():
            for c in ("6-OH", "7-OH"):
                rng = np.random.default_rng(1)
                v = np.array([np.hypot(q[2][s][k], o[1]) for q in parts if q[0] == c]) 
                v = v * np.exp(rng.normal(0, S[s], len(v)))
                R["predictive"][f"{s} {k} | {c}"] = dict(obs=o[0], lo=float(np.quantile(v, .05)), med=float(np.median(v)), hi=float(np.quantile(v, .95)))
    json.dump(R, open(f"{HERE}/results.json", "w"), indent=1)
    np.savez_compressed(f"{HERE}/particles.npz", cand=cand, ep=ep, preds=np.array([json.dumps(q[2]) for q in parts]))
    return R


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
