"""Tests 1, 3 and 4 of PROTOCOL.md: stress, choice of experiments, treatment of the 1H assignment.

    python simulate.py <cases dir with case.json, runs.json, library.npz> <out dir> <assignment|stress|policy> [case,case] [workers]

The loop, the predictions and the seeds are those of ../../../chefnmr2_ten_cases/code. Finished conditions are skipped, so an interrupted run goes on.
library.npz is written by run_case.py --all. One line per simulated sample goes to <out dir>/<test>/<case>.jsonl
"""
import json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.environ.get("TEN", os.path.join(HERE, "..", "..", "..", "chefnmr2_ten_cases", "code"))]
import engine as En
import multiprocessing as mp
import numpy as np
import selexp
D = En.D
MODES = {"known": (0, 0), "unaware": (0, 1), "aware": (1, 1)}                         # predictions average over assignments, samples have another plausible one
STRESS = ("J", "J, variable ones", "conformer", "distance", "shape, included", "shape, not included", "all")
FIXED = (1, 2, 4, 8, 16)
CASES = ["NMRShiftDB2-064", "NMRShiftDB2-204", "NMRShiftDB2-289", "NMRShiftDB2-257", "NMRShiftDB2-247", "NMRexp-480", "NMRexp-110", "NMRexp-056", "NMRexp-462", "SpecTeach-190"]


# ------------------------------------------------------------------ stressed samples

def high_shapes(alt):
    """Indices of the shapes outside the 12 kJ/mol window of the predictions, and the half of them that is taken out."""
    h = [i for i, c in enumerate(alt) if c["E_kJ"] > 12] or list(range(1, len(alt))); return h, h[0::2]


def stressed(case, cand, alt, what, r):
    c = json.loads(json.dumps(case)); h = json.loads(json.dumps(cand))
    if what in ("J", "all"):
        for f in h["fragments"]:
            for j in f["J"]:
                if j[4] not in ("gem3", "gem2", "allyl", "meta"): j[3] = 3.0
    if what == "J, variable ones":                                                   # added after the first case, see the end of PROTOCOL.md
        for f in h["fragments"]:
            for j in f["J"]:
                if j[4] in ("vic", "sp2sp3", "diene", "ene"): j[3] = 3.0
    if what in ("conformer", "all"):
        o = h["conformers"][1:] or [next(a for a in alt if a["E_kJ"] > h["conformers"][0]["E_kJ"] + .01)]; h["conformers"] = [o[r.integers(len(o))]]
    if what in ("distance", "all"): c["uncertainty"]["r6_lognormal"] *= 2; c["uncertainty"]["tau_c_ns"] *= 2
    if what.startswith("shape"):
        o = high_shapes(alt)[what == "shape, not included"]; h["conformers"] = [alt[o[r.integers(len(o))]]]
    return c, h


def sample(a):
    """Exact integrals of one stressed sample for the whole menu."""
    case, cons, alts, ci, s, aware, what = a; cand = case["candidates"][ci]; con = cons[cand["constitution"]]; r = np.random.default_rng([13, ci, s]); c = En.pick(con, cand, r, aware)
    k, c = stressed(case, c, alts[ci], what, np.random.default_rng([14, ci, s])); d = selexp.sample(k, En.strip(c), r)
    return np.concatenate([En.predict(selexp.Library(D.sub(case, q)), d, En.NMAX_SAMPLE) for q in ("tocsy", "noesy")]).astype(np.float32)


def without_held(muN, cons, case, alts, aware):
    """NOESY predictions in which particles that use a held-out shape are replaced by other particles of the same hypothesis."""
    mu = muN.copy(); r = np.random.default_rng(15)
    for ci, cand in enumerate(case["candidates"]):
        held = set(high_shapes(alts[ci])[1]); bad = np.zeros(mu.shape[1], bool)
        for s in range(mu.shape[1]):                                                 # the random numbers of engine.draw, up to the choice of the shape
            q = np.random.default_rng([12, ci, s])
            if aware: q.integers(len(cons[cand["constitution"]]["alt"]))
            bad[s] = q.random() < D.P_ALT and int(q.integers(len(alts[ci]))) in held
        mu[ci, bad] = mu[ci, r.choice(np.flatnonzero(~bad), bad.sum())]
    return mu


# ------------------------------------------------------------------ ways to choose experiments

_table = D.dm.table


def eig32(logW, mu, sn, ma, mr, idx, z):
    """design_multi.eig in single precision: 1.5 times faster, same choices. It only ranks experiments, the update stays in double precision."""
    M, K, R = mu.shape; f = mu.reshape(M * K, R).astype(np.float32); q = f * f; v = np.float32(sn ** 2 + ma ** 2) + np.float32(mr * mr) * q; iv = 1 / v; y = f[idx] + np.sqrt(v[idx]) * z.astype(np.float32)
    l = -.5 * ((y * y) @ iv.T - 2 * (y @ (f * iv).T) + ((q * iv).sum(1) + np.log(v).sum(1))); l[np.arange(len(idx)), idx] = -np.inf; l += logW.reshape(1, -1).astype(np.float32); l -= l.max(1, keepdims=True)
    p = np.exp(l, out=l).reshape(-1, M, K).sum(2).astype(float); p /= p.sum(1, keepdims=True); a = np.exp(logW - logW.max()); a = (a / a.sum()).sum(1); return D.dm.entropy_bits(a) - D.dm.entropy_bits(p).mean()


D.dm.eig = eig32
D.ADD_SCANS = False                                                                 # the stored results were made when every experiment could be measured only once


class Forget(dict):
    def __setitem__(self, k, v): pass


def choose(policy):
    """Replaces the ranking of experiments in the loop. A random choice does not know that a scan is useless, so it never stops for that."""
    D.dm.table = _table
    if policy == "adaptive": return
    D._G["firstT"] = Forget()                                                        # the loop remembers its first choice, which only makes sense for the adaptive one
    def rand(lib, mu, logW, snr, left, rng):
        e = int(rng.choice(left))
        if policy == "random experiment": g, b, t, e, ns = _table(lib, mu, logW, snr, [e], rng)[0]
        elif policy == "random experiment, typical scans": ns = D._G["typical"][snr][lib.exps[e].kind]; t = lib.time_s(e, ns); g = b = 1.0
        else: ns = int(rng.choice(lib.case["ns"])); t = lib.time_s(e, ns); g = b = 1.0
        return [(max(g, 1.0), max(b, 1.0), t, e, ns)]
    D.dm.table = rand


def loop(a):
    truth, ci, snr, seed, policy = a; choose(policy); h, n1 = D.two_stage(truth, snr, seed); g = D._G
    return {"p": np.round(h[-1]["p"], 5).tolist() if h else g["prior"].tolist(), "min": round(h[-1]["time_s"] / 60, 3) if h else 0.0, "n": len(h), "n_tocsy": n1}


def fixed(a):
    """One TOCSY (80 ms) and one NOESY (400 ms) on every peak, equal scans, analysed together."""
    truth, ci, snr, seed, minutes = a; g = D._G; rng = np.random.default_rng(seed); T, N = g["T"], g["N"]; nT = len(T.exps)
    S = [(T, e, 0) for e, x in enumerate(T.exps) if abs(x.delay_s - .08) < 1e-6] + [(N, e, nT) for e, x in enumerate(N.exps) if abs(x.delay_s - .4) < 1e-6]
    per = sum(l.time_s(e, 1) - l.time_s(e, 0) for l, e, _ in S); ns = max(2, int((60 * minutes - sum(l.time_s(e, 0) for l, e, _ in S)) / per)); L = {0: 0.0, nT: 0.0}
    for l, e, o in S:
        sn = l.noise_1scan(snr)[e] / np.sqrt(ns); y = truth[o + e] + sn * rng.standard_normal(truth.shape[-1]); L[o] = L[o] + D.loglik(y, g["muN"] if o else g["muT"], l, e, sn)
    ev = lambda x: np.log(np.exp(x - x.max(1, keepdims=True)).mean(1)) + x.max(1); lp = np.log(g["prior"]) + ev(L[0])[g["cls"]] + ev(L[nT]); p = np.exp(lp - lp.max()); p /= p.sum()
    w = np.exp(L[0] - L[0].max(1, keepdims=True)); ess = (w.sum(1) ** 2 / (w * w).sum(1))[g["cls"][ci]]
    return {"p": np.round(p, 5).tolist(), "min": round(sum(l.time_s(e, ns) for l, e, _ in S) / 60, 3), "n": len(S), "ns": ns, "ess_tocsy": round(float(ess), 1)}


def main(cases, out, test, only, workers):
    ctx = mp.get_context("fork"); os.makedirs(f"{out}/{test}", exist_ok=True)
    for cid in only:
        c = json.load(open(f"{cases}/{cid}/case.json")); case, cons, alts = c["case"], c["constitutions"], c["alternatives"]; z = np.load(f"{cases}/{cid}/library.npz"); ids = [int(i) for i in z["ids"]]
        cls = np.array([h["constitution"] for h in case["candidates"]]); prior = np.array([h["prior"] for h in case["candidates"]], float); prior /= prior.sum(); f = f"{out}/{test}/{cid}.jsonl"
        done = {}
        for l in open(f) if os.path.exists(f) else (): r = json.loads(l); k = (r["mode"], r["snr"], r["sample_kind"], r["policy"]); done[k] = done.get(k, 0) + 1
        typical = {}                                                                 # median scans of the adaptive runs with known assignment, per SNR and kind (added later, see PROTOCOL.md)
        for r in json.load(open(f"{cases}/{cid}/runs.json"))["runs"]:
            if r["mode"] == "known":
                for j, x in enumerate(r["steps"]): typical.setdefault(r["snr"], {"tocsy": [], "noesy": []})["tocsy" if j < r["n_tocsy"] else "noesy"].append(x["ns"])
        typical = {s: {k: min(case["ns"], key=lambda n: abs(n - np.median(v or [case["ns"][0]]))) for k, v in q.items()} for s, q in typical.items()}
        def go(mode, snrs, kind="as predicted", policies=("adaptive",), minutes=None):
            """policies: names, or numbers for the fixed set (multiples of the adaptive time)."""
            todo = [(s, p) for s in snrs for p in policies if done.get((mode, s, kind, str(p)), 0) < len(ids)]
            if not todo: return
            ap, as_ = MODES[mode]; t0 = time.time(); muN = z[f"N{ap}"].astype(float)
            if kind == "as predicted": S = z[f"S{as_}"].astype(float)
            else:
                with ctx.Pool(workers) as p: S = np.array(p.map(sample, [(case, cons, alts, i, q, as_, kind) for q, i in enumerate(ids)], chunksize=4), float)
            if kind == "shape, not included": muN = without_held(muN, cons, case, alts, ap)
            g = {"case": case, "cls": cls, "prior": prior, "muT": z[f"T{ap}"].astype(float), "muN": muN, "typical": typical}
            with ctx.Pool(workers, initializer=En.init, initargs=(g,)) as p:
                for s, pol in todo:
                    t1 = time.time()
                    if isinstance(pol, str): r = p.map(loop, [(S[q], i, s, 1000 + q, pol) for q, i in enumerate(ids)], chunksize=2)
                    else: r = p.map(fixed, [(S[q], i, s, 1000 + q, pol * minutes[s]) for q, i in enumerate(ids)], chunksize=4)
                    with open(f, "a") as h: h.write("".join(json.dumps({"case": cid, "mode": mode, "snr": s, "sample_kind": kind, "policy": str(pol), "sample": q, "truth": i, **x}) + "\n" for q, (i, x) in enumerate(zip(ids, r))))
                    P = np.array([x["p"] for x in r]); C = np.array([P[:, cls == k].sum(1) for k in range(cls.max() + 1)]).T; dec = C.max(1) >= .99; ok = C.argmax(1) == cls[ids]
                    print(cid, mode, s, kind, pol, f"right {(dec & ok).mean():.3f} wrong {(dec & ~ok).mean():.3f}  median {np.median([x['min'] for x in r]):.2f} min  [{time.time() - t1:.0f} s]", flush=True)
        if test == "assignment":
            for m in ("unaware", "aware"): go(m, (1000.0, 30.0))
        if test == "stress":
            for k in STRESS: go("known", (1000.0, 100.0, 30.0), k); go("aware", (100.0,), k)
        if test == "policy":
            for m in ("known", "aware"):
                a = [r for r in json.load(open(f"{cases}/{cid}/runs.json"))["runs"] if r["mode"] == m]; T = {}
                for r in a: T.setdefault(r["snr"], []).append(r["steps"][-1]["time_s"] / 60 if r["steps"] else 0.0)
                if m == "aware":
                    for r in map(json.loads, open(f"{out}/assignment/{cid}.jsonl")):
                        if r["mode"] == "aware": T.setdefault(r["snr"], []).append(r["min"])
                go(m, (1000.0, 100.0, 30.0), policies=("random experiment", "random experiment and scans", "random experiment, typical scans") + FIXED, minutes={s: float(np.mean(v)) for s, v in T.items()})


if __name__ == "__main__":
    a = sys.argv[1:]; main(a[0], a[1], a[2], a[3].split(",") if len(a) > 3 and a[3] else CASES, int(a[4]) if len(a) > 4 else 4)
