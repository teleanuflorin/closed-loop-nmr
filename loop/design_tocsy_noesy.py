"""Two-stage protocol that does not rely on predicted 1H-1H couplings:

  stage 1  selective TOCSY decides the connectivity (which carbon carries the group),
  stage 2  selective NOESY decides the stereochemistry (and re-checks the connectivity).

In stage 1 the couplings are treated as unknown: every vicinal J is drawn uniformly from 0.5-13 Hz and every
allylic J from 0 to -3 Hz, the SAME draws for both epimers. The TOCSY evidence is therefore identical for epimers and
cannot shift alpha/beta, whatever the measured transfer is. The NOESY integrals do not depend on J at all; they use
the predicted 3D geometry, tau_c and leakage with their uncertainties. A quarter of the NOESY particles take a random
high-energy conformer (other ring forms), because a wrong ring shape is what misleads NOESY.

python design_tocsy_noesy.py case_taxane004_stereo.json --out results/taxane004_tocsy_noesy           # everything
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import os
import time

import numpy as np

import design_multi as dm
import selexp
import seltocsy

P_ALT = 0.25       # share of NOESY particles that use any other ring shape, from the file case["alternative_conformers"]
EIG_K = 300        # particles per hypothesis used to rank experiments (the update uses all)
MAX_TOCSY, BUDGET_S, STOP = 4, 3600.0, 0.99
ADD_SCANS = True   # the loop may go back to an experiment and add scans to it. False: every experiment at most once, as in all stored results


def sub(case, kind):
    return {**case, "experiment_menu": {kind: case["experiment_menu"][kind]}}


def connectivity_classes(case):
    """Candidates with the same coupled network and assignment (epimers) share a class."""
    key = lambda c: json.dumps([[[(g["n"], g["peak"], g.get("dppm", 0)) for g in f["groups"]],
                                 sorted((a, b) for a, b, *_ in f["J"])] for f in c["fragments"]])
    keys = [key(c) for c in case["candidates"]]
    uniq = list(dict.fromkeys(keys))
    return np.array([uniq.index(k) for k in keys])


def has_stereoisomers(case):
    """True if two candidates have the same constitution (same SMILES once stereochemistry is dropped).
    Regioisomers can share a coupled network, so connectivity_classes alone is not the right test."""
    from rdkit import Chem
    smi = [c.get("smiles") for c in case["candidates"]]
    if not all(smi):
        return False
    flat = [Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=False) for s in smi]
    return len(set(flat)) < len(flat)


def alt_file(case):
    """Path of the alternative ring shapes: as given, or next to this script. None if the case has none."""
    f = case.get("alternative_conformers")
    if not f:
        return None
    return f if os.path.exists(f) else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "examples", f)


def unknown_J(cand, rng):
    """Copy of a candidate without J prediction: broad couplings, no conformer dependence."""
    c = {k: v for k, v in cand.items() if k not in ("conformers", "carbons", "JCH")}
    fr = []
    for f in cand["fragments"]:
        J = []
        for a, b, j, s in f["J"]:
            if j < -5:                       # geminal sp3: well known
                J.append([a, b, rng.normal(-13.5, 1.0), 0.0])
            elif j == 1.5:                   # =CH2 geminal
                J.append([a, b, rng.uniform(0.0, 3.0), 0.0])
            elif j < 0:                      # allylic
                J.append([a, b, rng.uniform(-3.0, 0.0), 0.0])
            else:                            # vicinal
                J.append([a, b, rng.uniform(0.5, 13.0), 0.0])
        fr.append({**f, "J": J})
    return {**c, "fragments": fr}


def truth_draw(case, ci, scenario, rng):
    """Parameters of one synthetic sample. The predictions never change; only the sample does."""
    c = json.loads(json.dumps(case))
    cand = c["candidates"][ci]
    if scenario == "J off":                  # every vicinal J 3 Hz (1 sigma) away from the prediction instead of 1
        for f in cand["fragments"]:
            for j in f["J"]:
                if j[2] > 1.6 or 0 <= j[2] < 1.4:
                    j[3] = 3.0
    if scenario == "other conformer":        # the real molecule sits in one of the other computed conformers
        o = cand["conformers"][1:]
        cand["conformers"] = [o[rng.integers(len(o))]]
    if scenario == "ring flipped":           # ring C in its other form (not among the predicted conformers); see alt_file
        cand["conformers"] = [json.load(open(alt_file(case)))["ring_flipped"][ci]]
    if scenario == "NOE off":                # distances twice as uncertain, tumbling twice as slow as assumed
        c["uncertainty"]["r6_lognormal"] *= 2
        c["uncertainty"]["tau_c_ns"] *= 2
    return selexp.sample(c, cand, rng)


def _job(a):
    what, case, ci, scenario, seeds, p_alt = a
    if what == "tocsy":
        lib = selexp.Library(sub(case, "tocsy"))
        rs = [np.random.default_rng([11, ci, s]) for s in seeds]
        return np.array([lib.predict(selexp.sample(case, unknown_J(case["candidates"][ci], r), r)) for r in rs])
    if what == "noesy":
        lib = selexp.Library(sub(case, "noesy"))
        cand, out = case["candidates"][ci], []
        alt = json.load(open(alt_file(case)))["alternatives"][ci] if p_alt and alt_file(case) else []
        for s in seeds:
            r = np.random.default_rng([12, ci, s])
            c = {**cand, "conformers": [alt[r.integers(len(alt))]]} if alt and r.random() < p_alt else cand
            out.append(lib.predict(selexp.sample(case, c, r)))
        return np.array(out)
    T, N = selexp.Library(sub(case, "tocsy")), selexp.Library(sub(case, "noesy"))
    ds = [truth_draw(case, ci, scenario, np.random.default_rng([13, ci, s])) for s in seeds]
    return np.array([np.concatenate([T.predict(d), N.predict(d)]) for d in ds])


def loglik(y, mu, lib, e, sn):
    return selexp.loglik(y[None], mu[:, :, e].reshape(-1, mu.shape[-1]), sn, lib.model_abs[e], lib.model_rel[e]).reshape(mu.shape[:2])


def post(logW):
    p = np.exp(logW - logW.max()).sum(1)
    return p / p.sum()


def stage(lib, mu, p0, truth, snr, rng, clock, stop, nmax, first):
    """Sequential design with one kind; hypotheses = rows of mu. Returns [(e, ns, y, posterior, clock)], fresh particles.
    With ADD_SCANS an experiment can be measured again: y is then the average of the new scans alone, and "added" is set."""
    M, K, E, R = mu.shape
    logW = np.log(np.maximum(np.repeat(np.asarray(p0)[:, None], K, 1), 1e-300) / K)
    s1, left, out = lib.noise_1scan(snr), list(range(E)), []
    seen = {}
    while left and len(out) < nmax and clock < BUDGET_S and post(logW).max() < stop:
        key = (snr, len(out)) if not out else None
        if key in first:                                    # the first choice does not depend on the sample
            e, ns, g = first[key]
        else:
            _, g, _, e, ns = dm.table(lib, mu[:, :EIG_K], logW[:, :EIG_K], snr, left, rng, *([seen] if seen else []))[0]
            if key is not None:
                first[key] = (e, ns, g)
        if g < 0.005:
            break
        sn = s1[e] / np.sqrt(ns)
        y = truth[e] + sn * rng.standard_normal(R)
        y0, n0, v1 = seen.get(e, (0.0, 0, s1[e] ** 2))
        if n0:
            f, v = dm.next_average(mu[:, :, e].reshape(-1, R), lib.model_abs[e], lib.model_rel[e], v1, y0, n0)
            logW = logW + dm.loglik_var(y[None], f, v + sn ** 2).reshape(M, K)
        else:
            logW = logW + loglik(y, mu, lib, e, sn)
        logW -= logW.max()
        clock += lib.time_s(e, ns)
        if ADD_SCANS:
            seen[e] = (n0 * y0 + ns * y) / (n0 + ns), n0 + ns, v1
        else:
            left.remove(e)
        out.append({"experiment": lib.exps[e].label(), "ns": int(ns), "y": y.tolist(), "p": post(logW).tolist(), "time_s": clock})
        if n0:
            out[-1]["added"] = True
    return out, clock


_G = {}


def _init(d):
    global ADD_SCANS
    ADD_SCANS = d.get("add_scans", ADD_SCANS)            # worker processes started by spawn do not see a change made in the parent
    _G.update(d)
    c = json.loads(json.dumps(_G["case"]))
    c["design"]["eig_outer_samples"] = 150
    _G["T"], _G["N"], _G["firstT"], _G["firstB"] = selexp.Library(sub(c, "tocsy")), selexp.Library(sub(c, "noesy")), {}, {}


def two_stage(truth, snr, seed):
    g, rng = _G, np.random.default_rng(seed)
    cls, prior = g["cls"], g["prior"]
    nT = len(g["T"].exps)
    pc = np.array([prior[cls == k].sum() for k in range(cls.max() + 1)])
    s1, clock = stage(g["T"], g["muT"], pc, truth[:nT], snr, rng, 0.0, STOP, MAX_TOCSY, g["firstT"])
    qc = np.array(s1[-1]["p"]) if s1 else pc               # no informative TOCSY: go straight to NOESY
    within = prior / pc[cls]
    for h in s1:
        h["p"] = (np.array(h["p"])[cls] * within).tolist()                # epimer ratio untouched
    s2, clock = stage(g["N"], g["muN"], qc[cls] * within, truth[nT:], snr, rng, clock, STOP, 99, {})
    return s1 + s2, len(s1)


def tocsy_only(truth, snr, seed):
    g = _G
    h, clock = stage(g["T"], g["muB"], g["prior"], truth[:len(g["T"].exps)], snr, np.random.default_rng(seed), 0.0, STOP, 99, g["firstB"])
    return h, len(h)


def _run(a):
    name, truth, ci, snr, sc, seed = a
    h, n1 = {"TOCSY then NOESY": two_stage, "TOCSY only": tocsy_only}[name](truth, snr, seed)
    return name, sc, snr, ci, h, n1


def run_case(case, snr, out, workers=4, seed=0, KT=1200, KN=1000):
    """The default protocol for stereoisomers, one run on the case's ground truth. Writes <out>/run_snr<snr>.json."""
    names, cls = [c["name"] for c in case["candidates"]], connectivity_classes(case)
    if not alt_file(case):
        print("WARNING: no alternative_conformers in the case: NOESY trusts the predicted ring shapes, and a wrong one can mislead it")
    os.makedirs(out, exist_ok=True)
    cache = f"{out}/library.npz"
    key = json.dumps([{k: v for k, v in case.items() if k not in ("noise", "ns", "truth")}, KT, KN, P_ALT], sort_keys=True)
    if os.path.exists(cache) and str(np.load(cache)["key"]) == key:
        z = np.load(cache)
        muT, muN = z["muT"], z["muN"]
    else:
        split = lambda N: [list(range(N))[i::workers] for i in range(workers)]
        reps = [int(np.flatnonzero(cls == k)[0]) for k in range(cls.max() + 1)]
        jobs = [("tocsy", case, c, None, s, 0) for c in reps for s in split(KT)]
        jobs += [("noesy", case, c, None, s, P_ALT) for c in range(len(names)) for s in split(KN)]
        with mp.get_context("spawn").Pool(workers) as pool:
            r = pool.map(_job, jobs, chunksize=1)
        r = [np.concatenate(r[i:i + workers]) for i in range(0, len(r), workers)]
        muT, muN = np.array(r[:len(reps)]), np.array(r[len(reps):])
        np.savez_compressed(cache, muT=muT, muN=muN, key=key)
    prior = np.array([c["prior"] for c in case["candidates"]], float)
    _init({"case": case, "cls": cls, "prior": prior / prior.sum(), "muT": muT, "muN": muN})
    t = case["truth"]
    d = selexp.sample(case, case["candidates"][t["candidate"]], np.random.default_rng(t["seed"]))
    truth = np.concatenate([_G["T"].predict(d), _G["N"].predict(d)])
    h, n1 = two_stage(truth, snr, seed)
    print(f"protocol: TOCSY then NOESY, truth {names[t['candidate']]}, SNR {snr:g}")
    for i, s in enumerate(h):
        print(f"{i + 1}. {s['experiment']}, ns {s['ns']} (t = {s['time_s'] / 60:.1f} min) -> " + ", ".join(f"{n}: {p:.3f}" for n, p in zip(names, s["p"])))
    json.dump({"protocol": "tocsy-noesy", "truth": names[t["candidate"]], "snr": snr, "names": names, "n_tocsy": n1, "steps": h},
              open(f"{out}/run_snr{snr:g}.json", "w"), indent=1, ensure_ascii=False)
    return h


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("case")
    ap.add_argument("--out", default="results/taxane004_tocsy_noesy")
    ap.add_argument("--per-candidate", type=int, default=50)
    ap.add_argument("--snr", default="1000,100,30")
    ap.add_argument("--strategies", default="TOCSY then NOESY,TOCSY only")
    ap.add_argument("--samples", default="as predicted,J off,other conformer,NOE off,ring flipped", help="how the synthetic samples differ from the predictions")
    ap.add_argument("--p-alt", type=float, default=P_ALT, help="0 = trust the predicted conformers")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--once", action="store_true", help="every experiment at most once, as in the stored results")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    case = seltocsy.load_case(a.case)
    M, scen = len(case["candidates"]), a.samples.split(",")
    cls = connectivity_classes(case)
    KT, KN, n = 1200, 1000, a.per_candidate
    cache, key = f"{a.out}/library.npz", json.dumps([{k: v for k, v in case.items() if k != "alternative_conformers"}, KT, KN, n, scen, a.p_alt], sort_keys=True)
    ctx = mp.get_context("spawn")
    if os.path.exists(cache) and str(np.load(cache)["key"]) == key:
        z = np.load(cache)
        muT, muN, muB, tr = z["muT"], z["muN"], z["muB"], z["tr"]
    else:
        t0, w = time.time(), a.workers
        split = lambda N: [list(range(N))[i::w] for i in range(w)]
        reps = [int(np.flatnonzero(cls == k)[0]) for k in range(cls.max() + 1)]
        jobs = [("tocsy", case, c, None, s, 0) for c in reps for s in split(KT)] + [("noesy", case, c, None, s, a.p_alt) for c in range(M) for s in split(KN)]
        jobs += [("truth", case, c, s, [1000 * k + i for i in range(n)], 0) for k, s in enumerate(scen) for c in range(M)]
        with ctx.Pool(w) as pool:
            r = pool.map(_job, jobs, chunksize=1)
        a1, a2 = len(reps) * w, len(reps) * w + M * w
        muT = np.array([np.concatenate(r[i:i + w]) for i in range(0, a1, w)])
        muN = np.array([np.concatenate(r[i:i + w]) for i in range(a1, a2, w)])
        tr = np.array(r[a2:]).reshape(len(scen), M, n, -1, muT.shape[-1])
        muB = np.load("results/taxane004_stereo/library.npz")["mu"][:, :, :muT.shape[2]]    # trusted J's: the design_multi library
        np.savez_compressed(cache, muT=muT, muN=muN, muB=muB, tr=tr, key=key)
        print(f"library in {time.time() - t0:.0f} s; classes {cls.tolist()}", flush=True)
    prior = np.array([c["prior"] for c in case["candidates"]])
    g = {"case": case, "cls": cls, "prior": prior / prior.sum(), "muT": muT, "muN": muN, "muB": muB, "add_scans": not a.once}
    names = [c["name"] for c in case["candidates"]]
    with ctx.Pool(a.workers, initializer=_init, initargs=(g,)) as pool:
        for snr in map(float, a.snr.split(",")):
            for st in a.strategies.split(","):
                jobs = [(st, tr[k, c, i], c, snr, s, 1000 * k + 100 * c + i) for k, s in enumerate(scen) for c in range(M) for i in range(n)]
                t0, res = time.time(), pool.map(_run, jobs, chunksize=4)
                rows = []
                for s in scen:
                    x = [q for q in res if q[1] == s]
                    P = np.array([q[4][-1]["p"] for q in x]); ci = np.array([q[3] for q in x])
                    top, dec = P.argmax(1), P.max(1) >= STOP
                    t = np.array([q[4][-1]["time_s"] for q in x]) / 60
                    n1 = np.array([q[5] for q in x]); nn = np.array([len(q[4]) for q in x])
                    rows.append({"strategy": st, "snr": snr, "sample": s, "n": len(x), "decided": int(dec.sum()),
                                 "wrong": int((dec & (top != ci)).sum()), "wrong_connectivity": int((dec & (cls[top] != cls[ci])).sum()),
                                 "top_right": int((top == ci).sum()), "median_min": round(float(np.median(t)), 2),
                                 "p90_min": round(float(np.percentile(t, 90)), 1), "median_tocsy": float(np.median(n1)),
                                 "median_experiments": float(np.median(nn)), "one_plus_one": int(((n1 == 1) & (nn == 2) & dec).sum())})
                    print(json.dumps(rows[-1]), flush=True)
                tag = f"{st.replace(' ', '_')}_snr{snr:g}"
                json.dump({"names": names, "rows": rows, "runs": [{"sample": q[1], "truth": q[3], "tocsy": q[5],
                          "steps": [{k: v for k, v in h.items() if k != "y"} for h in q[4]]} for q in res]},
                          open(f"{a.out}/{tag}.json", "w"), ensure_ascii=False)
                print(f"# {tag}: {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
