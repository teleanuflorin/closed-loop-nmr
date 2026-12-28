"""Bayesian design over the whole selective 1D library (selexp.py): build the library, run the loop.

python design_multi.py case_taxane004_stereo.json                        # truth and SNR from the case file
python design_multi.py case_taxane004_stereo.json --snr 30 --kinds tocsy,noesy
python design_multi.py case_taxane004_stereo.json --replicates 40        # calibration: truths drawn from the prior

Same scheme as design_loop.py (expected information gain per minute, nested Monte Carlo, Bayes update), with
  * experiments of different kinds in one list, each with its own cost, noise and model error;
  * region integrals as data, and a model error that is partly proportional to the predicted signal;
  * an experiment (kind, target, delay) is run at most once, with a chosen number of scans: its model error
    is systematic, so repeating it must not average it away.
"""
from __future__ import annotations

import argparse
import csv
import json
import multiprocessing as mp
import os
import time

import numpy as np

import selexp
import seltocsy
from design_loop import entropy_bits, marginal_over_candidates


def _draws(args):
    case, ci, seeds = args
    lib = selexp.Library(case)
    return np.array([lib.predict(selexp.sample(case, case["candidates"][ci], np.random.default_rng(s))) for s in seeds])


def build(case, workers=4, seed=1):
    """mu (M, K, E, R): particles; test (M, Kt, E, R): independent draws used as synthetic truths."""
    K, Kt = case["design"]["particles_per_candidate"], case["design"]["test_draws_per_candidate"]
    M, jobs = len(case["candidates"]), []
    for ci in range(M):
        s = [[seed, ci, k] for k in range(K + Kt)]
        jobs += [(case, ci, s[i::workers]) for i in range(workers)]
    with mp.get_context("spawn").Pool(workers) as pool:
        res = pool.map(_draws, jobs, chunksize=1)
    mu = np.array([np.concatenate(res[ci * workers:(ci + 1) * workers]) for ci in range(M)])
    return mu[:, Kt:], mu[:, :Kt]


def stressed(case):
    """The same case with a worse truth model, to test the update against predictions that are off:
    J and distance errors doubled, conformer energies +-8 kJ/mol, tau_c doubled. Assignment swaps, if the case has any, 50:50."""
    c = json.loads(json.dumps(case))
    u = c["uncertainty"]
    u["conformer_kJ"], u["r6_lognormal"], u["tau_c_ns"] = 8.0, 2 * u["r6_lognormal"], 2 * u["tau_c_ns"]
    for cand in c["candidates"]:
        for f in cand["fragments"]:
            for j in f["J"]:
                j[3] *= 2
        for x in cand["JCH"]:
            x[3] *= 2
        for x in cand["swaps"] + cand["swaps_C"]:
            x[2] = 0.5
    return c


def eig(logW, mu, sn, ma, mr, idx, z):
    """Expected information gain (bits) about the candidate; the generating particle is left out."""
    M, K, R = mu.shape
    flat = mu.reshape(M * K, R)
    y = flat[idx] + np.sqrt(sn ** 2 + ma ** 2 + (mr * flat[idx]) ** 2) * z
    ll = selexp.loglik(y, flat, sn, ma, mr)
    ll[np.arange(len(idx)), idx] = -np.inf
    p = np.exp(logW - logW.max())
    p = (p / p.sum()).sum(1)
    return entropy_bits(p) - entropy_bits(marginal_over_candidates(logW.reshape(1, -1) + ll, M, K)).mean()


def next_average(mu, ma, mr, v1, y, n):
    """Prediction for the next average of an experiment that already has n scans with mean y, for every particle: (mean, variance), without the
    thermal noise of the new scans. v1: thermal variance of one scan. The model error is the same in every scan of an experiment, so the scans
    taken so far tell part of it, and more scans average the thermal noise but never the model error. n = 0: not measured yet."""
    m2 = ma ** 2 + (mr * mu) ** 2
    if not n:
        return mu, m2
    v = v1 / n
    return mu + m2 / (m2 + v) * (y - mu), m2 * v / (m2 + v)


def loglik_var(y, mu, v):
    """selexp.loglik with a variance (N, R) of its own for every particle."""
    iv = 1 / v
    return -0.5 * ((y ** 2) @ iv.T - 2 * y @ (mu * iv).T + (mu ** 2 * iv).sum(1) + np.log(v).sum(1))


def eig_more(logW, mu, sn, ma, mr, v1, y, n, idx, z):
    """eig for more scans of an experiment that already has n scans with mean y."""
    M, K, R = mu.shape
    f, v = next_average(mu.reshape(M * K, R), ma, mr, v1, y, n)
    v = v + sn ** 2
    ll = loglik_var(f[idx] + np.sqrt(v[idx]) * z, f, v)
    ll[np.arange(len(idx)), idx] = -np.inf
    p = np.exp(logW - logW.max())
    p = (p / p.sum()).sum(1)
    return entropy_bits(p) - entropy_bits(marginal_over_candidates(logW.reshape(1, -1) + ll, M, K)).mean()


def table(lib, mu, logW, snr, allowed, rng, seen=None):
    """Best number of scans for every allowed experiment: rows (bits/min, bits, seconds, e, ns).
    seen: {e: (mean of the scans so far, their number, thermal variance of one scan)}; those rows are for scans added to them."""
    M, K, E, R = mu.shape
    S = lib.case["design"]["eig_outer_samples"]
    p = np.exp(logW - logW.max())
    idx = rng.choice(M * K, size=S, p=(p / p.sum()).ravel())
    z = rng.standard_normal((S, R))
    s1, rows = lib.noise_1scan(snr), []
    for e in allowed:
        best = None
        for ns in lib.case["ns"]:
            t = lib.time_s(e, ns)
            if best and (entropy_bits(np.exp(logW).sum(1) / np.exp(logW).sum()) / t * 60 < best[0]):
                break                                  # even perfect information would not pay for more scans
            if seen and e in seen:
                y, n, v1 = seen[e]
                g = eig_more(logW, mu[:, :, e], s1[e] / np.sqrt(ns), lib.model_abs[e], lib.model_rel[e], v1, y, n, idx, z)
            else:
                g = eig(logW, mu[:, :, e], s1[e] / np.sqrt(ns), lib.model_abs[e], lib.model_rel[e], idx, z)
            row = (60 * g / t, g, t, e, ns)
            best = row if best is None or row[0] > best[0] else best
        rows.append(best)
    return sorted(rows, reverse=True)


def run(lib, mu, truth, snr, rng, kinds=None, log=None, verbose=False):
    """truth (E, R): noise-free data of the true parameters. The model error is not added to it:
    truths are draws from the same uncertainty model but never one of the particles."""
    case = lib.case
    M, K, E, R = mu.shape
    pr = np.array([c["prior"] for c in case["candidates"]], float)
    logW = np.log(np.repeat(pr[:, None] / pr.sum() / K, K, 1))
    left = [e for e in range(E) if kinds is None or lib.exps[e].kind in kinds]
    s1, clock, hist = lib.noise_1scan(snr), 0.0, [{"time_s": 0.0, "posterior": (pr / pr.sum()).tolist()}]
    while left:
        if max(hist[-1]["posterior"]) >= case["design"]["stop_posterior"] or clock >= case["design"]["time_budget_s"]:
            break
        rows = table(lib, mu, logW, snr, left, rng)
        rate, g, t, e, ns = rows[0]
        if g < 0.005:
            break                                      # nothing in the menu is informative any more
        if log is not None:
            log += [{"step": len(hist), "experiment": lib.exps[r[3]].label(), "kind": lib.exps[r[3]].kind, "ns": r[4],
                     "eig_bits": round(r[1], 4), "time_s": round(r[2], 1), "bits_per_min": round(r[0], 4)} for r in rows]
        sn = s1[e] / np.sqrt(ns)
        y = truth[e] + sn * rng.standard_normal(R)
        logW = logW + selexp.loglik(y[None], mu[:, :, e].reshape(M * K, R), sn, lib.model_abs[e], lib.model_rel[e]).reshape(M, K)
        logW -= logW.max()
        left.remove(e)
        clock += t
        p = np.exp(logW).sum(1)
        hist.append({"experiment": lib.exps[e].label(), "kind": lib.exps[e].kind, "e": e, "ns": ns, "eig_bits": g,
                     "time_s": clock, "posterior": (p / p.sum()).tolist(), "y": y.tolist()})
        if verbose:
            print(f"{len(hist) - 1}. {hist[-1]['experiment']}, ns {ns} ({t / 60:.1f} min, EIG {g:.2f} bits) -> "
                  + ", ".join(f"{c['name']}: {q:.3f}" for c, q in zip(case["candidates"], hist[-1]["posterior"])))
    return hist


def confirm(lib, mu, truth, snr, rng, hist, kinds=None, verbose=False):
    """Independent check of a decision with a different kind of experiment (e.g. NOE after J transfer).
    Starts again from equal odds and unweighted particles, uses only kinds not used so far, and runs the most
    informative experiment per minute until one candidate passes 0.95. Returns (agrees, seconds, history):
    agrees is True, False (another candidate wins: do not trust the decision) or None (undecided)."""
    used = {h["kind"] for h in hist[1:]}
    other = [k for k in lib.case["experiment_menu"] if k not in used and (kinds is None or k in kinds)]
    if not other:
        return None, 0.0, []
    case = lib.case
    flat = {**case, "candidates": [{**c, "prior": 1.0} for c in case["candidates"]],
            "design": {**case["design"], "stop_posterior": 0.95, "time_budget_s": 1800}}
    lib2 = selexp.Library(flat)
    h = run(lib2, mu, truth, snr, rng, other, None, verbose)
    p = np.array(h[-1]["posterior"])
    agrees = bool(p.argmax() == np.argmax(hist[-1]["posterior"])) if p.max() >= 0.95 else None
    return agrees, h[-1]["time_s"], h


def _rep(args):
    lib, mu, truth, ci, snr, seed, kinds, check = args
    rng = np.random.default_rng(seed)
    hist = run(lib, mu, truth, snr, rng, kinds)
    ok, t, _ = confirm(lib, mu, truth, snr, rng, hist, kinds) if check else (None, 0.0, [])
    return ci, hist[-1]["posterior"], hist[-1]["time_s"], ok, t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("case")
    ap.add_argument("--snr", type=float)
    ap.add_argument("--kinds", help="comma list; default: the whole menu")
    ap.add_argument("--replicates", type=int, default=0)
    ap.add_argument("--stress", action="store_true", help="replicates with truths from the stressed() model")
    ap.add_argument("--no-confirm", action="store_true", help="replicates without the confirmation step (faster)")
    ap.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1))
    ap.add_argument("--out", help="default: results/taxane004_stereo, or results/<case>_protocol for tocsy-noesy")
    ap.add_argument("--protocol", choices=["auto", "tocsy-noesy", "mixed"], default="auto",
                    help="auto: TOCSY then NOESY (design_tocsy_noesy.py) if some candidates differ only in stereochemistry, "
                         "else the mixed menu. --kinds, --replicates and --stress always mean the mixed menu")
    ap.add_argument("--once", action="store_true", help="TOCSY then NOESY: every experiment at most once, as in the stored results. The mixed menu always works that way")
    a = ap.parse_args()
    case = seltocsy.load_case(a.case)
    if a.protocol != "mixed" and not (a.kinds or a.replicates or a.stress):
        import design_tocsy_noesy as tn
        tn.ADD_SCANS = not a.once
        if a.protocol == "tocsy-noesy" or tn.has_stereoisomers(case):
            stem = os.path.splitext(os.path.basename(a.case))[0].removeprefix("case_")
            return tn.run_case(case, a.snr or case["noise"]["snr_1H_singlet_per_scan"], a.out or f"results/{stem}_protocol", a.workers)
    a.out = a.out or "results/taxane004_stereo"
    snr = a.snr or case["noise"]["snr_1H_singlet_per_scan"]
    kinds = a.kinds.split(",") if a.kinds else None
    lib = selexp.Library(case)
    os.makedirs(a.out, exist_ok=True)
    cache = os.path.join(a.out, "library.npz")
    key = json.dumps({k: v for k, v in case.items() if k not in ("noise", "ns", "truth", "alternative_conformers")}, sort_keys=True)
    if os.path.exists(cache) and str(np.load(cache)["key"]) == key:
        d = np.load(cache)
        mu, test = d["mu"], d["test"]
    else:
        t0 = time.time()
        mu, test = build(case, a.workers)
        np.savez_compressed(cache, mu=mu, test=test, key=key)
        print(f"library {mu.shape} in {time.time() - t0:.0f} s")
    tag = f"snr{snr:g}" + (f"_{'-'.join(kinds)}" if kinds else "")
    if a.replicates:
        if a.stress:
            wide = stressed(case)
            n = max(2, a.replicates // 2)
            test = np.array([_draws((wide, ci, [[77, ci, k] for k in range(n)])) for ci in range(len(mu))])
            tag += "_stress"
        lib.case["design"]["eig_outer_samples"] = 150          # enough to rank experiments, and faster
        rng = np.random.default_rng(5)
        pr = np.array([c["prior"] for c in case["candidates"]])
        jobs = []
        for r in range(a.replicates):
            ci = int(rng.choice(len(pr), p=pr / pr.sum()))
            jobs.append((lib, mu, test[ci, r % test.shape[1]], ci, snr, 100 + r, kinds, not a.no_confirm))
        with mp.get_context("spawn").Pool(a.workers) as pool:
            res = pool.map(_rep, jobs, chunksize=1)
        P = np.array([r[1] for r in res]); ci = np.array([r[0] for r in res]); t = np.array([r[2] for r in res]) / 60
        top = P.argmax(1); done = P.max(1) >= case["design"]["stop_posterior"]
        s = {"snr": snr, "kinds": kinds or "all", "stress": a.stress, "replicates": a.replicates, "decided": int(done.sum()),
             "decided_correct": int((done & (top == ci)).sum()), "top_correct": int((top == ci).sum()),
             "mean_posterior_of_top": float(P.max(1).mean()), "median_time_min": float(np.median(t)), "max_time_min": float(t.max())}
        if a.no_confirm:
            json.dump(s, open(os.path.join(a.out, f"replicates_{tag}.json"), "w"), indent=1)
            print(json.dumps(s))
            return
        ok, good = [r[3] for r in res], top == ci
        s["confirmation"] = {n: {"right": int(sum(o is v and g for o, g in zip(ok, good))), "wrong": int(sum(o is v and not g for o, g in zip(ok, good)))}
                             for n, v in (("agrees", True), ("disagrees", False), ("undecided", None))}
        s["confirmation"]["median_extra_min"] = float(np.median([r[4] for r in res]) / 60)
        json.dump(s, open(os.path.join(a.out, f"replicates_{tag}.json"), "w"), indent=1)
        print(json.dumps(s))
        return
    t = case["truth"]
    truth = lib.predict(selexp.sample(case, case["candidates"][t["candidate"]], np.random.default_rng(t["seed"])))
    log = []
    print("truth:", case["candidates"][t["candidate"]]["name"], " SNR", snr)
    h = run(lib, mu, truth, snr, np.random.default_rng(0), kinds, log, True)
    print("confirmation with another kind of experiment (from equal odds):")
    ok, _, h2 = confirm(lib, mu, truth, snr, np.random.default_rng(1), h, kinds, True)
    print("agrees:", ok)
    json.dump({"confirmation": {"agrees": ok, "history": h2}, "truth": case["candidates"][t["candidate"]]["name"], "snr": snr, "names": [c["name"] for c in case["candidates"]],
               "regions_ppm": lib.regions, "history": h}, open(os.path.join(a.out, f"run_{tag}.json"), "w"), indent=1, ensure_ascii=False)
    with open(os.path.join(a.out, f"eig_{tag}.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, list(log[0])); wr.writeheader(); wr.writerows(log)


if __name__ == "__main__":
    main()
