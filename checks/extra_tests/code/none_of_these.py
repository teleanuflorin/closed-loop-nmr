"""Test 2 of PROTOCOL.md: the loop for measured spectra with the right structure listed or missing, three extra NOESY scans, and a "none of these" hypothesis N.

    python none_of_these.py <cases dir with case.json, library.npz> <work dir> <samples per case> [case,case] [workers]

One line per run goes to <work dir>/none.jsonl. Finished runs are skipped.
"""
import contextlib, io, json, os, shutil, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault("TEN", os.path.join(HERE, "..", "..", "..", "chefnmr2_ten_cases", "code")); sys.path[:0] = [os.environ.get("REAL", os.path.join(HERE, "..", "..", "..", "real_sample"))]
import real_sample as R, test_real_sample as TT
import engine as En, seltocsy
import multiprocessing as mp
import numpy as np
from scipy.special import logsumexp
PRIORS, MAX, NONE_K = (.10, .25, .50), 12, 400
CASES = ["NMRShiftDB2-064", "NMRShiftDB2-204", "NMRShiftDB2-289", "NMRShiftDB2-257", "NMRShiftDB2-247", "NMRexp-480", "NMRexp-110", "NMRexp-056", "NMRexp-462", "SpecTeach-190"]


def prepare(cid, cases, work, drop):
    """Case file and predictions of one candidate list. drop: constitution taken out, or None."""
    b = f"{work}/base/{cid}_{'listed' if drop is None else drop}"
    if os.path.exists(f"{b}/ok"): return b
    os.makedirs(b, exist_ok=True); c = json.load(open(f"{cases}/{cid}/case.json")); z = np.load(f"{cases}/{cid}/library.npz"); T, N = z["T1"].astype(np.float32), z["N1"].astype(np.float32); H = c["case"]["candidates"]
    if drop is not None:
        keep = [i for i, h in enumerate(H) if h["constitution"] != drop]; T, N = np.delete(T, drop, 0), N[keep]; c["constitutions"].pop(drop); c["alternatives"] = [c["alternatives"][i] for i in keep]
        c["case"]["candidates"] = [{**H[i], "constitution": H[i]["constitution"] - (H[i]["constitution"] > drop)} for i in keep]
    json.dump(c, open(f"{b}/case.json", "w")); np.save(f"{b}/library_tocsy.npy", T); np.save(f"{b}/library_noesy.npy", N); open(f"{b}/ok", "w").close(); return b


# ------------------------------------------------------------------ the hypothesis N

def lik_none(S, x, y, s, use, mu, ma, mr, ref):
    """ln p(spectrum | none of these): every region on its own, half the weight on the predictions of all candidates for this region, half on their
    predictions for any other region (per proton), averaged over the free scale like the candidates."""
    r = np.random.default_rng([16, x["target"], int(x["mix"]), x["kind"] == "noesy"]); L = S["lib"]["tocsy"]; n = np.zeros(len(S["regions"]))
    for i, p in enumerate(S["case"]["measured_peaks"]): n[L.region_of[i]] += p["nH"]
    n = n[use]; sel = int(np.flatnonzero(np.flatnonzero(use) == x["region"])[0]); m = mu.reshape(-1, mu.shape[-1]); o = [i for i in range(len(n)) if i != sel]; A = []
    for i in range(len(n)):
        own = m[r.integers(len(m), size=NONE_K), i]
        if i == sel or len(o) < 2: A.append(np.concatenate([own, m[r.integers(len(m), size=NONE_K), i]])); continue
        j = r.choice([k for k in o if k != i], NONE_K); A.append(np.concatenate([own, m[r.integers(len(m), size=NONE_K), j] * n[i] / n[j]]))
    A = np.array(A).T; c = np.log(max(y[ref].sum(), 3 * np.sqrt((s[ref] ** 2).sum())) / max(float(np.median(mu[..., ref].sum(-1))), .05)); out = []
    for k, z in enumerate(R.Z):
        g = np.exp(c + z); v = s ** 2 + g * g * (ma ** 2 + (mr * A) ** 2); out.append(R.LZ[k] + (logsumexp(-.5 * ((y - g * A) ** 2 / v + np.log(v)), axis=0) - np.log(len(A))).sum())
    return float(logsumexp(out))


def odds(S, prior_none):
    """Odds after every spectrum, per constitution and N last. prior_none None: without N (the present loop)."""
    n = S["cls"].max() + 1; H = len(S["cls"]); q0 = prior_none or 0.0; lp = np.log(S["prior"] * (1 - q0)); W = {"tocsy": np.zeros((n, R.KT)), "noesy": np.zeros((H, R.KN))}; wn, hist = np.log(q0) if q0 else -np.inf, []
    def post():
        l = np.append(lp + (logsumexp(W["tocsy"], axis=1) - np.log(R.KT))[S["cls"]] + logsumexp(W["noesy"], axis=1) - np.log(R.KN), wn); return np.exp(l - logsumexp(l))
    P = post()
    for x in S["spectra"]:
        k, l, ln = S["_l"][(x["kind"], x["target"], x["mix"])]; ph = np.array([P[:-1][S["cls"] == c].sum() for c in range(n)]) if k == "tocsy" else P[:-1]
        w = W[k] - logsumexp(W[k], axis=1, keepdims=True); mean = np.logaddexp(logsumexp(np.log(np.maximum(ph, 1e-300))[:, None] + w + l), np.log(max(P[-1], 1e-300)) + ln)
        mix = lambda t: np.logaddexp(np.log(1 - R.EPS) + t, np.log(R.EPS) + mean); W[k] = W[k] + mix(l); wn = wn + mix(ln); P = post(); hist.append([round(float(P[:-1][S["cls"] == c].sum()), 6) for c in range(n)] + [round(float(P[-1]), 6)])
    return hist


def evaluate(S):
    S["_l"] = {}
    for x in S["spectra"]:
        use = np.array([v is not None and i not in S["mask"] for i, v in enumerate(x["y"])]); y = np.array([v or 0.0 for v in x["y"]])[use]; s = np.array([v or 0.0 for v in x["sigma"]])[use]
        mu = R.predictions(S, x["kind"], x["target"], x["mix"], 1)[..., use]; ref = np.flatnonzero(use) == x["region"] if x["kind"] == "noesy" else np.ones(use.sum(), bool); ma, mr = R.model_error(S, x["kind"], x["mix"])
        S["_l"][(x["kind"], x["target"], x["mix"])] = (x["kind"], R.loglik(y, s, mu, ma, mr, ref)[0], lik_none(S, x, y, s, use, mu, ma, mr, ref))
    return {"without N": odds(S, None), **{f"N {q:g}": odds(S, q) for q in PRIORS}}


# ------------------------------------------------------------------ one run

def run(a):
    cid, full, base, i, ci, drop, snr, work = a; t0 = time.time(); R._STATE.clear(); tag = "listed" if drop is None else "missing"; s = f"{work}/s/{cid}_{tag}_{snr:g}_{i}"; shutil.rmtree(s, ignore_errors=True); os.makedirs(s)
    for q in ("tocsy", "noesy"): os.symlink(os.path.abspath(f"{base}/library_{q}.npy"), f"{s}/library_{q}.npy")
    F = json.load(open(f"{full}/case.json")); case, cons, alts = F["case"], F["constitutions"], F["alternatives"]; lib = {q: R.selexp.Library(R.D.sub(case, q)) for q in ("tocsy", "noesy")}; sim = seltocsy.Simulator({**case, "experiments": {"selective_bw_Hz": 30.0}})
    rng = np.random.default_rng([91, i, int(snr)]); log = io.StringIO(); bad = False; steps = []
    with contextlib.redirect_stdout(log):
        mask = set(R.exchangeable(case, cons, lib["tocsy"].regions, lib["tocsy"].region_of)); need = {x.target for L in lib.values() for x in L.exps}; Q = []
        miss = lambda d: len({t for t in need - set(d.peak.tolist()) if lib["tocsy"].region_of[t] not in mask})
        for j in range(200):                                                         # a sample whose C-H protons fill every peak that can be selected
            Q.append(En.draw("sample", case, cons, alts, ci, 30000 + i + 1000 * j, 1))
            if miss(Q[-1]) == 0: break
        d = min(Q, key=miss); TT.record(case, d, lib["tocsy"], None, 8, snr, rng, f"{s}/h1", sim, True); R.main(["init", s, f"{base}/case.json", "--h1", f"{s}/h1", "--mhz", "599.86", "--no-add-scans"])
        def record(kind, x, ns):
            f = f"{s}/exp{len(steps) + 1}"; TT.record(case, d, lib[kind], x, ns, snr, rng, f, sim); steps.append([kind, float(x.ppm), round(x.delay_s * 1000), ns])
            try: R.main(["add", s, f, "--kind", kind, "--ppm", str(x.ppm), "--mix", f"{x.delay_s * 1000:g}", "--workers", "1"]); return None
            except SystemExit as e: return str(e)[:80]
        for _ in range(MAX):
            S = R.load(s); res = R.update(S, 1); bad = any(x["fit"] <= R.BAD for x in S["spectra"])
            if bad: break
            kind, rows = R.suggest(S, res[0], res[2], 1, seed=i)
            if not rows: break
            bad = record(kind, S["lib"][kind].exps[rows[0][3]], int(rows[0][4])) or False
            if bad: break
        S = R.load(s); P, c, *_ = R.update(S, 1); bad = bad or any(x["fit"] <= R.BAD for x in S["spectra"]); n = len(S["spectra"]); refused = []
        if c.max() >= .99 and not bad:                                               # three NOESY scans fixed in advance
            L = S["lib"]["noesy"]; v = [x["target"] for x in S["spectra"] if x["kind"] == "noesy"]; done = {(x["target"], x["mix"]) for x in S["spectra"] if x["kind"] == "noesy"}
            ex = sorted((x for x in L.exps if abs(x.delay_s - .4) < 1e-6 and (x.target, 400) not in done and L.region_of[x.target] not in S["mask"]), key=lambda x: (v.count(x.target) > 0, -x.ppm))
            refused = [e for e in (record("noesy", x, 32) for x in ex[:3]) if e]; S = R.load(s); R.update(S, 1)
        H = evaluate(S)
    names = [q["smiles"] for q in S["cons"]]; true = cons[case["candidates"][ci]["constitution"]]["smiles"]; keep = {q: [round(x[q], 4) if isinstance(x[q], float) else x[q] for x in S["spectra"]] for q in ("kind", "mix", "fit")}
    os.makedirs(f"{work}/spectra", exist_ok=True); json.dump({"mask": S["mask"], "spectra": S["spectra"]}, open(f"{work}/spectra/{cid}_{tag}_{snr:g}_{i}.json", "w")); shutil.rmtree(s)
    return {"case": cid, "list": tag, "snr": snr, "sample": i, "truth": names.index(true) if true in names else None, "n_structures": len(names), "stopped": bad, "empty_peaks": miss(d), "n_loop": n, "refused": refused, "steps": steps, **keep, "odds": H, "wall": round(time.time() - t0)}


if __name__ == "__main__":
    cases, work, per = sys.argv[1], sys.argv[2], int(sys.argv[3]); only = sys.argv[4].split(",") if len(sys.argv) > 4 and sys.argv[4] else CASES; workers = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    os.makedirs(work, exist_ok=True); f = f"{work}/none.jsonl"; done = {(r["case"], r["list"], r["snr"], r["sample"]) for r in map(json.loads, open(f))} if os.path.exists(f) else set(); J = []
    for cid in only:
        H = json.load(open(f"{cases}/{cid}/case.json"))["case"]["candidates"]; m = max(h["constitution"] for h in H) + 1; ids = [[j for j, h in enumerate(H) if h["constitution"] == c] for c in range(m)]; full = prepare(cid, cases, work, None)
        for i in range(per):
            ci = ids[i % m][(i // m) % len(ids[i % m])]
            for snr in (1000.0, 100.0): J += [(cid, full, full if d is None else prepare(cid, cases, work, d), i, ci, d, snr, work) for d in (None, i % m) if (cid, "listed" if d is None else "missing", snr, i) not in done]
    J.sort(key=lambda j: j[3])                                                       # all cases advance together
    with mp.get_context("fork").Pool(workers, maxtasksperchild=4) as p, open(f, "a") as h:
        for r in p.imap_unordered(run, J, chunksize=1):
            o = r["odds"]; print(r["case"], r["list"], f"{r['snr']:g}", r["sample"], "true", r["truth"], "stopped", r["stopped"], "n", r["n_loop"], "loop", o["without N"][r["n_loop"] - 1][:-1] if r["n_loop"] else "-", "end", {k: v[-1] if v else "-" for k, v in o.items() if k != "N 0.5" and k != "N 0.1"}, r["wall"], "s", flush=True)
            h.write(json.dumps(r) + "\n"); h.flush()
