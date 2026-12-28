"""Rehearsal, step 2: the loop on simulated samples, then three fixed NOESY scans (400 ms, 32 scans) when a structure reached 0.99.
    python reh.py <id> <first> <last>       10 samples x SNR 1000, 100 x real structure listed / missing -> run/<id>/runs.jsonl"""
import sys, json, os, io, shutil, contextlib, time
import os as _os, sys as _sys
_R = _os.environ.get("SBD", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", ".."))
_sys.path[:0] = [_os.path.join(_R, "real_sample"), _os.path.join(_R, "chefnmr2_ten_cases", "code")]
import numpy as np, multiprocessing as mp
import real_sample as R, test_real_sample as TT, engine as En, selexp, seltocsy
from prep import REAL, G
TAG = os.environ.get("TAG", "")
def one(a):
    i, base, q, snr = a; t0 = time.time(); R._STATE.clear(); s = f"run/{i}{TAG}/s_{base}_{snr:g}_{q}"; shutil.rmtree(s, ignore_errors=True); os.makedirs(s)
    for f in os.listdir(f"run/{i}{TAG}/{base}"):
        if f.startswith("library"): os.symlink(os.path.abspath(f"run/{i}{TAG}/{base}/{f}"), f"{s}/{f}")
    F = json.load(open(f"run/{i}{TAG}/sample.json")); B = R.load(f"run/{i}{TAG}/with"); case = {**F["case"], **{k: B["case"][k] for k in ("field_T", "readout", "acquisition", "experiment_menu")}}
    LB = B["lib"]; need = {x.target for L in LB.values() for x in L.exps if L.region_of[x.target] not in B["mask"]}; rng = np.random.default_rng([77, q]); miss = lambda d: len(need - set(d.peak.tolist())); Q = []
    for j in range(200):                                                            # a sample whose C-H protons fill every peak that can be selected
        Q.append(En.draw("sample", case, F["constitutions"], F["alternatives"], 0, 9000 + q + 1000 * j, 1))
        if miss(Q[-1]) == 0: break
    d = min(Q, key=miss); sim = seltocsy.Simulator({**case, "experiments": {"selective_bw_Hz": 30.0}}); log = io.StringIO(); steps = []; bad = False; kind = "?"; extra = []
    def rec(kind, x, ns, t):
        f = f"{s}/e{len(steps)}"; TT.record(case, d, LB[kind], x, ns, snr, rng, f, sim); steps.append([kind, round(float(x.ppm), 2), round(x.delay_s * 1000), ns, round(t / 60, 2)])
        try: R.main(["add", s, f, "--kind", kind, "--ppm", str(x.ppm), "--mix", f"{x.delay_s * 1000:g}", "--workers", "1"]); return False
        except SystemExit as e: return str(e)[:80]
    with contextlib.redirect_stdout(log):
        TT.record(case, d, LB["tocsy"] if LB["tocsy"].exps else LB["noesy"], None, 8, snr, rng, f"{s}/h1", sim, True)
        R.main(["init", s, f"run/{i}{TAG}/{'blind' if base == 'with' else 'blind_without'}.json", "--h1", f"{s}/h1", "--mhz", "599.86", "--no-add-scans"])
        for _ in range(12):
            S = R.load(s); res = R.update(S, 1); bad = any(x["fit"] <= R.BAD for x in S["spectra"])
            if bad: break
            kind, rows = R.suggest(S, res[0], res[2], 1, seed=q)
            if not rows: break
            g, b, t, e, ns = rows[0]; bad = rec(kind, S["lib"][kind].exps[e], int(ns), t)
            if bad: break
        S = R.load(s); P, c, _, h = R.update(S, 1); bad = bad or any(x["fit"] <= R.BAD for x in S["spectra"]); n = len(S["spectra"]); after = None
        if c.max() >= .99 and not bad:
            L = S["lib"]["noesy"]; v = [x["target"] for x in S["spectra"] if x["kind"] == "noesy"]; done = {(x["target"], x["mix"]) for x in S["spectra"] if x["kind"] == "noesy"}
            ex = sorted((e for e, x in enumerate(L.exps) if abs(x.delay_s - .4) < 1e-6 and (x.target, 400) not in done and L.region_of[x.target] not in S["mask"]), key=lambda e: (v.count(L.exps[e].target) > 0, -L.exps[e].ppm))
            extra = [r for r in (rec("noesy", L.exps[e], 32, L.time_s(e, 32)) for e in ex[:3]) if r]; S = R.load(s); P2, c2, *_ = R.update(S, 1); after = [int(c2.argmax()), round(float(c2.max()), 5), bool(any(x["fit"] <= R.BAD for x in S["spectra"])), S["case"]["candidates"][int(P2.argmax())]["name"], round(float(P2.max()), 4)]
    open(f"{s}/log.txt", "w").write(log.getvalue()); T = G.flat(REAL[i]); mir = G.mirror_set(REAL[i]); smi = [x["smiles"] for x in S["cons"]]; H = S["case"]["candidates"]
    r = {"id": i, "list": base, "sample": q, "snr": snr, "structures": smi, "truth": smi.index(T) if T in smi else None, "stereo_truth": [x["name"] for x in H if x["smiles"] in mir], "bad": bad, "end": kind, "n_loop": n, "best": int(c.argmax()), "p": round(float(c.max()), 5),
         "best_full": H[int(P.argmax())]["name"], "p_full": round(float(P.max()), 4), "after": after, "refused": extra, "steps": steps, "empty_peaks": miss(d), "hist": np.round([[float(p[S["cls"] == k].sum()) for k in range(len(c))] for p in h], 4).tolist(), "fits": [x["fit"] for x in S["spectra"]], "wall": round(time.time() - t0)}
    for f in os.listdir(s):
        if f.startswith("pred_"): os.remove(f"{s}/{f}")
    return r
if __name__ == "__main__":
    i, a, b = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); J = [(i, l, q, s) for q in range(a, b) for s in (1000., 100.) for l in (os.environ.get("LISTS", "with,without").split(",")) if os.path.exists(f"run/{i}{TAG}/{l}/session.json")]
    with mp.get_context("fork").Pool(4) as p, open(f"run/{i}{TAG}/runs.jsonl", "a") as f:
        for r in p.imap_unordered(one, J, chunksize=1): print(r["list"], r["sample"], r["snr"], "truth", r["truth"], "best", r["best"], r["p"], "after", r["after"], r["bad"], r["n_loop"], sum(x[4] for x in r["steps"][:r["n_loop"]]), r["wall"], flush=True); f.write(json.dumps(r) + "\n"); f.flush()
