"""The TOCSY-then-NOESY loop on a real sample: it names the next experiment, you record it, it reads the spectrum and updates the odds.

    python real_sample.py init  <session dir> <case.json> --h1 <1H experiment>     (or --snr 200)
    python real_sample.py next  <session dir>
    python real_sample.py add   <session dir> <spectrum> --kind tocsy --ppm 2.25 --mix 40
    python real_sample.py status <session dir>

The candidates, the forward models and the choice of experiment are those of ../chefnmr2_ten_cases/code. Every prediction averages over the plausible 1H
assignments of each candidate. What a real spectrum needs on top:
  scale     the intensity of a selective spectrum is not known in protons, so one free factor per spectrum is averaged over
  outliers  every spectrum has a chance EPS to mislead, which limits how far a single one can move the odds
  misfit    a spectrum that no candidate explains is reported, instead of just favouring the least bad candidate
  masks     regions that may hold OH or NH are left out, because exchange is not modelled
  scans     the same experiment can be recorded again: the recordings are averaged and count as one spectrum
  shapes    NOESY predictions use a larger set of 3D shapes (ring_shapes.py), because a badly predicted ring shape can favour a wrong stereoisomer
"""
import argparse, json, os, sys
import multiprocessing as mp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.environ.get("TEN", os.path.join(HERE, "..", "chefnmr2_ten_cases", "code"))]
import engine as En
import numpy as np
import design_multi as dm
import selexp
import spectra
from scipy.special import logsumexp
D = En.D
EPS, STOP, MAX_TOCSY, MIN_GAIN, BAD = .05, .99, 4, .005, .005
OUTSIDE = .3                                                                         # a spectrum with a larger share of its signal just outside the regions is refused
KT, KN = 4000, 1600
KN_MORE, P_MINIMA, P_DISTORTED = 4000, .25, .25                                    # with the larger shape set: draws, share of extra minima, of distorted shapes
Z = np.linspace(-3, 3, 61); LZ = -.5 * Z ** 2 - np.log(np.exp(-.5 * Z ** 2).sum())         # free scale: lognormal, sigma 1, around the first guess


# ------------------------------------------------------------------ session

def path(d, f): return os.path.join(d, f)


def load(d):
    if not os.path.exists(path(d, "session.json")): raise SystemExit(f"{d} is not a session. Start with: real_sample.py init")
    S = json.load(open(path(d, "session.json"))); S["dir"] = d; c = json.load(open(path(d, "case.json")))
    S["case"], S["cons"], S["alts"] = c["case"], c["constitutions"], c["alternatives"]
    S.setdefault("shapes", "old")                                                   # sessions made before the larger set existed go on as they were
    S.setdefault("add_scans", False)                                                # the same for sessions made before scans could be added
    if S["shapes"] == "more": S["more"] = c["shapes"]; S["draws"] = (KT, KN_MORE)
    S["cls"] = np.array([h["constitution"] for h in S["case"]["candidates"]]); p = np.array([h["prior"] for h in S["case"]["candidates"]], float); S["prior"] = p / p.sum()
    S["lib"] = {k: selexp.Library(D.sub(S["case"], k)) for k in ("tocsy", "noesy")}; S["regions"] = S["lib"]["tocsy"].regions
    return S


def save(S):
    keep = {k: S[k] for k in ("snr", "offset", "mask", "skip", "shapes", "add_scans", "spectra")}
    json.dump(keep, open(path(S["dir"], "session.json.tmp"), "w"), indent=1); os.replace(path(S["dir"], "session.json.tmp"), path(S["dir"], "session.json"))


def exchangeable(case, cons, regions, region_of):
    """Regions that are probably OH or NH: candidates with at least half of the votes have one and leave protons of the region unexplained."""
    from rdkit import Chem
    bad = {}; tot = sum(c["votes"] for c in cons); nH = [p["nH"] for p in case["measured_peaks"]]
    for c in cons:
        if not any(a.GetAtomicNum() in (7, 8, 16) and a.GetTotalNumHs() for a in Chem.MolFromSmiles(c["smiles"]).GetAtoms()): continue
        got = np.zeros(len(nH))
        for u, k in zip(c["units"], c["assign"]): got[k] += u["n"]
        for r in {region_of[i] for i in range(len(nH)) if nH[i] - got[i] >= 1}: bad[r] = bad.get(r, 0) + c["votes"] / tot
    return sorted(r for r, v in bad.items() if v >= .5)


# ------------------------------------------------------------------ predictions

def noesy_job(a):
    """engine.job for NOESY with the larger shape set: half of the draws use the predicted conformers, a quarter each a minimum or a distorted shape."""
    case, cons, more, ci, seeds = a; cand = case["candidates"][ci]; lib = selexp.Library(D.sub(case, "noesy")); out = []
    for s in seeds:
        r = np.random.default_rng([42, ci, s]); c = En.pick(cons[cand["constitution"]], cand, r, 1); u = r.random(); q = more["minima"] if u < P_MINIMA else more["distorted"] if u < P_MINIMA + P_DISTORTED else []
        if q: c = {**c, "conformers": [q[r.integers(len(q))]]}
        out.append(En.predict(lib, selexp.sample(case, En.strip(c), r)))
    return np.array(out, np.float32)


def simulate(S, kind, workers, case=None):
    """Predicted integrals of every experiment in the menu: (classes or hypotheses, draws, experiments, regions)."""
    case = case or S["case"]; ids = [int(np.flatnonzero(S["cls"] == k)[0]) for k in range(S["cls"].max() + 1)] if kind == "tocsy" else range(len(S["cls"]))
    N = S.get("draws", (KT, KN))[kind == "noesy"]; J = [(kind, case, S["cons"], S["alts"], i, list(range(a, min(N, a + 25))), 1) for i in ids for a in range(0, N, 25)]
    f = En.job
    if kind == "noesy" and S["shapes"] == "more": f = noesy_job; J = [(case, S["cons"], S["more"][j[4]], j[4], j[5]) for j in J]
    with mp.get_context("fork").Pool(workers) as p: r = p.map(f, J, chunksize=1)
    k = len(J) // len(ids); return np.array([np.concatenate(r[i:i + k]) for i in range(0, len(r), k)], float)


def library(S, kind, workers):
    f = path(S["dir"], f"library_{kind}.npy")
    if not os.path.exists(f):
        print(f"simulating every {kind.upper()} of the menu for every candidate (once per session, a few minutes)", flush=True)
        np.save(f, simulate(S, kind, workers).astype(np.float32))
    return np.load(f, mmap_mode="r")


def predictions(S, kind, target, mix, workers):
    """Predictions for the experiment as it was recorded, also when it is not in the menu."""
    f = path(S["dir"], f"pred_{kind}_{target}_{mix:g}.npy")
    if os.path.exists(f): return np.load(f).astype(float)
    L = S["lib"][kind]; e = [i for i, x in enumerate(L.exps) if x.target == target and abs(x.delay_s * 1000 - mix) < 1e-6]; g = path(S["dir"], f"library_{kind}.npy")
    if e and os.path.exists(g): mu = np.array(np.load(g, mmap_mode="r")[:, :, e[0]], float)
    else:
        m = {**S["case"]["experiment_menu"][kind], "targets": [target], "delays_ms": [mix]}
        mu = simulate(S, kind, workers, {**S["case"], "experiment_menu": {**S["case"]["experiment_menu"], kind: m}})[:, :, 0]
    np.save(f, mu.astype(np.float32)); return mu


# ------------------------------------------------------------------ likelihood with a free scale

def model_error(S, kind, mix):
    m = S["case"]["experiment_menu"][kind]
    return (np.interp(mix / 1000, list(En.TRUNC), list(En.TRUNC.values())) if kind == "tocsy" else m["model_abs"]), m["model_rel"]


def loglik(y, s, mu, ma, mr, ref):
    """ln p(y | draw), averaged over the scale. y, s (R,): integral and noise in spectrum units. mu (..., R): protons. Also the mean ln scale per draw.
    ref: regions whose sum gives the first guess of the scale (all for TOCSY, which can empty the selected peak; the selected one for NOESY)."""
    c = np.log(max(y[ref].sum(), 3 * np.sqrt((s[ref] ** 2).sum())) / max(float(np.median(mu[..., ref].sum(-1))), .05)); sh = mu.shape[:-1]; m = mu.reshape(-1, mu.shape[-1]); q = m * m; out = np.empty((len(m), len(Z)))
    for j, z in enumerate(Z):
        g = np.exp(c + z); v = s ** 2 + g * g * (ma ** 2 + mr ** 2 * q); out[:, j] = LZ[j] - .5 * (((y - g * m) ** 2) / v + np.log(v)).sum(1)
    l = logsumexp(out, axis=1); return l.reshape(sh), (np.exp(out - l[:, None]) @ (c + Z)).reshape(sh)


_STATE = {}                                                                        # state after each series of spectra, so that a new one does not repeat the earlier ones


def update(S, workers=4):
    """Odds after all spectra. Returns posterior per hypothesis and per structure, the draw weights and a history."""
    n = S["cls"].max() + 1; W = {"tocsy": np.full((n, S.get("draws", (KT, KN))[0]), 0.0), "noesy": np.full((len(S["cls"]), S.get("draws", (KT, KN))[1]), 0.0)}; hist = []
    lm = lambda w: logsumexp(w, axis=1) - np.log(w.shape[1])
    def post():
        l = np.log(S["prior"]) + lm(W["tocsy"])[S["cls"]] + lm(W["noesy"]); return np.exp(l - logsumexp(l))
    P = post(); key = (S["dir"], tuple(S["mask"]), S["prior"].tobytes())
    for x in S["spectra"]:
        k = x["kind"]; key += (k, x["target"], x["mix"], str(x["y"]), str(x["sigma"]))
        if key in _STATE: W[k], P, x["scale"], x["fit"] = _STATE[key]; hist.append(P); continue
        use = np.array([v is not None and i not in S["mask"] for i, v in enumerate(x["y"])]); y = np.array([v or 0.0 for v in x["y"]])[use]; s = np.array([v or 0.0 for v in x["sigma"]])[use]
        mu = predictions(S, k, x["target"], x["mix"], workers)[..., use]; ref = np.flatnonzero(use) == x["region"] if k == "noesy" else np.ones(use.sum(), bool); ma, mr = model_error(S, k, x["mix"])
        l, sc = loglik(y, s, mu, ma, mr, ref)
        ph = np.array([P[S["cls"] == c].sum() for c in range(n)]) if k == "tocsy" else P                          # odds before this spectrum
        w = W[k] - logsumexp(W[k], axis=1, keepdims=True); mean = logsumexp(np.log(np.maximum(ph, 1e-300))[:, None] + w + l)
        q = np.exp(np.log(np.maximum(ph, 1e-300))[:, None] + w + l - mean); x["scale"] = float((q * sc).sum())
        x["fit"] = fit(y, s, mu, w + np.log(np.maximum(ph, 1e-300))[:, None], q, ma, mr, ref, x["scale"], mean)
        W[k] = W[k] + np.logaddexp(np.log(1 - EPS) + l, np.log(EPS) + mean); P = post(); hist.append(P); _STATE[key] = W[k], P, x["scale"], x["fit"]
    return P, np.array([P[S["cls"] == c].sum() for c in range(n)]), W, hist


def fit(y, s, mu, lw, q, ma, mr, ref, lnscale, seen, n=200, K=1200, seed=5):
    """Share of spectra simulated from the updated model that are as unlikely as the measured one. Near 0: no candidate explains the spectrum."""
    r = np.random.default_rng(seed); R = mu.shape[-1]; m = mu.reshape(-1, R); g = np.exp(lnscale)
    b = r.choice(len(m), K, p=np.exp(lw - logsumexp(lw)).ravel()); i = r.choice(len(m), n, p=(q / q.sum()).ravel())        # draws from before and after the update
    b = np.concatenate([b, i]); pr = np.exp((lw - logsumexp(lw)).ravel()[b]); qq = np.exp(np.log(q.ravel()[b] + 1e-300)); w = np.log(pr) - np.log(K * pr + n * qq)    # importance weights
    ev = lambda t: logsumexp(w + loglik(t, s, m[b], ma, mr, ref)[0]); own = ev(y); c = 0
    for j in i:
        t = g * m[j] + np.sqrt(s ** 2 + g * g * (ma ** 2 + (mr * m[j]) ** 2)) * r.standard_normal(R); c += ev(t) <= own
    return round(float((c + 1) / (n + 1)), 3)


# ------------------------------------------------------------------ several recordings of one experiment

def recordings(x): return x.get("parts", [x])


def combine(parts):
    """Average of several recordings of one experiment, weighted by scans (by the noise if a scan number is missing). A factor between two recordings does not
    bias the average, because the scale of a spectrum is free. It is taken out when it is large, so that no recording drowns the others, or when they cover
    different regions. The thermal noise averages, what is left of the baseline may be the same every time and does not."""
    a = lambda k: np.array([[np.nan if v is None else v for v in p.get(k, p["sigma"])] for p in parts]); Y, S, H = a("y"), a("sigma"), a("thermal")
    H = np.minimum(H, S); ok = ~np.isnan(Y); both = ok.all(0); f = np.ones(len(parts))
    if both.any():
        f = Y[:, both] @ Y[0, both] / (Y[0, both] ** 2).sum()
        if not (f > 0).all(): raise SystemExit("this recording does not resemble the earlier one of the same experiment. Check that it is the same experiment, and the phase")
        if (ok == ok[0]).all() and f.max() / f.min() < 1.25: f[:] = 1.0
    elif len(parts) > 1: raise SystemExit("the recordings of this experiment have no region in common")
    Y, S, H = Y / f[:, None], S / f[:, None], H / f[:, None]; n = [p["ns"] for p in parts]
    w = (np.array(n, float) if all(n) else 1 / np.nanmedian(S[:, both], axis=1) ** 2)[:, None] * ok; t = w.sum(0); w = w / np.where(t > 0, t, 1)
    s = lambda q: np.where(ok, q, 0.0); th = (w * s(H)) ** 2; rest = w * np.sqrt(s(S) ** 2 - s(H) ** 2); sg = np.sqrt(th.sum(0) + rest.sum(0) ** 2)
    j = lambda v: [float(q) if k else None for q, k in zip(v, t > 0)]
    return {"y": j((w * s(Y)).sum(0)), "sigma": j(sg), "thermal": j(np.sqrt(th.sum(0))), "ns": int(sum(n)) if all(n) else None}, f


def merged(parts):
    """One entry of the session for all recordings of an experiment."""
    if len(parts) == 1: return parts[0]
    return {**{k: parts[-1][k] for k in ("kind", "target", "mix", "region", "source", "pulprog")}, **combine(parts)[0], "parts": parts}


# ------------------------------------------------------------------ choice of the next experiment

def suggest(S, P, W, workers, seed=0):
    """(stage, rows): the best experiments, new ones or more scans of a recorded one (add_scans). rows = (bits/min, bits, seconds, experiment index, scans)."""
    c = np.array([P[S["cls"] == k].sum() for k in range(S["cls"].max() + 1)]); done = {(x["kind"], x["target"], x["mix"]): x for x in S["spectra"]}; r = np.random.default_rng(seed)
    if P.max() >= STOP: return "done", []
    for kind in ("tocsy", "noesy"):
        if kind == "tocsy" and (c.max() >= STOP or sum(len(recordings(x)) for x in S["spectra"] if x["kind"] == "tocsy") >= MAX_TOCSY): continue
        L = S["lib"][kind]; L.case["design"]["eig_outer_samples"] = 150; mu = library(S, kind, workers); h = c if kind == "tocsy" else P
        left = [e for e, x in enumerate(L.exps) if (S["add_scans"] or (kind, x.target, x.delay_s * 1000) not in done) and L.region_of[x.target] not in S["mask"]]
        if not left: continue
        K = max(60, min(300, 1200 // len(h))); m = []
        for a in range(len(h)):                                                      # draws that agree with the spectra so far
            w = np.exp(W[kind][a] - logsumexp(W[kind][a])); m.append(np.asarray(mu[a])[np.sort(r.choice(len(w), K, p=w / w.sum()))])
        m = np.array(m, float); m[..., S["mask"]] = 0.0
        L.model_abs = np.array([model_error(S, kind, x.delay_s * 1000)[0] for x in L.exps])
        seen = {}
        for e in left:                                                               # recorded already: more scans average its noise, not the model error
            x = done.get((kind, L.exps[e].target, L.exps[e].delay_s * 1000))
            if x is None: continue
            use = np.array([v is not None and i not in S["mask"] for i, v in enumerate(x["y"])]); g = np.exp(x["scale"])
            seen[e] = np.array([(v or 0.0) / g for v in x["y"]]) * use, 1, np.where(use, np.array([(v or 0.0) / g for v in x["sigma"]]) ** 2, 1e9)
        rows = [q for q in dm.table(L, m, np.log(np.maximum(np.repeat(h[:, None], K, 1), 1e-300) / K), S["snr"], left, r, seen) if q[1] >= MIN_GAIN]
        if rows: return kind, rows
    return "exhausted", []


# ------------------------------------------------------------------ commands

def init(a):
    os.makedirs(a.session, exist_ok=True)
    if os.path.exists(path(a.session, "session.json")): raise SystemExit(f"{a.session} already holds a session. Use a new folder.")
    c = json.load(open(a.case))
    if "constitutions" not in c: raise SystemExit(f"{a.case} is not a case file. Make one with make_case.py")
    k = c["case"]; k["field_T"] = round(a.mhz / 42.577478, 4); f = 600 / a.mhz; k["ns"] = [8, 32, 128, 512, 2048]
    k["readout"]["region_half_width_ppm"] = a.half_width or round(.035 * f, 4); k["acquisition"]["sweep_Hz"] = round(k["acquisition"]["sweep_Hz"] / f)
    for m in k["experiment_menu"].values(): m["selective_bw_Hz"] = a.bw
    k["truth"] = None                                                               # a real sample has none
    json.dump(c, open(path(a.session, "case.json"), "w")); skip = [[x - .05, x + .05] for x in a.skip]
    S = {"dir": a.session, "snr": a.snr, "offset": a.offset, "mask": [], "skip": skip, "shapes": "more" if a.shapes == "more" and "shapes" in c else "old", "add_scans": not a.no_add_scans, "spectra": []}; save(S); S = load(a.session); L = S["lib"]["tocsy"]
    S["mask"] = sorted(set([] if a.keep_exchangeable else exchangeable(k, S["cons"], S["regions"], L.region_of)) | {i for i, (p, q) in enumerate(S["regions"]) for x in a.mask + a.skip if p <= x <= q})
    if a.h1:
        I, sg, info = spectra.load(a.h1, S["regions"], skip, a.offset); nH = np.array([sum(p["nH"] for i, p in enumerate(k["measured_peaks"]) if L.region_of[i] == r) for r in range(len(S["regions"]))])
        one = np.nanmedian(I / nH); print("  region (ppm)     H expected   H found")
        for r, (p, q) in enumerate(S["regions"]): print(f"  {p:5.2f} - {q:5.2f}   {nH[r]:7d}   {I[r] / one:9.2f}" + ("   <- check" if not .6 < I[r] / one / nH[r] < 1.6 and r not in S["mask"] else ""))
        if S["snr"] is None: S["snr"] = snr_of(S, info.get("thermal", sg), one, info["ns"])
    if S["snr"] is None: os.remove(path(a.session, "session.json")); raise SystemExit("give the 1H spectrum (--h1) or the signal-to-noise of one proton in one scan (--snr)")
    save(S); print(f"candidates {', '.join(h['name'] for h in k['candidates'])}; SNR of one proton in one scan {S['snr']:.0f}; field {a.mhz:g} MHz")
    print("3D shapes: " + ("larger set" if S["shapes"] == "more" else "old set" + ("" if a.shapes == "old" else ", because the case file has no larger one. Make it again with make_case.py to use it")))
    if a.h1 and info.get("outside", 0) > OUTSIDE: print(f"WARNING: {info['outside']:.0%} of the 1H signal lies just outside the regions of the peak list. Check the chemical shift reference and give --offset")
    if S["mask"]: print("left out (may hold OH, NH or solvent): " + ", ".join(f"{np.mean(S['regions'][i]):.2f} ppm" for i in S["mask"]))


def snr_of(S, sigma, one, ns):
    """Signal-to-noise of a one-proton singlet in one scan, from the noise of the integrals. sigma and one are per scan."""
    u = S["lib"]["tocsy"].noise_1scan(1.0)[0]; ok = ~np.isnan(sigma); return float(np.median(u[ok] / (sigma[ok] / one * np.sqrt(ns or 1))))


def add(a):
    S = load(a.session); L = S["lib"][a.kind]; pk = S["case"]["measured_peaks"]; t = min(range(len(pk)), key=lambda i: abs(pk[i]["ppm"] - a.ppm))
    if abs(pk[t]["ppm"] - a.ppm) > .03: raise SystemExit(f"no measured 1H peak within 0.03 ppm of {a.ppm:g}. Peaks: " + ", ".join(f"{p['ppm']:g}" for p in pk))
    old = next((i for i, x in enumerate(S["spectra"]) if (x["kind"], x["target"], x["mix"]) == (a.kind, t, a.mix)), None)
    if old is not None and not S["add_scans"]: raise SystemExit("this experiment is already in the session. Use undo to take the last spectrum out")
    if old is not None and any(p["source"] == os.path.abspath(a.spectrum) for p in recordings(S["spectra"][old])): raise SystemExit("this spectrum is already in the session. More scans must be recorded as a new experiment")
    I, s, info = spectra.load(a.spectrum, S["regions"], S["skip"], S["offset"], a.noise, a.procno); r = L.region_of[t]
    if r in S["mask"]: raise SystemExit("the selected peak is in a region that is left out (OH, NH or solvent)")
    if np.isnan(I[r]): raise SystemExit("the selected peak is outside the spectrum, or missing from the table")
    use = np.array([not np.isnan(v) and i not in S["mask"] for i, v in enumerate(I)]) if a.kind == "tocsy" else np.arange(len(I)) == r
    one, err = I[use].sum(), np.sqrt((s[use] ** 2).sum())                           # TOCSY can empty the selected peak, so there the sum counts
    if one < 0: I, one = -I, -one                                                   # phased upside down
    if one < 5 * err: raise SystemExit(f"no signal above the noise after selecting {a.ppm:g} ppm. Check the chemical shift reference (init --offset) and the phase")
    if info.get("outside", 0) > OUTSIDE: raise SystemExit(f"{info['outside']:.0%} of the signal lies just outside the integration regions. Check the chemical shift reference (init --offset)")
    j = lambda v: [None if np.isnan(q) else float(q) for q in v]
    new = {"kind": a.kind, "target": t, "mix": a.mix, "region": r, "y": j(I), "sigma": j(s), "thermal": j(info.get("thermal", s)), "ns": info["ns"], "source": os.path.abspath(a.spectrum), "pulprog": info["pulprog"]}
    parts = [new] if old is None else recordings(S["spectra"][old]) + [{**new, "place": old}]; f = combine(parts)[1][-1]
    if old is not None: S["spectra"].pop(old)
    S["spectra"].append(merged(parts))                                               # the average goes to the end, undo puts the earlier recordings back in their place
    print(f"{a.kind.upper()} from {pk[t]['ppm']:g} ppm, {a.mix:g} ms: integrals, " + ("sum = 1" if a.kind == "tocsy" else "selected peak = 1"))
    for i, (p, q) in enumerate(S["regions"]):
        if not np.isnan(I[i]): print(f"  {np.mean((p, q)):5.2f} ppm  {I[i] / one:7.3f} +- {s[i] / one:.3f}" + ("   selected" if i == r else "   left out" if i in S["mask"] else ""))
    x = S["spectra"][-1]
    if old is not None: print(f"averaged with the earlier recording{'s' * (len(parts) > 2)} of this experiment" + (f", {x['ns']} scans in all" if x["ns"] else ""))
    res = update(S, a.workers)
    if info["ns"]: S["snr"] = snr_of(S, info["thermal"], np.exp(x["scale"]) * f, info["ns"])
    save(S); report(S, res)


def report(S, res):
    P, c, W, hist = res; print("\nafter" + " " * 23 + "  ".join(f"{h['name']:>5}" for h in S["case"]["candidates"]) + "   fit"); print(f"{'ChefNMR2 votes':28}" + "  ".join(f"{p:5.3f}" for p in S["prior"]))
    for x, p in zip(S["spectra"], hist): print(f"{x['kind'].upper() + ' ' + format(S['case']['measured_peaks'][x['target']]['ppm'], 'g') + ' ppm, ' + format(x['mix'], 'g') + ' ms':28}" + "  ".join(f"{q:5.3f}" for q in p) + f"   {x['fit']:.3f}" + ("  MISFIT" if x["fit"] <= BAD else ""))
    bad = [x for x in S["spectra"] if x["fit"] <= BAD]; k = int(c.argmax()); h = int(P.argmax()); print()
    if bad: print("No candidate explains the spectra marked MISFIT. Do not trust the odds: check phase, reference and peak list, or the right structure may be missing.")
    elif P[h] >= STOP: print(f"Decided: {S['case']['candidates'][h]['name']}  {S['case']['candidates'][h]['smiles']}  ({P[h]:.3f})")
    elif c[k] >= STOP: print(f"Structure decided: {S['cons'][k]['smiles']}  ({c[k]:.3f}). Stereochemistry open.")
    else: print(f"Not decided. Most likely structure: {S['cons'][k]['smiles']}  ({c[k]:.3f})")


def nxt(a):
    S = load(a.session); res = update(S, a.workers); report(S, res)
    if any(x["fit"] <= BAD for x in S["spectra"]): return
    kind, rows = suggest(S, res[0], res[2], a.workers)
    if kind == "exhausted": print("No experiment in the menu is expected to help any more.")
    if not rows: return
    n = {(x["kind"], x["target"], x["mix"]): x["ns"] or "earlier" for x in S["spectra"]}
    print("\nrecord next (selective 1D, zero-quantum filter, best first):"); print("  kind    select      mixing    scans   time      expected information")
    for g, b, t, e, ns in rows[:3]:
        x = S["lib"][kind].exps[e]; print(f"  {kind.upper():6}  {x.ppm:5.2f} ppm  {x.delay_s * 1000:4.0f} ms   {ns:5d}   {t / 60:4.1f} min  {b:.2f} bit" + (f"   added to the {n[k]} scans recorded" if (k := (kind, x.target, x.delay_s * 1000)) in n else ""))


def undo(a):
    S = load(a.session)
    if not S["spectra"]: return
    x = S["spectra"].pop(); *rest, last = recordings(x)
    if rest: S["spectra"].insert(last["place"], merged(rest))
    save(S); print(f"removed {x['kind'].upper()} {x['mix']:g} ms, {last['source']}" + (", the earlier scans of this experiment stay" if rest else ""))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); q = p.add_subparsers(dest="cmd", required=True)
    for n, f in (("init", init), ("next", nxt), ("add", add), ("status", lambda a: (lambda S: report(S, update(S, a.workers)))(load(a.session))), ("undo", undo)):
        s = q.add_parser(n); s.set_defaults(f=f); s.add_argument("session"); s.add_argument("--workers", type=int, default=os.cpu_count() or 4)
        if n == "init":
            s.add_argument("case"); s.add_argument("--h1", help="ordinary 1H spectrum of the sample: checks the regions, gives the signal-to-noise"); s.add_argument("--snr", type=float)
            s.add_argument("--mhz", type=float, default=600.0, help="1H frequency"); s.add_argument("--bw", type=float, default=30.0, help="selective pulse, full width at half height, Hz")
            s.add_argument("--offset", type=float, default=0.0, help="ppm added to the axis of every spectrum"); s.add_argument("--half-width", type=float, help="half width of an integration region, ppm")
            s.add_argument("--mask", type=float, nargs="*", default=[], help="ppm of regions to leave out"); s.add_argument("--skip", type=float, nargs="*", default=[], help="ppm of solvent or impurity lines")
            s.add_argument("--keep-exchangeable", action="store_true"); s.add_argument("--shapes", choices=("more", "old"), default="more", help="3D shapes for the NOESY predictions; old: the set used before 2026-12-25")
            s.add_argument("--no-add-scans", action="store_true", help="record every experiment at most once, the rule before scans could be added")
        if n == "add":
            s.add_argument("spectrum"); s.add_argument("--kind", choices=("tocsy", "noesy"), required=True); s.add_argument("--ppm", type=float, required=True); s.add_argument("--mix", type=float, required=True, help="mixing time, ms")
            s.add_argument("--noise", type=float, help="noise of an integral, for a table without sigma"); s.add_argument("--procno")
    a = p.parse_args(argv); a.f(a)


if __name__ == "__main__":
    main()
