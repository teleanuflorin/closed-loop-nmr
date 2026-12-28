"""Replays the spectra of finished test samples (test_real_sample.py) under conditions that must fail or must not matter.

    python test_failures.py <out dir of test_real_sample.py> [case,case]

  missing    the right structure is taken out of the candidates: the misfit check should fire before a wrong structure is decided
  shifted    every spectrum is referenced 0.06 ppm off: it must stop or report a misfit
  text       spectra exported as two columns, and as tables of integrals: the odds must stay the same
"""
import contextlib, io, json, os, sys
import multiprocessing as mp
import numpy as np
import real_sample as R
import spectra


def replay(S, use):
    """[(fit, highest odds of a structure)] after each recorded spectrum, up to a decision. "stop" if a spectrum is refused."""
    X = S["spectra"]; S["spectra"] = []; T = []
    for x in X:
        y = use(x)
        if y is None: return T + ["stop"]
        S["spectra"].append(y); P, c, *_ = R.update(S, 1); T.append((S["spectra"][-1]["fit"], round(float(c.max()), 4)))
        if T[-1][0] <= R.BAD or (c.max() >= R.STOP and np.count_nonzero(S["prior"][:, None] * (S["cls"][:, None] == np.arange(len(c))), axis=0).astype(bool).sum() > 1): break      # with one structure left there is nothing to decide
    return T


def verdict(T): return "none" if not T else "stopped" if T[-1] == "stop" or T[-1][0] <= R.BAD else "unnoticed" if T[-1][1] >= R.STOP else "open"


def read(S, x, src, offset):
    """As real_sample.add. src: one file per recording of the experiment."""
    P = [read1(S, p, f, offset) for p, f in zip(R.recordings(x), src)]; return None if None in P else R.merged(P)


def read1(S, x, src, offset):
    I, s, info = spectra.load(src, S["regions"], S["skip"], offset); r = x["region"]
    u = np.array([not np.isnan(v) and i not in S["mask"] for i, v in enumerate(I)]) if x["kind"] == "tocsy" else np.arange(len(I)) == r; one = I[u].sum()
    if abs(one) < 5 * np.sqrt((s[u] ** 2).sum()) or info.get("outside", 0) > R.OUTSIDE: return None
    j = lambda v: [None if np.isnan(q) else float(q) for q in v]; return {**x, "y": j(I * np.sign(one)), "sigma": j(s), "thermal": j(info.get("thermal", s))}


def job(a):
    s, ci = a; r = {"session": s}; R._STATE.clear()
    with contextlib.redirect_stdout(io.StringIO()):
        S = R.load(s); P0 = R.update(S, 1)[0]; k = S["cls"][ci]; X = [dict(x) for x in S["spectra"]]
        S["prior"] = np.where(S["cls"] == k, 0, S["prior"]); S["prior"] = S["prior"] / S["prior"].sum()
        with np.errstate(divide="ignore"): r["missing"] = replay(S, lambda x: x)
        S = R.load(s); S["spectra"] = [dict(x) for x in X]; r["shifted"] = replay(S, lambda x: read(S, x, [p["source"] for p in R.recordings(x)], .06))
        S = R.load(s); T = []
        for n, x in enumerate(X):
            F = []
            for k, p in enumerate(R.recordings(x)):
                ppm, y, info = spectra.read_bruker(p["source"]); f = f"{s}/replay{n}_{k}.txt"; F.append(f)
                if n % 2: I, sg, _ = spectra.load(p["source"], S["regions"]); np.savetxt(f, np.c_[[np.mean(q) for q in S["regions"]], I / 1e3, sg / 1e3], fmt="%.8g", delimiter=",")
                else: np.savetxt(f, np.c_[ppm, y * 7.0], fmt="%.8g")
            T.append(read(S, x, F, 0.0))
        S["spectra"] = T; r["text"] = float(np.abs(R.update(S, 1)[0] - P0).max())
    return r


if __name__ == "__main__":
    o = sys.argv[1]; V = []; only = sys.argv[2].split(",") if len(sys.argv) > 2 else None; J = [(f"{o}/{r['case']}/s{r['sample']}", r["truth"]) for r in map(json.loads, open(f"{o}/results.jsonl")) if r["n"] and (not only or r["case"] in only)]
    with mp.get_context("fork").Pool(4) as p, open(f"{o}/failures.jsonl", "a") as f:
        for r in p.imap_unordered(job, J, chunksize=1): f.write(json.dumps(r) + "\n"); f.flush(); V.append(r); print(r["session"], {k: verdict(r[k]) for k in ("missing", "shifted")}, f"text: odds change by {r['text']:.1e}", flush=True)
    for k in ("missing", "shifted"): v = [verdict(r[k]) for r in V]; print(k, {q: v.count(q) for q in sorted(set(v))})
