"""Closed-loop test: spectra of known samples are written as Bruker folders and go through real_sample.py like measured ones.

    python test_real_sample.py <cases dir> <out dir> [samples per case] [snr] [case,case] [--once]

--once forbids adding scans to a recorded experiment, as in the stored test results.

Each sample has its own assignment (one of the 40), couplings, conformers, tumbling time, gain, sign, baseline roll and reference error.
"""
import contextlib, io, json, os, shutil, sys
import multiprocessing as mp
import numpy as np
import real_sample as R
import engine as En, selexp, seltocsy
from make_case_figure import spectrum


STEPS = 12
ONCE = ["--no-add-scans"] if "--once" in sys.argv else []


def write_bruker(d, ppm, y, ns, sf=600.0, pulprog="selmlgp"):
    os.makedirs(f"{d}/pdata/1", exist_ok=True); y = y * ns; nc = int(np.ceil(np.log2(np.abs(y).max() / 2 ** 28)))
    np.round(y / 2.0 ** nc).astype("<i4").tofile(f"{d}/pdata/1/1r"); si = len(y); sw = (ppm[0] - ppm[1]) * si * sf
    open(f"{d}/pdata/1/procs", "w").write(f"##TITLE= x\n##$BYTORDP= 0\n##$DTYPP= 0\n##$NC_proc= {nc}\n##$OFFSET= {ppm[0]:.8f}\n##$SF= {sf}\n##$SI= {si}\n##$SW_p= {sw:.8f}\n##END=\n")
    open(f"{d}/acqus", "w").write(f"##TITLE= x\n##$NS= {ns}\n##$PULPROG= <{pulprog}>\n##END=\n")


def record(case, d, lib, x, ns, snr, rng, out, sim, h1=False):
    """The spectrum of one sample as a Bruker folder, with what goes wrong in real life."""
    if h1: a = np.ones(len(d.shifts))
    elif x.kind == "tocsy": a = En.tocsy_amps(one(lib, x), d, En.NMAX_SAMPLE)[0]
    else: a = selexp.amplitudes(lib.case, d, [x], lib.hz_1H, lib.hz_13C)[0]
    ax, y = spectrum(case, d, a, sim); ax = np.asarray(ax)
    if np.ndim(y) == 0: ax = ax if ax.ndim else np.arange(0, 12, .0005); y = np.zeros(len(ax))                  # nothing at the selected position
    st = abs(ax[1] - ax[0])
    edge = 1.0; n = int(edge / st); ax = np.concatenate([ax[0] + (ax[0] - ax[1]) * np.arange(n, 0, -1), ax, ax[-1] + (ax[-1] - ax[-2]) * np.arange(1, n + 1)]); y = np.pad(y, n)
    o = np.argsort(-ax); ax, y = ax[o], y[o]; lw = case["acquisition"]["linewidth_Hz"]; top = 2 / (np.pi * lw) * st * lib.hz_1H                 # height of a one-proton singlet, protons per point
    y = y + rng.normal(0, top / snr / np.sqrt(ns), len(y)); u = np.linspace(-1, 1, len(y)); y = y + top * .002 * (rng.normal() * u + rng.normal() * u ** 2 + rng.normal() * np.sin(5 * u))
    write_bruker(out, ax + rng.normal(0, .002), y * np.exp(rng.normal(8, 1.5)) * rng.choice([1, -1] if not h1 else [1]), ns)


def one(lib, x):
    q = object.__new__(selexp.Library); q.__dict__ = {**lib.__dict__, "exps": [x]}; return q


def prepare(cid, cases, out):
    """A session with the predictions already computed for the ten-case study (same draws). For the larger shape set the NOESY part is computed here."""
    s = f"{out}/{cid}/base"; shutil.rmtree(s, ignore_errors=True); R.main(["init", s, f"{cases}/{cid}/case.json", "--snr", "1000", "--mhz", "599.86", *ONCE])
    z = np.load(f"{cases}/{cid}/library.npz"); np.save(f"{s}/library_tocsy.npy", z["T1"].astype(np.float32)); S = R.load(s)
    if S["shapes"] == "old": np.save(f"{s}/library_noesy.npy", z["N1"].astype(np.float32))
    else: R.library(S, "noesy", 4)                                                   # case files with the larger shape set
    return s


def run(a):
    R._STATE.clear()
    cid, base, i, ci, snr, drop = a; s = f"{os.path.dirname(base)}/s{i}"; shutil.rmtree(s, ignore_errors=True); shutil.copytree(base, s); rng = np.random.default_rng([5, i]); log = io.StringIO()
    S = R.load(s); case = S["case"]; need = {x.target for L in S["lib"].values() for x in L.exps}
    miss = lambda q: len({t for t in need - set(q.peak.tolist()) if S["lib"]["tocsy"].region_of[t] not in S["mask"]})
    Q = []
    for j in range(200):                                                            # a sample whose C-H protons fill every peak that can be selected
        Q.append(En.draw("sample", case, S["cons"], S["alts"], ci, 5000 + i + 1000 * j, 1))
        if miss(Q[-1]) == 0: break
    d = min(Q, key=miss); lost = miss(d)
    sim = seltocsy.Simulator({**case, "experiments": {"selective_bw_Hz": 30.0}})
    with contextlib.redirect_stdout(log):
        record(case, d, S["lib"]["tocsy"], None, 8, snr, rng, f"{s}/h1", sim, True); os.remove(f"{s}/session.json"); L = [f"{s}/library_{k}.npy" for k in ("tocsy", "noesy")]
        R.main(["init", s, f"{s}/case.json", "--h1", f"{s}/h1", "--mhz", "599.86", *ONCE]); snr0 = R.load(s)["snr"]; kind = "?"
        for step in range(STEPS):
            S = R.load(s); res = R.update(S, 1); bad = any(x["fit"] <= R.BAD for x in S["spectra"])
            if bad: break
            kind, rows = R.suggest(S, res[0], res[2], 1, seed=i)
            if not rows: break
            g, b, t, e, ns = rows[0]; x = S["lib"][kind].exps[e]; f = f"{s}/exp{step + 1}"; record(case, d, S["lib"][kind], x, int(ns), snr, rng, f, sim)
            try: R.main(["add", s, f, "--kind", kind, "--ppm", str(x.ppm), "--mix", f"{x.delay_s * 1000:g}", "--workers", "1"])
            except SystemExit as err: print("STOP", err); bad = str(err); break
        S = R.load(s); P, c, *_ = R.update(S, 1)
    open(f"{s}/log.txt", "w").write(log.getvalue()); k = S["cls"][ci]
    return {"case": cid, "sample": i, "truth": ci, "structure": "right" if c[k] >= .99 else "wrong" if c.max() >= .99 else "open", "full": "right" if P[ci] >= .99 else "wrong" if P.max() >= .99 else "open", "misfit": bad, "n": sum(len(R.recordings(x)) for x in S["spectra"]), "fits": [x["fit"] for x in S["spectra"]], "snr": round(snr0), "end": kind, "empty_peaks": lost}


if __name__ == "__main__":
    sys.argv = [x for x in sys.argv if x != "--once"]; cases, out = sys.argv[1:3]; per = int(sys.argv[3]) if len(sys.argv) > 3 else 6; snr = float(sys.argv[4]) if len(sys.argv) > 4 else 1000.0; J = []
    done = {(r["case"], r["sample"]) for r in map(json.loads, open(f"{out}/results.jsonl"))} if os.path.exists(f"{out}/results.jsonl") else set()      # an interrupted test goes on where it stopped
    for cid in (sys.argv[5].split(",") if len(sys.argv) > 5 else sorted(x for x in os.listdir(cases) if os.path.exists(f"{cases}/{x}/library.npz"))):
        with contextlib.redirect_stdout(io.StringIO()): b = f"{out}/{cid}/base" if os.path.exists(f"{out}/{cid}/base/library_noesy.npy") else prepare(cid, cases, out)
        H = json.load(open(f"{b}/case.json"))["case"]["candidates"]; n = max(h["constitution"] for h in H) + 1
        ids = [[j for j, h in enumerate(H) if h["constitution"] == c] for c in range(n)]; J += [(cid, b, i, ids[i % n][(i // n) % len(ids[i % n])], snr, None) for i in range(per) if (cid, i) not in done]
    with mp.get_context("fork").Pool(4) as p, open(f"{out}/results.jsonl", "a") as f:
        for r in p.imap_unordered(run, J, chunksize=1): print(r, flush=True); f.write(json.dumps({**r, "snr_true": snr}) + "\n"); f.flush()
