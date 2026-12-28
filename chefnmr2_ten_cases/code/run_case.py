"""Run one case: simulated samples of every candidate, TOCSY then NOESY, three signal-to-noise levels.

    python run_case.py <case dir> [workers KT KN per KTA]      needs case.json (gencase.build), writes runs.json and library.npz

By default the 1H assignment is uncertain: predictions average over the plausible assignments of each candidate ("aware").
This is the default for real samples. Add --all for the comparison of the ten-case summary: assignment known (three SNR),
wrong and unnoticed, and averaged (SNR 100). The figure scripts need runs made with --all.
The loop may add scans to an experiment it has already measured. Add --once to forbid that, as in the stored runs.
"""
import os, sys, json, time
import multiprocessing as mp
import numpy as np
import engine as En

MODES = {"known": (0, 0), "unaware": (0, 1), "aware": (1, 1)}       # predictions average over assignments, samples have another plausible assignment


def summarise(runs, cls, names):
    """Outcome by structure (constitution) and with stereochemistry; decided = above 0.99."""
    out = {}
    for m, snr in dict.fromkeys((r["mode"], r["snr"]) for r in runs):
        x = [r for r in runs if (r["mode"], r["snr"]) == (m, snr)]; P = np.array([r["steps"][-1]["p"] if r["steps"] else r["p0"] for r in x]); ci = np.array([r["truth"] for r in x])
        C = np.array([[p[cls == k].sum() for k in range(cls.max() + 1)] for p in P]); t = np.array([r["steps"][-1]["time_s"] if r["steps"] else 0 for r in x]) / 60
        d, w = C.max(1) >= .99, C.argmax(1) != cls[ci]; df, wf = P.max(1) >= .99, P.argmax(1) != ci
        f = lambda s: {"n": int(s.sum()), "right": int((s & d & ~w).sum()), "wrong": int((s & d & w).sum()), "undecided": int((s & ~d).sum()), "full_right": int((s & df & ~wf).sum()), "full_wrong": int((s & df & wf).sum()),
                       "median_min": round(float(np.median(t[s])), 2), "median_experiments": float(np.median([len(r["steps"]) for r, q in zip(x, s) if q]))}
        rep = np.array([r["reported"] for r in x]); out[f"{m}|{snr:g}"] = {"all": f(np.ones(len(x), bool)), "reported": f(rep)}
    return out


def main(d, workers=4, KT=1000, KN=1600, per=50, KTA=4000, modes=("aware",)):
    # KTA: TOCSY draws when they also average over assignments. With 1000, 8 of 50 test samples were decided wrongly (NMRShiftDB2-064, SNR 1000), with 4000, 1 of 50.
    c = json.load(open(f"{d}/case.json")); case, cons, alts = c["case"], c["constitutions"], c["alternatives"]; t0 = time.time()
    names = [h["name"] for h in case["candidates"]]; prior = np.array([h["prior"] for h in case["candidates"]]); tr = case["truth"]["candidate"]
    ctx = mp.get_context("fork"); keep, runs = {}, []
    with ctx.Pool(workers) as pool:
        for aw in sorted({x for m in modes for x in MODES[m]}):
            cls, T, N, go = En.library(pool, workers, case, cons, alts, KTA if aw else KT, KN, aw); keep[f"T{aw}"], keep[f"N{aw}"] = T, N
            # per samples of each constitution, spread over its stereoisomers; the reported stereoisomer gets all samples of its constitution
            ids = [tr if k == cls[tr] else int(np.flatnonzero(cls == k)[i % (cls == k).sum()]) for k in range(cls.max() + 1) for i in range(per)]
            J = [("sample", case, cons, alts, i, [q], aw) for q, i in enumerate(ids)]; keep[f"S{aw}"] = np.concatenate(pool.map(En.job, J, chunksize=2))
            print(f"library {aw}: {T.shape} {N.shape} {time.time() - t0:.0f} s", flush=True)
    for mode in modes:
        ap, as_ = MODES[mode]
        print(f"samples, {mode} {time.time() - t0:.0f} s", flush=True)
        g = {"case": case, "cls": cls, "prior": prior / prior.sum(), "muT": keep[f"T{ap}"].astype(float), "muN": keep[f"N{ap}"].astype(float)}
        with ctx.Pool(workers, initializer=En.init, initargs=(g,)) as pool:
            for snr in En.SNRS if mode == modes[0] else En.SNRS[1:2]:
                r = pool.map(En.run1, [(keep[f"S{as_}"][q].astype(float), i, snr, 1000 + q) for q, i in enumerate(ids)], chunksize=2)
                runs += [{"mode": mode, "snr": snr, "sample": q, "truth": ci, "reported": bool(ci == tr), "n_tocsy": n1, "p0": (prior / prior.sum()).tolist(), "steps": [{k: v for k, v in s.items() if k != "y" or (mode == modes[0] and ci == tr)} for s in h]} for q, (ci, _, h, n1) in enumerate(r)]
    s = summarise(runs, cls, names); json.dump({"names": names, "cls": cls.tolist(), "truth": tr, "prior": prior.tolist(), "summary": s, "runs": runs}, open(f"{d}/runs.json", "w"))
    np.savez_compressed(f"{d}/library.npz", ids=ids, **keep)
    print(f"{d} {time.time() - t0:.0f} s"); [print("  ", k, v["all"], "\n      reported", v["reported"]) for k, v in s.items()]


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x not in ("--all", "--once")]; En.D.ADD_SCANS = "--once" not in sys.argv
    main(a[0], *map(int, a[1:]), modes=tuple(MODES) if "--all" in sys.argv else ("aware",))
