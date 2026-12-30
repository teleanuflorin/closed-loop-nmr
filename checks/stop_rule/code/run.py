"""Run one or more of the ten cases.   python run.py <case,case|all> [--out results] [--workers N] [--arms "published;stop rule;both"] ...

Writes the predictions (<out>/<case>/*.npy) and <out>/<case>/runs.jsonl, one line per simulated sample. Everything finished is kept: run it again and it goes on.
"""
import os
for v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"): os.environ[v] = "1"      # one thread per worker
import argparse, json, time
import multiprocessing as mp
import numpy as np
import engine as En, published, policies as Po
D = En.D; HERE = os.path.dirname(os.path.abspath(__file__)); D.ADD_SCANS = False              # every experiment at most once, as in the paper
CASES = ["NMRShiftDB2-064", "NMRShiftDB2-204", "NMRShiftDB2-289", "NMRShiftDB2-257", "NMRShiftDB2-247", "NMRexp-480", "NMRexp-110", "NMRexp-056", "NMRexp-462", "SpecTeach-190"]
STAGE = {"published": published.stage_of(D, None), "stop rule": published.stage_of(D, .005), "both": D.stage}
MODES = {"known": (0, 0), "averaged": (1, 1), "ignored": (0, 1)}      # (predictions, samples): 1 = averaged over the plausible 1H assignments / another plausible assignment than the listed one


def sizes(a, arm): return dict(zip(("T0", "T1", "N"), (a.KT, a.KTA, a.KN) if arm == "both" else (1000, 4000, 1600)))


def cached(f, key, K, make):
    """Predictions for the first K draws; a file with more draws than needed serves too."""
    if os.path.exists(f) and os.path.exists(f + ".key") and open(f + ".key").read() == key:
        x = np.load(f, mmap_mode="r")
        if x.shape[1] >= K: return x
    t = time.time(); x = make(); np.save(f + ".tmp.npy", x); os.replace(f + ".tmp.npy", f); open(f + ".key", "w").write(key); print(f"  {os.path.basename(f)} {x.shape} {time.time() - t:.0f} s", flush=True); return x


def one(a):
    truth, ci, snr, seed, arm, policy, minutes = a; g = D._G; D.stage = STAGE[arm]
    if isinstance(policy, int):
        p, t, n = Po.fixed(truth, snr, seed, minutes * policy); return {"truth": ci, "p": np.round(p, 5).tolist(), "min": round(t, 3), "n": n}
    if policy != "loop": g["firstT"] = Po.Forget(); keep, D.dm.table = D.dm.table, Po.random_table(policy, D.dm.table, np.random.default_rng([seed, 16]))
    try: h, n1 = D.two_stage(truth, snr, seed)
    finally:
        if policy != "loop": D.dm.table = keep
    p, t, n2 = h[-1]["p"] if h else g["prior"].tolist(), h[-1]["time_s"] if h else 0.0, len(h) - n1
    end = "decided" if max(p) >= D.STOP else "budget" if t >= D.BUDGET_S else "menu used up" if n2 == len(g["N"].exps) else "no gain left"
    return {"truth": ci, "p": np.round(p, 5).tolist(), "min": round(t / 60, 3), "n": len(h), "n_tocsy": n1, "end": end, "ess": [round(s["ess_min"], 1) for s in h], "steps": [[s["experiment"], s["ns"]] for s in h]}


def run_case(cid, a, ctx):
    c = json.load(open(f"{a.cases}/{cid}/case.json")); case, cons, alts = c["case"], c["constitutions"], c["alternatives"]; out = f"{a.out}/{cid}"; os.makedirs(out, exist_ok=True); t0 = time.time()
    prior = np.array([h["prior"] for h in case["candidates"]], float); prior /= prior.sum(); cls = np.array([h["constitution"] for h in case["candidates"]]); tr = case["truth"]["candidate"]; nc = cls.max() + 1; reps = [int(np.flatnonzero(cls == k)[0]) for k in range(nc)]
    ids = [tr if k == cls[tr] else int(np.flatnonzero(cls == k)[i % (cls == k).sum()]) for k in range(nc) for i in range(a.per)]      # as in run_case.py of the paper
    f = f"{out}/runs.jsonl"; done = {}
    if os.path.exists(f):                                                            # an interrupted write leaves at most one broken last line
        good = []
        for l in open(f):
            try: r = json.loads(l)
            except ValueError: continue
            good.append(l if l.endswith("\n") else l + "\n"); done.setdefault((r["mode"], r["arm"], r["snr"], r["policy"], json.dumps(r["set"])), {})[r["sample"]] = r
        with open(f + ".tmp", "w") as h: h.writelines(good)
        os.replace(f + ".tmp", f)
    need = {k: max(sizes(a, x)[k] for x in a.arms) for k in ("T0", "T1", "N")}; off = a.draw_set; mem = {}

    def predictions(what, aw):
        """what: tocsy, noesy, sample. aw: with other plausible assignments."""
        if (what, aw) in mem: return mem[what, aw]
        with ctx.Pool(a.workers) as pool:
            def go(w, hyps, K, first, n):
                J = [(w, case, cons, alts, i, list(range(first + q, first + min(q + n, K))), aw) for i in hyps for q in range(0, K, n)]; m = len(range(0, K, n)); r = pool.map(En.job, J, chunksize=1); return np.array([np.concatenate(r[i:i + m]) for i in range(0, len(r), m)])
            if what == "sample":
                x = cached(f"{out}/samples_{aw}.npy", json.dumps(a.per), 0, lambda: np.concatenate(pool.map(En.job, [("sample", case, cons, alts, i, [q], aw) for q, i in enumerate(ids)], chunksize=1)))
            else:
                K = need[f"T{aw}" if what == "tocsy" else "N"]; first = off * 1000000                # draw set 1, 2, ...: other draws of the same predictions
                x = cached(f"{out}/{what}_{aw}_set{off}.npy", str(first), K, lambda: go(what, reps if what == "tocsy" else range(len(cls)), K, first, 20))
        mem[what, aw] = x; return x

    for mode in a.modes:
        ap, as_ = MODES[mode]
        for arm in a.arms:
            z = sizes(a, arm); st = [z[f"T{ap}"], z["N"], a.per, off]; ks = json.dumps(st); pol = ["loop"] + (list(Po.FIXED) + ([] if a.no_random else list(Po.RANDOM)) if arm in a.choice_arms and mode != "ignored" else [])
            get = lambda s, p: done.get((mode, arm, s, str(p), ks), {})
            todo = [(s, p) for p in pol for s in a.snr if len(get(s, p)) < len(ids)]
            if not todo: continue
            T, N, S = predictions("tocsy", ap)[:, :st[0]], predictions("noesy", ap)[:, :st[1]], predictions("sample", as_)
            def go_on(todo, typical):
                g = {"case": case, "cls": cls, "prior": prior, "muT": np.ascontiguousarray(T), "muN": np.ascontiguousarray(N), "typical": typical}
                with ctx.Pool(a.workers, initializer=En.init, initargs=(g,)) as pool:
                    for snr, p in todo:
                        t = time.time(); m = float(np.mean([r["min"] for r in get(snr, "loop").values()])) if p != "loop" else 0
                        r = pool.map(one, [(S[q].astype(float), i, snr, 1000 + q, arm, p, m) for q, i in enumerate(ids)], chunksize=1)
                        rows = [{"case": cid, "mode": mode, "arm": arm, "snr": snr, "policy": str(p), "set": st, "sample": q, "cls": cls.tolist(), **x} for q, x in enumerate(r)]; have = get(snr, p)
                        with open(f, "a") as h: h.write("".join(json.dumps(x) + "\n" for x in rows if x["sample"] not in have))
                        done[mode, arm, snr, str(p), ks] = {x["sample"]: x for x in rows}
                        P = np.array([x["p"] for x in r]); C = np.array([P[:, cls == k].sum(1) for k in range(nc)]).T; d = C.max(1) >= .99; ok = C.argmax(1) == cls[ids]
                        print(f"  {mode:8s} SNR {snr:<5g} {arm:10s} {p if isinstance(p, str) else f'fixed set x{p}':34s} right {100 * (d & ok).mean():5.1f} %  wrong {100 * (d & ~ok).mean():4.1f} %  median {np.median([x['min'] for x in r]):6.2f} min  [{time.time() - t:.0f} s]", flush=True)
            loops = [x for x in todo if x[1] == "loop"]; rest = [x for x in todo if x[1] != "loop"]
            if loops: go_on(loops, None)
            if rest:                                                                 # scans the loop typically takes with the assignment known, per SNR and kind of experiment (as in the paper)
                src = {s: done.get(("known", arm, s, "loop", json.dumps([z["T0"], z["N"], a.per, off])), {}) for s in a.snr}
                assert all(src.values()), "the random choices need the runs with the assignment known: put known first in --modes"
                ty = {}
                for s, R in src.items():
                    v = {"tocsy": [], "noesy": []}
                    for r in R.values():
                        for j, x in enumerate(r["steps"]): v["tocsy" if j < r["n_tocsy"] else "noesy"].append(x[1])
                    ty[str(s)] = {k: min(case["ns"], key=lambda n: abs(n - np.median(q or [case["ns"][0]]))) for k, q in v.items()}
                go_on(rest, ty)
    print(f"{cid} finished, {(time.time() - t0) * a.workers / 3600:.2f} core-hours in this run", flush=True)


def main():
    p = argparse.ArgumentParser(); p.add_argument("cases_", metavar="cases"); p.add_argument("--out", default=f"{HERE}/../results"); p.add_argument("--cases", default=f"{HERE}/../cases")
    p.add_argument("--workers", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", os.cpu_count() or 1))); p.add_argument("--per", type=int, default=50, help="samples per constitution")
    p.add_argument("--KT", type=int, default=16000, help="TOCSY draws in the arm 'both', assignment known"); p.add_argument("--KTA", type=int, default=64000, help="the same, assignment averaged"); p.add_argument("--KN", type=int, default=16000, help="NOESY draws in the arm 'both'")
    p.add_argument("--modes", default="known,averaged,ignored"); p.add_argument("--snr", default="1000,100,30"); p.add_argument("--arms", default=";".join(STAGE), help="semicolon list")
    p.add_argument("--choice-arms", default="stop rule;both", help="arms that also get the fixed set and the random choices (Fig. 5 and the table of choices); '' = none")
    p.add_argument("--no-random", action="store_true", help="fixed set only")
    p.add_argument("--draw-set", type=int, default=0, help="1, 2, ... repeats everything with other draws, to see how much still depends on them"); a = p.parse_args()
    a.modes = a.modes.split(","); a.snr = [float(x) for x in a.snr.split(",")]; a.arms = a.arms.replace("-", " ").split(";"); a.choice_arms = a.choice_arms.replace("-", " ").split(";"); assert set(a.arms) <= set(STAGE), list(STAGE); assert set(a.modes) <= set(MODES), list(MODES)
    ids = CASES if a.cases_ == "all" else a.cases_.split(","); print(f"{len(ids)} case(s), {a.workers} workers", flush=True)
    for q in ids: print(q, flush=True); run_case(q, a, mp.get_context("fork"))


if __name__ == "__main__": main()
