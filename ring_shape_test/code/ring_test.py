"""NOESY predictions with more shapes, and the runs of PROTOCOL.md.

    python ring_test.py library <cases dir> <shapes dir> <out dir> [case,case] [workers]
    python ring_test.py run     <cases dir> <shapes dir> <out dir> [case,case] [workers]

Finished parts are skipped, so an interrupted run goes on. One line per simulated sample goes to <out dir>/<case>.jsonl
"""
import json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.environ.get("EXTRA", os.path.join(HERE, "..", "..", "ten_case_extra_tests", "code"))]
import simulate as S                                                                 # also sets the path to the ten-case code and the faster ranking of experiments
import multiprocessing as mp
import numpy as np
En, D, selexp = S.En, S.D, S.selexp
PARTS = {"conformers": 3000, "old": 1000, "minima": 1000, "distorted": 1000}
SETS = {"old shapes, 4000 draws": {"conformers": 3000, "old": 1000}, "more minima": {"conformers": 3000, "minima": 1000}, "more minima and distorted": {"conformers": 2000, "minima": 1000, "distorted": 1000}}
CONDITIONS = (("known", 1000.0), ("known", 100.0), ("aware", 100.0))
KINDS = ("as predicted", "true shape removed", "independent shape")


def pick_shape(part, ci, s, n): return int(np.random.default_rng([41, list(PARTS).index(part), ci, s]).integers(n))


def draw(a):
    case, cons, ci, part, shapes, seeds, aware = a; cand = case["candidates"][ci]; lib = selexp.Library(D.sub(case, "noesy")); out = []
    for s in seeds:
        r = np.random.default_rng([42, list(PARTS).index(part), ci, s]); c = En.pick(cons[cand["constitution"]], cand, r, aware)
        if part != "conformers": c = {**c, "conformers": [shapes[pick_shape(part, ci, s, len(shapes))]]}
        out.append(En.predict(lib, selexp.sample(case, En.strip(c), r)))
    return np.array(out, np.float32)


def independent(a):
    case, cons, shapes, ci, s, aware = a; cand = case["candidates"][ci]; r = np.random.default_rng([13, ci, s]); c = En.pick(cons[cand["constitution"]], cand, r, aware); i = int(np.random.default_rng([43, ci, s]).integers(len(shapes)))
    d = selexp.sample(case, En.strip({**c, "conformers": [shapes[i]]}), r)
    return i, np.concatenate([En.predict(selexp.Library(D.sub(case, q)), d, En.NMAX_SAMPLE) for q in ("tocsy", "noesy")]).astype(np.float32)


def load(cases, shapes, cid):
    c = json.load(open(f"{cases}/{cid}/case.json")); sh = json.load(open(f"{shapes}/{cid}.json"))
    for h, alt in zip(sh, c["alternatives"]):
        held = set(S.high_shapes(alt)[1]); h["old"] = [{**x, "near_held": i in held} for i, x in enumerate(alt)]
    return c["case"], c["constitutions"], c["alternatives"], sh


def library(cases, shapes, out, only, workers):
    for cid in only:
        f = f"{out}/{cid}.npz"
        if os.path.exists(f): continue
        case, cons, _, sh = load(cases, shapes, cid); t = time.time(); J = []
        for aware in (0, 1):
            for part, n in PARTS.items():
                for ci in range(len(sh)): J += [(case, cons, ci, part, sh[ci].get(part), range(i, i + 50), aware) for i in range(0, n, 50)]
        with mp.get_context("fork").Pool(workers) as p: r = p.map(draw, J, chunksize=1)
        z, k = {}, 0
        for aware in (0, 1):
            for part, n in PARTS.items(): m = len(sh) * n // 50; z[f"{part}{aware}"] = np.concatenate(r[k:k + m]).reshape(len(sh), n, *r[0].shape[1:]); k += m
        np.savez(f + ".tmp.npz", **z); os.replace(f + ".tmp.npz", f); print(cid, len(sh), "candidates", f"{time.time() - t:.0f} s", flush=True)


def particles(z, sh, name, aware, removed):
    """Predictions of one set. removed: draws that use a held-out shape, or one within 0.4 A of it, are replaced by other draws of the same kind."""
    out = []
    for part, n in SETS[name].items():
        mu = z[f"{part}{aware}"][:, :n].astype(float)
        if removed and part != "conformers":
            for ci in range(len(sh)):
                L = sh[ci][part]; bad = np.array([L[pick_shape(part, ci, s, len(L))]["near_held"] for s in range(n)]); r = np.random.default_rng([44, ci])
                mu[ci, bad] = mu[ci, r.choice(np.flatnonzero(~bad), bad.sum())] if not bad.all() else z[f"conformers{aware}"][ci, r.choice(PARTS["conformers"], bad.sum())]
        out.append(mu)
    mu = np.concatenate(out, 1); return mu[:, np.random.default_rng(45).permutation(mu.shape[1])]           # mixed, because the loop ranks experiments with the first few hundred draws only


def run(cases, shapes, out, only, workers):
    ctx = mp.get_context("fork")
    for cid in only:
        case, cons, alts, sh = load(cases, shapes, cid); old = np.load(f"{cases}/{cid}/library.npz"); z = np.load(f"{out}/{cid}.npz"); z = {k: z[k] for k in z.files}; ids = [int(i) for i in old["ids"]]
        cls = np.array([h["constitution"] for h in case["candidates"]]); prior = np.array([h["prior"] for h in case["candidates"]], float); prior /= prior.sum(); f = f"{out}/{cid}.jsonl"; done = {}
        for l in open(f) if os.path.exists(f) else (): r = json.loads(l); k = (r["mode"], r["snr"], r["sample_kind"], r["predictions"]); done[k] = done.get(k, 0) + 1
        for kind in KINDS:
            q = [i for i, c in enumerate(ids) if kind != "independent shape" or sh[c]["independent"]]; X = {}; near = {}
            for name in (["old"] if kind == "independent shape" else []) + list(SETS):                                    # the old predictions were run on the other two kinds in the earlier tests
                for aware in (0, 1):
                    snrs = [s for m, s in CONDITIONS if S.MODES[m][0] == aware and done.get((m, s, kind, name), 0) < len(q)]; mode = "aware" if aware else "known"
                    if not snrs: continue
                    if aware not in X:
                        if kind == "as predicted": X[aware] = old[f"S{aware}"].astype(float)
                        else:
                            with ctx.Pool(workers) as p:
                                if kind == "true shape removed": X[aware] = np.array(p.map(S.sample, [(case, cons, alts, ids[i], i, aware, "shape, not included") for i in q], chunksize=4), float)
                                else: r = p.map(independent, [(case, cons, sh[ids[i]]["independent"], ids[i], i, aware) for i in q], chunksize=4); X[aware] = np.array([b for _, b in r], float); near[aware] = [sh[ids[i]]["independent"][a] for i, (a, _) in zip(q, r)]
                    muN = old[f"N{aware}"].astype(float) if name == "old" else particles(z, sh, name, aware, kind == "true shape removed")
                    with ctx.Pool(workers, initializer=En.init, initargs=({"case": case, "cls": cls, "prior": prior, "muT": old[f"T{aware}"].astype(float), "muN": muN},)) as p:
                        for s in snrs:
                            t = time.time(); r = p.map(S.loop, [(X[aware][j], ids[i], s, 1000 + i, "adaptive") for j, i in enumerate(q)], chunksize=2)
                            extra = [{k: round(near[aware][j][k], 3) for k in ("near_old", "near_new", "near_distorted")} if kind == "independent shape" else {} for j in range(len(q))]
                            with open(f, "a") as h: h.write("".join(json.dumps({"case": cid, "mode": mode, "snr": s, "sample_kind": kind, "predictions": name, "sample": i, "truth": ids[i], **x, **e}) + "\n" for i, x, e in zip(q, r, extra)))
                            P = np.array([x["p"] for x in r]); T = np.array([ids[i] for i in q]); dec = P.max(1) >= .99; ok = P.argmax(1) == T
                            print(cid, mode, s, kind, "|", name, f"| configuration right {(dec & ok).mean():.3f} wrong {(dec & ~ok).mean():.3f} [{time.time() - t:.0f} s]", flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]; os.makedirs(a[3], exist_ok=True); {"library": library, "run": run}[a[0]](a[1], a[2], a[3], a[4].split(",") if len(a) > 4 and a[4] else S.CASES, int(a[5]) if len(a) > 5 else 4)
