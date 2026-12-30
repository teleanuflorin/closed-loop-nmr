"""Shapes of every stereoisomer: a larger set of minima, distorted shapes, and independent "true" shapes from another force field.

    python shapes.py <cases dir> <out dir> [workers]        writes <out dir>/<case>.json
"""
import json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault("SHIFTTAB", os.path.join(HERE, "..", "..", "..", "real_sample", "shift_table_1H.pkl")); B = os.environ.get("SBD", os.path.join(HERE, "..", "..", "..")); sys.path[:0] = [HERE, os.environ.get("TEN", os.path.join(B, "chefnmr2_ten_cases", "code")), B]
import multiprocessing as mp
import numpy as np
import gencase as G
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import rdForceFieldHelpers as FF
T, KIND = G.T, G.KIND
NEAR, TOP = .4, 60.0


def measure(mh, cf, iso, g, J):
    """J(HH) and group distances of one conformer, as in gencase.conformers, and the heavy-atom distances."""
    if G.FIX_LABELS:                                                                 # label fix, 2026-12-29: on a copy, so that the shapes themselves stay those of the published test
        w = Chem.Mol(mh, confId=cf.GetId()); k = w.GetConformer().GetId(); G.same_names(w, [k], g, iso.GetNumAtoms()); mh, cf = w, w.GetConformer(k)
    hs = {a.GetIdx(): [x.GetIdx() for x in mh.GetAtomWithIdx(a.GetIdx()).GetNeighbors() if x.GetAtomicNum() == 1] for a in iso.GetAtoms()}; at = [hs[q["C"]] if not q["half"] else [hs[q["C"]]["ab".index(q["half"])]] for q in g]; X = cf.GetPositions(); jv = []
    for a, b, k in J:
        v = KIND[k][0]
        if v is None:
            ca, cb = g[a]["C"], g[b]["C"]
            if k == "ene": v = float(np.mean([G.ene_J(cf, ca, cb, x, y, mh) for x in at[a] for y in at[b]]))
            elif k == "vic": v = float(np.mean([G.structure._hla(cf, x, ca, cb, y, mh) for x in at[a] for y in at[b]]))
            else: v = float(np.mean([6.6 * np.cos(f) ** 2 + 2.6 * np.sin(f) ** 2 + (5.0 * np.cos(f) ** 2 if abs(np.degrees(f)) > 90 else 0) for x in at[a] for y in at[b] for f in [np.radians(T.GetDihedralDeg(cf, x, ca, cb, y))]]))
        jv.append(round(v, 2))
    n = len(g); r = np.zeros((n, n))
    for a in range(n):
        for b in range(a, n):
            d = np.array([np.linalg.norm(X[i] - X[j]) for i in at[a] for j in at[b] if i != j]); r[a, b] = r[b, a] = np.mean(d ** -6.0) ** (-1 / 6) if len(d) else 0.0
    h = X[:iso.GetNumAtoms()]; return {"JHH": jv, "r_eff": np.round(r, 2).tolist(), "dm": np.linalg.norm(h[:, None] - h[None], axis=-1)}


def far(dm, L): return all(np.abs(dm - q["dm"]).max() >= NEAR for q in L)


def distinct(mh, ids, E, emin, iso, g, J, first=(), top=TOP):
    out = list(first)
    for i in np.argsort(E):
        if E[i] - emin > top: break
        s = {"E_kJ": round(float(E[i] - emin), 2), **measure(mh, mh.GetConformer(ids[i]), iso, g, J)}
        if far(s["dm"], out): out.append(s)
    return out[len(first):]


def embed(iso, n, seed, know=True):
    mh = Chem.AddHs(iso); p = AllChem.ETKDGv3(); p.randomSeed = seed; p.numThreads = 1; p.maxIterations = 30
    if not know: p.useExpTorsionAnglePrefs = False; p.useBasicKnowledge = False; p.useRandomCoords = True
    return mh, list(AllChem.EmbedMultipleConfs(mh, n, p))


def mmff(mh): return np.array([e for _, e in AllChem.MMFFOptimizeMoleculeConfs(mh, maxIters=1000, mmffVariant="MMFF94s", numThreads=1)]) * 4.184


def job(a):
    cid, ci, con, smiles, stored = a; g, J = con["groups"], con["J"]; iso = next(i for i in G.isomers(Chem.MolFromSmiles(con["smiles"])) if Chem.MolToSmiles(i) == smiles)
    mh, ids = embed(iso, 40, 7); E = mmff(mh); e0 = E.min(); old = distinct(mh, ids, E, e0, iso, g, J)[:40]                                          # the shapes of the published predictions, made again to get their coordinates
    same = len(old) == len(stored) and all(np.allclose(x["r_eff"], y["r_eff"], atol=.03) for x, y in zip(old, stored)); new, pool = [], []
    for seed, know in ((7, True), (21, True), (22, False)):
        m, k = (mh, ids) if seed == 7 else embed(iso, 80 if know else 120, seed, know)
        if k: pool.append((m, k, E if seed == 7 else mmff(m)))
    best = min(e.min() for *_, e in pool)
    for m, k, e in pool: new += distinct(m, k, e, e0, iso, g, J, new)
    r = np.random.default_rng([31, ci]); D = Chem.GetDistanceMatrix(iso); pr = np.argwhere(np.triu(D >= 3)); P = AllChem.MMFFGetMoleculeProperties(mh, mmffVariant="MMFF94s"); dist = []
    for _ in range(600):                                                             # distorted shapes: minima with two atom pairs pulled or pushed
        if len(dist) >= 80 or not len(pr): break
        m, k, e = pool[r.integers(len(pool))]; ok = np.flatnonzero(e - e0 < TOP - 10)
        if not len(ok): continue
        w = Chem.Mol(m, confId=int(k[ok[r.integers(len(ok))]])); X = w.GetConformer().GetPositions(); f = FF.MMFFGetMoleculeForceField(w, P); f.Initialize()
        for i, j in pr[r.choice(len(pr), min(2, len(pr)), replace=False)]: d = np.linalg.norm(X[i] - X[j]) * r.uniform(.75, 1.25); f.MMFFAddDistanceConstraint(int(i), int(j), False, float(d), float(d), 60.0)
        f.Minimize(maxIts=400); u = FF.MMFFGetMoleculeForceField(w, P); x = u.CalcEnergy() * 4.184 - e0
        if x < TOP and Chem.FindMolChiralCenters(w, useLegacyImplementation=False) == Chem.FindMolChiralCenters(m, useLegacyImplementation=False): dist.append({"E_kJ": round(float(x), 2), **measure(w, w.GetConformer(), iso, g, J)})
    m, k = embed(iso, 60, 101, False); e = np.array([q for _, q in AllChem.UFFOptimizeMoleculeConfs(m, maxIters=2000, numThreads=1)]) * 4.184; ind = [s for s in distinct(m, k, e, e.min(), iso, g, J) if s["E_kJ"] > 12]
    for s in ind: s["near_old"], s["near_new"], s["near_distorted"] = (min((float(np.abs(s["dm"] - q["dm"]).max()) for q in L), default=99.) for L in (old, new, dist))
    high = [i for i, c in enumerate(stored) if c["E_kJ"] > 12] or list(range(1, len(stored))); held = [old[i] for i in high[0::2]] if same else None                   # rule of the stress test
    for L in (new, dist): [s.update(E_kJ=s["E_kJ"]) for s in L]
    return cid, ci, {"same": same, "n_old": len(old), "e_lower": round(float(e0 - best), 1), "minima": new, "distorted": dist, "independent": ind, "held": held}


if __name__ == "__main__":
    cases, out = sys.argv[1:3]; os.makedirs(out, exist_ok=True); R, C = [], {}
    for cid in sorted(x for x in os.listdir(cases) if os.path.exists(f"{cases}/{x}/case.json")):
        c = json.load(open(f"{cases}/{cid}/case.json")); C[cid] = [None] * len(c["alternatives"]); R += [(cid, i, c["constitutions"][h["constitution"]], h["smiles"], c["alternatives"][i]) for i, h in enumerate(c["case"]["candidates"])]
    t = time.time()
    with mp.get_context("fork").Pool(int(sys.argv[3]) if len(sys.argv) > 3 else 4) as p:
        for cid, ci, r in p.imap_unordered(job, R, chunksize=1):
            bad = lambda s: r["held"] is not None and not far(s["dm"], r["held"]); print(cid, ci, "reproduced", r["same"], "old", r["n_old"], "minima", len(r["minima"]), "distorted", len(r["distorted"]), "independent", len(r["independent"]), "held", len(r["held"] or []), "removed near held", sum(map(bad, r["minima"])), sum(map(bad, r["distorted"])), f"{time.time() - t:.0f} s", flush=True)
            for s in r["minima"] + r["distorted"]: s["near_held"] = bad(s)
            for L in ("minima", "distorted", "independent", "held"):
                for s in r[L] or []: s.pop("dm", None)
            C[cid][ci] = r
            if all(C[cid]): json.dump(C[cid], open(f"{out}/{cid}.json", "w"))
