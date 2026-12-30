"""More 3D shapes per candidate for the NOESY predictions, so that a badly predicted ring shape misleads the odds less often.

minima      every distinct minimum up to 60 kJ/mol from 240 starts, half of them without the usual torsion preferences
distorted   shapes between minima: two random atom pairs of a minimum pulled or pushed by up to 25 %, energy below 60 kJ/mol
Tested in ../checks/ring_shapes (same method, see its README.md).
"""
import multiprocessing as mp
import numpy as np
import gencase as G
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import rdForceFieldHelpers as FF
T, KIND = G.T, G.KIND
NEAR, TOP, N_DISTORTED = .4, 60.0, 80


def measure(mh, cf, iso, g, J):
    """J(HH) and group distances of one conformer, as in gencase.conformers, and the heavy-atom distances."""
    if G.FIX_LABELS:                                                                 # the two H of a CH2 get the same names in every shape, by geometry; on a copy, so that the shapes themselves do not change
        w = Chem.Mol(mh, confId=cf.GetId()); k = w.GetConformer().GetId(); G.same_names(w, [k], g, iso.GetNumAtoms()); mh, cf = w, w.GetConformer(k)
    hs = {a.GetIdx(): [x.GetIdx() for x in mh.GetAtomWithIdx(a.GetIdx()).GetNeighbors() if x.GetAtomicNum() == 1] for a in iso.GetAtoms()}
    at = [hs[q["C"]] if not q["half"] else [hs[q["C"]]["ab".index(q["half"])]] for q in g]; X = cf.GetPositions(); jv = []
    for a, b, k in J:
        v = KIND[k][0]
        if v is None:
            ca, cb = g[a]["C"], g[b]["C"]; pairs = [(x, y) for x in at[a] for y in at[b]]
            if k == "ene": v = float(np.mean([G.ene_J(cf, ca, cb, x, y, mh) for x, y in pairs]))
            elif k == "vic": v = float(np.mean([G.structure._hla(cf, x, ca, cb, y, mh) for x, y in pairs]))
            else: v = float(np.mean([6.6 * np.cos(f) ** 2 + 2.6 * np.sin(f) ** 2 + (5.0 * np.cos(f) ** 2 if abs(np.degrees(f)) > 90 else 0) for x, y in pairs for f in [np.radians(T.GetDihedralDeg(cf, x, ca, cb, y))]]))
        jv.append(round(v, 2))
    n = len(g); r = np.zeros((n, n))
    for a in range(n):
        for b in range(a, n):
            d = np.array([np.linalg.norm(X[i] - X[j]) for i in at[a] for j in at[b] if i != j]); r[a, b] = r[b, a] = np.mean(d ** -6.0) ** (-1 / 6) if len(d) else 0.0
    h = X[:iso.GetNumAtoms()]; return {"JHH": jv, "r_eff": np.round(r, 2).tolist()}, np.linalg.norm(h[:, None] - h[None], axis=-1)


def embed(iso, n, seed, know=True):
    mh = Chem.AddHs(iso); p = AllChem.ETKDGv3(); p.randomSeed = seed; p.numThreads = 1; p.maxIterations = 30
    if not know: p.useExpTorsionAnglePrefs = False; p.useBasicKnowledge = False; p.useRandomCoords = True
    return mh, list(AllChem.EmbedMultipleConfs(mh, n, p))


def more_shapes(a):
    """{"minima": [...], "distorted": [...]} of one stereoisomer. a = (constitution entry of the case, SMILES of the stereoisomer, seed)."""
    con, smiles, seed = a; g, J = con["groups"], con["J"]; iso = next(i for i in G.isomers(Chem.MolFromSmiles(con["smiles"])) if Chem.MolToSmiles(i) == smiles); pool, minima, seen = [], [], []
    mm = AllChem.MMFFHasAllMoleculeParams(Chem.AddHs(iso))                             # UFF where MMFF94s has no parameters, as in gencase
    for n, s, know in ((40, 7, True), (80, 21, True), (120, 22, False)):
        m, ids = embed(iso, n, s, know)
        if not ids: continue
        r = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=1000, mmffVariant="MMFF94s", numThreads=1) if mm else AllChem.UFFOptimizeMoleculeConfs(m, maxIters=1000, numThreads=1)
        pool.append((m, ids, np.array([e for _, e in r]) * 4.184))
    if not pool: return {"minima": [], "distorted": []}
    e0 = pool[0][2].min()
    for m, ids, E in pool:
        for i in np.argsort(E):
            if E[i] - e0 > TOP: break
            q, dm = measure(m, m.GetConformer(ids[i]), iso, g, J)
            if all(np.abs(dm - x).max() >= NEAR for x in seen): seen.append(dm); minima.append({"E_kJ": round(float(E[i] - e0), 2), **q})
    r = np.random.default_rng([31, seed]); pr = np.argwhere(np.triu(Chem.GetDistanceMatrix(iso) >= 3)); P = AllChem.MMFFGetMoleculeProperties(pool[0][0], mmffVariant="MMFF94s") if mm else None; out = []
    field = lambda w: FF.MMFFGetMoleculeForceField(w, P) if mm else FF.UFFGetMoleculeForceField(w); centers = lambda w: Chem.FindMolChiralCenters(w, useLegacyImplementation=False)
    for _ in range(600):
        if len(out) >= N_DISTORTED or not len(pr): break
        m, ids, E = pool[r.integers(len(pool))]; ok = np.flatnonzero(E - e0 < TOP - 10)
        if not len(ok): continue
        w = Chem.Mol(m, confId=int(ids[ok[r.integers(len(ok))]])); X = w.GetConformer().GetPositions(); f = field(w); f.Initialize(); add = f.MMFFAddDistanceConstraint if mm else f.UFFAddDistanceConstraint
        for i, j in pr[r.choice(len(pr), min(2, len(pr)), replace=False)]: d = float(np.linalg.norm(X[i] - X[j]) * r.uniform(.75, 1.25)); add(int(i), int(j), False, d, d, 60.0)
        f.Minimize(maxIts=400); e = field(w).CalcEnergy() * 4.184 - e0
        if e < TOP and centers(w) == centers(m): out.append({"E_kJ": round(float(e), 2), **measure(w, w.GetConformer(), iso, g, J)[0]})
    return {"minima": minima, "distorted": out}


def add(c, workers=4):
    """Puts the larger shape set into a case (one entry per candidate). The old shapes stay in it."""
    J = [(c["constitutions"][h["constitution"]], h["smiles"], i) for i, h in enumerate(c["case"]["candidates"])]
    with mp.get_context("fork").Pool(workers) as p: c["shapes"] = p.map(more_shapes, J, chunksize=1)
    return c
