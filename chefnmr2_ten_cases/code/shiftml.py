"""1H shift model: gradient boosting on the surroundings of the carbon, trained on nmrshiftdb2 without any molecule of ChefNMR2's test sets."""
import os; H = os.path.dirname(os.path.abspath(__file__)); W = os.environ.get("WORK", "work")      # WORK: folder with the ChefNMR2 clone, its checkpoints and all intermediate files
import pickle, sys, os, json, glob, zlib
import numpy as np
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
SP2, SP3, SP = Chem.HybridizationType.SP2, Chem.HybridizationType.SP3, Chem.HybridizationType.SP
TYPES = ["CH3", "CH2", "CH", "C", "C=", "C=O", "Car", "C#", "N", "Nar", "N+", "OH", "O", "O=", "Oar", "F", "Cl", "Br", "I", "S", "SO", "P", "Si", "x"]


def atype(a):
    z, h, ar = a.GetAtomicNum(), a.GetTotalNumHs(), a.GetIsAromatic()
    if z == 6:
        if ar: return "Car"
        if a.GetHybridization() == SP: return "C#"
        if a.GetHybridization() == SP2:
            return "C=O" if any(b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(a).GetAtomicNum() in (7, 8, 16) for b in a.GetBonds()) else "C="
        return ("C", "CH", "CH2", "CH3", "CH3")[min(h, 4)]
    if z == 7: return "Nar" if ar else ("N+" if a.GetFormalCharge() > 0 else "N")
    if z == 8: return "Oar" if ar else ("O=" if a.GetDegree() == 1 and h == 0 else ("OH" if h else "O"))
    if z == 16: return "S" if a.GetDegree() <= 2 else "SO"
    return {9: "F", 17: "Cl", 35: "Br", 53: "I", 15: "P", 14: "Si"}.get(z, "x")


def features(m):
    """One row per carbon with H: counts of atom types at 0..5 bonds, ring sizes, and through which kind of neighbour each branch goes."""
    ty = [TYPES.index(atype(a)) for a in m.GetAtoms()]; D = Chem.GetDistanceMatrix(m).astype(int); ri = m.GetRingInfo(); rs = [len(r) for r in ri.AtomRings()]
    out, idx = [], []
    for a in m.GetAtoms():
        if a.GetAtomicNum() != 6 or not a.GetTotalNumHs(): continue
        i = a.GetIdx(); F = np.zeros((5, len(TYPES)))
        for j in range(m.GetNumAtoms()):
            if 1 <= D[i, j] <= 5: F[D[i, j] - 1, ty[j]] += 1
        own = np.zeros(len(TYPES)); own[ty[i]] = 1
        ring = [sum(len(r) == s for r in ri.AtomRings() if i in r) for s in (3, 4, 5, 6, 7)] + [any(len(r) > 7 for r in ri.AtomRings() if i in r)]
        nring = [max([0] + [sum(len(r) == s for r in ri.AtomRings() if n.GetIdx() in r) for n in a.GetNeighbors()]) for s in (3, 4, 5, 6)]
        # aromatic / olefinic carbons: substituents ortho (cis-side or trans-side not separated), meta, para by type of the first atom
        sub = np.zeros((3, 8))
        if a.GetHybridization() == SP2:
            for j in range(m.GetNumAtoms()):
                if m.GetAtomWithIdx(j).GetHybridization() == SP2 and 1 <= D[i, j] <= 3 and (m.GetAtomWithIdx(j).GetIsAromatic() == a.GetIsAromatic()):
                    for n in m.GetAtomWithIdx(j).GetNeighbors():
                        if D[i, n.GetIdx()] == D[i, j] + 1 and not n.GetIsAromatic():
                            t = TYPES[ty[n.GetIdx()]]; k = 0 if t in ("CH3", "CH2", "CH", "C") else 1 if t == "C=O" else 2 if t in ("OH", "O") else 3 if t == "N" else 4 if t == "N+" else 5 if t in ("F", "Cl", "Br", "I") else 6 if t == "C=" else 7
                            sub[D[i, j] - 1, k] += 1
        beta = sum(n.GetTotalNumHs() for n in a.GetNeighbors())
        gem = [sum(TYPES[ty[x.GetIdx()]] == t for n in a.GetNeighbors() if n.GetHybridization() == SP3 for x in n.GetNeighbors() if x.GetIdx() != i) for t in ("O", "OH", "N", "C=", "Car", "C=O")]
        out.append(np.concatenate([own, F.ravel(), ring, nring, sub.ravel(), gem, [beta, a.GetDegree(), a.GetTotalNumHs()]])); idx.append(i)
    return np.array(out), idx


if __name__ == "__main__":
    import lightgbm as lgb
    tab, asg = pickle.load(open(W+"/nsd/tab.pkl", "rb"))
    test = set()
    for f in glob.glob(W+"/chefnmr2/data/*.jsonl"):
        for l in open(f): test.add(Chem.MolToInchiKey(Chem.MolFromSmiles(json.loads(l)["smiles"]))[:14])
    X, y, grp = [], [], []
    held = []
    for n, ((ik, iso), L) in enumerate(asg.items()):
        if iso != "H" or not ik: continue
        for smi, per, _, b in L:
            m = Chem.Mol(b); Chem.SanitizeMol(m); F, idx = features(m)
            if ik in test: held.append((ik, F, idx, per)); continue
            for f, i in zip(F, idx):
                if i in per: X.append(f); y.append(np.mean(per[i])); grp.append(zlib.crc32(ik.encode()) % 10)
    X, y, grp = np.array(X, np.float32), np.array(y), np.array(grp); tr = grp > 0
    P = dict(objective="mae", learning_rate=.08, num_leaves=127, min_child_samples=8, feature_fraction=.5, bagging_fraction=.8, bagging_freq=1, num_threads=1, verbose=-1, max_bin=63)
    a = lgb.train(P, lgb.Dataset(X[tr], y[tr]), 500); e = np.abs(a.predict(X[~tr]) - y[~tr])
    print("train", tr.sum(), "validation MAE", e.mean().round(3), "median", np.median(e).round(3), "90%", np.percentile(e, 90).round(2), flush=True)
    s = lgb.train({**P, "objective": "l2", "num_leaves": 31}, lgb.Dataset(X[~tr], np.log(e + .05)), 60)
    he = np.concatenate([np.abs(a.predict(F) - np.array([np.mean(per.get(i, [np.nan])) for i in idx])) for _, F, idx, per in held if len(idx)]); print("ChefNMR2 test molecules in nmrshiftdb2 (not trained on):", len(held), "MAE", np.nanmean(he).round(3))
    a.save_model(os.path.join(H,"shift_model.txt")); s.save_model(os.path.join(H,"shift_sigma.txt"))
