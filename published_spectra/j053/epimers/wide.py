"""Wider ring-shape search: 600 embeddings per epimer with and without torsion knowledge, MMFF to 30 kcal/mol, then GFN2-xTB."""
import json, os, sys
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from multiprocessing import Pool
import conformers as C
from rdkit import Chem
from rdkit.Chem import AllChem
RING = [("C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8", "C9", "C10", "C11", "C12", "C13", "C14", "C15")]


def ringtors(X, ix):
    """Endocyclic torsions of the three rings: the ring shape, without OH or methyl rotors."""
    from jcoup import dih
    R = [["C3", "C4", "C5", "C6", "C7", "C8"], ["C1", "C2", "C3", "C8", "C9", "C10", "C11", "C15"], ["C1", "C14", "C13", "C12", "C11", "C15"]]
    return np.array([np.degrees(dih(*(X[ix[r[(i + k) % len(r)]]] for k in range(4)))) for r in R for i in range(len(r))])


def tdiff(a, b): return np.abs((a - b + 180) % 360 - 180).max()


def emb(a):
    smi, mode, seed = a
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); p = AllChem.ETKDGv3(); p.randomSeed = seed; p.useRandomCoords = True
    if mode: p.useExpTorsionAnglePrefs = False; p.useBasicKnowledge = False; p.useMacrocycleTorsions = False
    ids = list(AllChem.EmbedMultipleConfs(m, 100, p)); e = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=3000)
    return [(e[k][1], m.GetConformer(i).GetPositions()) for k, i in enumerate(ids)]


if __name__ == "__main__":
    D = json.load(open("conformers.json")); jobs = [(n, (c["smiles"], md, s)) for n, c in D.items() for md in (0, 1) for s in (1, 2, 3)]
    with Pool(4) as p:
        E = p.map(emb, [j[1] for j in jobs], chunksize=1); sel = {}
        for n in D:
            L = sorted((x for j, r in zip(jobs, E) if j[0] == n for x in r), key=lambda t: t[0]); e0 = L[0][0]; u = []
            for e, X in L:
                t = ringtors(X, D[n]["ix"])
                if e - e0 < 30 and all(tdiff(t, q[2]) > 12 for q in u): u.append((e - e0, X, t))
            sel[n] = u; print(n, len(L), "minima ->", len(u), "ring shapes (MMFF < 30)", np.round([q[0] for q in u][:20], 1), flush=True)
        todo = [(n, X) for n in D for _, X, _ in sel[n][:30]]; X = p.map(C.xtb, [(D[n]["numbers"], x) for n, x in todo], chunksize=1)
    out = {}
    for n, c in D.items():
        r = sorted([x for t, x in zip(todo, X) if t[0] == n], key=lambda t: t[0]); u = []; e0 = min(r[0][0], 1e9)
        for e, x in r:
            t = ringtors(x, c["ix"])
            if all(tdiff(t, q[2]) > 12 for q in u): u.append((e - e0, x, t))
        m = Chem.AddHs(Chem.MolFromSmiles(c["smiles"]))
        old = [ringtors(np.array(x), c["ix"]) for x in c["X"]]; nov = [min(tdiff(q[2], o) for o in old) > 12 for q in u]
        out[n] = dict(smiles=c["smiles"], ix=c["ix"], numbers=c["numbers"], E=[float(q[0]) for q in u], X=[q[1].tolist() for q in u], H=[C.labels(m, q[1], c["ix"]) for q in u], new=[bool(v) for v in nov])
        no = []; [no.append(o) for o in old if all(tdiff(o, q) > 12 for q in no)]
        print(n, "old set ring shapes", len(no), "| wide", len(u), [(round(q[0], 1), "new" if v else "") for q, v in zip(u, nov)], flush=True)
    json.dump(out, open("conformers_wide.json", "w"))
