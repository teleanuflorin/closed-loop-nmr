"""Conformers of the four CHOH epimers: ETKDG/MMFF, then GFN2-xTB. Saves energies, coordinates, consistent H labels."""
import sys, json, os
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import geometry as G
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign


def xtb(a):
    from ase import Atoms; from ase.optimize import LBFGS; from tblite.ase import TBLite
    z, x = a
    m = Atoms(numbers=z, positions=x); m.calc = TBLite(method="GFN2-xTB", verbosity=0)
    LBFGS(m, logfile=None).run(fmax=0.03, steps=400)
    return m.get_potential_energy() * 23.0605, m.get_positions()


def labels(m, X, ix):
    """H atom index per label. CH2 protons: 'b' is on the Me-19 (beta) face, 'a' on the other, from the C8-C19 direction or,
    for C9, C10, C14, by the signed volume with the two carbon neighbours (fixed naming a1/a2)."""
    H = {}
    for c in ix:
        h = G.hs(m, ix[c]); k = c.replace("C", "H")
        if len(h) == 1: H[k] = h
        elif len(h) == 3: H[k] = h
        elif len(h) == 2:
            nb = sorted((n.GetIdx() for n in m.GetAtomWithIdx(ix[c]).GetNeighbors() if n.GetAtomicNum() > 1), key=lambda i: [q for q in ix if ix[q] == i][0])
            v = np.dot(X[h[0]] - X[ix[c]], np.cross(X[nb[0]] - X[ix[c]], X[nb[1]] - X[ix[c]]))
            H[k + "p"], H[k + "m"] = ([h[0]], [h[1]]) if v > 0 else ([h[1]], [h[0]])
    return H


def job(a):
    name, smi, carb, names = a
    ix = {n: i for i, n in enumerate(names)}
    m, ids, E = G.embed(Chem.MolFromSmiles(smi), 120, 11)
    # EnumerateStereoisomers SMILES may reorder atoms: map back to the named skeleton
    order = m.GetSubstructMatch(Chem.MolFromSmiles(G.REF if carb == "C7" else G.SIX)); ix = {n: order[i] for n, i in ix.items()}
    E = E - E.min(); keep = []
    heavy = Chem.RemoveHs(m)
    for i in np.argsort(E):
        if E[i] > 12: break
        if all(rdMolAlign.GetBestRMS(Chem.Mol(heavy), Chem.Mol(heavy), int(i), int(j), maxMatches=1) > .15 for j in keep): keep.append(int(i))
    return name, m, ix, [(E[i], m.GetConformer(i).GetPositions()) for i in keep]


if __name__ == "__main__":
    g = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "geometry.json")))
    J = [("7-beta" if e["is_paper"] else "7-alpha", e["smiles"], "C7", G.NAMES7) for e in g["7-OH"]] + [(f"6-OH e{i}", e["smiles"], "C6", G.NAMES6) for i, e in enumerate(g["6-OH"])]
    out = {}
    with Pool(4) as p:
        R = p.map(job, J, chunksize=1); todo = [(k, z, x) for k, (n, m, ix, c) in enumerate(R) for z in [[t.GetAtomicNum() for t in m.GetAtoms()]] for _, x in c]
        print([(r[0], len(r[3])) for r in R], flush=True)
        X = p.map(xtb, [(z, x) for _, z, x in todo], chunksize=1)
    for k, (n, m, ix, c) in enumerate(R):
        e = np.array([X[i][0] for i in range(len(todo)) if todo[i][0] == k]); xs = [X[i][1] for i in range(len(todo)) if todo[i][0] == k]
        o = np.argsort(e); e = e - e.min(); u = []
        for i in o:
            d = lambda A: np.sort(np.linalg.norm(A[:, None] - A[None], axis=2)[np.triu_indices(len(A), 1)])
            if all(abs(e[i] - e[j]) > .05 or np.abs(d(xs[i]) - d(xs[j])).max() > .1 for j in u): u.append(i)
        L = [labels(m, xs[i], ix) for i in u]
        out[n] = dict(smiles=J[k][1], ix=ix, numbers=todo[[t[0] for t in todo].index(k)][1], E=[float(e[i]) for i in u], X=[xs[i].tolist() for i in u], H=L)
        print(n, len(u), np.round(e[u][:8], 2), flush=True)
    json.dump(out, open("conformers.json", "w"))
