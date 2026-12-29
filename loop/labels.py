"""Stereo-stable names for the two members of a geminal pair (H's of a CH2, methyls of a CMe2, H's of a =CH2).
RDKit's atom index does not fix which member is pro-R: embedding is free to place either one. flipped() returns True for a conformer
in which the pair sits the other way round than in the convention (signed volume > 0; for =CH2: first member cis to the lowest-index substituent)."""
import numpy as np
from rdkit import Chem


def flipped(mol, X, c, x1, x2):
    A = mol.GetAtomWithIdx(c); nb = sorted(n.GetIdx() for n in A.GetNeighbors() if n.GetIdx() not in (x1, x2))
    if len(nb) == 2:
        return bool(np.dot(X[x1] - X[c], np.cross(X[nb[0]] - X[c], X[nb[1]] - X[c])) < 0)
    if len(nb) == 1:                                             # planar X2C=C: cis / trans
        s = sorted(n.GetIdx() for n in mol.GetAtomWithIdx(nb[0]).GetNeighbors() if n.GetIdx() != c)
        if len(s) < 2 and not s: return False
        u = X[nb[0]] - X[c]; u = u / np.linalg.norm(u); p = lambda v: v - np.dot(v, u) * u
        return bool(np.dot(p(X[x1] - X[c]), p(X[s[0]] - X[nb[0]])) < 0)
    return False


def pairs(mol):
    """(centre, member 1, member 2) of every geminal pair: CH2 / =CH2 protons and gem-dimethyl carbons. Members in index order."""
    out = []
    for a in mol.GetAtoms():
        if a.GetAtomicNum() != 6: continue
        h = sorted(n.GetIdx() for n in a.GetNeighbors() if n.GetAtomicNum() == 1)
        me = sorted(n.GetIdx() for n in a.GetNeighbors() if n.GetAtomicNum() == 6 and sum(x.GetAtomicNum() == 1 for x in n.GetNeighbors()) == 3)
        if len(h) == 2 and a.GetDegree() in (3, 4): out.append((a.GetIdx(), *h))
        if len(me) == 2 and a.GetDegree() == 4: out.append((a.GetIdx(), *me))
    return out


def normalise(mol, conf_ids, minus=()):
    """Exchange the coordinates of the two members wherever a conformer has them the other way round. Geometry is unchanged, only names."""
    P = pairs(mol); swapped = 0
    for k in conf_ids:
        cf = mol.GetConformer(k); X = cf.GetPositions()
        for c, a, b in P:
            if flipped(mol, X, c, a, b) != (c in minus):
                ha, hb = ([n.GetIdx() for n in mol.GetAtomWithIdx(q).GetNeighbors() if n.GetAtomicNum() == 1] for q in (a, b))
                for i, j in [(a, b), *(zip(ha, hb) if len(ha) == 3 else ())]:
                    p, q = cf.GetAtomPosition(i), cf.GetAtomPosition(j); cf.SetAtomPosition(i, q); cf.SetAtomPosition(j, p)
                swapped += 1
    return swapped
