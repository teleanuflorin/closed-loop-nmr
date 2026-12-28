"""3D models of the J-053 candidates -> predicted 3J(HH), nJ(CH) and H-H distances.

Written BEFORE the raw spectra were opened. The skeleton configuration (C1, C3, C8, C13) is
that of the paper; the configuration at the new carbinol carbon is unknown a priori, so both
epimers of each constitution are modelled.   Output: geometry.json
"""
import json, sys
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers

REF = "CC1=C2CCC3(C)C(O)CC=C(C)C3C(=O)C(CC1O)C2(C)C"          # 7,13-diol
SIX = "CC1=C2CCC3(C)CC(O)C=C(C)C3C(=O)C(CC1O)C2(C)C"          # 6,13-diol
NAMES7 = "C18 C12 C11 C10 C9 C8 C19 C7 O7 C6 C5 C4 C20 C3 C2 O2 C1 C14 C13 O13 C15 C16 C17".split()
NAMES6 = "C18 C12 C11 C10 C9 C8 C19 C7 C6 O6 C5 C4 C20 C3 C2 O2 C1 C14 C13 O13 C15 C16 C17".split()
CENTRES = {"C8": ("C9", "C3", "C7", "C19"), "C3": ("C2", "C4", "C8"), "C1": ("C2", "C14", "C15"), "C13": ("C12", "C14", "O13")}
RT = 0.593


def vol(X, ix, c):
    n = CENTRES[c]
    a, b, d = (X[ix[k]] - X[ix[c]] for k in n[:3])
    return np.sign(np.dot(a, np.cross(b, d)))


def embed(m, n, seed=7):
    m = Chem.AddHs(m)
    p = AllChem.ETKDGv3(); p.randomSeed = seed; p.useRandomCoords = True
    ids = list(AllChem.EmbedMultipleConfs(m, n, p))
    res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=5000)
    return m, ids, np.array([e for _, e in res])


def karplus_hh(phi, n_oxygen):      # Haasnoot-type generic form; -0.9 Hz per attached O (approximate)
    c = np.cos(phi)
    return max(0.0, 13.0 * c * c - 0.9 * c + 0.3 - (1.2 * c * c + 0.3) * n_oxygen)


def karplus_ch(phi):
    c = np.cos(phi)
    return 5.7 * c * c - 0.6 * c + 0.5


def dih(X, a, b, c, d):
    b0, b1, b2 = X[a] - X[b], X[c] - X[b], X[d] - X[c]
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - b0 @ b1 * b1, b2 - b2 @ b1 * b1
    return np.arctan2(np.cross(b1, v) @ w, v @ w)


def analyse(smiles, names, ref_signs):
    ix = {n: i for i, n in enumerate(names)}
    out = []
    for iso in EnumerateStereoisomers(Chem.MolFromSmiles(smiles)):
        m, ids, E = embed(iso, 4)
        if not ids:
            continue
        X = m.GetConformer(ids[0]).GetPositions()
        s = {c: vol(X, ix, c) for c in CENTRES}
        if ref_signs is None or s == ref_signs:
            out.append((iso, s))
    return ix, out


def hs(m, i):
    return [a.GetIdx() for a in m.GetAtomWithIdx(i).GetNeighbors() if a.GetAtomicNum() == 1]


def predict(iso, ix, carb):
    """carb: carbinol carbon name; the other of C6/C7 is the CH2."""
    m, ids, E = embed(iso, 60)
    E = E - E.min(); keep = E < 5; w = np.exp(-E / RT) * keep; w /= w.sum()
    ch2 = "C7" if carb == "C6" else "C6"
    H = {"H5": hs(m, ix["C5"]), "H3": hs(m, ix["C3"]), "CH": hs(m, ix[carb]), "Me19": hs(m, ix["C19"]),
         "Me20": hs(m, ix["C20"]), "H13": hs(m, ix["C13"]), "H1": hs(m, ix["C1"])}
    a, b = hs(m, ix[ch2]); H["Ha"], H["Hb"] = [a], [b]
    acc = {}
    def add(k, v, wi): acc[k] = acc.get(k, 0) + wi * v
    for c, wi in zip(ids, w):
        if wi < 1e-3: continue
        X = m.GetConformer(c).GetPositions()
        cc, c2, c5 = ix[carb], ix[ch2], ix["C5"]
        for lab in ("Ha", "Hb"):
            add(f"J_CH_{lab}", karplus_hh(dih(X, H["CH"][0], cc, c2, H[lab][0]), 1), wi)
        nb, labs = (c2, ("Ha", "Hb")) if ch2 == "C6" else (cc, ("CH",))
        for lab in labs:           # vinylic-allylic 3J(H5,H6): Garbisch
            f = dih(X, H["H5"][0], c5, nb, H[lab][0])
            add(f"J_H5_{lab}", 6.6 * np.cos(f) ** 2 + 2.6 * np.sin(f) ** 2 if abs(f) < np.pi / 2 else 11.6 * np.cos(f) ** 2 + 2.6 * np.sin(f) ** 2, wi)
        for t in ("CH", "Ha", "Hb"):
            for p in ("H5", "H3", "Me19", "H13"):
                d = np.array([[np.linalg.norm(X[i] - X[j]) for i in H[t]] for j in H[p]])
                add(f"r6_{t}_{p}", (d ** -6).mean(), wi)
        add("r6_H3_H13", np.linalg.norm(X[H["H3"][0]] - X[H["H13"][0]]) ** -6, wi)   # NOESY reference, same skeleton in all
        # free methyl rotation: 3J(Me19 H, C) = rotational mean of the Karplus curve
        add("dummy", 0, wi)
    r = {k: (round(v ** (-1 / 6), 2) if k.startswith("r6") else round(v, 2)) for k, v in acc.items() if k != "dummy"}
    r["n_conformers_5kcal"] = int(keep.sum())
    r["3J_CH_methyl_mean"] = round(float(np.mean([karplus_ch(x) for x in np.linspace(0, 2 * np.pi, 360)])), 2)
    return r


if __name__ == "__main__":
    ref = Chem.MolFromSmiles(REF)
    want = {"C1": "R", "C3": "R", "C7": "S", "C8": "S", "C13": "R"}
    ix7 = {n: i for i, n in enumerate(NAMES7)}
    sel = None
    for iso in EnumerateStereoisomers(ref):
        Chem.AssignStereochemistry(iso, cleanIt=True, force=True)
        from rdkit.Chem import rdCIPLabeler; rdCIPLabeler.AssignCIPLabels(iso)
        if all(iso.GetAtomWithIdx(ix7[c]).GetProp("_CIPCode") == v for c, v in want.items()): sel = iso
    m, ids, _ = embed(sel, 4)
    signs = {c: vol(m.GetConformer(ids[0]).GetPositions(), ix7, c) for c in CENTRES}
    out = {"paper_7beta_smiles": Chem.MolToSmiles(sel)}
    from multiprocessing import Pool
    todo = []
    for key, smi, names, carb in (("7-OH", REF, NAMES7, "C7"), ("6-OH", SIX, NAMES6, "C6")):
        ix, isos = analyse(smi, names, signs)
        for iso, _ in isos:
            todo.append((key, iso, ix, carb))
    with Pool(4) as pool:
        preds = pool.starmap(predict, [t[1:] for t in todo])
    for (key, iso, *_), p in zip(todo, preds):
        s = Chem.MolToSmiles(iso)
        out.setdefault(key, []).append({"smiles": s, "is_paper": s == out["paper_7beta_smiles"], **p})
    json.dump(out, open(sys.argv[1] if len(sys.argv) > 1 else "geometry.json", "w"), indent=1)
    print(json.dumps(out, indent=1))
