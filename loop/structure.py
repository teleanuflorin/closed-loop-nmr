"""From a stereo-SMILES to everything the selective 1D experiments need (RDKit only, no spin dynamics).

build_candidate(...) returns one entry of case["candidates"], in the existing format
(name, smiles, prior, fragments with proton groups and J's), plus the new keys

    group_ids    label of every proton group, numbered through all fragments ("global groups")
    carbons      [{label, peak, n}]             one entry per carbon with an assigned 13C peak
    JCH          [[carbon, group, nbonds, sigma_Hz]]   coupling values are in the conformers
    conformers   [{E_kJ, JHH, JCH, r_eff}]      per conformer: relative MMFF94 energy, the values of
                 all fragment couplings (concatenated) and JCH, and the group-to-group distance
                 r_eff = <r^-6>^(-1/6) in Angstrom (diagonal: within the group)
    swaps        [[group, group, probability]]  pairs whose 1H assignment may be exchanged
    swaps_C      [[carbon, carbon, probability]]  the same for 13C

Rules used (typical errors are carried as sigmas, so they enter the Bayesian update):
    2J(HH) sp3 -13.5 Hz, =CH2 1.5 Hz; 3J(HH) sp3-sp3 Haasnoot-de Leeuw-Altona; allylic 4J to =CH2 -1.2 Hz
    1J(CH) 125 Hz + 20 Hz per O (sp3), 157 Hz (sp2)
    2J(CH) sp3 -3 Hz; to sp2 carbon -5.5 Hz   (weakly predictable: sigma 2 Hz)
    3J(CH) 4.26 - cos(phi) + 3.56 cos(2 phi) (Wasylishen-Schaefer form)
"""
from __future__ import annotations

import numpy as np

import labels as _labels
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions
from rdkit.Chem import rdMolTransforms as T

ELNEG = {1: 2.20, 6: 2.60, 7: 3.05, 8: 3.50, 9: 3.90, 16: 2.60, 17: 3.15}


def stereoisomers(smiles, max_isomers=64):
    """All stereoisomers consistent with a (partly) flat SMILES, e.g. a ChefNMR2 candidate.
    Only one of each enantiomeric pair is kept: NMR in an achiral solvent cannot separate them."""
    opts = StereoEnumerationOptions(tryEmbedding=True, unique=True, onlyUnassigned=True, maxIsomers=max_isomers)
    out, seen = [], set()
    for iso in EnumerateStereoisomers(Chem.MolFromSmiles(smiles), options=opts):
        smi = Chem.MolToSmiles(iso)
        mirror = Chem.Mol(iso)
        for a in mirror.GetAtoms():
            a.InvertChirality()
        if Chem.MolToSmiles(mirror) not in seen:
            seen.add(smi)
            out.append(smi)
    return out


def _hla(conf, ha, ca, cb, hb, mol):
    """3J(HH) of H-C-C-H, Haasnoot, de Leeuw and Altona, Tetrahedron 36, 2783 (1980), general parameter set."""
    P1, P2, P3, P4, P5, P6, P7 = 13.70, -0.73, 0.0, 0.56, -2.47, 16.9, 0.14
    phi = np.radians(T.GetDihedralDeg(conf, ha, ca, cb, hb))
    J = P1 * np.cos(phi) ** 2 + P2 * np.cos(phi) + P3
    for c, h, c2, h2 in ((ca, ha, cb, hb), (cb, hb, ca, ha)):
        for s in mol.GetAtomWithIdx(c).GetNeighbors():
            if s.GetIdx() in (c2, h):
                continue
            beta = sum(ELNEG.get(b.GetAtomicNum(), 2.6) - ELNEG[1] for b in s.GetNeighbors() if b.GetIdx() != c)
            dx = ELNEG.get(s.GetAtomicNum(), 2.6) - ELNEG[1] - P7 * beta
            # orientation: +1 if the substituent is clockwise from the geminal H seen along C->C'
            d = np.radians(T.GetDihedralDeg(conf, s.GetIdx(), c, c2, h2) - T.GetDihedralDeg(conf, h, c, c2, h2))
            xi = 1.0 if np.sin(d) > 0 else -1.0
            xi = -xi
            J += dx * (P4 + P5 * np.cos(xi * phi + np.radians(P6) * abs(dx)) ** 2)
    return float(J)


def _conformers(mol, n_embed, window_kJ, max_conf, seed, minus=()):
    ps = AllChem.ETKDGv3()
    ps.randomSeed, ps.numThreads = seed, 0
    ids = list(AllChem.EmbedMultipleConfs(mol, n_embed, ps))
    if not ids:
        raise RuntimeError("no 3D structure for this stereoisomer (impossible ring fusion?)")
    res = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=2000, mmffVariant="MMFF94s", numThreads=0)
    E = np.array([e for _, e in res]) * 4.184
    order = np.argsort(E)
    E = E - E.min()
    keep, heavy = [], Chem.RemoveHs(mol)
    for i in order:
        if E[i] > window_kJ or len(keep) >= max_conf:
            break
        if all(abs(E[i] - E[j]) > 0.5 or AllChem.AlignMol(heavy, heavy, int(ids[i]), int(ids[j])) > 0.3 for j in keep):
            keep.append(int(i))
    # Label fix, 2026-12-29: the same atom index must mean the same prochiral position in every conformer.
    _labels.normalise(mol, [int(ids[i]) for i in keep], minus)
    return [(ids[i], float(E[i])) for i in keep]


def build_candidate(name, smiles, prior, labels, h_peaks, c_peaks, swaps=(), n_embed=60, window_kJ=15.0,
                    max_conf=12, seed=7, sigma_JHH=1.0, swaps_C=None, minus=(), order=None, made_order=None):
    """minus: centres whose pair is named the other way round (labels.py). order / made_order: use / return which proton of each CH2 is "a",
    so that a second conformer list (other ring shapes) gets the same names as the first.
    labels: one label per heavy atom in SMILES order.
    h_peaks: {carbon label: 1H peak index | [peak, peak] | [[peak, dppm], ...]}. For a CH2 the first entry is
             the proton with the smaller sum of vicinal couplings ("a", usually equatorial), the second "b".
    c_peaks: {carbon label: 13C peak index}.
    swaps:   {CH2 carbon label or (label, label): probability} that the two 1H assignments are exchanged."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    heavy = [a for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    assert len(labels) == len(heavy) and len(set(labels)) == len(labels), "need one unique label per heavy atom"
    idx = {l: i for i, l in enumerate(labels)}
    confs = _conformers(mol, n_embed, window_kJ, max_conf, seed, [idx[l] for l in minus])
    w = np.exp(-np.array([e for _, e in confs]) / 2.479)
    w /= w.sum()

    def vicinal(h):
        c = mol.GetAtomWithIdx(h).GetNeighbors()[0].GetIdx()
        out = 0.0
        for c2 in mol.GetAtomWithIdx(c).GetNeighbors():
            if c2.GetAtomicNum() != 6 or c2.GetHybridization() != Chem.HybridizationType.SP3:
                continue
            for h2 in c2.GetNeighbors():
                if h2.GetAtomicNum() == 1:
                    out += sum(wi * _hla(mol.GetConformer(k), h, c, c2.GetIdx(), h2.GetIdx(), mol) for wi, (k, _) in zip(w, confs))
        return out

    # proton groups
    groups = []        # label, carbon, atoms, peak, dppm
    for lab, pk in h_peaks.items():
        c = idx[lab]
        hs = [a.GetIdx() for a in mol.GetAtomWithIdx(c).GetNeighbors() if a.GetAtomicNum() == 1]
        pk = pk if isinstance(pk, (list, tuple)) else [pk]
        pk = [p if isinstance(p, (list, tuple)) else (p, 0.0) for p in pk]
        num = lab[1:] if lab[0] == "C" else lab
        if len(pk) == 1:
            groups.append((("H" if len(hs) < 3 else "Me") + num, c, hs, *pk[0]))
        else:
            assert len(hs) == 2, lab
            hs = sorted(hs, key=vicinal) if order is None or lab not in order else [hs[i] for i in order[lab]]
            if made_order is not None: made_order[lab] = [sorted(hs).index(h) for h in hs]
            groups += [("H" + num + s, c, [h], *p) for s, h, p in zip("ab", hs, pk)]
    owner = {h: gi for gi, g in enumerate(groups) for h in g[2]}
    sp2 = Chem.HybridizationType.SP2

    # H-H couplings between groups
    pairs, kind = [], []
    for a in range(len(groups)):
        for b in range(a + 1, len(groups)):
            ca, cb = groups[a][1], groups[b][1]
            A, B = mol.GetAtomWithIdx(ca), mol.GetAtomWithIdx(cb)
            path = Chem.GetShortestPath(mol, ca, cb) if ca != cb else (ca,)
            if ca == cb:
                pairs.append((a, b)); kind.append(("gem2" if A.GetHybridization() == sp2 else "gem3", 0.5))
            elif len(path) == 2 and A.GetHybridization() != sp2 and B.GetHybridization() != sp2:
                pairs.append((a, b)); kind.append(("vic", sigma_JHH))
            elif len(path) == 3 and mol.GetAtomWithIdx(path[1]).GetHybridization() == sp2:
                ends = sorted([ca, cb], key=lambda c: mol.GetAtomWithIdx(c).GetHybridization() == sp2)
                e = mol.GetAtomWithIdx(ends[1])
                if e.GetHybridization() == sp2 and e.GetTotalNumHs(includeNeighbors=True) == 2 \
                        and mol.GetAtomWithIdx(ends[0]).GetHybridization() != sp2:
                    pairs.append((a, b)); kind.append(("allyl", 0.6))

    # C-H couplings over 1-3 bonds
    carbons = [{"label": l, "peak": p, "n": 1} for l, p in c_peaks.items()]
    jch = []
    for ci, l in enumerate(c_peaks):
        for gi, g in enumerate(groups):
            nb = len(Chem.GetShortestPath(mol, idx[l], g[2][0])) - 1
            if nb <= 3:
                jch.append([ci, gi, nb, {1: 5.0, 2: 2.0, 3: 1.0}[nb]])

    def jhh_value(conf, p, k):
        if k == "gem2":
            return 1.5
        if k == "gem3":
            return -13.5
        if k == "allyl":
            return -1.2
        ga, gb = groups[p[0]], groups[p[1]]
        return float(np.mean([_hla(conf, x, ga[1], gb[1], y, mol) for x in ga[2] for y in gb[2]]))

    def jch_value(conf, ci, gi, nb):
        c, g = idx[labels_c[ci]], groups[gi]
        A = mol.GetAtomWithIdx(g[1])
        if nb == 1:
            nO = sum(x.GetAtomicNum() == 8 for x in A.GetNeighbors())
            return 157.0 if A.GetHybridization() == sp2 else 125.0 + 20.0 * nO
        if nb == 2:
            return -5.5 if mol.GetAtomWithIdx(c).GetHybridization() == sp2 else -3.0
        v = []
        for h in g[2]:
            pth = Chem.GetShortestPath(mol, c, h)
            f = np.radians(T.GetDihedralDeg(conf, *pth))
            v.append(4.26 - np.cos(f) + 3.56 * np.cos(2 * f))
        return float(np.mean(v))

    labels_c = list(c_peaks)
    # fragments = connected components of the H-H coupling graph
    comp = list(range(len(groups)))
    for a, b in pairs:
        ra, rb = comp[a], comp[b]
        comp = [ra if x == rb else x for x in comp]
    frag_ids, fragments, order_g, order_p = [], [], [], []
    for r in comp:
        if r not in frag_ids:
            frag_ids.append(r)
    for r in frag_ids:
        mem = [i for i in range(len(groups)) if comp[i] == r]
        pr = [i for i, p in enumerate(pairs) if comp[p[0]] == r]
        order_g += mem
        order_p += pr
        fragments.append((mem, pr))
    new = {g: i for i, g in enumerate(order_g)}

    conformers = []
    for k, e in confs:
        conf = mol.GetConformer(k)
        X = conf.GetPositions()
        G = len(groups)
        r = np.zeros((G, G))
        for a in range(G):
            for b in range(G):
                d = np.array([np.linalg.norm(X[i] - X[j]) for i in groups[order_g[a]][2] for j in groups[order_g[b]][2] if i != j])
                r[a, b] = np.mean(d ** -6.0) ** (-1 / 6) if len(d) else 0.0
        conformers.append({"E_kJ": round(e, 2),
                           "JHH": [round(jhh_value(conf, pairs[i], kind[i][0]), 2) for i in order_p],
                           "JCH": [round(jch_value(conf, c, g, nb), 2) for c, g, nb, _ in jch],
                           "r_eff": np.round(r, 2).tolist()})
    Jmean = w @ np.array([c["JHH"] for c in conformers]) if order_p else []
    out_frags, pos = [], 0
    for mem, pr in fragments:
        gs = []
        for g in mem:
            lab, _, hs, pk, dppm = groups[g]
            gs.append({"label": lab, "n": len(hs), "peak": pk, **({"dppm": dppm} if dppm else {})})
        js = []
        for i in pr:
            a, b = pairs[i]
            js.append([mem.index(a), mem.index(b), round(float(Jmean[pos]), 2), kind[i][1]])
            pos += 1
        out_frags.append({"groups": gs, "J": js})
    lab_new = [groups[g][0] for g in order_g]
    sw = []
    for key, prob in (swaps.items() if isinstance(swaps, dict) else swaps):
        a, b = (key if isinstance(key, tuple) else (key[1:] + "a", key[1:] + "b"))
        find = lambda s: next(i for i, l in enumerate(lab_new) if l in ("H" + s, "Me" + s, s))
        sw.append([find(a), find(b), prob])
    return {"name": name, "smiles": smiles, "prior": prior, "fragments": out_frags, "group_ids": lab_new,
            "carbons": carbons, "JCH": [[c, new[g], nb, s] for c, g, nb, s in jch], "conformers": conformers, "swaps": sw,
            "swaps_C": [[labels_c.index(a), labels_c.index(b), p] for (a, b), p in (swaps_C or {}).items()]}
