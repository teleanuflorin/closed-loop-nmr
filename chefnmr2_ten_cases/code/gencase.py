"""From flat ChefNMR2 candidates and a measured 1H peak list to a case for the TOCSY-then-NOESY protocol, for any molecule.

What had to be done by hand for taxane-004 is automatic here:
  shifts       1H shift of every CH from nmrshiftdb2 look-up by atom environment; all candidates of the case are left out of the table
  assignment   every proton of every candidate is matched to a measured 1H peak (integer programming: shift, number of H, multiplicity)
  couplings    kind of every H-H coupling (geminal, vicinal, allylic, olefinic, aromatic) from the bond graph
  stereo       diastereomers of each constitution, 3D conformers (ETKDG + MMFF94s), J(HH) and distances per conformer
"""
import os, pickle, sys, json
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions
from rdkit.Chem import rdMolTransforms as T
from scipy.optimize import milp, LinearConstraint, Bounds
sys.path[:0] = [os.path.join(os.environ.get("SBD", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")), "loop"), os.path.dirname(os.path.abspath(__file__))]
import structure
from shiftdb import envs
from shiftml import features
RDLogger.DisableLog("rdApp.*")
SP2, SP3 = Chem.HybridizationType.SP2, Chem.HybridizationType.SP3
_tab = _ml = None
FIX_LABELS = os.environ.get("FIX_LABELS", "1") != "0"      # 0 = the names used until 2026-12-29


def table():
    global _tab
    if _tab is None:
        _tab = pickle.load(open(os.environ.get("SHIFTTAB", os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../real_sample/shift_table_1H.pkl")), "rb"))[0]
    return _tab


def key(smi):
    return Chem.MolToInchiKey(Chem.MolFromSmiles(smi))[:14]


def flat(smi):
    return Chem.MolToSmiles(Chem.MolFromSmiles(smi), isomericSmiles=False)


def predict_H(m, leave_out):
    """(ppm, sigma) for the protons of every carbon: the model of shiftml.py, averaged with identical environments (radius 3-4) in nmrshiftdb2."""
    global _ml
    if _ml is None:
        import lightgbm as lgb
        d = os.path.dirname(os.path.abspath(__file__)); _ml = [lgb.Booster(model_file=f"{d}/{f}") for f in ("shift_model.txt", "shift_sigma.txt")]
    F, idx = features(m); mu, sg = _ml[0].predict(F, num_threads=1), np.exp(_ml[1].predict(F, num_threads=1))
    E, t, out = envs(m), table()["H"], {}
    for i, q, s in zip(idx, mu, sg):
        s = float(np.clip(1.4 * s, .1, .8))                          # mean absolute error -> sigma, with some margin
        v = [p for r in (4, 3) for k, p in t[r].get(int(E[i, r]), []) if k not in leave_out]
        if v:
            w = 1 / .2 ** 2; q = (q / s ** 2 + np.median(v) * w) / (1 / s ** 2 + w); s = max(.1, (1 / s ** 2 + w) ** -.5)
        out[i] = (float(q), float(s))
    return out


def units(m):
    """Sets of protons that share one shift: [{atoms (carbon idx), n, half}], diastereotopic pairs split into halves a and b."""
    f = Chem.Mol(m); Chem.RemoveStereochemistry(f)
    rank = list(Chem.CanonicalRankAtoms(f, breakTies=False, includeChirality=False))
    chiral = len(Chem.FindMolChiralCenters(f, includeUnassigned=True, useLegacyImplementation=False)) > 0
    cl = {}
    for a in m.GetAtoms():
        if a.GetAtomicNum() == 6 and a.GetTotalNumHs():
            cl.setdefault(rank[a.GetIdx()], []).append(a.GetIdx())
    U = []
    for at in cl.values():
        nh = m.GetAtomWithIdx(at[0]).GetTotalNumHs(); hyb = m.GetAtomWithIdx(at[0]).GetHybridization()
        parent = lambda c: [x.GetIdx() for x in m.GetAtomWithIdx(c).GetNeighbors()]
        if nh == 2 and (chiral or hyb == SP2 or m.GetAtomWithIdx(at[0]).IsInRing()):
            U += [{"C": at, "n": len(at), "half": h} for h in "ab"]
        elif nh == 3 and len(at) == 2 and set(parent(at[0])) & set(parent(at[1])):     # diastereotopic CMe2 or iPr
            U += [{"C": [c], "n": 3, "half": h, "pair": True} for c, h in zip(at, "ab")]
        else:
            U.append({"C": at, "n": nh * len(at), "half": ""})
    return U


def nvic(m, c):
    """Number of protons on neighbouring carbons."""
    return sum(x.GetTotalNumHs() for x in m.GetAtomWithIdx(c).GetNeighbors() if x.GetAtomicNum() == 6)


def mult_penalty(m, u, mult):
    c = u["C"][0]; v = nvic(m, c); nh = m.GetAtomWithIdx(c).GetTotalNumHs(); mult = (mult or "").strip().lower()
    if nh == 3:
        want = {0: "s", 1: "d", 2: "t"}.get(v)
        return 5.0 if mult in ("s", "d", "t", "q") and want and mult != want else 0.0
    if u["half"] and m.GetAtomWithIdx(c).GetHybridization() == SP3:
        v += 1
    if mult == "s":
        return 4.0 if v and not m.GetAtomWithIdx(c).GetIsAromatic() and m.GetAtomWithIdx(c).GetHybridization() == SP3 else (1.5 if v else 0.0)
    if mult in ("d", "t", "q", "dd", "td", "dt", "ddd") and v == 0 and m.GetAtomWithIdx(c).GetHybridization() == SP3:
        return 4.0
    if mult in ("t", "q", "dd", "ddd", "td", "dt") and v == 1 and m.GetAtomWithIdx(c).GetHybridization() == SP3:
        return 2.0
    return 0.0


def assign(m, U, peaks, pred, rng=None):
    """Cheapest matching of the units (and of OH/NH, optional) to the measured peaks. rng: perturb the predicted shifts by their sigma."""
    P = len(peaks); obs = np.array([p[0] for p in peaks], float); cap = np.array([p[1] for p in peaks], float)
    rows, n, opt = [], [], []
    bump = {}
    for u in U:
        mu, s = pred[u["C"][0]]
        if rng is not None:
            mu = mu + rng.normal(0, s)
        rows.append([((mu - o) / s) ** 2 + mult_penalty(m, u, p[2]) for o, p in zip(obs, peaks)]); n.append(u["n"]); opt.append(0)
    for a in m.GetAtoms():
        if a.GetAtomicNum() in (7, 8, 16) and a.GetTotalNumHs():
            acid = a.GetAtomicNum() == 8 and any(b.GetBeginAtom().GetAtomicNum() == 6 and any(y.GetBondTypeAsDouble() == 2 and y.GetOtherAtom(x).GetAtomicNum() == 8 for y in x.GetBonds()) for b in a.GetBonds() for x in [b.GetOtherAtom(a)])
            mu, s = (11, 1.5) if acid else ((3, 2) if a.GetAtomicNum() == 8 else (6.5, 2))
            for _ in range(a.GetTotalNumHs()):
                rows.append([((mu - o) / s) ** 2 + .5 for o in obs]); n.append(1); opt.append(1)
    G = len(rows); c = np.minimum(np.array(rows), 60.0); n = np.array(n, float)
    nx = G * P                                                        # x[g,p], then over[p], under[p]
    cost = np.concatenate([c.ravel(), np.full(P, 6.0), np.full(P, 3.0)])
    A1 = np.zeros((G, nx + 2 * P)); A2 = np.zeros((P, nx + 2 * P))
    for g in range(G):
        A1[g, g * P:(g + 1) * P] = 1
        A2[np.arange(P), g * P + np.arange(P)] = n[g]
    A2[np.arange(P), nx + np.arange(P)] = -1; A2[np.arange(P), nx + P + np.arange(P)] = 1
    r = milp(cost, constraints=[LinearConstraint(A1, np.where(np.array(opt) == 1, 0, 1), 1), LinearConstraint(A2, cap, cap)],
             integrality=np.concatenate([np.ones(nx), np.zeros(2 * P)]), bounds=Bounds(0, np.concatenate([np.ones(nx), np.full(2 * P, 60)])),
             options={"time_limit": 10, "mip_rel_gap": 1e-3})
    if r.x is None:
        raise RuntimeError("no assignment")
    x = r.x[:nx].reshape(G, P)
    return [int(q) for q in x[:len(U)].argmax(1)], float(r.fun)


def groups_and_couplings(m, U):
    """Spin groups (CH3 = one group of 3, otherwise one proton each unless enantiotopic) and typed couplings, from the bond graph."""
    g = []
    for ui, u in enumerate(U):
        for c in u["C"]:
            nh = m.GetAtomWithIdx(c).GetTotalNumHs()
            g.append({"unit": ui, "C": c, "n": nh if not (u["half"] and nh == 2) else 1, "half": u["half"] if nh == 2 else ""})
    ri = m.GetRingInfo(); D = Chem.GetDistanceMatrix(m); J = []
    for a in range(len(g)):
        for b in range(a + 1, len(g)):
            ca, cb = g[a]["C"], g[b]["C"]; A, B = m.GetAtomWithIdx(ca), m.GetAtomWithIdx(cb); d = D[ca, cb]
            ha, hb = A.GetHybridization() == SP3, B.GetHybridization() == SP3
            if ca == cb:
                J.append((a, b, "gem3" if ha else "gem2"))
            elif d == 1:
                bd = m.GetBondBetweenAtoms(ca, cb)
                if ha and hb: k = "me" if 3 in (g[a]["n"], g[b]["n"]) else "vic"
                elif bd.GetIsAromatic(): k = "ortho"
                elif bd.GetBondTypeAsDouble() == 2: k = "ene"
                elif not ha and not hb: k = "diene"
                else: k = "sp2sp3me" if 3 in (g[a]["n"], g[b]["n"]) else "sp2sp3"
                J.append((a, b, k))
            elif d == 2:
                mid = [x.GetIdx() for x in A.GetNeighbors() if m.GetBondBetweenAtoms(x.GetIdx(), cb) is not None][0]; M = m.GetAtomWithIdx(mid)
                b1, b2 = m.GetBondBetweenAtoms(ca, mid), m.GetBondBetweenAtoms(mid, cb)
                if b1.GetIsAromatic() and b2.GetIsAromatic():
                    J.append((a, b, "meta"))
                elif M.GetAtomicNum() == 6 and not (b1.GetIsAromatic() or b2.GetIsAromatic()) and {b1.GetBondTypeAsDouble(), b2.GetBondTypeAsDouble()} == {1.0, 2.0} and ha != hb:
                    J.append((a, b, "allyl"))
    return g, J


# value when the sample is simulated (None = from the conformer), its sigma, and the range used when J is treated as unknown (TOCSY stage)
KIND = {"gem3": (-13.5, 1.0, (-16, -11)), "gem2": (1.5, .5, (0, 3)), "vic": (None, 1.0, (.5, 13)), "me": (6.9, .4, (5.5, 8)), "ortho": (7.8, .7, (4.5, 9)),
        "meta": (1.6, .5, (.3, 3)), "diene": (9.0, 2.0, (3, 13)), "sp2sp3": (None, 1.5, (.5, 11)), "sp2sp3me": (6.6, .5, (5, 8)), "allyl": (-1.3, .5, (-3, 0)), "ene": (None, 1.0, None)}


def ene_J(conf, ca, cb, ha, hb, m):
    if abs(T.GetDihedralDeg(conf, ha, ca, cb, hb)) > 90:
        return 16.0
    s = [len(r) for r in m.GetRingInfo().AtomRings() if ca in r and cb in r]
    return {3: 1.5, 4: 2.8, 5: 5.6, 6: 9.9}.get(min(s), 11.0) if s else 10.5


def isomers(mf):
    """Diastereomers of a flat molecule, atom order kept; one of each mirror pair."""
    o = StereoEnumerationOptions(tryEmbedding=False, unique=True, onlyUnassigned=False, maxIsomers=128)
    out, seen = [], set()
    for i in EnumerateStereoisomers(Chem.Mol(mf), options=o):
        s = Chem.MolToSmiles(i); q = Chem.Mol(i)
        for a in q.GetAtoms(): a.InvertChirality()
        if Chem.MolToSmiles(q) in seen or s in seen: continue
        seen.add(s); out.append(i)
    return out


def mirror_set(smi):
    a = Chem.MolFromSmiles(smi); q = Chem.Mol(a)
    for x in q.GetAtoms(): x.InvertChirality()
    return {Chem.MolToSmiles(a), Chem.MolToSmiles(Chem.MolFromSmiles(Chem.MolToSmiles(q)))}


def _volume(X, c, h, n1, n2): return float(np.dot(X[h] - X[c], np.cross(X[n1] - X[c], X[n2] - X[c])))


def same_names(mh, ids, g, nheavy):
    """Label fix, 2026-12-29. RDKit's atom index does not say which H of a CH2 (or methyl of a CMe2) is which: embedding places them either way
    round, so picking them by index and averaging over conformers mixed the two. Here the two are exchanged, conformer by conformer, until the
    same index is the same prochiral position everywhere. Shapes and energies do not change, only names. Returns the number of exchanges."""
    H = {a.GetIdx(): sorted(n.GetIdx() for n in a.GetNeighbors() if n.GetAtomicNum() == 1) for a in mh.GetAtoms() if a.GetAtomicNum() == 6}
    P = []                                                          # [centre, member 1, member 2, neighbour 1, neighbour 2, wanted sign]
    for a in mh.GetAtoms():
        c = a.GetIdx()
        if a.GetAtomicNum() != 6: continue
        for two in (H[c], sorted(n.GetIdx() for n in a.GetNeighbors() if n.GetAtomicNum() == 6 and len(H[n.GetIdx()]) == 3)):
            if len(two) != 2: continue
            nb = sorted(n.GetIdx() for n in a.GetNeighbors() if n.GetIdx() not in two)
            if len(nb) == 2: P.append([c, *two, *nb, 1])
            elif len(nb) == 1:                                      # =CH2: cis or trans to the first substituent of the other carbon
                q = sorted(n.GetIdx() for n in mh.GetAtomWithIdx(nb[0]).GetNeighbors() if n.GetIdx() != c)
                if q: P.append([c, *two, nb[0], q[0], 0])
    by = {p[0]: p for p in P if p[1] in H.get(p[0], ())}; X0 = mh.GetConformer(ids[0]).GetPositions(); ri = mh.GetRingInfo().AtomRings()

    def labelled(c, k):                                             # the molecule with a deuterium at member k of centre c, and its mirror image
        out = []
        for f in (1, -1):
            m = Chem.Mol(mh, True); Chem.RemoveStereochemistry(m); cf = Chem.Conformer(m.GetNumAtoms())
            for i, x in enumerate(X0): cf.SetAtomPosition(i, (f * float(x[0]), float(x[1]), float(x[2])))
            m.AddConformer(cf); m.GetAtomWithIdx(by[c][k]).SetIsotope(2); Chem.AssignStereochemistryFrom3D(m); out.append(Chem.MolToSmiles(Chem.RemoveHs(m)))
        return set(out)
    units = {}
    for q in g:
        if q["half"] == "a" and q["C"] in by and by[q["C"]][5]: units.setdefault(q["unit"], []).append(q["C"])
    for cs in units.values():                                       # equivalent carbons that share a peak: their "a" protons must be the equivalent ones
        c1 = cs[0]; v1 = _volume(X0, c1, by[c1][1], *by[c1][3:5]) > 0
        for c2 in cs[1:]:
            v2 = _volume(X0, c2, by[c2][1], *by[c2][3:5]) > 0; ref = labelled(c1, 1); e1, e2 = bool(ref & labelled(c2, 1)), bool(ref & labelled(c2, 2))
            if e1 != e2: by[c2][5] = 1 if (v1 == v2) == e1 else -1
            else:                                                   # all four equivalent: take the pair on the same face of the ring
                r = next((r for r in ri if c1 in r and c2 in r), None)
                if r:
                    d = lambda c: 1 if (r[(r.index(c) - 1) % len(r)], r[(r.index(c) + 1) % len(r)]) == tuple(by[c][3:5]) else -1
                    by[c2][5] = d(c1) * d(c2)
    n = 0
    for k in ids:
        cf = mh.GetConformer(k); X = cf.GetPositions()
        for c, a, b, n1, n2, want in P:
            if want: bad = _volume(X, c, a, n1, n2) * want < 0
            else:
                u = X[n1] - X[c]; u = u / np.linalg.norm(u); w = lambda v: v - np.dot(v, u) * u; bad = np.dot(w(X[a] - X[c]), w(X[n2] - X[n1])) < 0
            if bad:
                n += 1
                for i, j in [(a, b)] + (list(zip(H[a], H[b])) if len(H.get(a, ())) == 3 else []):
                    p, q = cf.GetAtomPosition(i), cf.GetAtomPosition(j); cf.SetAtomPosition(i, q); cf.SetAtomPosition(j, p)
    return n


def conformers(iso, g, J, n_embed=40, window=12.0, max_conf=8, seed=7):
    """(low-energy conformers, other shapes up to 60 kJ/mol) with J(HH) per coupling and group distances."""
    mh = Chem.AddHs(iso); ps = AllChem.ETKDGv3(); ps.randomSeed = seed; ps.numThreads = 1; ps.maxIterations = 30
    ids = list(AllChem.EmbedMultipleConfs(mh, n_embed, ps))
    if len(ids) < 3:
        return None
    res = AllChem.MMFFOptimizeMoleculeConfs(mh, maxIters=1000, mmffVariant="MMFF94s", numThreads=1) if AllChem.MMFFHasAllMoleculeParams(mh) else AllChem.UFFOptimizeMoleculeConfs(mh, maxIters=1000, numThreads=1)
    E = np.array([e for _, e in res]) * 4.184; emin = E.min(); od = np.argsort(E); hs = {}
    for a in iso.GetAtoms():
        hs[a.GetIdx()] = [x.GetIdx() for x in mh.GetAtomWithIdx(a.GetIdx()).GetNeighbors() if x.GetAtomicNum() == 1]
    at = [hs[q["C"]] if not q["half"] else [hs[q["C"]]["ab".index(q["half"])]] for q in g]
    if FIX_LABELS: same_names(mh, ids, g, iso.GetNumAtoms())
    out, kept = [], []
    for i in od:
        cf = mh.GetConformer(ids[i]); X = cf.GetPositions(); e = float(E[i] - emin)
        if e > 60: break
        heavy = X[:iso.GetNumAtoms()]; dm = np.linalg.norm(heavy[:, None] - heavy[None], axis=-1)
        if any(np.abs(dm - q).max() < .4 for q in kept): continue
        kept.append(dm); jv = []
        for a, b, k in J:
            v = KIND[k][0]
            if v is None:
                ca, cb = g[a]["C"], g[b]["C"]
                if k == "ene": v = float(np.mean([ene_J(cf, ca, cb, x, y, mh) for x in at[a] for y in at[b]]))
                elif k == "vic": v = float(np.mean([structure._hla(cf, x, ca, cb, y, mh) for x in at[a] for y in at[b]]))
                else: v = float(np.mean([6.6 * np.cos(f) ** 2 + 2.6 * np.sin(f) ** 2 + (5.0 * np.cos(f) ** 2 if abs(np.degrees(f)) > 90 else 0) for x in at[a] for y in at[b] for f in [np.radians(T.GetDihedralDeg(cf, x, ca, cb, y))]]))
            jv.append(round(v, 2))
        G = len(g); r = np.zeros((G, G))
        for a in range(G):
            for b in range(a, G):
                d = np.array([np.linalg.norm(X[i1] - X[j1]) for i1 in at[a] for j1 in at[b] if i1 != j1])
                r[a, b] = r[b, a] = np.mean(d ** -6.0) ** (-1 / 6) if len(d) else 0.0
        out.append({"E_kJ": round(e, 2), "JHH": jv, "r_eff": np.round(r, 2).tolist()})
        if len(out) >= 40: break
    low = [c for c in out if c["E_kJ"] <= window][:max_conf]
    return low, out, emin


def constitution(smi, peaks, leave_out, n_alt=40, seed=3):
    """Everything about one flat candidate that does not depend on stereochemistry."""
    m = Chem.MolFromSmiles(flat(smi)); U = units(m); pred = predict_H(m, leave_out)
    best, cost = assign(m, U, peaks, pred); rng = np.random.default_rng(seed)
    alt = [assign(m, U, peaks, pred, rng)[0] for _ in range(n_alt)]
    g, J = groups_and_couplings(m, U)
    comp = list(range(len(g)))
    for a, b, _ in J:
        x, y = comp[a], comp[b]; comp = [x if q == y else q for q in comp]
    od = sorted(range(len(g)), key=lambda i: (comp.index(comp[i]), i)); new = {o: i for i, o in enumerate(od)}
    g = [g[i] for i in od]; J = sorted((min(new[a], new[b]), max(new[a], new[b]), k) for a, b, k in J); comp = [comp[i] for i in od]
    J.sort(key=lambda t: (comp.index(comp[t[0]]), t[0], t[1]))
    return {"mol": m, "smiles": Chem.MolToSmiles(m), "units": U, "pred": pred, "assign": best, "cost": cost, "alt": alt, "groups": g, "J": J, "comp": comp}


def candidate(con, name, smiles, prior, low, assignment=None):
    """Candidate entry in the format of selexp.sample."""
    p = assignment or con["assign"]; g, J, comp = con["groups"], con["J"], con["comp"]; fr, base = [], 0
    for r in dict.fromkeys(comp):
        ix = [i for i, c in enumerate(comp) if c == r]
        fr.append({"groups": [{"label": f"C{g[i]['C']}{g[i]['half']}", "n": g[i]["n"], "peak": p[g[i]["unit"]]} for i in ix],
                   "J": [[a - base, b - base, KIND[k][0] or 7.0, KIND[k][1], k] for a, b, k in J if comp[a] == r]})
        base += len(ix)
    sw = []
    for i, q in enumerate(g):                                       # which proton of a CH2, which methyl of a CMe2: not known
        for j in range(i + 1, len(g)):
            if q["half"] and g[j]["C"] == q["C"] and p[q["unit"]] != p[g[j]["unit"]]: sw.append([i, j, .5])
    ui = {u: [i for i, q in enumerate(g) if q["unit"] == u] for u in range(len(con["units"]))}
    U = con["units"]
    for a in range(len(U) - 1):
        if U[a].get("pair") and U[a]["half"] == "a" and p[a] != p[a + 1]: sw.append([ui[a][0], ui[a + 1][0], .5])
    return {"name": name, "smiles": smiles, "prior": prior, "fragments": fr, "conformers": low, "swaps": sw, "swaps_C": [], "carbons": [], "JCH": []}


def menu_targets(peaks, cons, gap=.05):
    """Isolated 1H multiplets (no neighbour within gap ppm) that carry C-H protons; for TOCSY also coupled in at least one candidate."""
    P = np.array([p[0] for p in peaks]); ok = [i for i in range(len(P)) if np.delete(np.abs(P - P[i]), i).min() >= gap]
    used = {i: 0 for i in range(len(P))}; coupled = set()
    for c in cons:
        cu = {q for a, b, k in c["J"] if k != "meta" for q in (a, b)}
        for i, q in enumerate(c["groups"]):
            pk = c["assign"][q["unit"]]; used[pk] += 1
            if i in cu: coupled.add(pk)
    noe = [i for i in ok if used[i]]
    return [i for i in noe if i in coupled], noe


def build(cid, rec, cands, truth_smiles, max_iso=4, log=print):
    """cands: [(flat smiles, votes)]. Returns the case dict (with conformers) ready for run_case.py."""
    peaks = [(float(a), int(round(b)), c) for a, b, c in rec["h"]]
    leave = {key(s) for s, _ in cands} | {key(truth_smiles)}
    cons = [constitution(s, peaks, leave) for s, _ in cands]; tk = key(truth_smiles); tset = mirror_set(truth_smiles)
    vt = sum(v for _, v in cands); hyps, alts = [], []; truth = None
    for ci, ((s, v), con) in enumerate(zip(cands, cons)):
        L = []; full = isomers(con["mol"])
        is_true = key(s) == tk
        specified = is_true and ("@" in truth_smiles or "/" in truth_smiles)
        rank = []
        for i in full:                                              # quick look at every diastereomer: can it exist, and at what energy
            r = conformers(i, con["groups"], con["J"], n_embed=6 if len(full) > max_iso else 40)
            if r: rank.append((r[2], i, r))
        rank.sort(key=lambda t: t[0]); pick = rank[:max_iso]
        if specified:
            q = Chem.MolFromSmiles(truth_smiles)
            match = [t for t in rank if t[1].HasSubstructMatch(q, useChirality=True) or any(Chem.MolFromSmiles(Chem.MolToSmiles(t[1])).HasSubstructMatch(Chem.MolFromSmiles(x), useChirality=True) for x in tset)]
            log("  reported stereo matches", len(match), "of", len(rank))
            if match and not any(t is match[0] for t in pick): pick = [match[0]] + pick[:max_iso - 1]
            t0 = match[0] if match else pick[0]
        else:
            t0 = pick[0] if is_true else None
        for t in pick:
            r = conformers(t[1], con["groups"], con["J"], n_embed=40) or t[2]
            smi = Chem.MolToSmiles(t[1]); L.append((smi, r))
            if t is t0: truth = len(hyps) + len(L) - 1
        for k, (smi, r) in enumerate(L):
            hyps.append({**candidate(con, f"{chr(65 + ci)}{k + 1}" if len(L) > 1 else chr(65 + ci), smi, v / vt / len(L), r[0]), "constitution": ci, "E_rel": round(r[2] - rank[0][0], 1)})
            alts.append(r[1])
        log(f"  {chr(65 + ci)} {con['smiles']} votes {v}, {len(full)} stereo, {len(rank)} possible, kept {len(L)}, assignment cost {con['cost']:.1f}, distinct alternatives {len({tuple(a) for a in con['alt']})}")
    tt, tn = menu_targets(peaks, cons); from rdkit.Chem.Descriptors import MolWt
    lo, hi = min(p[0] for p in peaks), max(p[0] for p in peaks); span = max(hi - lo + 1.0, 8.0)
    case = {"id": cid, "field_T": 14.1, "acquisition": {"offset_ppm": round((lo + hi) / 2, 2), "sweep_Hz": round(600 * span), "npoints": 8192, "linewidth_Hz": 1.5, "bin_ppm": [0, 12, .01]},
            "measured_peaks": [{"ppm": p, "nH": n, "mult": q} for p, n, q in peaks], "measured_peaks_13C": [{"ppm": c} for c in rec["c"]],
            "uncertainty": {"shift_ppm": .004, "J_Hz": .5, "conformer_kJ": 4.0, "r6_lognormal": .2, "tau_c_ns": round(.13 * MolWt(cons[0]["mol"]) / 520, 3), "tau_c_lognormal": .7, "leak_per_s": .15},
            "candidates": hyps, "truth": {"candidate": truth, "seed": 2024}, "readout": {"type": "region integrals", "region_half_width_ppm": .035},
            "experiment_menu": {"tocsy": {"targets": tt, "delays_ms": [20, 40, 80, 160], "selective_bw_Hz": 30.0, "selective_pulse_ms": 60.0, "d1_s": 1.5, "dummy_scans": 2, "model_abs": .01, "model_rel": .15},
                                "noesy": {"targets": tn, "delays_ms": [200, 400, 800], "selective_bw_Hz": 30.0, "selective_pulse_ms": 60.0, "d1_s": 2.0, "dummy_scans": 4, "model_abs": .002, "model_rel": .2}},
            "ns": [2, 8, 32, 128, 512, 2048], "noise": {"snr_1H_singlet_per_scan": 1000.0},
            "design": {"particles_per_candidate": 300, "test_draws_per_candidate": 50, "eig_outer_samples": 150, "stop_posterior": .99, "time_budget_s": 3600}}
    con_out = [{"smiles": c["smiles"], "votes": v, "units": c["units"], "assign": c["assign"], "alt": c["alt"], "cost": c["cost"], "groups": c["groups"], "J": c["J"], "comp": c["comp"],
                "pred": {str(k): v2 for k, v2 in c["pred"].items()}} for c, (_, v) in zip(cons, cands)]
    return case, con_out, alts
