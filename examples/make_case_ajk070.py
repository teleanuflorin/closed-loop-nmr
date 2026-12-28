"""Write case_ajk070.json for design_multi.py: the AJK-070 regioisomers with the selective 1D library.

Shifts, J(HH) and assignments: measured in published_spectra/ajk070 (assignments taken as correct). J(CH): class values below, checked
against DFT (published_spectra/ajk070/dft). Distances: RDKit/MMFF94 conformers. structure.build_candidate only knows sp3 couplings, so the
entries are written directly here, in the same format.
python make_case_ajk070.py [output.json]
"""
import json, os, sys
import numpy as np
from rdkit import Chem
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "published_spectra", "ajk070"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "loop"))
import structure
import bayes_update as B                       # isomers(), coupling(): the same bookkeeping as for the measured data

FRAG = {"H": "[H]", "Cl": "Cl", "V": "C=C", "Ac": "C(=O)C=C"}
PEAKS_H = [8.6754, 6.9688, 6.8445, 6.7761, 6.2394, 6.1840, 5.8475]
GROUPS = [("ringH", 0), ("vCH", 1), ("vCH2t", 2), ("vCH2c", 6), ("aCH", 3), ("aCH2t", 4), ("aCH2c", 5)]
C13 = {"CO": 191.74, "V": 163.43, "Cl": 162.51, "Ac": 127.85, "H": 159.91, "aCH": 135.76, "aCH2": 133.88, "vCH": 130.72, "vCH2": 128.39}
VAL = {"2J": (3.5, 2.5), "3J": (4.0, 1.5), "3Jcis/trans": (10.0, 3.0), "4J": (0.7, 0.5), "5J": (0.3, 0.3)}      # Hz, sigma
OWN = {("vCH", "vCH"): 1, ("vCH2t", "vCH2"): 1, ("vCH2c", "vCH2"): 1, ("aCH", "aCH"): 1, ("aCH2t", "aCH2"): 1, ("aCH2c", "aCH2"): 1,
       ("vCH", "vCH2"): 2, ("vCH2t", "vCH"): 2, ("vCH2c", "vCH"): 2, ("aCH", "aCH2"): 2, ("aCH2t", "aCH"): 2, ("aCH2c", "aCH"): 2}


def ring_J(iso, x):
    """Ring H to the ring carbon that carries x: value and sigma (B.RING, from DFT and AJK-071)."""
    return B.ring_value(iso, x)


def smiles(iso):
    at = {v: k for k, v in iso.items()}
    sub = lambda p: "" if at[p] == "H" else "(%s)" % FRAG[at[p]]
    return "n1c%snc%sc%sc1%s" % (sub(2), sub(4), sub(5), "" if at[6] == "H" else FRAG[at[6]])


def entry(name, iso, prior):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles(iso)))
    find = lambda s, k=0: m.GetSubstructMatch(Chem.MolFromSmarts(s))[k]
    h = lambda i: [a.GetIdx() for a in m.GetAtomWithIdx(i).GetNeighbors() if a.GetAtomicNum() == 1]
    vC, vC2 = find("[CH1;!$(C-C=O)]=[CH2]"), find("[CH1;!$(C-C=O)]=[CH2]", 1)
    aC, aC2 = find("[CH1;$(C-C=O)]=[CH2]"), find("[CH1;$(C-C=O)]=[CH2]", 1)
    confs = structure._conformers(m, 60, 25.0, 12, 7)
    X0 = m.GetConformer(confs[0][0])
    from rdkit.Chem import rdMolTransforms as T

    def split(c, c2):                         # trans / cis hydrogen of =CH2 with respect to the =CH hydrogen
        hh = h(c)[0]
        return sorted(h(c2), key=lambda k: abs(np.cos(T.GetDihedralRad(X0, hh, c, c2, k)) + 1))
    vt, vc = split(vC, vC2); at_, ac_ = split(aC, aC2)
    atoms = [h(find("[cH1]"))[0], h(vC)[0], vt, vc, h(aC)[0], at_, ac_]
    labels = [g[0] for g in GROUPS]
    carb = list(C13)
    jch = []
    for ci, c in enumerate(carb):
        for gi, g in enumerate(labels):
            if (g, c) in OWN:
                n = OWN[g, c]; jch.append([ci, gi, n, 5.0 if n == 1 else 1.5, 160.0 if n == 1 else 3.0])
            elif c in ("CO", "V", "Cl", "Ac"):
                cls = B.coupling(iso, g, "CO" if c == "CO" else iso[c])
                if g == "ringH" and c != "CO":
                    v, s = ring_J(iso, c)
                else:
                    v, s = VAL[cls]
                n = {"2Jring": 2, "3J2": 3, "3J46": 3, "3Jcis/trans": 3}.get(cls) or int(cls[0])
                jch.append([ci, gi, n, s, v])
            elif (g, c) == ("ringH", "H"):
                jch.append([ci, gi, 1, 5.0, 187.0])
    JHH = [16.75, 10.5, 1.55, 17.4, 10.65, 0.6]
    cf = []
    for k, e in confs:
        X = m.GetConformer(k).GetPositions()[atoms]
        cf.append({"E_kJ": round(e, 2), "JHH": JHH, "JCH": [x[4] for x in jch],
                   "r_eff": np.round(np.linalg.norm(X[:, None] - X[None], axis=2), 2).tolist()})
    g = [{"label": l, "n": 1, "peak": p} for l, p in GROUPS]
    vin = lambda o: [[0, 1, JHH[o], .1], [0, 2, JHH[o + 1], .1], [1, 2, JHH[o + 2], .1]]
    return {"name": name, "smiles": Chem.MolToSmiles(Chem.RemoveHs(m)), "prior": prior,
            "fragments": [{"groups": g[:1], "J": []}, {"groups": g[1:4], "J": vin(0)}, {"groups": g[4:], "J": vin(3)}],
            "group_ids": labels, "carbons": [{"label": c, "peak": i, "n": 1} for i, c in enumerate(carb)],
            "JCH": [x[:4] for x in jch], "conformers": cf, "swaps": [], "swaps_C": []}


def case(names=("A", "B", "2-V,4-Ac,5-Cl,6-H", "2-Cl,4-Ac,5-H,6-V"), priors=(0.45, 0.45, 0.05, 0.05), snr=40.0):
    """The last two stand for "none of these": the two other regioisomers that the measured HMBC excludes least."""
    iso = B.isomers()
    T1 = [0, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 2.0, 4.0]          # ms; 162.5 and 163.4 ppm differ by 139 Hz (half a turn in 3.6 ms)
    em = lambda **k: {"selective_bw_Hz": 30.0, "selective_pulse_ms": 60.0, **k}
    return {
        "name": "AJK-070 regioisomers", "short": "AJK-070", "field_T": 14.1,
        "source": "Zenodo 10.5281/zenodo.24841458, sample AJK-070; candidates from SpecDeck (arXiv 2612.13505)",
        "acquisition": {"offset_ppm": 7.3, "sweep_Hz": 4800.0, "npoints": 8192, "linewidth_Hz": 1.5, "bin_ppm": [5.4, 9.2, 0.01]},
        "measured_peaks": [{"ppm": p, "nH": 1} for p in PEAKS_H], "measured_peaks_13C": [{"ppm": p} for p in C13.values()],
        "uncertainty": {"shift_ppm": 0.002, "J_Hz": 0.2, "conformer_kJ": 6.0, "r6_lognormal": 0.3, "tau_c_ns": 0.05, "tau_c_lognormal": 0.7, "leak_per_s": 0.15},
        "candidates": [entry({"A": "A (2-Cl, 4-vinyl)", "B": "B (4-Cl, 2-vinyl)"}.get(n, n), iso[n], p) for n, p in zip(names, priors)],
        "truth": {"candidate": 0, "seed": 2024}, "readout": {"type": "region integrals", "region_half_width_ppm": 0.026},
        "experiment_menu": {
            "tocsy": em(targets=[1, 3], delays_ms=[40, 80], d1_s=1.5, dummy_scans=2, model_abs=0.01, model_rel=0.15),
            "noesy": em(targets=[0, 1, 2, 3, 4, 6], delays_ms=[400, 800, 1500], d1_s=4.0, dummy_scans=4, model_abs=0.0005, model_rel=0.25),
            "hsqc": em(targets=[0, 1], delays_ms=[2.7, 3.1], t1_ms=[0, 0.1], carrier_13C_ppm=145.0, d1_s=1.5, dummy_scans=4, model_abs=0.02, model_rel=0.15),
            "hmbc": em(targets=[0, 1, 2, 3, 6], delays_ms=[35, 50, 62.5, 80, 100], t1_ms=T1, carrier_13C_ppm=145.0, d1_s=1.5, dummy_scans=4,
                       model_abs=0.03, model_rel=0.25, onebond_leak=0.02)},
        "ns": [2, 8, 32, 128, 512, 2048, 8192], "noise": {"snr_1H_singlet_per_scan": snr},
        "design": {"particles_per_candidate": 400, "test_draws_per_candidate": 60, "eig_outer_samples": 400, "stop_posterior": 0.99, "time_budget_s": 50400},
    }


if __name__ == "__main__":
    c = case()
    json.dump(c, open(sys.argv[1] if len(sys.argv) > 1 else "case_ajk070.json", "w"), indent=1)
    for q in c["candidates"]:
        r = np.array(q["conformers"][0]["r_eff"]); L = q["group_ids"]
        print(q["name"], q["smiles"], "conformers", [x["E_kJ"] for x in q["conformers"]])
        print("   lowest conformer, Angstrom:", {f"{L[i]}-{L[j]}": r[i, j] for i in range(7) for j in range(i + 1, 7) if r[i, j] < 4.5})
