"""Write case_taxane004_stereo.json: taxane-004, two regioisomers x two epimers of the ring C acetate.

ChefNMR2 ranked OAc-at-C7 and OAc-at-C5 (reported) 0.75 : 0.25 without stereochemistry, so each vote
fraction is split equally over the two epimers (ASSUMPTION). 13C shifts: ChefNMR2's data/taxanes.jsonl.
ASSUMED: the assignment of both peak lists, taken as correct (Florin, 2026-12-22).
structure.build_candidate(swaps=, swaps_C=) can put uncertainty back on them.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "loop"))
import structure
from make_case_taxane004 import case as old, peaks

C13 = [170.9, 169.4, 168.4, 146.6, 144.8, 137.4, 111.9, 79.3, 77.6, 75.2, 74.7, 69.2, 62.8, 44.3, 42.1, 39.7,
       27.4, 27.0, 24.6, 21.3, 20.8, 16.5, 11.5]
TAIL = "[C@]2(C)[C@@H]1C[C@]1(C(C)(C)O)C[C@H](OC(C)=O)C(C)=C1[C@@H](OC(C)=O)[C@@H]2OC(C)=O"
LTAIL = "C8 C19 C3 C2 C1 C15 C16 C17 O15 C14 C13 O13 CO13 Ac13 Od13 C12 C18 C11 C10 O10 CO10 Ac10 Od10 C9 O9 CO9 Ac9 Od9".split()
SMI = {5: "C=C1[C%sH](OC(C)=O)CC" + TAIL, 7: "C=C1CC[C%sH](OC(C)=O)" + TAIL}
LAB = {5: "C20 C4 C5 O5 CO5 Ac5 Od5 C6 C7".split() + LTAIL, 7: "C20 C4 C5 C6 C7 O7 CO7 Ac7 Od7".split() + LTAIL}


def h_peaks(pos):
    p = {"C20": [4, 5], "C3": 6, "C2": [12, [11, 0.01]], "C6": [9, [11, -0.01]], "C9": 1, "C10": 0, "C13": 2,
         "C14": [7, 8], "C18": 18, "C16": 19, "C17": 20, "C19": 21, "Ac13": 14, "Ac10": 15, "Ac9": 16}
    p.update({"C5": 3, "C7": [10, 13], "Ac5": 17} if pos == 5 else {"C7": 3, "C5": [10, 13], "Ac7": 17})
    return p


def c_peaks(pos):
    p = {"C12": 3, "C4": 4, "C11": 5, "C20": 6, "C13": 7, "C9": 8, "C15": 9, "C10": 11, "C1": 12, "C8": 13,
         "C14": 14, "C3": 15, "C19": 21, "C18": 22,
         "C2": 16, "C16": 16, "C6": 17, "C17": 18, "CO13": 0, "CO10": 1, "CO9": 2, "Ac13": 19, "Ac10": 19, "Ac9": 20}
    p.update({"C5": 10, "C7": 17, "CO5": 1, "Ac5": 20} if pos == 5 else {"C7": 10, "C5": 17, "CO7": 1, "Ac7": 20})
    return p


def face(smi, labels, pos):
    """beta if the OAc is on the same face of ring C as C19 (beta in taxanes), else alpha."""
    from rdkit import Chem
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    k, _ = structure._conformers(m, 20, 100.0, 1, 7)[0]
    X = m.GetConformer(k).GetPositions()
    at = {l: X[i] for i, l in enumerate(labels)}
    ring = np.array([at[f"C{i}"] for i in (3, 4, 5, 6, 7, 8)])
    n = np.linalg.svd(ring - ring.mean(0))[2][2]
    side = lambda s, c: np.sign((at[s] - at[c]) @ n)
    return "β" if side(f"O{pos}", f"C{pos}") == side("C19", "C8") else "α"


T1 = [0, 0.03, 0.06, 0.12, 0.25, 0.5, 1.0]      # ms; 13C spans about 24 kHz here
cands, ORDER = [], {}      # minus C15: Me16 / Me17 named as in the best conformer of the reported structure
for pos, prior in ((7, 0.75), (5, 0.25)):
    for chi in ("@", "@@"):
        smi = SMI[pos] % chi
        name = f"{pos}{face(smi, LAB[pos], pos)}-OAc" + (" (reported)" if (pos, chi) == (5, "@@") else "")
        cands.append(structure.build_candidate(
            name, smi, prior / 2, LAB[pos], h_peaks(pos), c_peaks(pos), minus=("C15",), made_order=ORDER.setdefault(name, {})))      # assignments taken as correct: no swaps
        c = cands[-1]
        print(name, "conformers:", [x["E_kJ"] for x in c["conformers"]])

case = {k: old[k] for k in ("field_T", "acquisition")}
case = {
    "name": "taxane-004: OAc at C5 or C7, alpha or beta", "short": "taxane-004: two regioisomers x two epimers",
    "source": old["source"] + " 13C list from the same record.",
    "prior_note": "ChefNMR2 0.75 : 0.25 for C7 : C5 (renormalised); split equally over the epimers (assumption).",
    **case,
    "measured_peaks": [{"ppm": p, "nH": n, "mult": m} for p, n, m in peaks],
    "measured_peaks_13C": [{"ppm": p} for p in C13],
    "uncertainty": {"shift_ppm": 0.004, "J_Hz": 0.5, "conformer_kJ": 4.0, "r6_lognormal": 0.2, "tau_c_ns": 0.13,
                    "tau_c_lognormal": 0.7, "leak_per_s": 0.15,
                    "note": "tau_c estimated (uncertain by a factor 2, which matters: a narrow prior made the NOESY update overconfident) for 520 g/mol in CDCl3 at 298 K. In DMSO it is several times longer, close to the NOE null at 600 MHz: use roesy there."},
    "candidates": cands,
    "alternative_conformers": "alternative_conformers_taxane004.json",   # other ring shapes, used by the NOESY step
    "truth": {"candidate": next(i for i, c in enumerate(cands) if "reported" in c["name"]), "seed": 2024},
    "readout": {"type": "region integrals", "region_half_width_ppm": 0.035},
    "experiment_menu": {
        "tocsy": {"targets": [3, 6, 4, 5, 9, 10, 13], "delays_ms": [20, 40, 80, 160], "selective_bw_Hz": 30.0,
                  "selective_pulse_ms": 60.0, "d1_s": 1.5, "dummy_scans": 2, "model_abs": 0.01, "model_rel": 0.15},
        "noesy": {"targets": [3, 6, 4, 5, 13, 21], "delays_ms": [200, 400, 800], "selective_bw_Hz": 30.0,
                  "selective_pulse_ms": 60.0, "d1_s": 2.0, "dummy_scans": 4, "model_abs": 0.002, "model_rel": 0.2},
        "hsqc": {"targets": [3, 6, 9, 13], "delays_ms": [3.45], "t1_ms": T1, "carrier_13C_ppm": 70.0,
                 "selective_bw_Hz": 30.0, "selective_pulse_ms": 60.0, "d1_s": 1.5, "dummy_scans": 4,
                 "model_abs": 0.02, "model_rel": 0.15},
        "hmbc": {"targets": [3, 6, 9, 13], "delays_ms": [40, 60, 80], "t1_ms": T1, "carrier_13C_ppm": 70.0,
                 "selective_bw_Hz": 30.0, "selective_pulse_ms": 60.0, "d1_s": 1.5, "dummy_scans": 4,
                 "model_abs": 0.03, "model_rel": 0.25, "onebond_leak": 0.02}},
    "ns": [2, 8, 32, 128, 512, 2048],
    "noise": {"snr_1H_singlet_per_scan": 1000.0},
    "design": {"particles_per_candidate": 300, "test_draws_per_candidate": 50, "eig_outer_samples": 400,
               "stop_posterior": 0.99, "time_budget_s": 14400},
}
if __name__ == "__main__":
    json.dump(case, open("case_taxane004_stereo.json", "w"), indent=1, ensure_ascii=False)
    for c in cands:
        fr = max(c["fragments"], key=lambda f: len(f["groups"]))
        print(c["name"], [(fr["groups"][a]["label"], fr["groups"][b]["label"], j) for a, b, j, _ in fr["J"] if abs(j) != 1.2])
        ids = c["group_ids"]; r = np.array(c["conformers"][0]["r_eff"])
        k = ids.index("H5") if "H5" in ids else ids.index("H7")
        print("   ", ids[k], "distances:", {ids[i]: r[k, i] for i in np.argsort(r[k]) if 0 < r[k, i] < 4})
