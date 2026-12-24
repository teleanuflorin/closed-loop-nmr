"""Write case_taxane004_abeotaxusin.json: ChefNMR2's two regioisomers for taxane-004
(15-hydroxy-11(15->1)abeo-taxusin), OAc at C5 (reported) or at C7.

Assignment of the reported 1H list (all ASSUMED here, no literature assignment used):
 6.16 d H10, 5.78 d H9, 5.53 t H13, 5.31 t CH-OAc of ring C, 5.17 s / 4.76 s H20a/b,
 2.70 d H3, 2.49 dd / 2.17 dd H14a/b, ring C CH2's and H2a/b in 1.88, 1.79, 1.69 (2H), 1.38 d, 1.22 dd,
 singlets: 2.04, 2.02, 2.01, 2.00 (OAc), 1.83 (Me18), 1.32 / 1.15 (C15 Me2), 0.78 (Me19); 2.42 s (OH) left out.
Ring C is a chair. Couplings are typical values with their own uncertainty (4th number, Hz).
"""
import json

P = {"H10": 0, "H9": 1, "H13": 2, "CHOAc": 3, "H20a": 4, "H20b": 5, "H3": 6, "H14a": 7, "H14b": 8,
     "m188": 9, "m179": 10, "m169": 11, "d138": 12, "dd122": 13}
peaks = [[6.16, 1, "d"], [5.78, 1, "d"], [5.53, 1, "t"], [5.31, 1, "t"], [5.17, 1, "s"], [4.76, 1, "s"],
         [2.70, 1, "d"], [2.49, 1, "dd"], [2.17, 1, "dd"], [1.88, 1, "m"], [1.79, 1, "m"], [1.69, 2, "m"],
         [1.38, 1, "d"], [1.22, 1, "dd"],
         [2.04, 3, "s"], [2.02, 3, "s"], [2.01, 3, "s"], [2.00, 3, "s"], [1.83, 3, "s"], [1.32, 3, "s"], [1.15, 3, "s"], [0.78, 3, "s"]]
singlets = [{"groups": [{"label": lab, "n": 3, "peak": 14 + i}], "J": []}
            for i, lab in enumerate(["OAc", "OAc", "OAc", "OAc", "Me18", "Me16/17", "Me16/17", "Me19"])]
common = [
    {"groups": [{"label": "H9", "n": 1, "peak": P["H9"]}, {"label": "H10", "n": 1, "peak": P["H10"]}], "J": [[0, 1, 10.5, 0.7]]},
    {"groups": [{"label": "H13", "n": 1, "peak": P["H13"]}, {"label": "H14a", "n": 1, "peak": P["H14a"]}, {"label": "H14b", "n": 1, "peak": P["H14b"]}],
     "J": [[0, 1, 7.5, 1.0], [0, 2, 7.0, 1.0], [1, 2, -14.5, 0.5]]},
] + singlets


def ringC(oac_at):
    """Fragment H20a, H20b, H3, H2a, H2b + ring C (C5, C6, C7). oac_at = 5 (reported) or 7."""
    g = [{"label": "H20a", "n": 1, "peak": P["H20a"]}, {"label": "H20b", "n": 1, "peak": P["H20b"]},
         {"label": "H3", "n": 1, "peak": P["H3"]}, {"label": "H2a", "n": 1, "peak": P["m169"], "dppm": 0.01},
         {"label": "H2b", "n": 1, "peak": P["d138"]}]
    J = [[0, 1, 1.5, 0.5], [2, 0, 1.2, 0.6], [2, 1, 1.0, 0.6], [2, 3, 7.0, 1.0], [2, 4, 0.5, 0.5], [3, 4, -14.5, 0.5]]
    if oac_at == 5:     # C4(=CH2)-C5H(OAc)-C6H2-C7H2-C8 ; H5 equatorial: small J's (broad t)
        g += [{"label": "H5 (CH-OAc)", "n": 1, "peak": P["CHOAc"]},
              {"label": "H6a", "n": 1, "peak": P["m188"]}, {"label": "H6b", "n": 1, "peak": P["m169"], "dppm": -0.01},
              {"label": "H7a", "n": 1, "peak": P["m179"]}, {"label": "H7b", "n": 1, "peak": P["dd122"]}]
        J += [[5, 0, 1.2, 0.6], [5, 1, 1.0, 0.6],                       # allylic H5-H20
              [5, 6, 2.8, 1.0], [5, 7, 2.8, 1.0], [6, 7, -14.0, 0.5],
              [6, 8, 4.0, 1.0], [6, 9, 13.0, 1.0], [7, 8, 3.5, 1.0], [7, 9, 4.0, 1.0], [8, 9, -13.5, 0.5]]
    else:               # C4(=CH2)-C5H2-C6H2-C7H(OAc)-C8 ; H7 axial next to quaternary C8: dd 11, 5
        g += [{"label": "H5a", "n": 1, "peak": P["m179"]}, {"label": "H5b", "n": 1, "peak": P["dd122"]},
              {"label": "H6a", "n": 1, "peak": P["m188"]}, {"label": "H6b", "n": 1, "peak": P["m169"], "dppm": -0.01},
              {"label": "H7 (CH-OAc)", "n": 1, "peak": P["CHOAc"]}]
        J += [[5, 0, 1.0, 0.6], [5, 1, 1.0, 0.6], [6, 0, 0.8, 0.5], [6, 1, 0.8, 0.5],   # allylic H5a/b-H20
              [5, 6, -13.5, 0.5], [5, 7, 4.0, 1.0], [5, 8, 13.0, 1.0], [6, 7, 3.5, 1.0], [6, 8, 4.0, 1.0],
              [7, 8, -14.0, 0.5], [7, 9, 4.5, 1.0], [8, 9, 11.5, 1.0]]
    return {"groups": g, "J": J}


case = {
    "name": "taxane-004, C28H40O9: 15-hydroxy-11(15→1)abeo-taxusin, OAc at C5 or at C7",
    "short": "taxane-004 (abeo-taxusin): ChefNMR2 regioisomers, OAc at C7 vs C5",
    "source": "ChefNMR2 test set data/taxanes.jsonl, id taxane-004 (reported structure: 15-hydroxy-11(15→1)abeo-taxusin, 5-OAc). Experimental 1H peak list as in the test set; multiplet assignment ASSUMED here (see make_case_taxane004.py).",
    "prior_source": "",
    "prior_note": "",
    "field_T": 14.1,
    "measured_peaks": [{"ppm": p, "nH": n, "mult": m} for p, n, m in peaks],
    "uncertainty": {"shift_ppm": 0.004, "J_Hz": 0.5,
                    "note": "Shifts tied to the measured multiplets; each coupling has its own sigma (0.5-1.0 Hz): ring C J's depend on the chair conformation, which is predicted, not measured."},
    "candidates": [
        {"name": "7-OAc isomer (ChefNMR2 rank 1)", "smiles": "", "prior": 0.0, "fragments": [ringC(7)] + common},
        {"name": "5-OAc, reported structure (rank 2)", "smiles": "", "prior": 0.0, "fragments": [ringC(5)] + common},
    ],
    "truth": {"candidate": 1, "seed": 2024, "note": "Synthetic ground truth: the reported structure, with shifts and J's drawn once from its uncertainty model (seed 2024)."},
    "acquisition": {"offset_ppm": 3.45, "sweep_Hz": 4800.0, "npoints": 8192, "linewidth_Hz": 1.5, "bin_ppm": [0.6, 6.4, 0.01]},
    "experiments": {"type": "z-filtered selective 1D TOCSY (ideal), as in the other examples",
                    "targets": [P["CHOAc"], P["H20a"], P["H20b"], P["H3"], P["m188"], P["m179"], P["dd122"]],
                    "mix_ms": [0, 20, 40, 80, 160, 320], "ns": [2, 4, 8, 16, 32, 64],
                    "selective_bw_Hz": 30.0, "selective_pulse_ms": 60.0, "d1_s": 1.5, "dummy_scans": 2},
    "noise": {"snr_1H_singlet_per_scan": 2.0, "model_error_per_bin": 0.002, "note": "As in the other examples."},
    "design": {"particles_per_candidate": 32, "eig_outer_samples": 600, "stop_posterior": 0.99, "time_budget_s": 1800},
}
if __name__ == "__main__":
    import sys
    cands = json.loads(sys.argv[1]) if len(sys.argv) > 1 else None   # [[smiles, vote_fraction], [smiles, vote_fraction]] for rank 1, rank 2
    if cands:
        for c, (smi, vf) in zip(case["candidates"], cands):
            c["smiles"], c["prior"] = smi, vf
    json.dump(case, open("case_taxane004_abeotaxusin.json", "w"), indent=1, ensure_ascii=False)
    print("wrote case_taxane004_abeotaxusin.json")
