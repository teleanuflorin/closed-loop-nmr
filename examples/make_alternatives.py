"""Other ring shapes for taxane-004, same recipe as alternative_conformers_taxane004.json (n_embed 50, 70 kJ/mol, max 40, seed 21)."""
import json, sys, numpy as np, structure, inspect
from make_case_taxane004_stereo import LAB, h_peaks, c_peaks, case
try: from make_case_taxane004_stereo import ORDER
except ImportError: ORDER = None
old = json.load(open("alternative_conformers_taxane004.json")); alt, fl = [], []
for ci, c in enumerate(case["candidates"]):
    pos = int(c["name"][0]); kw = {} if ORDER is None else dict(minus=("C15",), order=ORDER[c["name"]])
    a = structure.build_candidate(c["name"], c["smiles"], .1, LAB[pos], h_peaks(pos), c_peaks(pos), n_embed=50, window_kJ=70., max_conf=40, seed=21, **kw)
    o = old["alternatives"][ci]; n = a["conformers"]; alt.append(n)
    print(c["name"], len(n), len(o), "same energies", np.allclose([x["E_kJ"] for x in n], [x["E_kJ"] for x in o]) if len(n) == len(o) else None,
          "identical r_eff", sum(np.allclose(x["r_eff"], y["r_eff"], atol=.011) for x, y in zip(n, o)), ORDER and ORDER[c["name"]])
    k = [i for i, x in enumerate(o) if x == old["ring_flipped"][ci]]; fl.append(n[k[0]]); print("   flipped = index", k)
json.dump({"note": old["note"], "alternatives": alt, "ring_flipped": fl}, open("alternative_conformers_taxane004.json", "w"))
