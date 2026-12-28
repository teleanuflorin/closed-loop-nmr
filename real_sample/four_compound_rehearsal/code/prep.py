"""Rehearsal of the loop for one compound, step 1: candidates -> case files and prediction libraries.
    python prep.py <id> [max_iso]
blind.json   what a user would have: every ChefNMR2 structure with >= 2 votes, the max_iso lowest diastereomers each, real one not marked
sample.json  the real molecule only (real stereochemistry, its 40 plausible assignments); simulated samples are drawn from it
run/<id>/with, run/<id>/without: sessions with predictions, the real structure listed or taken out"""
import sys, json, os
import os as _os, sys as _sys
_R = _os.environ.get("SBD", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", ".."))
_sys.path[:0] = [_os.path.join(_R, "real_sample"), _os.path.join(_R, "chefnmr2_ten_cases", "code")]
import rdkit.Chem.rdMolDescriptors, numpy as np
import make_case as M, real_sample as R
G = M.G; Chem = G.Chem
REAL = {"isopimpinellin": "COc1c2ccoc2c(OC)c2oc(=O)ccc12", "NMRShiftDB2-002": "C/C1=C\\CC/C(C)=C/CC(C)(C)/C=C/C1", "NMRShiftDB2-073": "C=C1CC/C=C(\\C)CC[C@@H]2[C@@H]1CC2(C)C",
        "limonin": "CC1(C)O[C@H]2CC(=O)OC[C@]23[C@H]2CC[C@@]4(C)[C@H](c5ccoc5)OC(=O)[C@H]5O[C@]54[C@]2(C)C(=O)C[C@@H]13"}
dump = lambda o, f: json.dump(o, open(f, "w"), default=lambda x: x.item() if hasattr(x, "item") else str(x))
def cands(i):
    for r in map(json.loads, open("run/chef100.jsonl")):
        if r["id"] == i: return [(c["smiles"], c["votes"]) for c in r["candidates"] if c["votes"] >= 2], sum(c["votes"] for c in r["candidates"])
def every(m):
    s0 = G.StereoEnumerationOptions; G.StereoEnumerationOptions = lambda **k: s0(**{**k, "maxIsomers": 2048}); r = ISO(m); G.StereoEnumerationOptions = s0; return r
ISO, CONF, CACHE = G.isomers, G.conformers, {}
def quick(a):
    k, iso, g, J, n = a; return k, CONF(iso, g, J, n_embed=n)
def parallel(rec, c):
    """The quick energy look of gencase.build (6 embeddings per diastereomer) on 4 cores, same settings, results reused by build."""
    import multiprocessing as mp
    pk = [(float(a), int(round(b)), q) for a, b, q in rec["h"]]; J = []
    for s, _ in c:
        con = G.constitution(s, pk, {G.key(s)}, n_alt=1); J += [((Chem.MolToSmiles(x), 6), x, con["groups"], con["J"], 6) for x in G.isomers(con["mol"])]
    print("diastereomers to look at", len(J), flush=True)
    with mp.get_context("fork").Pool(4) as p: CACHE.update(p.imap_unordered(quick, J, chunksize=2))
    G.conformers = lambda iso, g, J, n_embed=40, **k: CACHE[(Chem.MolToSmiles(iso), n_embed)] if (Chem.MolToSmiles(iso), n_embed) in CACHE else CONF(iso, g, J, n_embed=n_embed, **k)
if __name__ == "__main__":
    i = sys.argv[1]; mi = int(sys.argv[2]) if len(sys.argv) > 2 else 4; os.makedirs(f"run/{i}", exist_ok=True)
    rec = {r["id"]: r for r in map(json.loads, open("run/lists.jsonl"))}[i]; c, valid = cands(i); print(i, "valid votes", valid, c, flush=True)
    if i == "limonin": parallel(rec, c)
    b = M.make({"id": i, "h": rec["h"], "c": rec["c"], "candidates": c}, mi); dump(b, f"run/{i}/blind.json"); T = G.flat(REAL[i])
    listed = any(x["smiles"] == T for x in b["constitutions"]); mir = G.mirror_set(REAL[i]); st = [h["name"] for h in b["case"]["candidates"] if h["smiles"] in mir]
    print("real constitution listed:", listed, "| real stereoisomer among the kept ones:", st, flush=True)
    if not st:                                                                     # the sample still has the real stereochemistry, whatever the candidates hold
        o, G.isomers = G.isomers, lambda m: [x for x in every(m) if Chem.MolToSmiles(x) in mir]
    case, con, alt = G.build(i, {"h": rec["h"], "c": rec["c"]}, [(T, 1)], REAL[i], max_iso=1); case["experiment_menu"] = b["case"]["experiment_menu"]
    assert case["candidates"][0]["smiles"] in mir, case["candidates"][0]["smiles"]
    dump({"case": case, "constitutions": con, "alternatives": alt}, f"run/{i}/sample.json")
    R.main(["init", f"run/{i}/with", f"run/{i}/blind.json", "--snr", "1000", "--mhz", "599.86", "--no-add-scans"]); S = R.load(f"run/{i}/with"); print("menu", {k: [S["case"]["measured_peaks"][t]["ppm"] for t in v["targets"]] for k, v in S["case"]["experiment_menu"].items()}, flush=True)
    for k in ("tocsy", "noesy"):
        if S["lib"][k].exps: R.library(S, k, 4)
    if listed and len(b["constitutions"]) > 2:
        o = json.load(open(f"run/{i}/blind.json")); t = [j for j, x in enumerate(o["constitutions"]) if x["smiles"] == T][0]; keep = [j for j, h in enumerate(o["case"]["candidates"]) if h["constitution"] != t]
        o["constitutions"].pop(t); o["alternatives"] = [o["alternatives"][j] for j in keep]; H = [o["case"]["candidates"][j] for j in keep]
        for h in H: h["constitution"] -= h["constitution"] > t
        o["case"]["candidates"] = H; dump(o, f"run/{i}/blind_without.json"); R.main(["init", f"run/{i}/without", f"run/{i}/blind_without.json", "--snr", "1000", "--mhz", "599.86", "--no-add-scans"])
        for k, f in (("tocsy", lambda a: np.delete(a, t, 0)), ("noesy", lambda a: a[keep])):
            if os.path.exists(f"run/{i}/with/library_{k}.npy"): np.save(f"run/{i}/without/library_{k}.npy", f(np.load(f"run/{i}/with/library_{k}.npy")))
