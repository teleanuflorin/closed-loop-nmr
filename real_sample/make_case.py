"""Peak list and ChefNMR2 candidates of a real sample -> case.json for real_sample.py.

    python make_case.py <sample.json> <case.json> [--max-iso 4] [--shapes old]

sample.json (see example_sample.json):
    {"id": "my sample",
     "h": [[ppm, number of H, "multiplicity"], ...],
     "c": [ppm, ...],
     "candidates": [["SMILES", ChefNMR2 votes], ...]}
Stereochemistry in the candidate SMILES is ignored: all diastereomers are built and the --max-iso lowest in energy are kept.
The case holds a larger set of 3D shapes per candidate (ring_shapes.py). --shapes old leaves it out.
"""
import argparse, json, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault("SHIFTTAB", os.path.join(HERE, "shift_table_1H.pkl"))
sys.path[:0] = [os.environ.get("TEN", os.path.join(HERE, "..", "chefnmr2_ten_cases", "code"))]
import gencase as G
if not hasattr(G, "same_names"): raise SystemExit("gencase.py is the version before 2026-12-29, which mixes the two protons of a CH2 group. Use the corrected one")


def make(s, max_iso=4, shapes="more", workers=4):
    votes = {}
    for smi, v in s["candidates"]:
        if G.Chem.MolFromSmiles(smi) is None: raise SystemExit(f"cannot read the SMILES {smi}")
        votes[G.flat(smi)] = votes.get(G.flat(smi), 0) + v
    c = sorted(votes.items(), key=lambda t: -t[1])
    if len(c) < 2: raise SystemExit("at least two different candidates are needed (stereochemistry is ignored here)")
    form = {G.Chem.rdMolDescriptors.CalcMolFormula(G.Chem.MolFromSmiles(q)) for q, _ in c}
    if len(form) > 1: print("WARNING: the candidates do not share one molecular formula:", ", ".join(sorted(form)))
    def log(t):
        print(t); n = re.search(r"(\d+) stereo, (\d+) possible, kept (\d+)", t)
        if n and int(n[2]) > int(n[3]): print(f"    WARNING: {int(n[2]) - int(n[3])} possible diastereomers left out. If one of them could be the sample, raise --max-iso")
    case, con, alts = G.build(s.get("id", "sample"), {"h": s["h"], "c": s.get("c", [])}, c, c[0][0], max_iso=max_iso, log=log); case["truth"] = None
    c = {"case": case, "constitutions": con, "alternatives": alts}
    if shapes == "more":
        import ring_shapes; ring_shapes.add(c, workers); print("shapes per candidate: " + ", ".join(f"{h['name']} {len(q['minima'])} minima + {len(q['distorted'])} distorted" for h, q in zip(case["candidates"], c["shapes"])))
    return c


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument("sample"); p.add_argument("case"); p.add_argument("--max-iso", type=int, default=4)
    p.add_argument("--shapes", choices=("more", "old"), default="more", help="old: only the shapes used before 2026-12-25"); p.add_argument("--workers", type=int, default=os.cpu_count() or 4); a = p.parse_args()
    import rdkit.Chem.rdMolDescriptors
    json.dump(make(json.load(open(a.sample)), a.max_iso, a.shapes, a.workers), open(a.case, "w"), default=lambda o: o.item() if hasattr(o, "item") else str(o)); print("written", a.case)
