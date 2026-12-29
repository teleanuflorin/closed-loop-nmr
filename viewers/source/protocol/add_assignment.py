"""Add the proton assignment of every candidate to a page's data, without touching its numbers.

    python viewers/source/protocol/add_assignment.py                      all pages in viewers/data
    python viewers/source/protocol/add_assignment.py SpecTeach-190        one page

For every candidate it writes a second drawing (`svg2`) together with the position of every atom in it (`xy`, in the
coordinates of that drawing), and `assign`: which carbon of that candidate carries the protons of every integration
region. The page uses this to mark the irradiated proton and the protons that should answer it.

Nothing else in the data file changes, so a page that is exported again with new runs keeps its own numbers; this
script only has to run again afterwards (or `export_case.py`, which writes the same fields).
"""
import json, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "viewers/source/protocol"), str(ROOT / "loop")]
import assignment as A
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D

W, H = 340, 240


def draw(mol):
    """The drawing of one candidate and the position of every atom in it."""
    d = rdMolDraw2D.MolDraw2DSVG(W, H); o = d.drawOptions(); o.useBWAtomPalette(); o.clearBackground = False
    o.padding = .14; o.bondLineWidth = 1.5
    d.DrawMolecule(mol); d.FinishDrawing(); s = d.GetDrawingText()
    xy = [[round(p.x, 1), round(p.y, 1)] for p in (d.GetDrawCoords(i) for i in range(mol.GetNumAtoms()))]
    return s[s.index("<svg"):].replace("\n", ""), xy


def case_of(page):
    if page == "taxane-004":
        c = json.load(open(ROOT / "examples/case_taxane004_stereo.json")); tax, smi = A.taxane_labels()
        return c, {5: tax[5], 7: tax[7]}, smi
    return json.load(open(ROOT / f"chefnmr2_ten_cases/cases/{page}/case.json"))["case"], None, None


def one(f):
    data = json.loads(f.read_text()); page = data["id"]
    case, tax, smi = case_of(page)
    cands, mols, maps = case["candidates"], [], []
    for i, c in enumerate(cands):
        m = Chem.MolFromSmiles(c["smiles"]); AllChem.Compute2DCoords(m); mols.append(m)
        maps.append(None if tax is None else tax[5 if c["name"].startswith("5") else 7])
    A.add(data, case, cands, mols, tax=maps[0] if tax else None)
    if tax:                                                    # the two regioisomers have their own atom labels
        for i, c in enumerate(data["cands"]):
            c["assign"] = A.per_candidate(case, cands[i], mols[i], data["regions"], tax=maps[i])
    for i, c in enumerate(data["cands"]):
        c["svg2"], c["xy"] = draw(mols[i]); c["wh"] = [W, H]
    f.write_text(json.dumps(data, separators=(",", ":")))
    placed = [sum(1 for g in c["assign"]["groups"] if g["atom"] is not None) for c in data["cands"]]
    print(page, len(data["cands"]), "candidates, groups placed:", min(placed), "to", max(placed),
          "of", max(len(c["assign"]["groups"]) for c in data["cands"]), f"{f.stat().st_size / 1e6:.1f} MB")


if __name__ == "__main__":
    pages = sys.argv[1:] or [p.stem for p in sorted((ROOT / "viewers/data").glob("*.json"))]
    for p in pages:
        one(ROOT / f"viewers/data/{p}.json")
