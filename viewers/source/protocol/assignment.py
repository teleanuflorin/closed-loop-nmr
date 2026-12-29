"""Which proton of each candidate belongs to which peak, for the step-by-step pages.

Every candidate of a case file carries its proton groups with a label and the index of the 1D peak the group was
assigned to. This module turns that into what a page needs: for each candidate and each integration region, the
carbon that carries the responsible protons, where that carbon sits in the drawing, and how many protons it has.

A group label of the ten cases is the atom index of its carbon in the SMILES (`C12`, or `C12a` and `C12b` for the
two protons of a CH2 taken apart). The taxane-004 case uses the published numbering (`H10`, `Me18`, `MeAc13`), so
its labels are translated with the list of atom labels in examples/make_case_taxane004_stereo.py.

The two protons of a CH2 are **not** told apart here: both are drawn on their carbon and the page says
"one of the two H". Which of them is which depends on the 3D models and is not something a reader can check.
"""
import ast, json, re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]


def taxane_labels():
    """{label of a heavy atom: its atom index} for both regioisomers of taxane-004, read from the case builder."""
    src = (ROOT / "examples/make_case_taxane004_stereo.py").read_text()
    env = {}
    for name in ("TAIL", "LTAIL", "SMI", "LAB"):
        m = re.search(rf"^{name} = (.+)$", src, re.M)
        env[name] = eval(compile(ast.Expression(ast.parse(m.group(1), mode="eval").body), "<lab>", "eval"), {}, env)
    return {pos: {l: i for i, l in enumerate(lab)} for pos, lab in env["LAB"].items()}, env["SMI"]


def carbon_of(label, mol, tax=None):
    """The atom index of the carbon that carries the protons of this group, or None if it cannot be told."""
    m = re.fullmatch(r"C(\d+)[ab]?", label)
    if m and tax is None:
        i = int(m.group(1))
        return i if i < mol.GetNumAtoms() and mol.GetAtomWithIdx(i).GetSymbol() == "C" else None
    if tax is None:
        return None
    key = re.fullmatch(r"(?:H|Me)(Ac\d+|\d+)[ab]?", label)                        # H10, H14a, Me18, MeAc13
    if not key:
        return None
    name = key.group(1)
    for l in (name if name.startswith("Ac") else f"C{name}",):
        if l in tax:
            return tax[l]
    return None


def groups(case, cand, mol, tax=None):
    """[{label, carbon atom index or None, protons, peak}] of one candidate, in the order of the case file."""
    out = []
    for frag in cand.get("fragments") or []:
        for g in frag["groups"]:
            out.append({"label": g["label"], "atom": carbon_of(g["label"], mol, tax), "nH": g["n"], "peak": g.get("peak")})
    return out


def region_of_ppm(regions, ppm):
    for r, (a, b) in enumerate(regions):
        if min(a, b) - 1e-9 <= ppm <= max(a, b) + 1e-9:
            return r
    return None


def per_candidate(case, cand, mol, regions, tax=None):
    """What the page shows for one candidate: its proton groups, and for every region the carbons behind it.

    region: {carbons: [atom index], labels: [...], nH: protons in that region, partial: some group could not be placed}
    """
    gs = groups(case, cand, mol, tax)
    peaks = case["measured_peaks"]
    reg = [{"carbons": [], "labels": [], "nH": 0, "unplaced": 0} for _ in regions]
    for g in gs:
        p = g["peak"]
        r = region_of_ppm(regions, peaks[p]["ppm"]) if isinstance(p, int) and p < len(peaks) else None
        g["region"] = r
        if r is None:
            continue
        q = reg[r]
        q["nH"] += g["nH"]
        if g["atom"] is None:
            q["unplaced"] += 1
        elif g["atom"] not in q["carbons"]:
            q["carbons"].append(g["atom"]); q["labels"].append(re.sub(r"[ab]$", "", g["label"]))
    return {"groups": gs, "regions": reg}


def add(data, case, cands, mols, tax=None):
    """Put the assignment of every candidate into an exported page's data, in place."""
    regions = data["regions"]
    for i, c in enumerate(data["cands"]):
        c["assign"] = per_candidate(case, cands[i], mols[i], regions, tax)
    data["assign_note"] = ("The two protons of a CH2 are drawn on their carbon, without saying which is which."
                           if any(re.search(r"[ab]$", g["label"]) for c in data["cands"] for g in c["assign"]["groups"]) else "")
    return data
