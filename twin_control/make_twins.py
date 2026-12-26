"""Build a case whose candidates come in identical twin pairs.

    python make_twins.py <case.json> <out.json> --pick 0,3

Each picked candidate is duplicated exactly (same SMILES, same fragments, J, conformers, carbons,
JCH), so **no experiment of any kind can tell a twin from its twin**: the data distribution of the
two is identical by construction. The pairs are named A1/A2, B1/B2, ... so that the group of a
candidate is its name's first letter, as elsewhere in this folder.

Use: a control for the stopping rule and for the information estimator. The true information any
experiment can carry about the candidate equals its information about the group, log2(#pairs) bits
at most; anything above that, and any run that crosses a 0.99 posterior on one twin, is an artefact.
"""
import argparse, json

p = argparse.ArgumentParser()
p.add_argument("case_in"); p.add_argument("case_out")
p.add_argument("--pick", default="", help="indices of the candidates to twin (default: all)")
a = p.parse_args()

d = json.load(open(a.case_in))
case = d["case"] if "case" in d else d
pick = [int(x) for x in a.pick.split(",")] if a.pick else list(range(len(case["candidates"])))
out = []
for n, i in enumerate(pick):
    src = case["candidates"][i]
    for half in (1, 2):
        c = json.loads(json.dumps(src))
        c["name"] = f"{chr(ord('A') + n)}{half}"
        c["twin_of"] = src["name"]
        c["prior"] = 1.0 / (2 * len(pick))
        out.append(c)
case["candidates"] = out
case["truth"] = {"candidate": 0, "seed": 11}
json.dump(d, open(a.case_out, "w"))
print(f"{len(out)} candidates in {len(pick)} identical pairs: "
      + ", ".join(f"{c['name']}={c['twin_of']}" for c in out))
