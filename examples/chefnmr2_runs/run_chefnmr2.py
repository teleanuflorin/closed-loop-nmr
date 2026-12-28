import os; H = os.path.dirname(os.path.abspath(__file__)); W = os.environ.get("WORK", "work")      # WORK: folder with the ChefNMR2 clone, its checkpoints and all intermediate files
import json, sys, time
from pathlib import Path
import torch
torch.set_num_threads(4)
from chefnmr2.infer import ChefNMR2, Peaks
ck = Path(W+"/chefnmr2/checkpoints")
members = [(d.name, d / "model.pt", d / "config.yaml") for d in sorted(ck.glob("chefnmr2-epoch*"))]
t0 = time.time(); model = ChefNMR2(members, device="cpu"); print("load", round(time.time() - t0), flush=True)
rows = {json.loads(l)["id"]: json.loads(l) for f in sys.argv[2:] for l in open(f)}
ids = sys.argv[1].split(",")
out_f = open(W+"/results_" + __import__("os").environ.get("NS","100") + ".jsonl", "a")
for i in ids:
    r = rows[i]; t0 = time.time()
    out = model.elucidate(Peaks(c=r["c"], h=[tuple(p) for p in r["h"]]), formula=r["formula"], n_samples=int(__import__("os").environ.get("NS","100")), seed=0)
    rec = {"id": i, "formula": r["formula"], "reported": r["smiles"], "n_samples": out.get("n_samples", 100),
           "candidates": out["candidates"][:6], "seconds": round(time.time() - t0)}
    out_f.write(json.dumps(rec) + "\n"); out_f.flush()
    print(i, rec["seconds"], "s", [(c["smiles"], c["vote_fraction"]) for c in rec["candidates"][:4]], flush=True)
