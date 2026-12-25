"""ChefNMR2 on published peak lists: 10 checkpoints, 100 samples, seed 0, every ranked candidate kept.
    python chef.py <peak lists.jsonl> <out.jsonl> id,id,..."""
import json, os, sys, time
from pathlib import Path
import torch
torch.set_num_threads(4)
from chefnmr2.infer import ChefNMR2, Peaks
W = Path(os.environ.get("CHEF_CHECKPOINTS", "checkpoints"))
if __name__ == "__main__":
    model = ChefNMR2([(d.name, d / "model.pt", d / "config.yaml") for d in sorted(W.glob("chefnmr2-epoch*"))], device="cpu")
    rows = {r["id"]: r for r in map(json.loads, open(sys.argv[1]))}
    for i in sys.argv[3].split(","):
        r = rows[i]; t = time.time(); o = model.elucidate(Peaks(c=r["c"], h=[tuple(p) for p in r["h"]]), formula=r["formula"], n_samples=100, seed=0)
        with open(sys.argv[2], "a") as f: f.write(json.dumps({"id": i, "reported": r["smiles"], "n_samples": 100, "candidates": o["candidates"], "seconds": round(time.time() - t)}) + "\n")
        print(i, round(time.time() - t), [(c["smiles"], c["votes"]) for c in o["candidates"][:8]], flush=True)
