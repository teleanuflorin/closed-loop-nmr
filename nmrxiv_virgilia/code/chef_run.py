"""ChefNMR2 on the five Virgilia peak lists: 10 checkpoints, 100 samples, seed 0."""
import json,sys,time
from pathlib import Path
import torch; torch.set_num_threads(4)
from chefnmr2.infer import ChefNMR2, Peaks
m=ChefNMR2([(d.name,d/"model.pt",d/"config.yaml") for d in sorted(Path("checkpoints").glob("chefnmr2-epoch*"))],device="cpu")
rows=json.load(open(sys.argv[1])); out=open(sys.argv[2],"a")
for r in rows:
    t=time.time(); o=m.elucidate(Peaks(c=r["c"],h=[tuple(p) for p in r["h"]]),formula=r["formula"],n_samples=100,seed=0)
    rec={"id":r["id"],"reported":r["smiles"],"candidates":o["candidates"],"seconds":round(time.time()-t)}
    out.write(json.dumps(rec)+"\n"); out.flush()
    print(r["id"],rec["seconds"],"s",[(c["smiles"],c["votes"]) for c in o["candidates"][:6]],flush=True)
