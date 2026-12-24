"""100-sample ChefNMR2 runs (paper's opening budget, all 10 checkpoints) for every screened molecule without a clear winner whose reported structure is listed."""
import os; H = os.path.dirname(os.path.abspath(__file__)); W = os.environ.get("WORK", "work")      # WORK: folder with the ChefNMR2 clone, its checkpoints and all intermediate files
import json,sys,os; sys.path[:0]=[os.path.join(H,".."),H]
from fast import *; from gencase import key
R=rows(); ids=[]
for l in open(W+"/run/screen.jsonl"):
    x=json.loads(l); c=x["candidates"]; k=key(x["reported"])
    if c and c[0]["vote_fraction"]<.75 and any(key(q["smiles"])==k for q in c) and x["id"] not in ids: ids.append(x["id"])
out=W+"/run/rank100.jsonl"; done={json.loads(l)["id"] for l in open(out)} if os.path.exists(out) else set()
print(len(ids),ids,flush=True); m=load(10,int(sys.argv[1]))
for i in ids:
    if i in done: continue
    r=run(m,R[i],100); open(out,"a").write(json.dumps(r)+"\n"); print(i,r["seconds"],r["n_valid"],[(c["smiles"],c["votes"]) for c in r["candidates"][:4]],"|",r["reported"],flush=True)
