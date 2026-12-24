import os; H = os.path.dirname(os.path.abspath(__file__)); W = os.environ.get("WORK", "work")      # WORK: folder with the ChefNMR2 clone, its checkpoints and all intermediate files
import json,time,torch,sys,os
from pathlib import Path
from chefnmr2.infer import ChefNMR2, Peaks
import warnings; warnings.filterwarnings("ignore")
def load(n=10,threads=4):
    torch.set_num_threads(threads)
    ck=Path(W+"/checkpoints")
    mem=[(d.name,d/"model.pt",d/"config.yaml") for d in sorted(ck.glob("chefnmr2-epoch*"),key=lambda d:int(d.name.split("epoch")[1]))][:: (1 if n==10 else 3)][:n]
    m=ChefNMR2(mem,device="cpu",recon_workers=2)
    for r in m.members:
        for q in r["chef"].model.modules():
            if isinstance(q,torch.nn.Linear): q.to(torch.bfloat16)
    return m
def run(m,r,n,seed=0):
    t=time.time()
    with torch.autocast("cpu",dtype=torch.bfloat16,cache_enabled=False):
        o=m.elucidate(Peaks(c=r["c"],h=[tuple(p) for p in r["h"]]),formula=r["formula"],n_samples=n,seed=seed)
    return {"id":r["id"],"formula":r["formula"],"reported":r["smiles"],"n_samples":o["n_samples"],"n_valid":o["n_valid"],"n_checkpoints":len(m.members),"seed":seed,"candidates":o["candidates"][:15],"seconds":round(time.time()-t)}
def rows():
    d={}
    for f in ["taxanes","known_natural_products","novel_natural_products","nmrshiftdb2","nmrexp","specteach"]:
        for l in open(W+f"/chefnmr2/data/{f}.jsonl"):
            x=json.loads(l); x["set"]=f; d[x["id"]]=x
    return d
if __name__=="__main__":
    R=[x for x in rows().values() if x.get("name")=="morphine"][0]
    m=load(10); print("loaded",flush=True)
    import resource
    for n in (10,30):
        o=run(m,R,n); print(n,o["seconds"],o["candidates"][:3],resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6,flush=True)
