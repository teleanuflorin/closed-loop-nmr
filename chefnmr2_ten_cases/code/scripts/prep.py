"""Choose the 10 least clear cases and write their case.json. Rule: at 100 samples the runner-up has at least a fifth of the winner's votes, and the
reported structure was proposed (any rank); the 10 closest contests. Hypotheses: structures with at least 5 % of the votes, at least 2 and at most 4; the reported one always kept."""
import os; H = os.path.dirname(os.path.abspath(__file__)); W = os.environ.get("WORK", "work")      # WORK: folder with the ChefNMR2 clone, its checkpoints and all intermediate files
import json,sys,os; sys.path[:0]=[os.path.join(H,".."),H]
from multiprocessing import Pool
from mk import make; from gencase import key
def sel():
    X=[]
    for l in open(W+"/run/rank100.jsonl"):
        x=json.loads(l); c=x["candidates"]; k=key(x["reported"]); rk=next((i for i,q in enumerate(c) if key(q["smiles"])==k),None); f=c[0]["vote_fraction"]
        merged={}
        for i,q in enumerate(c):                       # tautomers / kekule forms with one InChIKey count as one structure
            merged.setdefault(key(q["smiles"]),[q["smiles"],0,q["vote_fraction"]]); merged[key(q["smiles"])][1]+=q["votes"]
        M=list(merged.items()); L=[m for i,m in enumerate(M) if i<2 or m[1][1]/x["n_valid"]>=.05][:4]
        if rk is not None and k not in [m[0] for m in L]: L=L[:3]+[(k,merged[k])]
        X.append({"id":x["id"],"ratio":M[1][1][1]/M[0][1][1] if len(M)>1 else 0,"top":f,"reported_rank":None if rk is None else rk+1,"n_valid":x["n_valid"],"cands":[(m[1][0],m[1][1]) for m in L],"reported":x["reported"]})
    ok=sorted([x for x in X if x["ratio"]>=.2 and x["reported_rank"]],key=lambda x:-x["ratio"]); return X,ok
def one(x):
    out=[]
    make(x["id"],x["cands"],log=lambda *a:out.append(" ".join(map(str,a))))
    p=W+f"/cases/{x['id']}/case.json"; J=json.load(open(p)); J["n_valid"]=x["n_valid"]; J["reported_rank"]=x["reported_rank"]; json.dump(J,open(p,"w"))
    return x["id"]+"\n"+"\n".join(out)
if __name__=="__main__":
    X,ok=sel()
    for x in X: print(x["id"],round(x["top"],2),"rank",x["reported_rank"],"valid",x["n_valid"],[v for _,v in x["cands"]])
    json.dump(ok[:10],open(W+"/run/selected.json","w"),indent=1); print("eligible",len(ok),"selected",[x["id"] for x in ok[:10]])
    if len(sys.argv)>1:
        with Pool(4) as p:
            for r in p.imap_unordered(one,ok[:10]): print(r,flush=True)
