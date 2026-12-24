import os; H = os.path.dirname(os.path.abspath(__file__)); W = os.environ.get("WORK", "work")      # WORK: folder with the ChefNMR2 clone, its checkpoints and all intermediate files
import json,sys; sys.path.insert(0,os.path.join(H,"..")); from gencase import key
n=0;st={}
for l in open(W+"/run/screen.jsonl"):
    x=json.loads(l); c=x["candidates"]; k=key(x["reported"]); 
    rk=next((i+1 for i,q in enumerate(c) if key(q["smiles"])==k),None); f=c[0]["vote_fraction"] if c else 0
    cl="clear right" if f>=.75 and rk==1 else "clear wrong" if f>=.75 else "ambiguous, reported listed" if rk else "ambiguous, reported missing"; st[cl]=st.get(cl,0)+1
    if cl=="ambiguous, reported listed": print(x["id"],"valid",x["n_valid"],"rank",rk,"|",x["reported"],"\n    ",[(q["smiles"],q["votes"]) for q in c[:4]])
print(st)
