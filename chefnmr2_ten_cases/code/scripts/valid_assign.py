import os; H = os.path.dirname(os.path.abspath(__file__)); W = os.environ.get("WORK", "work")      # WORK: folder with the ChefNMR2 clone, its checkpoints and all intermediate files
import sys,json,pickle,numpy as np; sys.path[:0]=[os.path.join(H,".."),H]
import gencase as G; from rdkit import Chem
tab,asg=pickle.load(open(W+"/nsd/tab.pkl","rb"))
R=[json.loads(l) for l in open(W+"/chefnmr2/data/nmrshiftdb2.jsonl")]
n=ok=0; tot=okr=0; mols=perfect=0; ensok=0
for r in R[:140]:
    m=Chem.MolFromSmiles(G.flat(r["smiles"])); k=G.key(r["smiles"])
    if len(r["h"])<7 or (k,"H") not in asg: continue
    best=None
    for smi,per,_,b in asg[(k,"H")]:
        d=Chem.Mol(b); Chem.SanitizeMol(d); Chem.RemoveStereochemistry(d); mt=m.GetSubstructMatch(d)
        if len(mt)!=m.GetNumAtoms(): continue
        t={mt[i]:v for i,v in per.items()}
        if best is None or len(t)>len(best): best=t
    if not best: continue
    U=G.units(m); peaks=[(float(a),int(round(b)),c) for a,b,c in r["h"]]; pred=G.predict_H(m,{k})
    try: a,cost=G.assign(m,U,peaks,pred)
    except Exception as e: print(r["id"],e); continue
    rng=np.random.default_rng(0); ens=[G.assign(m,U,peaks,pred,rng)[0] for _ in range(8)]
    good=0;cnt=0
    for ui,(u,p) in enumerate(zip(U,a)):
        t=[x for c in u["C"] if c in best for x in best[c]]
        if not t: continue
        near=lambda q: min(abs(peaks[q][0]-x) for x in t)<.03
        if min(min(abs(q[0]-x) for q in peaks) for x in t)>.03: continue
        cnt+=1; good+=near(p); ensok+=np.mean([near(e[ui]) for e in ens])
    n+=cnt; ok+=good
    if cnt: mols+=1; perfect+=good==cnt
print("units",n,"right",round(ok/n,3),"| perturbed assignments right",round(ensok/n,3),"| molecules",mols,"all right",perfect)
