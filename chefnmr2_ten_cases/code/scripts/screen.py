import os; H = os.path.dirname(os.path.abspath(__file__)); W = os.environ.get("WORK", "work")      # WORK: folder with the ChefNMR2 clone, its checkpoints and all intermediate files
import json,random,sys
sys.path.insert(0,H)
from fast import *
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors as D
RDLogger.DisableLog("rdApp.*")
R=rows(); pool=[]
for x in R.values():
    m=Chem.AddHs(Chem.MolFromSmiles(x["smiles"])); n=m.GetNumAtoms()
    if x["set"] in("taxanes","known_natural_products","novel_natural_products"):
        if n<=80: pool.append((0,x["id"]))
        continue
    if "." in x["smiles"] or not 24<=n<=62: continue
    if D.CalcFractionCSP3(m)<.3 or len(x["h"])<7: continue
    pool.append((1,x["id"]))
random.seed(1); a=[i for p,i in pool if p==0]; b=[i for p,i in pool if p==1]; random.shuffle(b)
print(len(a),len(b),{s:sum(R[i]["set"]==s for i in b) for s in("nmrexp","nmrshiftdb2","specteach")},flush=True)
if len(sys.argv)>1: sys.exit()
first=["NMRShiftDB2-073","NMRShiftDB2-002","NMRShiftDB2-257","SpecTeach-190"]
order=first+b+a
import os
out=W+"/run/screen.jsonl"; done={json.loads(l)["id"] for l in open(out)} if os.path.exists(out) else set()
m=load(3,3)
for i in order:
    if i in done: continue
    try: r=run(m,R[i],12)
    except Exception as e: print(i,"ERR",e,flush=True); continue
    open(out,"a").write(json.dumps(r)+"\n")
    print(i,r["seconds"],r["n_valid"],[(c["smiles"],c["votes"]) for c in r["candidates"][:3]],"|",r["reported"],flush=True)
