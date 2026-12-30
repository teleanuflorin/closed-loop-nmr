"""The names must not depend on which conformers are looked at together: named one at a time (as ring_shapes.py does) and all together (as gencase.py does)."""
import os,sys,json; H="/tmp/w/rs/new"; os.environ["SBD"]=H; os.environ["SHIFTTAB"]=H+"/real_sample/shift_table_1H.pkl"; sys.path[:0]=[H+"/real_sample",H+"/chefnmr2_ten_cases/code"]
import ring_shapes as RS, numpy as np; from rdkit import Chem; G=RS.G; tot=ex=0; bad=[]
for d in sorted(os.listdir("/tmp/w/full/cases")):
    f=f"/tmp/w/full/cases/{d}/case.json"
    if not os.path.exists(f): continue
    c=json.load(open(f))
    for h in c["case"]["candidates"]:
        con=c["constitutions"][h["constitution"]]; iso=next(i for i in G.isomers(Chem.MolFromSmiles(con["smiles"])) if Chem.MolToSmiles(i)==h["smiles"]); m,ids=RS.embed(iso,12,3); g=con["groups"]; n=iso.GetNumAtoms()
        a=Chem.Mol(m); ex+=G.same_names(a,ids,g,n)
        for k in ids:
            w=Chem.Mol(m,confId=k); j=w.GetConformer().GetId(); G.same_names(w,[j],g,n); tot+=1
            if np.abs(w.GetConformer(j).GetPositions()-a.GetConformer(k).GetPositions()).max()>1e-6: bad.append((d,h["name"],k))
print("shapes checked",tot,"exchanges",ex,"named differently one at a time:",len(bad),sorted({b[:2] for b in bad}))
