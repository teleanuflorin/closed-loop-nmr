"""HOSE-like 1H and 13C shift tables from nmrshiftdb2 (assigned spectra). Molecules are kept by InChIKey so they can be left out."""
import os; H = os.path.dirname(os.path.abspath(__file__)); W = os.environ.get("WORK", "work")      # WORK: folder with the ChefNMR2 clone, its checkpoints and all intermediate files
import re,sys,pickle,collections
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
from rdkit.Chem import rdFingerprintGenerator as G
import numpy as np
gen={r:G.GetMorganGenerator(radius=r,includeChirality=False) for r in range(5)}
def envs(m):
    """hash of every atom's environment, radius 0..4"""
    inv=[hash((a.GetAtomicNum(),a.GetTotalNumHs(),a.GetDegree(),a.GetFormalCharge(),a.GetIsAromatic(),a.IsInRing(),a.IsInRingSize(3),a.IsInRingSize(4),a.IsInRingSize(5),a.IsInRingSize(6)))&0xffffffff for a in m.GetAtoms()]
    # own refinement: iterative hashing with bond types, one identifier per atom and radius (Morgan duplicates removal would drop some)
    out=[inv]
    for r in range(4):
        p=out[-1]
        out.append([hash((p[a.GetIdx()],tuple(sorted((int(b.GetBondTypeAsDouble()*2),p[b.GetOtherAtomIdx(a.GetIdx())]) for b in a.GetBonds()))))&0xffffffffffff for a in m.GetAtoms()])
    return np.array(out).T
if __name__=="__main__":
    H,C=[],[]; keys=[]; nm=0; asg={}
    txt=open(W+"/nsd/n.sd",errors="replace").read().split("$$$$\n")
    for rec in txt:
        try:
            m=Chem.MolFromMolBlock(rec.split("M  END")[0]+"M  END\n",removeHs=False)
            if m is None: continue
            props=re.findall(r"> *<([^>]*)>[^\n]*\n(.*?)\n\n",rec,re.S)
            sp=[(k,v) for k,v in props if k.startswith("Spectrum 1H") or k.startswith("Spectrum 13C")]
            if not sp: continue
            full=m; heavy=[-1]*full.GetNumAtoms(); k=0
            for a in full.GetAtoms():
                if a.GetAtomicNum()>1: heavy[a.GetIdx()]=k;k+=1
            mm=Chem.RemoveAllHs(full); 
            if mm.GetNumAtoms()!=k: continue
            ik=Chem.MolToInchiKey(mm)[:14]; E=envs(mm); nm+=1
            for name,v in sp:
                iso="H" if "1H" in name else "C"
                per=collections.defaultdict(list)
                for s in v.split("|"):
                    q=s.split(";")
                    if len(q)<3: continue
                    try: ppm=float(q[0]); i=int(q[2])
                    except ValueError: continue
                    if iso=="H":
                        a=full.GetAtomWithIdx(i)
                        if a.GetAtomicNum()==1: a=a.GetNeighbors()[0]
                        if a.GetAtomicNum()!=6: continue
                        j=heavy[a.GetIdx()]
                        if not -1<ppm<12.5: continue
                    else:
                        if full.GetAtomWithIdx(i).GetAtomicNum()!=6: continue
                        j=heavy[i]
                    per[j].append(ppm)
                for j,pp in per.items(): (H if iso=="H" else C).append((ik,*E[j].tolist(),float(np.mean(pp))))
                asg.setdefault((ik,iso),[]).append((Chem.MolToSmiles(mm),{j:pp for j,pp in per.items()},[int(x) for x in mm.GetProp("_smilesAtomOutputOrder").strip("[], ").split(",") if x] if mm.HasProp("_smilesAtomOutputOrder") else None,mm.ToBinary()))
        except Exception as e: pass
    tab={}
    for iso,L in(("H",H),("C",C)):
        t=[collections.defaultdict(list) for _ in range(5)]
        for ik,*e,p in L:
            for r in range(5): t[r][e[r]].append((ik,p))
        tab[iso]=[dict(x) for x in t]
        print(iso,len(L),len({x[0] for x in L}),[len(x) for x in t])
    pickle.dump((tab,asg),open(W+"/nsd/tab.pkl","wb"))
