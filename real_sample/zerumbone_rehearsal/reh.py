"""Rehearsal: simulated zerumbone sample (E,E,E) measured by the loop, candidates with (b6) or without (b5) zerumbone."""
import sys,json,os,io,shutil,contextlib,time
ROOT=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..')
sys.path.insert(0,ROOT+'/real_sample'); sys.path.insert(0,ROOT+'/chefnmr2_ten_cases/code')
import numpy as np, multiprocessing as mp
import real_sample as R, test_real_sample as TT, engine as En, selexp, seltocsy
from rdkit import Chem
Z=Chem.MolToSmiles(Chem.MolFromSmiles("C/C1=C\\CC(C)(C)/C=C/C(=O)/C(C)=C/CC1"))
def run(a):
    base,i,snr=a; t0=time.time(); R._STATE.clear(); s=f"run/s_{base}_{snr:g}_{i}"; shutil.rmtree(s,ignore_errors=True); os.makedirs(s)
    for f in os.listdir(f"run/{base}"):
        if f.startswith("library"): os.symlink(os.path.abspath(f"run/{base}/{f}"),f"{s}/{f}")
    S6=R.load("run/b6"); case6=S6["case"]; ci=[j for j,h in enumerate(case6["candidates"]) if Chem.MolToSmiles(Chem.MolFromSmiles(h["smiles"]))==Z][0]
    rng=np.random.default_rng([77,i]); need={x.target for L in S6["lib"].values() for x in L.exps}
    Q=[]
    for j in range(200):
        Q.append(En.draw("sample",case6,S6["cons"],S6["alts"],ci,9000+i+1000*j,1)); m=len(need-set(Q[-1].peak.tolist()))
        if m==0: break
    d=Q[-1]; sim=seltocsy.Simulator({**case6,"experiments":{"selective_bw_Hz":30.0}}); log=io.StringIO(); steps=[]; bad=False; kind="?"
    with contextlib.redirect_stdout(log):
        TT.record(case6,d,S6["lib"]["tocsy"],None,8,snr,rng,f"{s}/h1",sim,True)
        R.main(["init",s,f"run/{'case6' if base=='b6' else 'case5'}.json","--h1",f"{s}/h1","--mhz", "599.86", "--no-add-scans"])
        for st in range(12):
            S=R.load(s); res=R.update(S,1); bad=any(x["fit"]<=R.BAD for x in S["spectra"])
            if bad: break
            kind,rows=R.suggest(S,res[0],res[2],1,seed=i)
            if not rows: break
            g,b,t,e,ns=rows[0]; x=S["lib"][kind].exps[e]; f=f"{s}/e{st}"; TT.record(case6,d,S["lib"][kind],x,int(ns),snr,rng,f,sim)
            try: R.main(["add",s,f,"--kind",kind,"--ppm",str(x.ppm),"--mix",f"{x.delay_s*1000:g}","--workers","1"])
            except SystemExit as err: bad=str(err); break
            steps.append([kind,round(float(x.ppm),2),round(x.delay_s*1000),int(ns),round(t/60,2)])
        S=R.load(s); P,c,_,h=R.update(S,1)
    open(f"{s}/log.txt","w").write(log.getvalue()); smi=[q["smiles"] for q in S["cons"]]; k=int(c.argmax())
    hc=[[float(p[S["cls"]==q].sum()) for q in range(len(c))] for p in h]
    r={"base":base,"i":i,"snr":snr,"bad":bad,"end":kind,"best":smi[k],"p":round(float(c.max()),4),"p_full":round(float(P.max()),4),"best_full":S["case"]["candidates"][int(P.argmax())]["name"],"truth_full":case6["candidates"][ci]["name"],"steps":steps,"hist":np.round(hc,3).tolist(),"fits":[x["fit"] for x in S["spectra"]],"wall":round(time.time()-t0)}
    return r
if __name__=="__main__":
    n0,n1=int(sys.argv[1]),int(sys.argv[2]); J=[(b,i,s) for i in range(n0,n1) for s in (1000.,100.) for b in ("b6","b5")]
    with mp.get_context("fork").Pool(4) as p, open("run/reh.jsonl","a") as f:
        for r in p.imap_unordered(run,J,chunksize=1): print(r["base"],r["i"],r["snr"],r["best"],r["p"],r["p_full"],r["best_full"],r["truth_full"],r["bad"],len(r["steps"]),r["wall"],flush=True); f.write(json.dumps(r)+"\n"); f.flush()
