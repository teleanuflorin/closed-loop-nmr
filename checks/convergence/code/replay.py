
"""Replay the stored measurements (assignment known, samples of the reported structure) with independent parameter libraries.
Library 0 = the stored study (draw seeds 0..K-1); libraries 1..4 = new seeds. Same data, same experiments; only the draws change."""
import os, sys, json, time, zlib
R=os.environ.get("SBD") or os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")); sys.path.insert(0, R+"/chefnmr2_ten_cases/code"); os.environ["SBD"]=R
import engine as En, numpy as np, multiprocessing as mp
D=En.D; selexp=En.selexp
OUT=sys.argv[1]; cases=sys.argv[2:]; KT,KN,NL=1000,1600,5
def lsm(x,ax): m=x.max(ax,keepdims=True); return (m+np.log(np.exp(x-m).sum(ax,keepdims=True))).squeeze(ax)
def replay(L, mus, runs, prior, cls, T, N):
    muT,muN=mus; nT=len(T.exps); lt={x.label():i for i,x in enumerate(T.exps)}; ln={x.label():i for i,x in enumerate(N.exps)}
    pc=np.array([prior[cls==k].sum() for k in range(cls.max()+1)]); out=[]
    for r in runs:
        n1=r["n_tocsy"]; s1=r["steps"][:n1]; s2=r["steps"][n1:]; ess=[]
        LT=np.zeros(muT.shape[:2]); LN=np.zeros(muN.shape[:2])
        sT,sN=T.noise_1scan(r["snr"]),N.noise_1scan(r["snr"])
        for s in s1:
            e=lt[s["experiment"]]; LT+=D.loglik(np.array(s["y"]),muT,T,e,sT[e]/np.sqrt(s["ns"]))
        for s in s2:
            e=ln[s["experiment"]]; LN+=D.loglik(np.array(s["y"]),muN,N,e,sN[e]/np.sqrt(s["ns"]))
        f=lambda x: 1/np.exp(2*(x-lsm(x,1)[:,None])).sum(1)
        eT,eN=f(LT),f(LN)
        lT=lsm(LT,1)-np.log(LT.shape[1]); lN=lsm(LN,1)-np.log(LN.shape[1])
        l=np.log(prior)+lT[cls]+lN; l-=l.max(); p=np.exp(l); p/=p.sum()
        lc=np.array([lsm(l[cls==k][None],1)[0] for k in range(cls.max()+1)])
        out.append((l.tolist(),lc.tolist(),p.tolist(),eT.tolist(),eN.tolist()))
    return out
if __name__=="__main__":
    ctx=mp.get_context("fork")
    with ctx.Pool(4) as pool:
        for d in cases:
            t0=time.time(); c=json.load(open(f"{R}/chefnmr2_ten_cases/cases/{d}/case.json")); case,cons,alts=c["case"],c["constitutions"],c["alternatives"]
            J=json.load(open(f"{R}/chefnmr2_ten_cases/cases/{d}/runs.json"))
            cls=np.array([x["constitution"] for x in case["candidates"]]); reps=[int(np.flatnonzero(cls==k)[0]) for k in range(cls.max()+1)]
            prior=np.array([h["prior"] for h in case["candidates"]]); prior=prior/prior.sum()
            runs=[r for r in J["runs"] if r["mode"]=="known" and r["reported"] and r["steps"] and "y" in r["steps"][0]]
            T=selexp.Library(D.sub(case,"tocsy")); N=selexp.Library(D.sub(case,"noesy")); T.model_abs=np.array([En.TRUNC[round(x.delay_s,3)] for x in T.exps])
            res=[]; keep={}
            for L in range(NL):
                off=0 if L==0 else 10_000_000*L
                def go(what,ids,K):
                    jobs=[(what,case,cons,alts,i,list(range(off+a,off+min(K,a+25))),False) for i in ids for a in range(0,K,25)]
                    r=pool.map(En.job,jobs,chunksize=1); k=len(range(0,K,25)); return np.array([np.concatenate(r[i:i+k]) for i in range(0,len(r),k)]).astype(float)
                mus=(go("tocsy",reps,KT),go("noesy",range(len(cls)),KN)); res.append(replay(L,mus,runs,prior,cls,T,N))
                print(d,L,f"{time.time()-t0:.0f} s",flush=True)
            json.dump({"case":d,"truth":J["truth"],"cls":cls.tolist(),"snr":[r["snr"] for r in runs],"sample":[r["sample"] for r in runs],"stored_p":[r["steps"][-1]["p"] for r in runs],"n":[(r["n_tocsy"],len(r["steps"])) for r in runs],"libs":res},open(f"{OUT}/{d}.json","w"))
