"""Repeat the ten-case loop (assignment averaged over 40 plausible ones, sample follows another plausible one, every experiment once) with independent parameter libraries.
Samples and noise seeds are those of run_case.py; only the prediction draws change. L=0 repeats the stored runs."""
import os, sys, json, time
R=os.environ.get("SBD") or os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")); sys.path.insert(0, R+"/chefnmr2_ten_cases/code"); os.environ["SBD"]=R
import engine as En, numpy as np, multiprocessing as mp
D=En.D; D.ADD_SCANS=False
OUT=sys.argv[1]; Ls=[int(x) for x in sys.argv[2].split(",")]; cases=sys.argv[3:]; KT,KN=4000,1600; ctx=mp.get_context("fork")
for L in Ls:
    for d in cases:
        f=f"{OUT}/{d}_L{L}.json"
        if os.path.exists(f): continue
        t0=time.time(); c=json.load(open(f"{R}/chefnmr2_ten_cases/cases/{d}/case.json")); case,cons,alts=c["case"],c["constitutions"],c["alternatives"]
        J=json.load(open(f"{R}/chefnmr2_ten_cases/cases/{d}/runs.json")); prior=np.array([h["prior"] for h in case["candidates"]]); prior=prior/prior.sum(); tr=case["truth"]["candidate"]
        cls=np.array([x["constitution"] for x in case["candidates"]]); reps=[int(np.flatnonzero(cls==k)[0]) for k in range(cls.max()+1)]
        n=max(r["sample"] for r in J["runs"] if r["mode"]=="known")+1; ids=[next(r["truth"] for r in J["runs"] if r["mode"]=="known" and r["sample"]==q) for q in range(n)]
        off=10_000_000*L
        with ctx.Pool(4) as pool:
            def go(what,ii,K):
                r=pool.map(En.job,[(what,case,cons,alts,i,list(range(off+a,off+min(K,a+25))),True) for i in ii for a in range(0,K,25)],chunksize=1); k=len(range(0,K,25))
                return np.array([np.concatenate(r[i:i+k]) for i in range(0,len(r),k)]).astype(float)
            T,N=go("tocsy",reps,KT),go("noesy",range(len(cls)),KN)
            S=np.concatenate(pool.map(En.job,[("sample",case,cons,alts,i,[q],True) for q,i in enumerate(ids)],chunksize=2)).astype(float)
        t1=time.time(); g={"case":case,"cls":cls,"prior":prior,"muT":T,"muN":N}; out=[]
        with ctx.Pool(4,initializer=En.init,initargs=(g,)) as pool:
            for snr in En.SNRS:
                t2=time.time()
                r=pool.map(En.run1,[(S[q],i,snr,1000+q) for q,i in enumerate(ids)],chunksize=2)
                out+=[{"snr":snr,"sample":q,"truth":int(ci),"p":[float(x) for x in (h[-1]["p"] if h else prior)],"time_s":float(h[-1]["time_s"]) if h else 0.,"exps":[s["experiment"] for s in h]} for q,(ci,_,h,n1) in enumerate(r)]; print(d,L,snr,f"{time.time()-t2:.0f} s, library {t1-t0:.0f} s",flush=True)
        json.dump({"case":d,"L":L,"cls":cls.tolist(),"truth":tr,"runs":out},open(f,"w")); print(d,L,f"library {t1-t0:.0f} s, all {time.time()-t0:.0f} s",flush=True)
