"""Noise of the EIG ranking in the ten cases. Decisions of stored runs are replayed (same data, same updates, rebuilt library) and the ranking of the menu is repeated
with fresh imagined results (S = 150, as in the paper). python ten_eig.py <case> <aware 0|1> <out.jsonl>"""
import os,sys,json
os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); S0=os.environ.get("SBD", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")); sys.path[:0]=[S0+"/loop",S0+"/chefnmr2_ten_cases/code"]
import numpy as np, engine as En, selexp
D=En.D; H=D.dm.entropy_bits; cid,aw,out=sys.argv[1],int(sys.argv[2]),sys.argv[3]; NREP=60; NRUN=3
c=json.load(open(f"{S0}/chefnmr2_ten_cases/cases/{cid}/case.json"))["case"]; z=np.load(os.environ.get("EIG", "eig") + f"/{cid}_{aw}.npz"); cls=z["cls"]; prior=np.array([h["prior"] for h in c["candidates"]],float); prior/=prior.sum()
En.init({"case":c,"cls":cls,"prior":prior,"muT":z["T"].astype(float),"muN":z["N"].astype(float)}); g=D._G; T,N=g["T"],g["N"]; KE=D.EIG_K
def eigs(lib,mu,logW,snr,left,S,rng):
    """EIG for every (experiment, scans) of the menu with common random numbers; the estimator of design_multi.eig in single precision."""
    M,K,E,R=mu.shape; W=np.exp(logW-logW.max()); W/=W.sum(); idx=rng.choice(M*K,size=S,p=W.ravel()); Z=rng.standard_normal((S,R)).astype(np.float32); s1=lib.noise_1scan(snr); lw=logW.reshape(1,-1).astype(np.float32); h0=H(W.sum(1)); o=np.full((len(left),len(NS)),np.nan)
    for a,e in enumerate(left):
        f=mu[:,:,e].reshape(M*K,R).astype(np.float32); q=f*f
        for b,ns in enumerate(NS):
            v=(s1[e]**2/ns+lib.model_abs[e]**2+(lib.model_rel[e]**2)*q).astype(np.float32); iv=1/v; y=f[idx]+np.sqrt(v[idx])*Z
            l=-.5*((y*y)@iv.T-2*(y@(f*iv).T)+((q*iv).sum(1)+np.log(v).sum(1))); l[np.arange(S),idx]=-np.inf; l+=lw; l-=l.max(1,keepdims=True); p=np.exp(l).reshape(-1,M,K).sum(2).astype(float); p/=p.sum(1,keepdims=True); o[a,b]=h0-H(p).mean()
    return o
NS=list(c["ns"]); runs=json.load(open(f"{S0}/chefnmr2_ten_cases/cases/{cid}/runs.json"))["runs"]; fh=open(out,"a")
lab={k:[x.label() for x in l.exps] for k,l in (("T",T),("N",N))}
for snr in ([float(os.environ["SNR1"])] if os.environ.get("SNR1") else [1000.,100.,30.]):
    R=[r for r in runs if r["mode"]=="known" and r["snr"]==snr and r["reported"]][:NRUN]
    seen=set()
    for r in R:
        clock=0.0
        for kind,lib,mu,steps in (("T",T,g["muT"],r["steps"][:r["n_tocsy"]]),("N",N,g["muN"],r["steps"][r["n_tocsy"]:])):
            if kind=="T": p0=np.bincount(cls,prior)
            else: p0=np.array(r["steps"][r["n_tocsy"]-1]["p"]) if r["n_tocsy"] else prior
            M,K,E,_=mu.shape; logW=np.log(np.maximum(np.repeat(p0[:,None],K,1),1e-300)/K); left=list(range(E))
            for j,x in enumerate(steps[:3]):
                key=(kind,j,r["sample"] if (kind,j)!=("T",0) else -1); e=lab[kind].index(x["experiment"])
                if key not in seen:
                    seen.add(key); t=np.array([[lib.time_s(q,n) for n in NS] for q in left])/60; rng=np.random.default_rng([7,int(snr),r["sample"],j,kind=="N"])
                    G=np.array([eigs(lib,mu[:,:KE],logW[:,:KE],snr,left,150,rng) for _ in range(NREP)]); full=eigs(lib,mu,logW,snr,left,300,rng) if not aw or mu.shape[1]<=1600 else None
                    rate=(G/t).reshape(NREP,-1); A,B=rate[:NREP//2].mean(0),rate[NREP//2:].mean(0); ref=(A+B)/2; top=int(ref.argmax()); pick=rate.argmax(1); half=np.where(np.arange(NREP)<NREP//2,B[pick]/B.max(),A[pick]/A.max()); se=G.std(0,ddof=1).ravel(); gm=G.mean(0).ravel(); be=ref.reshape(len(left),-1).max(1); sb=np.sort(be)[::-1]
                    d=(rate-rate[:,[top]]).std(0,ddof=1); near=np.flatnonzero((ref>=.9*ref[top])&(np.arange(len(ref))!=top)); fr=(full/t).ravel() if full is not None else None
                    w=np.exp(logW-logW.max()); w/=w.sum(1,keepdims=True); ess=(1/(w**2).sum(1)); wm=np.exp(logW-logW.max()).sum(1); wm/=wm.sum()
                    fh.write(json.dumps({"case":cid,"aware":aw,"snr":snr,"kind":kind,"step":j,"sample":r["sample"],"entropy":float(H(wm)),"eig_top":float(gm[top]),"se_top":float(se[top]),"rate_top":float(ref[top]),"second_over_top":float(sb[1]/sb[0]) if len(sb)>1 else None,"n_within2":int((be>=.98*sb[0]).sum()),"n_within10":int((be>=.9*sb[0]).sum()),"n_exp":len(left),"diffse_near_median":float(np.median(d[near])/ref[top]) if len(near) else None,"n_picks":int(len(set((pick//len(NS)).tolist()))),"same_pick":float((pick//len(NS)==top//len(NS)).mean()),"regret_mean":float(1-half.mean()),"regret_max":float(1-half.min()),"rand_rate":float(be.mean()/sb[0]),"stored":x["experiment"],"stored_rel":float(ref.reshape(len(left),-1)[left.index(e)].max()/ref[top]),"best":lab[kind][left[top//len(NS)]],"fullK_pick_rel":float(np.mean(fr[pick])/fr.max()) if fr is not None else None,"fullK_eig_at_top":float(full.ravel()[top]) if full is not None else None,"ess_min_leading":float(ess[wm>.01].min()),"K":K})+"\n"); fh.flush()
                sn=lib.noise_1scan(snr)[e]/np.sqrt(x["ns"]); logW=logW+D.loglik(np.array(x["y"]),mu,lib,e,sn); logW-=logW.max(); left.remove(e); chk=np.abs(D.post(logW)-(np.array(x["p"]) if kind=="N" else np.bincount(cls,np.array(x["p"])))).max()
                if chk>1e-3: print(cid,snr,kind,j,"REPLAY DIFFERS",chk,flush=True)
print(cid,"done",flush=True)
