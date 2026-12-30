import json,glob,sys,numpy as np
D=sys.argv[1]; R=[]
for f in sorted(glob.glob(D+"/*.json")):
    J=json.load(open(f)); cls=np.array(J["cls"]); t=J["truth"]; tc=cls[t]; res=[]
    for r in range(len(J["snr"])):
        pc=[];lo=[];eT=[];eN=[]
        for l in J["libs"]:
            lm,lc,p,a,b=l[r]; p=np.array(p); pc.append([p[cls==k].sum() for k in range(cls.max()+1)]); lc=np.array(lc); lo.append(lc[tc]-np.delete(lc,tc).max()); eT.append(a[tc]); eN.append(b[t])
        pc=np.array(pc); a=np.where(pc.max(1)>=.99,pc.argmax(1),-1); lo=np.array(lo); n=J["n"][r]
        res.append((J["snr"][r],np.std(lo,ddof=1),lo.max()-lo.min(),np.std(np.clip(lo,-7,7),ddof=1),*[(x==tc) for x in a],*[(x>=0)&(x!=tc) for x in a],eT[0] if n[0] else np.nan,eN[0] if n[1]>n[0] else np.nan,np.median(np.abs(lo))))
    x=np.array(res,float); R.append(x); q=lambda x:f"SD med {np.median(x[:,1]):.2f}, SD of odds capped at 7 nats {np.median(x[:,3]):.2f}, median |odds| {np.median(x[:,-1]):.1f}, SD>1 {100*np.mean(x[:,1]>1):.0f}%, right by lib {100*x[:,4:9].mean(0)} wrong {100*x[:,9:14].mean(0)}, accepted by lib0 & then undecided elsewhere {100*(1-x[x[:,4]>0][:,5:9].mean()):.1f}%, ESS T med {np.nanmedian(x[:,14]):.0f} <10 {100*np.mean(x[~np.isnan(x[:,14]),14]<10):.0f}%, ESS N med {np.nanmedian(x[:,15]):.0f} <10 {100*np.mean(x[~np.isnan(x[:,15]),15]<10):.0f}%"
    print(J["case"],q(x))
x=np.concatenate(R); print("ALL",len(x),q(x))
