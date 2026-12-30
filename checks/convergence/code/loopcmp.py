import json,sys,glob,os,numpy as np
import os
W=sys.argv[1]; R=(sys.argv[2] if len(sys.argv)>2 else os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")))+"/chefnmr2_ten_cases/cases/"
tot={}
def st(P,cls,t):
    c=np.array([[p[cls==k].sum() for k in range(cls.max()+1)] for p in P]); a=np.where(c.max(1)>=.99,c.argmax(1),-1); w=cls[t]
    f=np.where(P.max(1)>=.99,P.argmax(1),-1); return a,w,f
for d in sorted(x for x in os.listdir(R) if os.path.isdir(R+x)):
    J=json.load(open(R+d+"/runs.json")); K={(r["snr"],r["sample"]):r for r in J["runs"] if r["mode"]=="known"}
    for f in sorted(glob.glob(f"{W}/{d}_L*.json")):
        X=json.load(open(f)); cls=np.array(X["cls"]); L=X["L"]; line=f"{d:16s}L{L} "
        for snr in (1000,100,30):
            r=[x for x in X["runs"] if x["snr"]==snr]; o=[K[(snr,x["sample"])] for x in r]; t=np.array([x["truth"] for x in r])
            P=np.array([x["p"] for x in r]); Q=np.array([(x["steps"][-1]["p"] if x["steps"] else x["p0"]) for x in o])
            a,w,fa=st(P,cls,t); b,_,fb=st(Q,cls,t); same=np.mean(a==b)*100; dif=np.sum((a!=b)&(a>=0)&(b>=0))
            v=[np.mean(b==w)*100,np.mean(a==w)*100,np.mean((b>=0)&(b!=w))*100,np.mean((a>=0)&(a!=w))*100,np.mean(fb==t)*100,np.mean(fa==t)*100,np.mean((fb>=0)&(fb!=t))*100,np.mean((fa>=0)&(fa!=t))*100,100-same,dif/len(a)*100,np.median([x["steps"][-1]["time_s"] if x["steps"] else 0 for x in o])/60,np.median([x["time_s"] for x in r])/60]
            tot.setdefault((L,snr),[]).append(v); line+=f"| {snr}: right {v[0]:.0f}>{v[1]:.0f} wrong {v[2]:.1f}>{v[3]:.1f} full {v[4]:.0f}>{v[5]:.0f} w {v[6]:.1f}>{v[7]:.1f} changed {v[8]:.1f} opp {v[9]:.1f} med {v[10]:.2f}>{v[11]:.2f} "
        print(line)
print("\nMEANS over cases: stored > new: right, wrong, full right, full wrong, % runs with another outcome, % with a different accepted structure, geo-mean median min")
for k,v in sorted(tot.items()): v=np.array(v); m=v.mean(0); g=np.exp(np.log(v[:,10:]).mean(0)); print(k,"cases",len(v),f"right {m[0]:.1f}>{m[1]:.1f} wrong {m[2]:.2f}>{m[3]:.2f} full {m[4]:.1f}>{m[5]:.1f} full wrong {m[6]:.2f}>{m[7]:.2f} changed {m[8]:.1f} opposite {m[9]:.2f} min {g[0]:.2f}>{g[1]:.2f}")
