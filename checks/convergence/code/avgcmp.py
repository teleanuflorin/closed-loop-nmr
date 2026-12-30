"""Averaged assignments: stored runs against a repeat with new parameter draws. python avgcmp.py <folder> [repo]"""
import json,gzip,glob,sys,os,numpy as np
W=sys.argv[1]; R=sys.argv[2] if len(sys.argv)>2 else os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
K={}
A=R+"/checks/extra_tests/results/assignment.jsonl.gz"   # the old separate file, removed with the label fix; runs.json below holds the same runs
if os.path.exists(A):
    for l in gzip.open(A,"rt"):
        r=json.loads(l)
        if r["mode"]=="aware": K[(r["case"],r["snr"],r["sample"])]=(r["truth"],r["p"],r["min"])
for f in glob.glob(R+"/chefnmr2_ten_cases/cases/*/runs.json"):
    for r in json.load(open(f))["runs"]:
        if r["mode"]=="aware": K[(f.split("/")[-2],r["snr"],r["sample"])]=(r["truth"],r["steps"][-1]["p"] if r["steps"] else r["p0"],r["steps"][-1]["time_s"]/60 if r["steps"] else 0)
def out(P,cls,t):
    P=np.array(P,float); C=np.array([P[:,cls==k].sum(1) for k in range(cls.max()+1)]).T
    return np.where(C.max(1)>=.99,C.argmax(1),-1),np.where(P.max(1)>=.99,P.argmax(1),-1)
tot={}; rng=np.random.default_rng(0)
for f in sorted(glob.glob(W+"/*_L*.json")):
    X=json.load(open(f)); cls=np.array(X["cls"]); line=f"{X['case']:16s}L{X['L']}"
    for s in (1000.,100.,30.):
        r=[x for x in X["runs"] if x["snr"]==s]; o=[K[(X["case"],s,x["sample"])] for x in r]; t=np.array([x["truth"] for x in r]); assert all(a[0]==b for a,b in zip(o,t))
        a,fa=out([x["p"] for x in r],cls,t); b,fb=out([x[1] for x in o],cls,t); w=cls[t]; m=np.mean
        v=[m(b==w),m(a==w),m((b>=0)&(b!=w)),m((a>=0)&(a!=w)),m(fb==t),m(fa==t),m((fb>=0)&(fb!=t)),m((fa>=0)&(fa!=t)),m(a!=b),m((a!=b)&(a>=0)&(b>=0))]
        v=[100*x for x in v]+[np.median([x[2] for x in o]),np.median([x["time_s"] for x in r])/60]
        d=(a==w).astype(float)-(b==w); boot=100*np.array([d[rng.integers(len(d),size=len(d))].mean() for _ in range(2000)])
        e=((a>=0)&(a!=w)).astype(float)-((b>=0)&(b!=w)); be=100*np.array([e[rng.integers(len(e),size=len(e))].mean() for _ in range(2000)])
        tot.setdefault((X["L"],s),[]).append((v,boot,be)); line+=f" | {s:.0f}: right {v[0]:.0f}>{v[1]:.0f} wrong {v[2]:.1f}>{v[3]:.1f} full {v[4]:.0f}>{v[5]:.0f} w {v[6]:.1f}>{v[7]:.1f} chg {v[8]:.0f} opp {v[9]:.1f}"
    print(line)
for k,x in sorted(tot.items()):
    m=np.mean([v for v,_,_ in x],0); q=lambda j:np.percentile(np.mean([y[j] for y in x],0),[2.5,97.5]).round(1)
    print(k,len(x),f"right {m[0]:.2f}>{m[1]:.2f} change CI {q(1)} wrong {m[2]:.2f}>{m[3]:.2f} change CI {q(2)} full {m[4]:.1f}>{m[5]:.1f} full wrong {m[6]:.2f}>{m[7]:.2f} changed {m[8]:.1f} opposite {m[9]:.2f} geomean min {np.exp(np.mean([np.log(v[10]) for v,_,_ in x])):.2f}>{np.exp(np.mean([np.log(v[11]) for v,_,_ in x])):.2f}")
