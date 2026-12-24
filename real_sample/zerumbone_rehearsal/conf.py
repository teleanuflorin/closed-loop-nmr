"""After each decided run: three confirmation NOESY scans fixed in advance (peaks not yet selected by NOESY first, 400 ms, 32 scans)."""
import sys,json,os,io,contextlib
from reh import *
def go(r):
    base,i,snr=r["base"],r["i"],r["snr"]; s=f"run/s_{base}_{snr:g}_{i}"; R._STATE.clear()
    S6=R.load("run/b6"); case6=S6["case"]; ci=[j for j,h in enumerate(case6["candidates"]) if Chem.MolToSmiles(Chem.MolFromSmiles(h["smiles"]))==Z][0]
    need={x.target for L in S6["lib"].values() for x in L.exps}
    for j in range(200):
        d=En.draw("sample",case6,S6["cons"],S6["alts"],ci,9000+i+1000*j,1)
        if not need-set(d.peak.tolist()): break
    rng=np.random.default_rng([78,i]); sim=seltocsy.Simulator({**case6,"experiments":{"selective_bw_Hz":30.0}})
    S=R.load(s); L=S["lib"]["noesy"]; n=[x["target"] for x in S["spectra"] if x["kind"]=="noesy"]; done={(x["target"],x["mix"]) for x in S["spectra"] if x["kind"]=="noesy"}
    ex=[x for x in L.exps if abs(x.delay_s-.4)<1e-6 and (x.target,400) not in done]; ex.sort(key=lambda x:(n.count(x.target),-x.ppm)); out=[]
    with contextlib.redirect_stdout(io.StringIO()):
        for q,x in enumerate(ex[:3]):
            f=f"{s}/c{q}"; TT.record(case6,d,L,x,32,snr,rng,f,sim)
            try: R.main(["add",s,f,"--kind","noesy","--ppm",str(x.ppm),"--mix","400","--workers","1"])
            except SystemExit as e: out.append(str(e)[:60])
        S=R.load(s); P,c,_,h=R.update(S,1)
    k=int(c.argmax()); return {"base":base,"i":i,"snr":snr,"before":[r["best"],r["p"]],"after":[S["cons"][k]["smiles"],round(float(c[k]),4)],"fits":[x["fit"] for x in S["spectra"][-3:]],"err":out,"n":len(S["spectra"])}
if __name__=="__main__":
    J=[r for r in map(json.loads,open("run/reh.jsonl")) if r["p"]>=.99 and not r["bad"]]
    with mp.get_context("fork").Pool(4) as p, open("run/conf.jsonl","w") as f:
        for r in p.imap_unordered(go,J,chunksize=1): print(r,flush=True); f.write(json.dumps(r)+"\n"); f.flush()
