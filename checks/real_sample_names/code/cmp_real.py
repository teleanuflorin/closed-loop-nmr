"""Old against corrected program on the same samples (correct names), the document ../comparison.txt.

    python3 cmp_real.py [folder with results_old_1000.jsonl and so on]      (default: ../results)
"""
import json,os,sys,numpy as np
R=sys.argv[1] if len(sys.argv)>1 else os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","results"); rng=np.random.default_rng(0)
for s in (1000,100):
    X={v:{(r["case"],r["sample"]):r for r in map(json.loads,open(f"{R}/results_{v}_{s}.jsonl"))} for v in ("old","new")}
    ok=lambda r:r["empty_peaks"]==0
    K=sorted(k for k in X["old"] if k in X["new"] and ok(X["old"][k]) and ok(X["new"][k])); print(f"SNR {s}: {len(K)} samples in both (left out, no C-H proton at a selected peak: {len(set(X['old'])&set(X['new']))-len(K)})")
    def cat(r,f): return "misfit" if r["misfit"] else r[f]
    for f in ("structure","full"):
        T={v:{c:sum(cat(X[v][k],f)==c for k in K) for c in ("right","open","misfit","wrong")} for v in X}; print("  ",f,T)
        for c in ("right","wrong","misfit"):
            d=np.array([(cat(X["new"][k],f)==c)*1-(cat(X["old"][k],f)==c)*1 for k in K]); b=[d[rng.integers(len(d),size=len(d))].mean() for _ in range(4000)]; print(f"      {c}: change {100*d.mean():+.1f} points ({100*np.percentile(b,2.5):+.1f} to {100*np.percentile(b,97.5):+.1f}); only corrected {int((d>0).sum())}, only old {int((d<0).sum())}")
    print("   spectra per sample",{v:round(float(np.mean([X[v][k]["n"] for k in K])),2) for v in X},"median fit",{v:round(float(np.median([q for k in K for q in X[v][k]["fits"]])),3) for v in X},"fit below 0.05, %",{v:round(100*float(np.mean([q<=.05 for k in K for q in X[v][k]["fits"]])),1) for v in X})
    print("   wrong full structure:",{v:[k for k in K if X[v][k]["full"]=="wrong"] for v in X})
