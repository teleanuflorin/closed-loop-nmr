"""Noise of the EIG estimate in the ester example (S=600, 48 draws per candidate): repeat step 1 with fresh imagined results."""
import os,sys
import numpy as np
os.environ["SPYNACH_NUMBA"]="0"; sys.path[:0]=[os.environ.get("SBD", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")),os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "ester_example")]; os.chdir(os.environ.get("SBD", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
import design_loop as L, seltocsy, esterloop as EL
for snr in (5.,2.):
    case=seltocsy.load_case("case_ethyl_butanoate.json"); case["noise"]["snr_1H_singlet_per_scan"]=snr; case=EL.prepare(case); lib=dict(np.load("results/library.npz")); mu=lib["mu"]; M,K,T,X,B=mu.shape
    s1=L.noise_model(case,seltocsy.Simulator(case)); sm=case["noise"]["model_error_per_bin"]; pr=np.array([.53,.47]); lw=np.log(np.repeat(pr[:,None]/K,K,1)); nsl=case["experiments"]["ns"]
    E=[(t,x,n) for t in range(T) for x in range(X) for n in nsl]; cost=np.array([L.exp_time(case,float(lib["mix_s"][x]),n)/60 for t,x,n in E]); off={t:np.abs(lib["bins"]-lib["targets_ppm"][t])>.06 for t in range(T)}; pm=pr
    sig=np.array([float((pm@mu[:,:,t,x].mean(1))[off[t]].max())/(s1/np.sqrt(n)) for t,x,n in E])
    def ev(S,seed):
        r=np.random.default_rng(seed); p=np.exp(lw); idx=r.choice(M*K,size=S,p=(p/p.sum()).ravel()); z=r.standard_normal((S,B)); return np.array([L.eig(lw,mu[:,:,t,x],s1/np.sqrt(n),sm,idx,z) for t,x,n in E])
    ref=np.mean([ev(6000,900+i) for i in range(4)],0); R=np.array([ev(600,i) for i in range(100)]); rate=R/cost; rr=ref/cost; o=np.argsort(-rr)
    se=R.std(0,ddof=1); top=o[0]; d=(rate-rate[:,[top]]).std(0,ddof=1)
    lab=lambda e:(round(float(lib["targets_ppm"][E[e][0]]),2),round(1000*float(lib["mix_s"][E[e][1]])),E[e][2])
    print("SNR",snr,"menu",len(E)); print("reference top:",[(lab(e),round(rr[e],3),"EIG %.4f SE %.4f"%(ref[e],se[e]),"rate SE %.1f%%"%(100*se[e]/ref[e]),"diff SE %.1f%%"%(100*d[e]/rr[top])) for e in o[:12]])
    print("SE over menu, bits: median %.4f max %.4f"%(np.median(se),se.max()),"; rel SE for entries within 10%% of best: median %.2f%% max %.2f%%"%tuple(100*f(se[rr>=.9*rr[top]]/ref[rr>=.9*rr[top]]) for f in(np.median,np.max)),"; n within 2%%/5%%/10%%: %s"%[int((rr>=q*rr[top]).sum()) for q in(.98,.95,.9)])
    plain=rate.argmax(1); tie=np.array([max((e for e in range(len(E)) if q[e]>=.98*q.max()),key=lambda e:sig[e]) for q in rate])
    for n,c in(("largest rate",plain),("with 2% tie-break",tie)):
        u,k=np.unique(c,return_counts=True); print(n,"picks:",[(lab(e),int(m)) for m,e in sorted(zip(k,u),reverse=True)],"true rate of pick / best: mean %.4f min %.4f"%((rr[c]/rr[top]).mean(),(rr[c]/rr[top]).min()))
