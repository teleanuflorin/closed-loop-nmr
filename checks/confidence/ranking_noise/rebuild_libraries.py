"""Rebuild the prediction libraries of the ten cases (same seeds as run_case.py), predictions only."""
import sys,json,time,os
import numpy as np, multiprocessing as mp
SBD=os.environ.get("SBD", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")); sys.path.insert(0,SBD+"/chefnmr2_ten_cases/code")
import engine as En
aw=int(sys.argv[1])
O=["NMRexp-480","SpecTeach-190","NMRexp-462","NMRShiftDB2-289","NMRShiftDB2-247","NMRexp-110","NMRShiftDB2-204","NMRShiftDB2-257","NMRexp-056","NMRShiftDB2-064"]
if __name__=="__main__":
    ctx=mp.get_context("fork")
    for cid in O:
        f=os.environ.get("EIG", "eig") + f"/{cid}_{aw}.npz"
        if os.path.exists(f): continue
        c=json.load(open(f"{SBD}/chefnmr2_ten_cases/cases/{cid}/case.json")); t=time.time()
        with ctx.Pool(4) as pool: cls,T,N,go=En.library(pool,4,c["case"],c["constitutions"],c["alternatives"],4000 if aw else 1000,1600,aw)
        np.savez(f,cls=cls,T=T,N=N); print(cid,T.shape,N.shape,round(time.time()-t),"s",flush=True)
