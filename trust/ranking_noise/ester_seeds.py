import os,sys,collections
import numpy as np
os.environ["SPYNACH_NUMBA"]="0"; sys.path[:0]=[os.environ.get("SBD", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")),os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "ester_example")]; os.chdir(os.environ.get("SBD", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
import design_loop as L, seltocsy, esterloop as EL
case=EL.prepare(seltocsy.load_case("case_ethyl_butanoate.json")); case["noise"]["snr_1H_singlet_per_scan"]=5.; lib=dict(np.load("results/library.npz")); C=collections.Counter(); t=[]
for q in range(60):
    h=EL.run(case,lib,lib["truth"],np.random.default_rng(5000+q)); C[tuple((x["target_ppm"],x["mix_ms"],x["ns"]) for x in h[1:])]+=1; t.append(round(h[-1]["time_s"],1))
print(C,collections.Counter(t))
