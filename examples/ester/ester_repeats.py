"""Table S2 rows for the two esters with the choices of the worked example (>= NS_MIN scans, tie-break).
   python repeats.py <sbd dir> <snr> <n adaptive> <n random>"""
import json, os, sys
import numpy as np
root = os.path.abspath(sys.argv[1]); sys.path.insert(0, root + "/loop"); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.chdir(root + "/examples"); os.environ.setdefault("SPYNACH_NUMBA", "0")
import design_loop as L, seltocsy, esterloop as EL
snr, na, nr = float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
case = EL.prepare(seltocsy.load_case("case_ethyl_butanoate.json")); case["noise"]["snr_1H_singlet_per_scan"] = snr
lib = dict(np.load("results/library.npz")); mu = lib["mu"]; M, K, T, X, B = mu.shape
s1 = L.noise_model(case, seltocsy.Simulator(case)); sm = case["noise"]["model_error_per_bin"]
ns = case["experiments"]["ns"]; pr = np.array([c["prior"] for c in case["candidates"]], float); pr /= pr.sum()
tr = case["truth"]["candidate"]; bud = case["design"]["time_budget_s"]
def rand(seed):
    r = np.random.default_rng(seed); lw = np.log(np.repeat(pr[:, None] / K, K, 1)); t = n = 0; p = pr
    while p.max() < .99 and t < bud:
        i, j, k = r.integers(T), r.integers(X), ns[r.integers(len(ns))]; s = s1 / np.sqrt(k)
        y = lib["truth"][i, j] + s * r.standard_normal(B)
        lw = lw + L.loglik(y[None], mu[:, :, i, j].reshape(M * K, B), s ** 2 + sm ** 2).reshape(M, K)
        lw -= lw.max(); p = np.exp(lw).sum(1); p /= p.sum(); t += L.exp_time(case, float(lib["mix_s"][j]), k); n += 1
    return t / 60, n, p
def stat(x):
    t = np.array([a[0] for a in x]); d = np.array([a[2].max() >= .99 for a in x]); ok = np.array([a[2].argmax() == tr for a in x])
    return dict(n=len(x), right=round(100 * float((d & ok).mean()), 1), wrong=round(100 * float((d & ~ok).mean()), 1),
                median_min=round(float(np.median(t)), 2), p90_min=round(float(np.percentile(t, 90)), 2),
                median_steps=float(np.median([a[1] for a in x])))
ad = []
for q in range(na):
    h = EL.run(case, lib, lib["truth"], np.random.default_rng(5000 + q))[-1]
    ad.append((h["time_s"] / 60, h["step"], np.array(h["posterior"])))
steps = {(round(h[1]), ) for h in ad}
print(json.dumps({"snr": snr, "ns_min": EL.NS_MIN, "adaptive": stat(ad), "random": stat([rand(q) for q in range(nr)]),
                  "adaptive_steps": sorted({h[1] for h in ad}), "adaptive_times": sorted({round(h[0] * 60) for h in ad})}))
