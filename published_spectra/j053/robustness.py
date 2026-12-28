"""Harder checks on the saved particles: whole-spectrum failure, calibration on synthetic data, fit per epimer."""
import json
import numpy as np
import bayes_update as B
R = json.load(open(f"{B.HERE}/results.json")); z = np.load(f"{B.HERE}/particles.npz"); obs = R["observed"]
P = [json.loads(s) for s in z["preds"]]; cand, ep = z["cand"], z["ep"]; seven = cand == "7-OH"
SP = ["COSY", "HMBC", "NOESY"]; S = dict(COSY=B.S_COSY, HMBC=B.S_HMBC, NOESY=B.S_NOE)
keys = {s: list(obs[s]) for s in SP}
pred = {s: np.log(np.hypot(np.array([[p[s][k] for k in keys[s]] for p in P]), np.array([obs[s][k][1] for k in keys[s]]))) for s in SP}
sd = {s: np.array([np.hypot(S[s], obs[s][k][2] if len(obs[s][k]) > 2 else 0) for k in keys[s]]) for s in SP}

def like(y, s, fail):       # y: ln ratios; returns likelihood per particle, with a chance `fail` that the whole spectrum misleads
    n = np.exp(-((y - pred[s]) / sd[s]) ** 2 / 2) / (sd[s] * np.sqrt(2 * np.pi)); u = 1 / B.LNRANGE
    return (1 - fail) * (0.95 * n + 0.05 * u).prod(1) + fail * u ** len(y)

def lnbf(ys, fail=0.05, skip=None):
    L = np.ones(len(P))
    for s in ys: L = L * like(ys[s], s, fail)
    if skip is not None: L[skip] = np.nan
    return float(np.log(np.nanmean(L[seven])) - np.log(np.nanmean(L[~seven])))

y = {s: np.log([obs[s][k][0] for k in keys[s]]) for s in SP}
assert abs(lnbf(y, 0) - R["steps"][-1]["ln_BF"]) < 1e-6
out = {"steps": [lnbf({s: y[s] for s in SP[:i]}) if i else 0.0 for i in range(4)], "alone": {s: lnbf({s: y[s]}) for s in SP}}
rng = np.random.default_rng(3); cal = {}
for c, m in (("6-OH", ~seven), ("7-OH", seven)):
    v = []
    for i in rng.choice(np.where(m)[0], 300):
        ys = {s: pred[s][i] + sd[s] * rng.standard_normal(len(sd[s])) for s in SP}
        v.append(lnbf(ys, skip=i) * (1 if c == "7-OH" else -1))
    v = np.array(v); cal[c] = {"correct": float((v > 0).mean()), "wrong_with_p>0.99": float((v < -np.log(99)).mean()), "p>0.99_right": float((v > np.log(99)).mean()), "median_lnBF": float(np.median(v))}
out["synthetic"] = cal
geo = json.load(open(f"{B.HERE}/geometry.json")); fit = {}
for c in ("6-OH", "7-OH"):
    for e in range(2):
        m = (cand == c) & (ep == e)
        fit[f"{c} epimer {e}" + (" (paper)" if geo[c][e]["is_paper"] else "")] = {f"{s} {k}": [round(float(t), 3) for t in (np.exp(y[s][j]), *np.exp(np.quantile(pred[s][m, j] + sd[s][j] * rng.standard_normal(m.sum()), [.05, .5, .95])))] for s in SP for j, k in enumerate(keys[s])}
out["obs_lo_med_hi"] = fit
out["p7"] = {str(q): [1 / (1 + np.exp(-b) * (1 - q) / q) for b in out["steps"]] for q in (.5, .05)}
json.dump(out, open(f"{B.HERE}/robustness.json", "w"), indent=1); print(json.dumps(out))
