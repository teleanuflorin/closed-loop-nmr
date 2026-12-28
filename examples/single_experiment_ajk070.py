"""How well does ONE selective experiment separate A from B (equal odds, simulated data)?  python single_experiment_ajk070.py [snr]
Truths are the test draws of the library (never among the particles). Needs results/ajk070/library.npz from design_multi.py.
Writes results/ajk070/single_snr<snr>.csv: per experiment and number of scans the time, mean information, share of runs decided right/wrong at 0.95."""
import csv, json, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "loop"))
import design_multi, selexp, seltocsy

Q = os.path.dirname(os.path.abspath(__file__))


def evaluate(snr, reps=4, seed=3):
    case = seltocsy.load_case(Q + "/case_ajk070.json"); lib = selexp.Library(case)
    d = np.load(Q + "/results/ajk070/library.npz"); mu, test = d["mu"], d["test"]
    s1, rng, rows = lib.noise_1scan(snr), np.random.default_rng(seed), []
    K = mu.shape[1]
    for e, x in enumerate(lib.exps):
        for ns in case["ns"][1:]:
            sn = s1[e] / np.sqrt(ns); pt = []
            for c in (0, 1):
                y = np.repeat(test[c][:, e], reps, 0); y = y + sn * rng.standard_normal(y.shape)
                l = np.stack([np.logaddexp.reduce(selexp.loglik(y, mu[k][:, e], sn, lib.model_abs[e], lib.model_rel[e]), 1) - np.log(K) for k in (0, 1)])
                p = np.exp(l - np.logaddexp(l[0], l[1])); pt.append(p[c])
            p = np.concatenate(pt)
            rows.append({"kind": x.kind, "experiment": x.label(), "ns": ns, "minutes": round(lib.time_s(e, ns) / 60, 1),
                         "bits": round(float(1 + np.mean(np.log2(np.maximum(p, 1e-12)))), 3), "right": round(float((p > .95).mean()), 3), "wrong": round(float((p < .05).mean()), 3)})
    return rows


def pair(snr, a, b, stress=False, reps=4, seed=4):
    """Two experiments (label, ns) used together, same couplings and geometry in both. stress: truths from design_multi.stressed()."""
    case = seltocsy.load_case(Q + "/case_ajk070.json"); lib = selexp.Library(case)
    d = np.load(Q + "/results/ajk070/library.npz"); mu, test = d["mu"], d["test"]
    if stress:
        w = design_multi.stressed(case); test = np.array([design_multi._draws((w, c, [[77, c, k] for k in range(60)])) for c in (0, 1)])
    lab = [x.label() for x in lib.exps]; use = [(lab.index(l), ns) for l, ns in (a, b)]
    s1, rng, pt = lib.noise_1scan(snr), np.random.default_rng(seed), []
    for c in (0, 1):
        L = 0
        for e, ns in use:
            sn = s1[e] / np.sqrt(ns); y = np.repeat(test[c][:, e], reps, 0); y = y + sn * rng.standard_normal(y.shape)
            L = L + np.stack([selexp.loglik(y, mu[k][:, e], sn, lib.model_abs[e], lib.model_rel[e]) for k in (0, 1)])
        l = np.logaddexp.reduce(L, 2); pt.append(np.exp(l[c] - np.logaddexp(l[0], l[1])))
    p = np.concatenate(pt)
    return {"snr": snr, "stress": stress, "experiments": [a, b], "minutes": round(sum(lib.time_s(e, n) for e, n in use) / 60, 1),
            "right": round(float((p > .95).mean()), 3), "wrong": round(float((p < .05).mean()), 3), "median_p_true": round(float(np.median(p)), 4)}


if __name__ == "__main__":
    snr = float(sys.argv[1]) if len(sys.argv) > 1 else 40.0
    rows = evaluate(snr)
    with open(f"{Q}/results/ajk070/single_snr{snr:g}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0])); w.writeheader(); w.writerows(rows)
    for T in (5, 15, 60, 240, 900):
        print(f"--- best per kind within {T} min")
        for k in ("noesy", "hmbc", "hsqc", "tocsy"):
            q = [r for r in rows if r["kind"] == k and r["minutes"] <= T]
            if q: print("  ", max(q, key=lambda r: r["bits"]))
    H, N = "sel-HMBC 1H 8.6754 ppm, 62.5 ms, t1 4 ms", "sel-NOESY 1H 6.7761 ppm, 800 ms"
    out = [pair(snr, (H, n), (N, n), st) for n in (32, 128, 512, 2048) for st in (False, True)]
    json.dump(out, open(f"{Q}/results/ajk070/pair_snr{snr:g}.json", "w"), indent=1)
    print("--- both together"); [print("  ", o) for o in out]
