"""The loop of design_loop.run with the two choices made for the worked example of the main text:
at least NS_MIN scans in every experiment, and, among experiments within MARGIN of the best rate,
the one whose expected transferred signal is largest, so that a chemist can check the peak by eye.
Importing module: design_loop must be importable (run from the spynach_bayes_design directory)."""
import os
import numpy as np
import design_loop as L, seltocsy

NS_MIN = int(os.environ.get("NS_MIN", 8))
MARGIN = float(os.environ.get("TIE_MARGIN", 0.02))


def prepare(case):
    """The menu of the worked example: at least NS_MIN scans."""
    case["experiments"]["ns"] = [n for n in case["experiments"]["ns"] if n >= NS_MIN] or [NS_MIN]
    return case


def run(case, lib, truth_spec, rng, verbose=False, log_rows=None, margin=None):
    """design_loop.run with the tie-break. Returns the same history."""
    margin = MARGIN if margin is None else margin
    mu = lib["mu"]; M, K, T, X, B = mu.shape
    mix_s, ns_list = lib["mix_s"], case["experiments"]["ns"]
    bins = np.asarray(lib["bins"], float); tgs = [float(t) for t in lib["targets_ppm"]]
    sim = seltocsy.Simulator(case); s1 = L.noise_model(case, sim)
    s_model = case["noise"]["model_error_per_bin"]
    priors = np.array([c["prior"] for c in case["candidates"]], float)
    logW = np.log(np.repeat(priors[:, None] / priors.sum() / K, K, axis=1))
    S = case["design"]["eig_outer_samples"]
    stop, budget = case["design"]["stop_posterior"], case["design"]["time_budget_s"]
    history = [{"step": 0, "time_s": 0.0, "posterior": (np.exp(logW).sum(1) / np.exp(logW).sum()).tolist()}]
    clock, step = 0.0, 0
    while True:
        p = np.exp(logW - logW.max()); p /= p.sum(); pm = p.sum(1)
        if pm.max() >= stop or clock >= budget:
            break
        step += 1
        idx = rng.choice(M * K, size=S, p=p.ravel()); z = rng.standard_normal((S, B))
        cand = []
        for ti in range(T):
            for xi in range(X):
                for ns in ns_list:
                    g = L.eig(logW, mu[:, :, ti, xi], s1 / np.sqrt(ns), s_model, idx, z)
                    cost = L.exp_time(case, mix_s[xi], ns); rate = g / (cost / 60)
                    off = np.abs(bins - tgs[ti]) > 0.06                     # outside the excited multiplet
                    sig = float((pm @ mu[:, :, ti, xi].mean(1))[off].max()) / (s1 / np.sqrt(ns))
                    cand.append((rate, g, cost, ti, xi, ns, sig))
                    if log_rows is not None:
                        log_rows.append({"step": step, "target_ppm": tgs[ti], "mix_ms": round(1000 * float(mix_s[xi])),
                                         "ns": ns, "eig_bits": round(float(g), 5), "time_s": round(cost, 1),
                                         "bits_per_min": round(float(rate), 5), "signal_sigma": round(sig, 3)})
        top = max(c[0] for c in cand)
        rate, g, cost, ti, xi, ns, sig = max((c for c in cand if c[0] >= (1 - margin) * top), key=lambda c: c[6])
        sigma_n = s1 / np.sqrt(ns)
        y = truth_spec[ti, xi] + sigma_n * rng.standard_normal(B)
        logW = logW + L.loglik(y[None, :], mu[:, :, ti, xi].reshape(M * K, B), sigma_n ** 2 + s_model ** 2).reshape(M, K)
        logW -= logW.max(); clock += cost
        p = np.exp(logW); p /= p.sum(); pm = p.sum(1)
        history.append({"step": step, "time_s": clock, "target_ppm": float(lib["targets_ppm"][ti]),
                        "mix_ms": round(1000 * float(mix_s[xi])), "ns": ns, "eig_bits": float(g),
                        "bits_per_min": float(rate), "signal_sigma": float(sig), "posterior": pm.tolist(), "y": y})
        if verbose:
            print(f"step {step}: {history[-1]['target_ppm']:.2f} ppm, {history[-1]['mix_ms']} ms, ns {ns}, "
                  f"{cost:.0f} s, EIG {g:.3f} bit, {rate:.3f} bits/min, signal {sig:.1f} sigma -> {np.round(pm, 4)}")
    return history
