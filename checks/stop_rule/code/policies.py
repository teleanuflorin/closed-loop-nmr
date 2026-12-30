"""Ways to choose experiments that the paper compares with the loop: random choices and a fixed set. From checks/extra_tests/code/simulate.py."""
import numpy as np
import design_tocsy_noesy as D
RANDOM = ("random experiment, typical scans", "random experiment", "random experiment and scans")
FIXED = (1, 2, 4, 8, 16)


class Forget(dict):
    def __setitem__(self, k, v): pass


def random_table(policy, table, own):
    """Replaces the ranking. A random choice does not know that a scan is useless, so it never stops for that. own: this sample's random numbers for the choice
    (the loop hands over a fixed generator for its first choice, which would give every sample the same first experiment)."""
    def rand(lib, mu, logW, snr, left, rng, seen=None, min_gain=None):
        e = int(own.choice(left))
        if policy == "random experiment": g, b, t, e, ns = table(lib, mu, logW, snr, [e], own)[0]
        elif policy == "random experiment, typical scans": ns = D._G["typical"][str(snr)][lib.exps[e].kind]; t = lib.time_s(e, ns); g = b = 1.0
        else: ns = int(own.choice(lib.case["ns"])); t = lib.time_s(e, ns); g = b = 1.0
        return [(max(g, 1.0), max(b, 1.0), t, e, ns)]
    return rand


def fixed(truth, snr, seed, minutes):
    """One TOCSY (80 ms) and one NOESY (400 ms) on every peak, equal scans, analysed together. Unchanged."""
    g = D._G; rng = np.random.default_rng(seed); T, N = g["T"], g["N"]; nT = len(T.exps)
    S = [(T, e, 0) for e, x in enumerate(T.exps) if abs(x.delay_s - .08) < 1e-6] + [(N, e, nT) for e, x in enumerate(N.exps) if abs(x.delay_s - .4) < 1e-6]
    per = sum(l.time_s(e, 1) - l.time_s(e, 0) for l, e, _ in S); ns = max(2, int((60 * minutes - sum(l.time_s(e, 0) for l, e, _ in S)) / per)); L = {0: 0.0, nT: 0.0}
    for l, e, o in S:
        sn = l.noise_1scan(snr)[e] / np.sqrt(ns); y = truth[o + e] + sn * rng.standard_normal(truth.shape[-1]); L[o] = L[o] + D.loglik(y, g["muN"] if o else g["muT"], l, e, sn)
    ev = lambda x: np.log(np.exp(x - x.max(1, keepdims=True)).mean(1)) + x.max(1); lp = np.log(g["prior"]) + ev(L[0])[g["cls"]] + ev(L[nT]); p = np.exp(lp - lp.max()); p /= p.sum()
    return p, sum(l.time_s(e, ns) for l, e, _ in S) / 60, len(S)
