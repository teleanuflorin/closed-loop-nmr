"""The loop as it was for the paper, and the same loop with only the stop rule corrected. design_tocsy_noesy.py itself holds the version with both corrections.

published   options are ranked by bits per minute first; the run ends if the winner gives less than 0.005 bit
stop rule   options below 0.005 bit are left out first, then ranked; the run ends only when none is left
Both rank with the first EIG_K draws of the list, as the paper did. One difference from the paper's code: the first TOCSY, which is the same for every sample and is
remembered, has its own random numbers, so that no run depends on which sample a worker process happened to start with. The rates are the same within sampling error."""
import numpy as np


def stage_of(D, min_gain):
    def stage(lib, mu, p0, truth, snr, rng, clock, stop, nmax, first, ids=None):
        M, K, E, R = mu.shape; logW = np.log(np.maximum(np.repeat(np.asarray(p0)[:, None], K, 1), 1e-300) / K); s1, left, out = lib.noise_1scan(snr), list(range(E)), []
        while left and len(out) < nmax and clock < D.BUDGET_S and D.post(logW).max() < stop:
            key = (snr, 0) if first is not None and not out else None
            if key is not None and key in first: e, ns, g = first[key]
            else:
                rows = D.dm.table(lib, np.asarray(mu[:, :D.EIG_K], float), logW[:, :D.EIG_K], snr, left, rng if key is None else np.random.default_rng(0), min_gain=min_gain)
                if not rows: break
                _, g, _, e, ns = rows[0]
                if key is not None: first[key] = (e, ns, g)
            if g < 0.005: break
            sn = s1[e] / np.sqrt(ns); y = truth[e] + sn * rng.standard_normal(R); logW = logW + D.loglik(y, mu, lib, e, sn); logW -= logW.max(); clock += lib.time_s(e, ns); left.remove(e)
            out.append({"experiment": lib.exps[e].label(), "ns": int(ns), "p": D.post(logW).tolist(), "time_s": clock, "ess_min": float(D.effective(logW)[D.post(logW) > 1e-3].min())})
        return out, clock
    return stage
