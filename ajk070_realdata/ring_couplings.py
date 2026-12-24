"""C-H couplings of the ring proton of AJK-070, and of its known product AJK-071 as a check, fitted to the HMBC line shapes.
python ring_couplings.py -> ring_couplings.json. Assumes a phase common to all carbons and a 1 Hz line width. Errors: curvature of the fit (noise only)."""
import json, os
import numpy as np
from scipy.optimize import minimize
import hmbc
import nmrproc as nm


def jfit(d, col, shifts, off, lw=1.0, starts=24):
    q, names = d.column(col, lw), list(shifts)

    def chi(p):                                    # minus the noise-normalised signal explained; the common complex amplitude is free
        m = sum(q.vec(shifts[n] + p[-1] - hmbc.F1_OFFSET, abs(j)) for n, j in zip(names, p))
        return -abs(np.vdot(m, q.z)) ** 2 / np.vdot(m, m).real
    rng, best = np.random.default_rng(0), None
    for _ in range(starts):
        p0 = np.r_[rng.uniform(1, 15, len(names)), off]
        simplex = np.vstack([p0, p0 + np.diag([2.0] * len(names) + [.05])])
        r = minimize(chi, p0, method="Nelder-Mead", options=dict(maxiter=900, xatol=.02, fatol=.1, initial_simplex=simplex))
        if best is None or r.fun < best.fun:
            best = r
    out = {}
    for i, n in enumerate(names):
        h = np.zeros(len(p0)); h[i] = .2
        c = (chi(best.x + h) + chi(best.x - h) - 2 * best.fun) / .04
        out[n] = {"J_Hz": round(float(abs(best.x[i])), 1), "error_Hz": round(float(np.sqrt(2 / c)), 2) if c > 0 else None}
    return out


if __name__ == "__main__":
    res = {"AJK-070": jfit(hmbc.Data(), "ringH", {k: hmbc.C_SHIFT[k] for k in ("CO", "q163.4", "q162.5", "C5")}, hmbc.F1_OFFSET)}
    nm.RAW = os.path.join(hmbc.HERE, "raw_AJK-071", "nmr")
    hmbc.COLS["cal"] = (9.0328, [])                # raw shift of the ring H of AJK-071; 13C below are its raw 1D shifts
    res["AJK-071"] = jfit(hmbc.Data(("04-HMBC",)), "cal", {"C=O 197.1": 197.12, "C4 182.0": 181.98, "C-Cl 163.5": 163.46, "C5 120.0": 119.96}, -.015)
    json.dump(res, open(os.path.join(hmbc.HERE, "ring_couplings.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
