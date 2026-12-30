"""NOESY amplitudes by a time-domain fit along t1.

For one F2 window (one resolved proton) the t1 interferogram is a sum of known frequencies (all protons of the sample), so the
amplitudes, including the diagonal, come from one linear fit. This separates a cross peak from a diagonal peak 60 Hz away, which
the earlier box integration (../nmrproc.volume) did not: its baseline strip for CHOH-H3 lay on the CHOH diagonal."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import nmrproc as nm
from scipy.optimize import minimize

ROWS = {"H5": (5.390, [4, 3]), "BHT-OH": (5.010, []), "H13": (4.350, [8.6, 4]), "Et2O": (3.478, [7, 7, 7]), "H7": (3.432, [10.4, 5.4, 4.1]),
        "H3": (3.306, []), "H1": (2.750, [7.2]), "H10a": (2.680, [15.5, 5.5, 5.5]), "H14a": (2.440, [16, 9.3]), "H10b": (2.300, [15.5, 11, 4]),
        "BHT-Me": (2.270, []), "H14b": (2.220, [16, 7, 3.7]), "H6a": (2.130, [17, 5, 4]), "H6b": (2.050, [17, 10, 3]), "OH13": (1.980, []),
        "Me18/H9a": (1.900, []), "H9b": (1.780, [15, 11, 5.5]), "H2O": (1.560, []), "Me20": (1.480, []), "BHT-tBu": (1.430, []),
        "Me16/OH7": (1.335, []), "grease": (1.250, []), "Me17": (1.210, []), "Me19": (0.900, []), "grease2": (0.850, [])}
WIN = {"H5": (5.390, .025), "H13": (4.350, .025), "H7": (3.430, .025), "H3": (3.306, .02), "H1": (2.750, .02), "H10a": (2.680, .03), "H14a": (2.440, .035),
       "H9b": (1.780, .035), "Me20": (1.480, .012), "Me19": (0.900, .012)}


def columns(d="series-02/02-NOESY", si2=4096):
    x, a, b = nm.load(d); x = np.conj(nm.undigital(x, a)); n = x.shape[1]; x[:, 0] *= .5
    s = np.fft.fftshift(np.fft.fft(x * np.cos(np.pi / 2 * np.arange(n) / n) ** 2, si2, axis=1), axes=1)
    p = nm.NOESY_PHASE; s = s * np.exp(1j * (p[0] + p[1] * np.arange(si2) / si2)); f2 = nm.axis(a, si2) + nm.REF
    m = s.shape[0] // 2; z = (s[0::2][:m].real - 1j * s[1::2][:m].real) * ((-1.0) ** np.arange(m))[:, None]
    edge = (np.abs(f2 - 6.3) < .25) | (np.abs(f2 - 0.2) < .15)         # flat F2 baseline from empty regions
    z = z - z[:, edge].mean(1)[:, None]
    return z, f2, b


def design(b, m, t0, lw):
    sw, bf, o1 = float(b["SW_h"]), float(b["BF1"]), float(b["O1"]); t = (np.arange(m) + t0) / sw
    A = []
    for ppm, J in ROWS.values():
        nu = (ppm - nm.REF) * bf - o1
        A.append(np.exp(2j * np.pi * SGN * nu * t) * np.exp(-np.pi * lw * t) * np.prod([np.cos(np.pi * j * t) for j in J], axis=0))
    return np.array(A).T


SGN = -1


def fit(z, f2, b, t0, ph, lw=4.0):
    m = z.shape[0]; w = np.cos(np.pi / 2 * np.arange(m) / m); A = design(b, m, t0, lw) * w[:, None]
    A = np.vstack([A.real, A.imag]); G = np.linalg.inv(A.T @ A); out, err, res = {}, {}, 0
    for k, (c, h) in WIN.items():
        y = z[:, np.abs(f2 - c) <= h].sum(1) * np.exp(1j * ph) * w; y = np.concatenate([y.real, y.imag]); co = G @ A.T @ y
        r = y - A @ co; s2 = r @ r / (len(y) - A.shape[1]); res += (r @ r) / (y @ y)
        out[k] = dict(zip(ROWS, co)); err[k] = dict(zip(ROWS, np.sqrt(s2 * np.diag(G))))
    return out, err, res


def measured():
    global SGN
    z, f2, b = columns(); best = None
    for SGN in (1, -1):
        for t0 in (0, .5, 1):
            for ph in np.arange(0, 2 * np.pi, .2):
                r = fit(z, f2, b, t0, ph)[2]
                if best is None or r < best[0]: best = (r, SGN, t0, ph)
    SGN = best[1]
    o = minimize(lambda p: fit(z, f2, b, p[0], p[1], abs(p[2]))[2], [best[2], best[3], 4.0], method="Nelder-Mead", options=dict(maxiter=300))
    v, e, r = fit(z, f2, b, o.x[0], o.x[1], abs(o.x[2]))
    if v["H13"]["H13"] < 0: v = {k: {q: -t for q, t in d.items()} for k, d in v.items()}
    return v, e, dict(sign=SGN, t0=float(o.x[0]), phase=float(o.x[1]), lw=float(abs(o.x[2])), residual=float(r / len(WIN)))


if __name__ == "__main__":
    v, e, info = measured(); print(info); print("       " + " ".join(f"{k:>9}" for k in WIN), " (columns: F2; % of the diagonal of the column proton; error)")
    for q in ROWS: print(f"{q:9}" + " ".join(f"{100*v[k][q]/v[k].get(k, v[k]['Me20']):6.2f}±{100*e[k][q]/abs(v[k][k]):.2f}" for k in WIN))
    print("diag", {k: round(v[k][k] / v["H13"]["H13"], 2) for k in WIN})
