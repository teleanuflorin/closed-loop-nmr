"""Bayesian update for AJK-070 on the measured HMBC: A (accepted), B (vinyl and Cl exchanged), N (none of these).

heights()   the analysis fixed in ANALYSIS_PLAN.md: peak heights in boxes, free scale per 1H column
coherent()  added after the spectra were seen: the same J ranges and hypotheses, but the whole line shape is fitted in the time
            domain (hmbc.py), which also measures the J values and separates the two carbons at 163.4 and 162.5 ppm
Run: python bayes_update.py  -> results.json
"""
import itertools, json, os
import numpy as np
import hmbc
import nmrproc as nm
from scipy.special import ndtr

HERE = os.path.dirname(os.path.abspath(__file__))
DIST = {frozenset(p): d for p, d in (((2, 4), 2), ((2, 6), 2), ((4, 6), 2), ((4, 5), 1), ((5, 6), 1), ((2, 5), 3))}
dist = lambda a, b: 0 if a == b else DIST[frozenset((a, b))]
PEAKS = ["q163.4", "q162.5", "C5"]                       # the three ring carbons without H, by 13C peak
BASE = {2: 158.0, 4: 157.0, 6: 157.0, 5: 122.0}          # rough shift model: pyrimidine + substituent on the carbon
SUBST = {"Cl": 3.0, "V": 7.0, "Ac": 6.0}
S_SHIFT, S_HEIGHT, OUT, EPS = 6.0, 0.5, 0.05, 0.4
R = {"2J": (0, 7), "2Jring": (3, 10), "3J": (2, 7), "3Jcis/trans": (5, 14), "3J46": (3, 8), "3J2": (7, 13), "4J": (0, 1.5),
     "5J": (0, 0.7), "flat": (0, 16)}


def isomers():
    out = []
    for p in itertools.permutations(("H", "Ac", "V", "Cl")):
        s = dict(zip((2, 4, 5, 6), p))
        if ("4", s[4]) <= ("4", s[6]):                   # 4 and 6 are equivalent: keep one of each pair
            out.append(s)
    pos = lambda s, x: next(k for k, v in s.items() if v == x)
    name = {}
    for s in out:
        key = tuple(s[k] for k in (2, 4, 5, 6))
        name[key] = "A" if key in (("Cl", "V", "Ac", "H"), ("Cl", "H", "Ac", "V")) else "B" if key in (("V", "Cl", "Ac", "H"), ("V", "H", "Ac", "Cl")) else "2-%s,4-%s,5-%s,6-%s" % key
    return {name[tuple(s[k] for k in (2, 4, 5, 6))]: {x: pos(s, x) for x in ("H", "Ac", "V", "Cl")} for s in out}


def coupling(iso, col, site):
    """Coupling class between a 1H column and a carbon ('CO' or a ring position)."""
    h, ac, v = iso["H"], iso["Ac"], iso["V"]
    far = lambda n: "4J" if n == 4 else "5J"
    if col == "ringH":
        if site == "CO":
            return {1: "3J", 2: "4J", 3: "5J"}[dist(h, ac)]
        d = dist(h, site)
        return {1: "2Jring", 3: "4J"}.get(d) or ("3J2" if 2 in (h, site) else "3J46")
    if col == "vCH":
        return far(3 + dist(v, ac)) if site == "CO" else {0: "2J", 1: "3J"}.get(dist(v, site)) or far(2 + dist(v, site))
    if col.startswith("vCH2"):
        return "5J" if site == "CO" else {0: "3Jcis/trans"}.get(dist(v, site)) or far(3 + dist(v, site))
    if col == "aCH":
        return "2J" if site == "CO" else {0: "3J"}.get(dist(ac, site)) or far(3 + dist(ac, site))
    return "3Jcis/trans" if site == "CO" else far(4 + dist(ac, site))


def orders(iso):
    """Every way to put the three H-free ring carbons on the three 13C peaks, with weights from the rough shifts (sum 1)."""
    sites = [(iso[x], BASE[iso[x]] + SUBST[x]) for x in ("Ac", "V", "Cl")]
    o = [[p[k] for k in range(3)] for p in itertools.permutations(sites)]
    w = np.array([np.exp(-sum((hmbc.C_SHIFT[PEAKS[k]] - s[1]) ** 2 for k, s in enumerate(q)) / 2 / S_SHIFT ** 2) for q in o])
    return [([s[0] for s in q], x) for q, x in zip(o, w / w.sum())]


# Ring H to ring carbon, Hz (mean, sigma): fermi-contact DFT on 2- and 4-chloropyrimidine (dft_j.py), sigma 1.5; H on C2: a guess, wide.
RING = {("3J2", "Cl"): (14.0, 1.5), ("3J2", "C"): (12.4, 1.5), ("3J46", "Cl"): (9.9, 1.5), ("3J46", "C"): (6.3, 1.5),
        ("3JH2", "Cl"): (12.5, 2.5), ("3JH2", "C"): (9.5, 2.5)}
R_DFT = {**R, **{f"{c}:{x}": ("G", *v) for (c, x), v in RING.items()}}


def coupling_dft(iso, col, site):
    """coupling(), with the ring proton's 3J split by what the carbon carries (Cl raises 3J by 3-4 Hz)."""
    c = coupling(iso, col, site)
    if col != "ringH" or c not in ("3J2", "3J46"):
        return c
    return ("3JH2" if iso["H"] == 2 else c) + (":Cl" if iso["Cl"] == site else ":C")


def ring_value(iso, x):
    c = coupling_dft(iso, "ringH", iso[x])
    return R_DFT[c][1:] if ":" in c else {"2Jring": (6.5, 1.5), "4J": (0.7, 0.5)}[c]


def draw(cls, n, rng, soft, ranges):
    if ranges[cls][0] == "G":
        return np.abs(rng.normal(*ranges[cls][1:], n))
    lo, hi = ranges[cls]
    return np.abs(rng.uniform(lo, hi, n) + (soft * rng.standard_normal(n) if cls not in ("flat", "4J", "5J") else 0))


def lnprior(cls, J, soft, ranges):
    """ln density of draw()."""
    if ranges[cls][0] == "G":
        return -((J - ranges[cls][1]) / ranges[cls][2]) ** 2 / 2 - np.log(ranges[cls][2] * np.sqrt(2 * np.pi))
    lo, hi = ranges[cls]
    if soft and cls not in ("flat", "4J", "5J"):
        f = lambda x: (ndtr((x - lo) / soft) - ndtr((x - hi) / soft)) / (hi - lo)
        return np.log(f(J) + f(-J) + 1e-300)
    return np.where((J >= lo) & (J <= hi), -np.log(hi - lo), -np.inf)


def combine(colL, isos, out=OUT, fail=OUT, coupling=coupling, cols=None):
    """ln evidence of every hypothesis from colL(col, classes) = ln evidence of one column. N holds the structured isomers."""
    cols = list(cols or colL.cols)
    flat = {c: colL(c, ("flat",) * 4) for c in cols}
    lnflat = sum(flat.values())
    ev = {"unstructured": lnflat}
    for n, iso in isos.items():
        t = []
        for sites, w in orders(iso):
            s = sum(np.logaddexp(np.log1p(-out) + colL(c, tuple(coupling(iso, c, x) for x in ("CO", *sites))), np.log(out) + flat[c]) for c in cols)
            t.append(np.log(w + 1e-300) + s)
        ev[n] = float(np.logaddexp(np.log1p(-fail) + np.logaddexp.reduce(t), np.log(fail) + lnflat))
    return ev


def posterior(ev, pN=0.10, pA_of_AB=0.5):
    others = [k for k in ev if k not in ("A", "B", "unstructured")]
    lN = np.logaddexp(np.log(.5) + ev["unstructured"], np.log(.5) + np.logaddexp.reduce([ev[k] for k in others]) - np.log(len(others)))
    L = np.array([ev["A"] + np.log((1 - pN) * pA_of_AB), ev["B"] + np.log((1 - pN) * (1 - pA_of_AB)), lN + np.log(pN)])
    p = np.exp(L - L.max()); p /= p.sum()
    return {k: float(x) for k, x in zip("ABN", p)}


# ------------------------------------------------------------------ planned analysis: heights
class Heights:
    cols = ["ringH", "vCH", "vCH2t", "vCH2c", "aCH", "aCH2t", "aCH2c"]
    WIN = {"ringH": .012, "vCH": .03, "aCH": .03, "aCH2c": .016}
    BOX = {"CO": (191.59, 1.0), "ring": (162.82, 1.2), "C5": (127.7, .8)}

    def __init__(s, data, n=20000, soft=0.0, sd=S_HEIGHT, ranges=R, seed=0, obs=None):
        s.n, s.soft, s.sd, s.rng, s.R, s.memo = n, soft, sd, np.random.default_rng(seed), ranges, {}
        if obs is None:
            m = nm.magnitude2d(data.Y, 4096, 4096); m = np.roll(m[::-1], 1, axis=0)
            _, a, b = nm.load("07-HMBC"); f1, f2 = nm.axis(b, 4096), nm.axis(a, 4096) + nm.REF
            m /= np.sqrt((m[:, (f2 > 9.2) & (f2 < 10.4)] ** 2).mean())
            obs = {c: {k: float(m[np.ix_(abs(f1 - x) < w, abs(f2 - hmbc.COLS[c][0] - nm.REF) < s.WIN.get(c, .022))].max()) for k, (x, w) in s.BOX.items()} for c in s.cols}
            s.floor = {c: float(np.median([m[np.ix_(abs(f1 - x) < 1, abs(f2 - hmbc.COLS[c][0] - nm.REF) < s.WIN.get(c, .022))].max() for x in (100, 105, 145, 150, 175, 180)])) for c in s.cols}
        s.obs = obs
        t = data.t2; J = np.arange(0, 22, .1); w = nm.sine(len(t))
        s.h = np.array([abs(np.sin(np.pi * j * hmbc.D2)) * abs(np.fft.fft(np.sin(np.pi * j * t) * w * np.exp(-np.pi * 1.5 * t), 8192)).max() for j in J])
        s.h /= s.h.max(); s.amp = lambda j: np.interp(j, J, s.h)

    def __call__(s, col, cl):
        if (col, cl) not in s.memo:
            a = np.array([s.amp(draw(c, s.n, s.rng, s.soft, s.R)) for c in cl])
            p = {"CO": a[0], "ring": a[1] + a[2], "C5": a[3]}
            if col == "vCH":        # own =CH2 carbon (128.4) is in the C5 box: two-bond coupling, plus residual one-bond signal
                p["C5"] = a[3] + s.amp(draw("2J", s.n, s.rng, 0, s.R)) + s.rng.uniform(0, 1, s.n)
            sc = np.exp(np.linspace(np.log(2), np.log(60), 40))[:, None]
            L = 0
            for k in s.BOX:
                z = (np.log(s.obs[col][k]) - np.log(np.hypot(p[k] * sc, s.floor[col]))) / s.sd
                L = L + np.log((1 - OUT) * np.exp(-z ** 2 / 2) / (s.sd * np.sqrt(2 * np.pi)) + OUT / np.log(60))
            s.memo[col, cl] = float(np.log(np.exp(L).mean()))
        return s.memo[col, cl]


# ------------------------------------------------------------------ coherent analysis
class Coherent:
    cols = Heights.cols
    OWN = {"vCH": ["vCH2"], "vCH2t": ["vCH"], "vCH2c": ["vCH"], "aCH": ["aCH2"], "aCH2t": ["aCH"], "aCH2c": ["aCH"], "ringH": []}
    SAT = {"vCH": [("vCH2t", "vCH2")], "vCH2t": [("vCH", "vCH")]}      # 1J(CH) lines of one vinyl proton that fall on another
    dJ = .1
    GRID = np.arange(0, 20.01, .1)

    def __init__(s, data, n=40000, soft=1.0, eps=EPS, lws=(1.0, 1.5, 2.5), ranges=R, seed=0, cols=None, ztrue=None):
        s.n, s.soft, s.eps, s.rng, s.R, s.memo, s.lws, s.smp, s.ess = n, soft, eps, np.random.default_rng(seed), ranges, {}, lws, {}, {}
        s.cols = cols or Heights.cols
        s.car = ["CO", *PEAKS]; s.g = {}
        for c in s.cols:
            for lw in lws:
                q = data.column(c, lw)
                if ztrue is not None: q.z = ztrue[c]
                own = [q.vec(hmbc.C_SHIFT[o], 5.0) for o in s.OWN[c]] + [q.satellite(l, hmbc.C_SHIFT[o]) for l, o in s.SAT.get(c, [])]
                if own:                                       # the group's own carbons: free amplitude, projected out
                    U = np.linalg.qr(np.stack(own, 1))[0]
                    q.z = q.z - U @ (U.conj().T @ q.z); v0 = q.vec
                    q.vec = lambda p, j, v0=v0, U=U: (lambda x: x - U @ (U.conj().T @ x))(v0(p, j))
                s.g[c, lw] = q.grams(s.car, s.GRID)
        # 1H amplitude: from the ring H singlet, best three-carbon fit; the same for every one-proton multiplet
        s.A = 0.0
        b, G = s.g[s.cols[0], lws[len(lws) // 2]]; m = len(s.GRID); i = [50 + m, 70 + 3 * m, 27]   # 5, 7, 2.7 Hz
        s.A = float(abs(b[i].sum() / G[np.ix_(i, i)].sum()))

    def lnL(s, col, J):
        """ln L (relative to pure noise) of couplings J (n, 4): C=O, then the three ring peaks; averaged over the line widths."""
        ix = np.clip(np.rint(J / s.dJ).astype(int), 0, len(s.GRID) - 1) + np.arange(4) * len(s.GRID)
        T = []
        for lw in s.lws:
            b, G = s.g[col, lw]
            g, y = G[ix[:, :, None], ix[:, None, :]], b[ix]
            k = (s.A * s.eps) ** 2                            # model error: each carbon's signal is off by a complex factor 1 + N(0, eps)
            M = np.eye(4) + k * g
            Kg = np.linalg.solve(M, np.concatenate([g, y[:, :, None]], 2))
            ss = (g.sum((1, 2)) - k * np.einsum("nia,nab->nb", g, Kg[:, :, :4]).sum(1)).real
            sy = y.sum(1) - k * np.einsum("nia,na->n", g, Kg[:, :, 4])
            yy = k * np.einsum("na,na->n", y.conj(), Kg[:, :, 4]).real
            t2 = (2 * s.A) ** 2                               # prior of the overall complex amplitude
            T.append(yy - np.log(abs(np.linalg.det(M))) + abs(sy) ** 2 / (ss + 1 / t2) - np.log1p(t2 * ss))
        return np.logaddexp.reduce(T, 0) - np.log(len(s.lws))

    def sample(s, col, rounds=5):
        """Adaptive importance sampling of J: each coupling is proposed from its current marginal, mixed with two uniform ranges."""
        r, e = s.rng, np.arange(0, 20.0001, .1); w_ = .1
        hist = [np.ones(len(e) - 1) / (len(e) - 1)] * 4
        for k in range(rounds + 1):
            n = s.n if k < rounds else 4 * s.n
            q = [.6 * h / w_ + .2 * (e[:-1] < 16) / 16 + .2 * (e[:-1] < 1.499) / 1.5 for h in hist]
            q = [x / x.sum() / w_ for x in q]
            i = np.stack([r.choice(len(x), n, p=x * w_) for x in q], 1)
            J = (i + r.random((n, 4))) * w_
            lnq = sum(np.log(q[c][i[:, c]]) for c in range(4))
            L = s.lnL(col, J)
            T = max(1.0, 8.0 / 2 ** k) if k < rounds else 1.0          # tempered at first, so that no mode is lost early
            p = L / T - lnq; p = np.exp(p - p.max())
            hist = [np.convolve(np.histogram(J[:, c], e, weights=p)[0], np.ones(3) / 3, "same") for c in range(4)]
            hist = [h / h.sum() for h in hist]
        return J, L, lnq

    def __call__(s, col, cl):
        if col not in s.smp:
            s.smp[col] = s.sample(col)
        if (col, cl) not in s.memo:
            J, L, lnq = s.smp[col]
            v = L - lnq + sum(lnprior(c, J[:, i], s.soft, s.R) for i, c in enumerate(cl))
            m = v.max(); p = np.exp(v - m)
            s.memo[col, cl] = float(np.log(p.mean()) + m); s.ess[col, cl] = float(p.sum() ** 2 / (p ** 2).sum())
        return s.memo[col, cl]
