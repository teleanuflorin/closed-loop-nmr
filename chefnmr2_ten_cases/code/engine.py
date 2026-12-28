"""TOCSY-then-NOESY on a case made by gencase.py. The design loop, Bayes update, noise and cost are those of design_tocsy_noesy.py, unchanged.

New here: (1) TOCSY transfer from the selected protons is computed exactly (Spynach coupling Hamiltonian) in the NMAX spins closest to them along the
coupling network, so fragments of any size work; (2) all stereoisomers of a constitution share one TOCSY prediction, with unknown vicinal J;
(3) predictions can average over alternative 1H assignments ("aware").
"""
import os, sys, json
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("SPYNACH_NUMBA", "0")
import numpy as np
from scipy.linalg import expm
sys.path[:0] = [os.path.join(os.environ.get("SBD", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")), "loop"), os.path.dirname(os.path.abspath(__file__))]
import selexp, seltocsy, design_tocsy_noesy as D
from gencase import KIND, candidate
NMAX, NMAX_SAMPLE = 9, 10             # spins per cluster: predictions, simulated samples
TRUNC = {.02: .01, .04: .01, .08: .017, .16: .03}   # TOCSY model error, protons (0.01 of the taxane-004 protocol plus the truncation error)
SNRS = (1000.0, 100.0, 30.0)


def cluster(J, grp, src, nmax):
    """The spins the magnetisation reaches first: random walk along the couplings with rates ~ J^2, whole groups, up to nmax spins.
    With 9 spins the region integrals differ from the 11-spin result by 0.001 / 0.003 / 0.013 / 0.025 rms at 20 / 40 / 80 / 160 ms."""
    G = grp.max() + 1; first = np.array([np.flatnonzero(grp == g)[0] for g in range(G)]); n = np.bincount(grp)
    A = np.abs(J[np.ix_(first, first)]) ** 2 * n[None, :]; L = A.copy(); L[np.diag_indices(G)] = -A.sum(1)
    q = expm(L * .009)[grp[src[0]]]; q[grp[src]] = 9; took = []
    for g in np.argsort(-q):
        if (not took or np.any(A[took, g] > 0)) and n[took].sum() + n[g] <= nmax: took.append(int(g))
    return np.flatnonzero(np.isin(grp, took))


def tocsy_from(J, w, delays):
    """a[d, k] = sum_j w_j T_jk(d): transfer from the weighted start state to every spin, one cluster."""
    n = len(J); out = np.zeros((len(delays), n))
    if n == 1 or not np.any(J):
        out[:] = w; return out
    dz, blocks = selexp._lz(n)
    H = sum(J[i, j] * selexp._pair(n, i, j) for i in range(n) for j in range(i + 1, n) if J[i, j] != 0).tocsr()
    src = w @ dz
    for ix in blocks:
        if len(ix) == 1:
            out += (dz[:, ix] @ src[ix])[None]; continue
        e, V = np.linalg.eigh(H[ix][:, ix].toarray())
        for di, t in enumerate(delays):
            c = (V * np.cos(e * t)) @ V.T; s = (V * np.sin(e * t)) @ V.T
            out[di] += dz[:, ix] @ ((c * c + s * s) @ src[ix])
    return out / (2 ** n / 4)


def tocsy_amps(lib, d, nmax=NMAX):
    a = np.zeros((len(lib.exps), len(d.shifts))); m = lib.case["experiment_menu"]["tocsy"]
    delays = sorted({x.delay_s for x in lib.exps})
    for t in dict.fromkeys(x.target for x in lib.exps):
        E = [i for i, x in enumerate(lib.exps) if x.target == t]
        w = selexp.gauss((d.shifts - lib.exps[E[0]].ppm) * lib.hz_1H, m["selective_bw_Hz"])
        for f in np.unique(d.frag[w > 0]):
            fr = np.flatnonzero(d.frag == f); g = np.unique(d.group[fr], return_inverse=True)[1]; Jf = d.J[np.ix_(fr, fr)]
            for g0 in np.unique(g[w[fr] > 0]):                      # one cluster per selected proton group
                s = np.flatnonzero(g == g0); c = cluster(Jf, g, s, nmax); wc = np.where(g[c] == g0, w[fr][c], 0.0)
                r = tocsy_from(Jf[np.ix_(c, c)], wc, delays)
                for i in E: a[i, fr[c]] += r[delays.index(lib.exps[i].delay_s)]
    return a


def integrate(lib, d, a):
    y = np.zeros((len(lib.exps), len(lib.regions))); np.add.at(y.T, np.array([lib.region_of[p] for p in d.peak]), a.T); return y


def predict(lib, d, nmax=NMAX):
    if lib.exps[0].kind == "tocsy": return integrate(lib, d, tocsy_amps(lib, d, nmax))
    return lib.predict(d)


def unknown_J(c, rng):
    fr = []
    for f in c["fragments"]:
        fr.append({**f, "J": [[a, b, rng.uniform(*(KIND[k][2] or ((5, 12) if rng.random() < .5 else (13, 18)))), 0.0] for a, b, _, _, k in f["J"]]})
    return {**{k: v for k, v in c.items() if k != "conformers"}, "fragments": fr}


def with_assignment(con, cand, p):
    return {**cand, **{k: v for k, v in candidate(con, cand["name"], cand["smiles"], cand["prior"], cand["conformers"], p).items() if k in ("fragments", "swaps")}}


def pick(con, cand, rng, aware):
    return with_assignment(con, cand, con["alt"][rng.integers(len(con["alt"]))]) if aware else cand


def strip(c):
    """selexp.sample reads [a, b, J, sigma]; the kind of the coupling is only for unknown_J."""
    return {**c, "fragments": [{**f, "J": [x[:4] for x in f["J"]]} for f in c["fragments"]]}


def draw(what, case, cons, alts, ci, s, aware):
    """Parameters of one prediction (tocsy, noesy) or of one simulated sample; the same arguments always give the same draw."""
    cand = case["candidates"][ci]; con = cons[cand["constitution"]]
    r = np.random.default_rng([{"tocsy": 11, "noesy": 12, "sample": 13}[what], cand["constitution"] if what == "tocsy" else ci, s]); c = pick(con, cand, r, aware)
    if what == "tocsy": c = unknown_J(c, r)
    if what == "noesy" and r.random() < D.P_ALT: c = {**c, "conformers": [alts[ci][r.integers(len(alts[ci]))]]}
    return selexp.sample(case, strip(c), r)


def job(a):
    """For samples, aware = the sample has another plausible assignment than the predictions assume."""
    what, case, cons, alts, ci, seeds, aware = a; out = []
    L = {k: selexp.Library(D.sub(case, k)) for k in (("tocsy", "noesy") if what == "sample" else (what,))}
    for s in seeds:
        d = draw(what, case, cons, alts, ci, s, aware); out.append(np.concatenate([predict(l, d, NMAX_SAMPLE if what == "sample" else NMAX) for l in L.values()]))
    return np.array(out, np.float32)


def library(pool, workers, case, cons, alts, KT, KN, aware):
    cls = np.array([c["constitution"] for c in case["candidates"]]); reps = [int(np.flatnonzero(cls == k)[0]) for k in range(cls.max() + 1)]
    split = lambda N: [list(range(i, min(N, i + 25))) for i in range(0, N, 25)]
    def go(what, ids, N, aw):
        J = [(what, case, cons, alts, i, s, aw) for i in ids for s in split(N)]; r = pool.map(job, J, chunksize=1); k = len(split(N))
        return np.array([np.concatenate(r[i:i + k]) for i in range(0, len(r), k)])
    return cls, go("tocsy", reps, KT, aware), go("noesy", range(len(cls)), KN, aware), go


def init(g):
    D.EIG_K = max(60, min(300, 1200 // len(g["prior"]))); D._init(g)
    T = D._G["T"]; T.model_abs = np.array([TRUNC[round(x.delay_s, 3)] for x in T.exps])


def run1(a):
    truth, ci, snr, seed = a; h, n1 = D.two_stage(truth, snr, seed); return ci, snr, h, n1
