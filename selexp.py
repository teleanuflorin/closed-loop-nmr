"""Library of selective 1D experiments and their forward models.

kind      selects             transfer used                    parameter            tells apart
tocsy     1H multiplet        J(HH), isotropic mixing          mixing time          H-H connectivity
noesy     1H multiplet        1H-1H cross-relaxation (r^-6)    mixing time          stereochemistry, through space
roesy     1H multiplet        same, rotating frame             spin-lock time       as noesy, when omega*tau_c ~ 1.12
hsqc      1H multiplet        1J(CH), INEPT there and back     delta = 1/(2 1J), t1 shift of the attached carbon
hmbc      1H multiplet        2,3J(CH), INEPT there and back   delta ~ 1/(2 nJ), t1 C-H connectivity over 2-3 bonds

hsqc and hmbc invert one 1H multiplet selectively in the INEPT echoes (with a hard 13C 180), so only that
proton's J(CH) evolve and its J(HH) are refocused, and they detect the same proton. The carbons are told
apart by a fixed 13C evolution time t1: each contributes sin^2(pi J delta) cos(2 pi (nu_C - carrier) t1).

Every experiment is reduced to one amplitude per proton, a_k (1 = that proton fully excited and
detected). All of them end with a purged longitudinal state and a hard 90, so the spectrum is the sum
of the protons' ordinary 1H multiplets scaled by a_k. The data vector is the integral over the region
of each measured 1H multiplet, y_r = sum_{k in r} a_k: insensitive to small errors of predicted shifts and
splittings, and directly measurable. Full spectra are available from spectrum().

hsqc and hmbc work at natural abundance: amplitudes are per 13C-containing molecule, summed over the
carbon positions; the factor 0.0107 goes into the noise (signal_scale).
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
import spynach

import seltocsy

NAT_13C = 0.0107
KINDS_H, KINDS_C = ("tocsy", "noesy", "roesy"), ("hsqc", "hmbc")


@dataclass(frozen=True)
class Experiment:
    kind: str
    target: int          # index into measured_peaks: the inverted / excited 1H multiplet
    ppm: float
    delay_s: float       # mixing time, or total INEPT evolution time delta
    t1_s: float = 0.0    # 13C evolution time (hsqc, hmbc)

    def label(self):
        s = f"sel-{self.kind.upper()} 1H {self.ppm:g} ppm, {1000 * self.delay_s:.4g} ms"
        return s + (f", t1 {1000 * self.t1_s:g} ms" if self.kind in KINDS_C else "")


def menu(case):
    """All experiments of case["experiment_menu"], as a flat list."""
    out = []
    for kind, m in case["experiment_menu"].items():
        peaks = case["measured_peaks"]
        for t in m["targets"]:
            for d in m["delays_ms"]:
                for t1 in m.get("t1_ms", [0.0]):
                    out.append(Experiment(kind, t, peaks[t]["ppm"], d / 1000, t1 / 1000))
    return out


# ------------------------------------------------------------------ parameters of one candidate, one draw

@dataclass
class Draw:
    shifts: np.ndarray        # per spin, ppm
    peak: np.ndarray          # per spin, index of the measured multiplet
    group: np.ndarray         # per spin, global group
    frag: np.ndarray          # per spin
    J: np.ndarray             # nspins x nspins, symmetric, Hz
    c_shifts: np.ndarray      # per carbon, ppm
    c_n: np.ndarray
    JCH: np.ndarray           # ncarbons x nspins, Hz
    nb: np.ndarray            # ncarbons x nspins, number of bonds (0 = further than 3)
    r6: np.ndarray | None     # nspins x nspins, 1/r^6 in 1/A^6
    tau_c: float
    leak: float


def sample(case, cand, rng):
    """One draw of all parameters of a candidate from the prediction-uncertainty model."""
    u = case["uncertainty"]
    groups = [(fi, g) for fi, f in enumerate(cand["fragments"]) for g in f["groups"]]
    G = len(groups)
    pk = [g["peak"] for _, g in groups]
    dp = [g.get("dppm", 0.0) for _, g in groups]
    for a, b, prob in cand.get("swaps", []):
        if rng.random() < prob:
            pk[a], pk[b], dp[a], dp[b] = pk[b], pk[a], dp[b], dp[a]
    gs = np.array([case["measured_peaks"][p]["ppm"] + d for p, d in zip(pk, dp)]) + rng.normal(0, u["shift_ppm"], G)
    grp = np.repeat(np.arange(G), [g["n"] for _, g in groups])
    frag = np.array([groups[g][0] for g in grp])

    JG = np.zeros((G, G))
    confs = cand.get("conformers")
    if confs:
        e = np.array([c["E_kJ"] for c in confs]) + rng.normal(0, u.get("conformer_kJ", 4.0), len(confs))
        w = np.exp(-(e - e.min()) / 2.479)
        w /= w.sum()
        jhh = w @ np.array([c["JHH"] for c in confs]) if confs[0]["JHH"] else np.zeros(0)
    pos = base = 0
    for f in cand["fragments"]:
        for a, b, j0, *s in f["J"]:
            j = (jhh[pos] if confs else j0) + rng.normal(0, s[0] if s else u["J_Hz"])
            JG[base + a, base + b] = JG[base + b, base + a] = j
            pos += 1
        base += len(f["groups"])
    J = JG[np.ix_(grp, grp)]          # equivalent spins: J within a group is unobservable, left at 0

    C = cand.get("carbons", [])
    csh = np.array([case["measured_peaks_13C"][c["peak"]]["ppm"] for c in C], float)
    for a, b, prob in cand.get("swaps_C", []):
        if rng.random() < prob:
            csh[a], csh[b] = csh[b], csh[a]
    jc, nb = np.zeros((len(C), G)), np.zeros((len(C), G), int)
    if cand.get("JCH"):
        val = w @ np.array([c["JCH"] for c in confs]) if confs else np.array([x[4] for x in cand["JCH"]])
        for (c, g, n, s, *_), v in zip(cand["JCH"], val):
            jc[c, g], nb[c, g] = v + rng.normal(0, s), n
    r6 = None
    if confs and "r_eff" in confs[0]:
        R = np.array([c["r_eff"] for c in confs], float)
        inv = np.where(R > 0, np.where(R > 0, R, 1.0) ** -6.0, 0.0)
        r6g = np.tensordot(w, inv, 1)
        s = u.get("r6_lognormal", 0.2)
        z = np.triu(rng.normal(0, s, (G, G)), 1)
        r6g = r6g * np.exp(z + z.T)
        nG = np.array([g["n"] for _, g in groups])
        r6g[np.diag_indices(G)] *= np.where(nG == 3, 0.25, 1.0)       # fast methyl rotation scales the internal dipoles
        r6 = r6g[np.ix_(grp, grp)]
        np.fill_diagonal(r6, 0.0)
    tau = 1e-9 * u.get("tau_c_ns", 0.1) * np.exp(rng.normal(0, u.get("tau_c_lognormal", 0.25)))
    leak = u.get("leak_per_s", 0.15) * np.exp(rng.normal(0, 0.3))
    return Draw(gs[grp], np.array(pk)[grp], grp, frag, J, csh, np.array([c.get("n", 1) for c in C]),
                jc[:, grp], nb[:, grp], r6, tau, leak)


# ------------------------------------------------------------------ transfer models

def gauss(d_hz, bw_hz):
    w = np.exp(-4 * np.log(2) * (d_hz / bw_hz) ** 2)
    return np.where(w > 1e-4, w, 0.0)


@lru_cache(maxsize=256)
def _pair(n, i, j):
    """Mz-diagonal data of the isotropic coupling of spins i, j (1 Hz), from Spynach."""
    coup = [[0.0] * n for _ in range(n)]
    coup[i][j] = 1.0
    ss = spynach.create({"isotopes": ["1H"] * n, "magnet": 14.1},
                        {"zeeman": {"scalar": [0.0] * n}, "coupling": {"scalar": coup}})
    ss = spynach.basis(ss, {"formalism": "zeeman-hilb", "approximation": "none"})
    return seltocsy._csr(spynach.hamiltonian(spynach.assume(ss, "nmr", "couplings"))).real.tocsr()


@lru_cache(maxsize=16)
def _lz(n):
    ss = spynach.create({"isotopes": ["1H"] * n, "magnet": 14.1}, {"zeeman": {"scalar": [0.0] * n}})
    ss = spynach.basis(ss, {"formalism": "zeeman-hilb", "approximation": "none"})
    dz = np.array([seltocsy._csr(spynach.state(ss, ["Lz"], [k])).diagonal().real for k in range(n)])
    mz = np.round(2 * dz.sum(0)).astype(int)
    return dz, [np.where(mz == m)[0] for m in sorted(set(mz.tolist()))]


def tocsy_transfer(J, delays_s):
    """T[d, j, k]: Lz_j -> Lz_k transfer under isotropic mixing (Spynach Hamiltonian, exact), one fragment."""
    n = len(J)
    out = np.zeros((len(delays_s), n, n))
    if n == 1 or not np.any(J):
        out[:] = np.eye(n)
        return out
    dz, blocks = _lz(n)
    H = sum(J[i, j] * _pair(n, i, j) for i in range(n) for j in range(i + 1, n) if J[i, j] != 0).tocsr()
    for ix in blocks:
        e, V = np.linalg.eigh(H[ix][:, ix].toarray())
        A = np.array([(V.T * d[ix]) @ V for d in dz])                 # Lz_k in the eigenbasis of this block
        dE = e[:, None] - e[None, :]
        for di, t in enumerate(delays_s):
            out[di] += np.einsum("jab,kab->jk", A * np.cos(dE * t), A, optimize=True)
    return out / (2 ** n / 4)


def dipolar_rates(tau_c, B0, frame="lab"):
    """(rho, sigma) of a 1H pair at 1 Angstrom, 1/s (isotropic tumbling; scale by r^-6)."""
    ss = spynach.create({"isotopes": ["1H", "1H"], "magnet": B0}, {"zeeman": {"scalar": [0.0, 0.0]}})
    b2 = (ss.gammas[0] ** 2 * ss.tols.hbar * ss.tols.mu0 / (4 * np.pi * 1e-30)) ** 2
    w = abs(ss.basefrqs[0])
    j = lambda x: tau_c / (1 + (x * tau_c) ** 2)
    if frame == "lab":
        return b2 / 10 * (j(0) + 3 * j(w) + 6 * j(2 * w)), b2 / 10 * (6 * j(2 * w) - j(0))
    return b2 / 20 * (5 * j(0) + 9 * j(w) + 6 * j(2 * w)), b2 / 10 * (2 * j(0) + 3 * j(w))


def noe_transfer(r6, tau_c, B0, leak, delays_s, frame="lab"):
    """T[d, j, k]: magnetisation of spin k after selecting spin j (Solomon equations, all protons, spin diffusion included)."""
    rho, sig = dipolar_rates(tau_c, B0, frame)
    R = sig * r6
    R[np.diag_indices(len(R))] = rho * r6.sum(1) + leak
    e, V = np.linalg.eigh(0.5 * (R + R.T))
    return np.array([(V * np.exp(-e * t)) @ V.T for t in delays_s])


def inept_amplitudes(d: Draw, delta_s, t1_s, inv, carrier_ppm, hz_13C, leak=None):
    """a[k]: 1H(k) -> 13C -> 1H(k) amplitude, summed over the 13C isotopomers.

    inv[k]: inversion efficiency of proton k (1 = inverted). The first and last echo contain the selective 1H
    inversion and a hard 13C 180, so proton k evolves under J_kC but not under J(HH), except to protons
    inverted with it. t1 carries a hard 1H 180 (no J_CH evolution). Weak coupling.
    leak: if given, the one-bond signals are replaced by this value (low-pass filter of the hmbc)."""
    S = np.sin(np.pi * d.JCH * delta_s) ** 2
    if leak is not None:
        S = np.where(d.nb == 1, leak, S)
    phase = np.cos(2 * np.pi * (d.c_shifts - carrier_ppm) * hz_13C * t1_s)
    hh = (1 - inv + inv * np.cos(np.pi * d.J * delta_s)).prod(1) ** 2
    return inv * hh * ((d.c_n * phase) @ S)


def amplitudes(case, d: Draw, exps, hz_1H, hz_13C):
    """a[e, k] for every experiment and proton."""
    em = case["experiment_menu"]
    a = np.zeros((len(exps), len(d.shifts)))
    for kind in {x.kind for x in exps}:
        mine = [i for i, x in enumerate(exps) if x.kind == kind]
        delays = sorted({exps[i].delay_s for i in mine})
        m = em[kind]
        if kind in KINDS_H:
            if kind == "tocsy":
                T = np.zeros((len(delays), len(d.shifts), len(d.shifts)))
                for f in np.unique(d.frag):
                    ix = np.where(d.frag == f)[0]
                    T[np.ix_(range(len(delays)), ix, ix)] = tocsy_transfer(d.J[np.ix_(ix, ix)], delays)
            else:
                if d.r6 is None:
                    raise ValueError(f"{kind} needs candidates with conformers/r_eff (see structure.py)")
                T = noe_transfer(d.r6, d.tau_c, case["field_T"], d.leak, delays, "lab" if kind == "noesy" else "rot")
            for i in mine:
                w = gauss((d.shifts - exps[i].ppm) * hz_1H, m["selective_bw_Hz"])
                a[i] = w @ T[delays.index(exps[i].delay_s)]
        else:
            if not len(d.c_shifts):
                raise ValueError(f"{kind} needs candidates with carbons/JCH (see structure.py)")
            for i in mine:
                w = gauss((d.shifts - exps[i].ppm) * hz_1H, m["selective_bw_Hz"])
                a[i] = inept_amplitudes(d, exps[i].delay_s, exps[i].t1_s, w, m["carrier_13C_ppm"], hz_13C,
                                        m.get("onebond_leak", 0.02) if kind == "hmbc" else None)
    return a


# ------------------------------------------------------------------ readout: regions, noise, cost

class Library:
    """Everything that depends on the case but not on a parameter draw."""

    def __init__(self, case):
        self.case, self.exps = case, menu(case)
        pr = spynach.create({"isotopes": ["1H", "13C"], "magnet": case["field_T"]}, {"zeeman": {"scalar": [0.0, 0.0]}})
        self.hz_1H, self.hz_13C = (abs(x) / (2e6 * np.pi) for x in pr.basefrqs)
        # regions: +- half_width around each measured multiplet, merged where they overlap
        hw = case["readout"]["region_half_width_ppm"]
        order = sorted(range(len(case["measured_peaks"])), key=lambda i: case["measured_peaks"][i]["ppm"])
        self.regions, self.region_of = [], {}
        for i in order:
            p = case["measured_peaks"][i]["ppm"]
            if self.regions and p - hw < self.regions[-1][1]:
                self.regions[-1][1] = p + hw
            else:
                self.regions.append([p - hw, p + hw])
            self.region_of[i] = len(self.regions) - 1
        self.width_hz = np.array([(b - a) * self.hz_1H for a, b in self.regions])
        em = case["experiment_menu"]
        self.scale = np.array([NAT_13C if x.kind in KINDS_C else 1.0 for x in self.exps])
        self.model_abs = np.array([em[x.kind]["model_abs"] for x in self.exps])
        self.model_rel = np.array([em[x.kind]["model_rel"] for x in self.exps])

    def predict(self, d: Draw):
        a = amplitudes(self.case, d, self.exps, self.hz_1H, self.hz_13C)
        y = np.zeros((len(self.exps), len(self.regions)))
        reg = np.array([self.region_of[p] for p in d.peak])
        np.add.at(y.T, reg, a.T)
        return y

    def noise_1scan(self, snr):
        """Noise sigma of a region integral, one scan, in units of one proton: (E, R).
        snr = peak height / rms noise of a one-proton singlet in one 90-degree scan."""
        lw = self.case["acquisition"]["linewidth_Hz"]
        # white noise of density s per sqrt(Hz): Lorentzian height 2/(pi lw) per Hz; matched rms bandwidth 1/aq
        aq = self.case["acquisition"]["npoints"] / self.case["acquisition"]["sweep_Hz"]
        s = 2 / (np.pi * lw) / snr * np.sqrt(self.width_hz / aq)
        return s[None, :] / self.scale[:, None]

    def time_s(self, e, ns):
        m, acq = self.case["experiment_menu"][self.exps[e].kind], self.case["acquisition"]
        aq = acq["npoints"] / acq["sweep_Hz"]
        n_delay = 2 if self.exps[e].kind in KINDS_C else 1
        return (ns + m["dummy_scans"]) * (m["d1_s"] + m["selective_pulse_ms"] / 1000 + n_delay * self.exps[e].delay_s + self.exps[e].t1_s + aq)

    def spectrum(self, d: Draw, exp: Experiment, zf=1):
        """Full-resolution spectrum (ppm axis, protons per point), exact strong-coupling multiplets."""
        sim = seltocsy.Simulator({**self.case, "experiments": {"selective_bw_Hz": 30.0}})
        case1 = {**self.case, "experiment_menu": {exp.kind: self.case["experiment_menu"][exp.kind]}}
        a = amplitudes(case1, d, [exp], self.hz_1H, self.hz_13C)[0]
        out = 0.0
        for f in np.unique(d.frag):
            ix = np.where(d.frag == f)[0]
            if np.abs(a[ix]).max() < 1e-6:
                continue
            fp = seltocsy.FragmentParams(d.shifts[ix], np.triu(d.J[np.ix_(ix, ix)]))
            out = out + sim._spectrum(sim.fragment_fids_blocked(fp, [0.0], [0.0], weights=a[ix])[0, 0], zf)
        return sim.fine_axis(zf), out


def loglik(y, mu, sn, ma, mr):
    """Gaussian log-likelihood (S, N) of y (S, R) for predictions mu (N, R); per-particle variance
    sn^2 + ma^2 + (mr mu)^2: thermal noise, absolute and relative error of the idealised model."""
    v = sn ** 2 + ma ** 2 + (mr * mu) ** 2
    iv = 1 / v
    return -0.5 * ((y ** 2) @ iv.T - 2 * y @ (mu * iv).T + (mu ** 2 * iv).sum(1) + np.log(v).sum(1))
