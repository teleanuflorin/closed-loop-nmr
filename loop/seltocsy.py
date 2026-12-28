"""Spynach simulation of z-filtered selective 1D TOCSY spectra for candidate structures.

One candidate = several isolated spin fragments (protons separated by a carbonyl or an
ester oxygen do not couple). Each fragment is simulated as its own Spynach spin system in
Hilbert space (zeeman-hilb) and the spectra are summed.

Pulse sequence (idealised, see README):
    selective Gaussian 90 on the target multiplet  ->  isotropic mixing (DIPSI-like) for tau_m
    ->  z-filter with ideal zero-quantum suppression  ->  read 90  ->  acquire
In practice the selective 90 and read 90 commute with the isotropic mixing, so we start from
the selectively weighted longitudinal state sum_k w_k Lz_k, mix under the pure J Hamiltonian
(which conserves it), keep the diagonal (Zeeman product populations only = z-filter with
ZQ suppression), then apply a hard 90 about y and acquire.

Spectra are normalised so that one proton fully excited integrates to 1, and are integrated
into fixed ppm bins (the features used by the Bayesian design).
"""
from __future__ import annotations

import json
import os
from dataclasses import dataclass

import numpy as np
import spynach
from spynach.plotting import axis_1d


# --------------------------------------------------------------------------- case handling

def load_case(path):
    with open(path) as fh:
        return json.load(fh)


@dataclass
class FragmentParams:
    shifts_ppm: np.ndarray   # one entry per spin (equivalent protons expanded)
    J_Hz: np.ndarray         # nspins x nspins, upper triangle used


def expand_fragment(case, frag, group_shift_offsets, group_J):
    """Expand a fragment of proton groups to individual spins.

    group_shift_offsets: ppm offset per group added to the assigned measured peak centre.
    group_J: J value per entry of frag['J'] (same order).
    """
    peaks = case["measured_peaks"]
    shifts, owner = [], []
    for gi, g in enumerate(frag["groups"]):
        for _ in range(g["n"]):
            shifts.append(peaks[g["peak"]]["ppm"] + g.get("dppm", 0.0) + group_shift_offsets[gi])
            owner.append(gi)
    n = len(shifts)
    J = np.zeros((n, n))
    for (ga, gb, *_), jval in zip(frag["J"], group_J):
        for a in range(n):
            for b in range(n):
                if owner[a] == ga and owner[b] == gb:
                    i, j = min(a, b), max(a, b)
                    J[i, j] = jval
    return FragmentParams(np.array(shifts), J)


def sample_candidate(case, cand, rng):
    """One draw of a candidate's spin parameters from the prediction-uncertainty model."""
    su, sj = case["uncertainty"]["shift_ppm"], case["uncertainty"]["J_Hz"]
    out = []
    for frag in cand["fragments"]:
        offs = rng.normal(0.0, su, size=len(frag["groups"]))
        js = [j[2] + rng.normal(0.0, j[3] if len(j) > 3 else sj) for j in frag["J"]]   # optional per-coupling sigma
        out.append(expand_fragment(case, frag, offs, js))
    return out


def truth_params(case):
    t = case["truth"]
    cand = case["candidates"][t["candidate"]]
    if "J" not in t:   # truth = one draw from the candidate's own uncertainty model, with a fixed seed
        return sample_candidate(case, cand, np.random.default_rng(t.get("seed", 777)))
    return [expand_fragment(case, frag, offs, js)
            for frag, offs, js in zip(cand["fragments"], t["shift_ppm_offsets"], t["J"])]


# --------------------------------------------------------------------------- Spynach simulation

class Simulator:
    def __init__(self, case):
        self.case = case
        acq = case["acquisition"]
        self.B0 = case["field_T"]
        self.sweep = acq["sweep_Hz"]
        self.npoints = acq["npoints"]
        self.lw = acq["linewidth_Hz"]
        lo, hi, step = acq["bin_ppm"]
        self.bin_edges = np.round(np.arange(lo, hi + step / 2, step), 6)
        self.bin_centres = 0.5 * (self.bin_edges[:-1] + self.bin_edges[1:])
        self.exp = case["experiments"]
        # carrier frequency (Hz per ppm) for 1H at this field, from Spynach's isotope table
        probe = spynach.create({"isotopes": ["1H"], "magnet": self.B0}, {"zeeman": {"scalar": [0.0]}})
        self.hz_per_ppm = abs(probe.basefrqs[0]) / (2 * np.pi) / 1e6
        self.offset_hz = acq["offset_ppm"] * self.hz_per_ppm
        self.t = np.arange(self.npoints) / self.sweep
        self.window = np.exp(-np.pi * self.lw * self.t)
        self.window[0] *= 0.5            # first-point correction, as Spinach's apodisation
        pars = {"spins": ["1H"], "offset": self.offset_hz, "sweep": self.sweep,
                "zerofill": self.npoints, "axis_units": "ppm"}
        self.ppm_axis, _ = axis_1d(probe, pars)
        self._bin_index = np.digitize(self.ppm_axis, self.bin_edges) - 1
        self.dense_max_spins = 8      # larger fragments use fragment_fids_blocked
        self.grid_factor = 64         # frequency grid of fragment_fids_blocked: sweep / (npoints * grid_factor)

    # -- one fragment
    def _spin_system(self, fp: FragmentParams):
        n = len(fp.shifts_ppm)
        coup = [[float(fp.J_Hz[i, j]) if j > i and fp.J_Hz[i, j] != 0 else 0 for j in range(n)] for i in range(n)]
        ss = spynach.create({"isotopes": ["1H"] * n, "magnet": self.B0},
                            {"zeeman": {"scalar": [float(x) for x in fp.shifts_ppm]},
                             "coupling": {"scalar": coup}})
        return spynach.basis(ss, {"formalism": "zeeman-hilb", "approximation": "none"})

    def fragment_spectra(self, fp: FragmentParams, targets_ppm, mix_s, binned=True, zf=1):
        """Spectra, shape (len(targets), len(mix), nbins), for one fragment.

        binned=False returns the full spectrum on self.fine_axis(zf) instead of bin integrals,
        zero-filled zf times (zf > 1 only interpolates the plot; the data are the same FID)."""
        if len(fp.shifts_ppm) > self.dense_max_spins:
            fids = self.fragment_fids_blocked(fp, targets_ppm, mix_s)
            return np.array([[self._bin(f) if binned else self._spectrum(f, zf) for f in row] for row in fids])
        ss = self._spin_system(fp)
        n = ss.nspins
        H = spynach.hamiltonian(spynach.assume(ss, "nmr"))
        H = spynach.frqoffset(ss, H, {"spins": ["1H"], "offset": self.offset_hz})
        HJ = spynach.hamiltonian(spynach.assume(ss, "nmr", "couplings"))   # isotropic mixing
        H, HJ = _dense(H), _dense(HJ)
        Ly = _dense(spynach.operator(ss, "Ly", "1H"))
        read = _dense(spynach.propagator(ss, Ly, np.pi / 2))
        coil = _dense(spynach.state(ss, "L+", "1H"))
        Lz = [_dense(spynach.state(ss, ["Lz"], [k])) for k in range(n)]

        # Acquisition is linear in the post-mixing state and that state is diagonal (z-filter),
        # so we diagonalise H once and evaluate FIDs analytically (equivalent to
        # spynach.evolution(..., 'observable'), checked in self_test()).
        E, V = np.linalg.eigh(H)
        coil_e = V.conj().T @ coil @ V
        read_e = V.conj().T @ read

        # mixing propagators
        EJ, VJ = np.linalg.eigh(HJ)
        bw = self.exp["selective_bw_Hz"]
        width = len(self.bin_centres) if binned else self.npoints * zf
        out = np.zeros((len(targets_ppm), len(mix_s), width))
        for ti, tppm in enumerate(targets_ppm):
            dnu = (fp.shifts_ppm - tppm) * self.hz_per_ppm
            w = np.exp(-4 * np.log(2) * (dnu / bw) ** 2)
            if w.max() < 1e-4:
                continue
            # Hilbert-space traces grow with the dimension: divide by dim/2 so one proton -> integral 1
            rho0 = sum(wk * Lzk for wk, Lzk in zip(w, Lz) if wk > 1e-6) / (H.shape[0] / 2)
            for mi, tm in enumerate(mix_s):
                if tm > 0:
                    U = VJ @ np.diag(np.exp(-1j * EJ * tm)) @ VJ.conj().T
                    rho = U @ rho0 @ U.conj().T
                else:
                    rho = rho0
                rho = np.diag(np.diag(rho))                       # z-filter + ZQ suppression
                rho_e = read_e @ rho @ read_e.conj().T            # read 90 about y, eigenbasis of H
                fid = self._fid(E, coil_e, rho_e)
                out[ti, mi] = self._bin(fid) if binned else self._spectrum(fid, zf)
        return out

    def fragment_fids_blocked(self, fp: FragmentParams, targets_ppm, mix_s, read_sign=1.0, weights=None):
        """FIDs, shape (len(targets), len(mix), npoints), for a fragment too large for dense algebra.

        Same experiment and normalisation as fragment_spectra, organised for 10-15 spins:
          * H and the mixing Hamiltonian conserve total Mz, so both are diagonalised block by block;
          * after the z-filter the state is diagonal, diag(p). Writing it in product operators,
            diag(p) = sum_S a_S prod_{k in S} sigma_z,k (a = Walsh-Hadamard transform of p), the hard
            90 about y turns every sigma_z into sigma_x, so the read state has elements
            rho_ab = a[mask(a) XOR mask(b)]; only its Mz = m+1 <- m blocks are observable with L+;
          * the lines (amplitude, frequency) are put on a frequency grid sweep/(npoints*grid_factor)
            by linear interpolation and the FID is one FFT of that grid (relative error ~1e-3 at the
            end of the FID, where the line-broadening window is already ~2e-3).
        Checked against the dense path in self_test().
        weights: optional initial Lz amplitude of every spin, replacing the selective-pulse profile."""
        ss = self._spin_system(fp)
        n = ss.nspins
        dim = 2 ** n
        H = spynach.frqoffset(ss, spynach.hamiltonian(spynach.assume(ss, "nmr")), {"spins": ["1H"], "offset": self.offset_hz})
        HJ = spynach.hamiltonian(spynach.assume(ss, "nmr", "couplings"))
        H, HJ = _csr(H), _csr(HJ)
        coil = _csr(spynach.state(ss, "L+", "1H"))
        dz = np.array([_csr(spynach.state(ss, ["Lz"], [k])).diagonal().real for k in range(n)])   # (n, dim), +-1/2
        mask = ((dz < 0).astype(np.int64) << np.arange(n)[:, None]).sum(axis=0)
        mz = np.round(dz.sum(axis=0) * 2).astype(int)          # 2*Mz
        levels = sorted(set(mz.tolist()))
        idx = {m: np.where(mz == m)[0] for m in levels}

        def blocks(A):
            out = {}
            for m in levels:
                B = A[idx[m]][:, idx[m]].toarray()
                if np.abs(B.imag).max() < 1e-9 * max(1.0, np.abs(B).max()):
                    B = B.real
                out[m] = np.linalg.eigh(B)
            return out

        offblock = sum(abs(A[idx[m]][:, np.setdiff1d(np.arange(dim), idx[m])]).sum() for A in (H, HJ) for m in levels)
        assert offblock < 1e-9, "Hamiltonian does not conserve Mz"
        EH, EJ = blocks(H), blocks(HJ)
        pairs = [(m + 2, m) for m in levels if m + 2 in idx]   # (Mz+1, Mz) in units of 1/2
        C = {}
        frq = {}
        for hi, lo in pairs:
            Vh, Vl = EH[hi][1], EH[lo][1]
            cb = coil[idx[hi]][:, idx[lo]].toarray()
            C[hi] = np.conj(Vh).T @ cb @ Vl
            frq[hi] = (EH[hi][0][:, None] - EH[lo][0][None, :]).ravel()
        bw = self.exp["selective_bw_Hz"]
        L = self.npoints * self.grid_factor
        dnu_grid = self.sweep / L
        fids = np.zeros((len(targets_ppm), len(mix_s), self.npoints), complex)
        sign_of = np.array([read_sign ** bin(S).count("1") for S in range(dim)])
        # |U_ab|^2 of the mixing propagator, per Mz block and mixing time (independent of the target)
        mixP = {}
        for mi, tm in enumerate(mix_s):
            if tm > 0:
                for m in levels:
                    e, V = EJ[m]
                    mixP[mi, m] = np.abs((V * np.exp(-1j * e * tm)) @ np.conj(V).T) ** 2
        for ti, tppm in enumerate(targets_ppm):
            w = np.exp(-4 * np.log(2) * ((fp.shifts_ppm - tppm) * self.hz_per_ppm / bw) ** 2)
            if weights is not None:
                w = np.asarray(weights, float)
            elif w.max() < 1e-4:
                continue
            else:
                w = np.where(w > 1e-6, w, 0.0)
            d0 = (w[:, None] * dz).sum(axis=0) / (dim / 2)
            for mi, tm in enumerate(mix_s):
                p = np.zeros(dim)
                for m in levels:
                    if tm > 0:
                        p[idx[m]] = mixP[mi, m] @ d0[idx[m]]
                    else:
                        p[idx[m]] = d0[idx[m]]
                q = np.zeros(dim)
                q[mask] = p
                a = _wht(q) / dim * sign_of
                grid_re = np.zeros(L)
                grid_im = np.zeros(L)
                for hi, lo in pairs:
                    rb = a[mask[idx[hi]][:, None] ^ mask[idx[lo]][None, :]]
                    R = np.conj(EH[hi][1]).T @ rb @ EH[lo][1]
                    amp = (np.conj(C[hi]) * R).ravel()
                    keep = np.abs(amp) > 1e-12
                    g = (frq[hi][keep] / (2 * np.pi)) / dnu_grid
                    g0 = np.floor(g)
                    f = g - g0
                    g0 = g0.astype(np.int64) % L
                    ak = amp[keep]
                    for gi, wt in ((g0, 1 - f), ((g0 + 1) % L, f)):
                        grid_re += np.bincount(gi, weights=ak.real * wt, minlength=L)
                        grid_im += np.bincount(gi, weights=ak.imag * wt, minlength=L)
                fids[ti, mi] = np.fft.fft(grid_re + 1j * grid_im)[: self.npoints]
        return fids

    def _fid(self, E, coil_e, rho_e):
        # hdot(coil, rho(t)) = sum_ab conj(coil_ab) rho_ab exp(-i (E_a - E_b) t)
        amp = (np.conj(coil_e) * rho_e).ravel()
        frq = (E[:, None] - E[None, :]).ravel()
        keep = np.abs(amp) > 1e-12
        return (amp[keep][None, :] * np.exp(-1j * np.outer(self.t, frq[keep]))).sum(axis=1)

    def _spectrum(self, fid, zf=1):
        """Real spectrum in 'protons per point': one proton (Lx, detected amplitude 1/2) sums to 1."""
        n = self.npoints * zf
        spec = np.fft.fftshift(np.fft.fft(fid * self.window, n))
        return spec.real * 4.0 / n

    def fine_axis(self, zf=1):
        """ppm axis of the unbinned spectrum zero-filled zf times."""
        if zf == 1:
            return self.ppm_axis
        probe = spynach.create({"isotopes": ["1H"], "magnet": self.B0}, {"zeeman": {"scalar": [0.0]}})
        pars = {"spins": ["1H"], "offset": self.offset_hz, "sweep": self.sweep,
                "zerofill": self.npoints * zf, "axis_units": "ppm"}
        return axis_1d(probe, pars)[0]

    def _bin(self, fid):
        spec = self._spectrum(fid)
        b = np.zeros(len(self.bin_centres))
        ok = (self._bin_index >= 0) & (self._bin_index < len(b))
        np.add.at(b, self._bin_index[ok], spec[ok])
        return b

    def candidate_spectra(self, frags, targets_ppm, mix_s):
        return sum(self.fragment_spectra(fp, targets_ppm, mix_s) for fp in frags)

    def fine_spectrum(self, frags, target_ppm, mix):
        """Unbinned spectrum on self.ppm_axis, for plotting."""
        return self.ppm_axis, sum(self.fragment_spectra(fp, [target_ppm], [mix], binned=False)[0, 0] for fp in frags)


def _csr(A):
    import scipy.sparse as sp
    return sp.csr_matrix(A)


def _wht(x):
    """Fast Walsh-Hadamard transform (unnormalised): out[S] = sum_i x[i] (-1)^popcount(S & i)."""
    x = x.copy()
    h = 1
    while h < len(x):
        x = x.reshape(-1, 2, h)
        x = np.stack([x[:, 0] + x[:, 1], x[:, 0] - x[:, 1]], axis=1).reshape(-1)
        h *= 2
    return x


def _dense(A):
    return A.toarray() if hasattr(A, "toarray") else np.asarray(A)


# --------------------------------------------------------------------------- checks

def self_test(case):
    """Check the analytic acquisition against spynach.liquid/evolution, and the normalisation."""
    sim = Simulator(case)
    fp = truth_params(case)[0]
    ss = sim._spin_system(fp)
    # hard 90 from Lz: every proton should integrate to 1
    pars = {"spins": ["1H"], "offset": sim.offset_hz, "sweep": sim.sweep, "npoints": sim.npoints,
            "rho0": spynach.state(ss, "Lz", "1H"), "coil": spynach.state(ss, "L+", "1H")}

    def pulse_acquire(spin_system, parameters, H, R, K):
        Ly = spynach.operator(spin_system, "Ly", "1H")
        P = spynach.propagator(spin_system, Ly, np.pi / 2)
        rho = P @ parameters["rho0"] @ P.conj().T
        return spynach.evolution(spin_system, H, rho, 1 / parameters["sweep"], parameters["npoints"] - 1,
                                 "observable", coil=parameters["coil"])

    fid_ref = spynach.liquid(ss, pulse_acquire, pars, "nmr")
    H = _dense(spynach.frqoffset(ss, spynach.hamiltonian(spynach.assume(ss, "nmr")),
                                 {"spins": ["1H"], "offset": sim.offset_hz}))
    E, V = np.linalg.eigh(H)
    Ly = _dense(spynach.operator(ss, "Ly", "1H"))
    read = _dense(spynach.propagator(ss, Ly, np.pi / 2))
    rho = read @ _dense(spynach.state(ss, "Lz", "1H")) @ read.conj().T
    fid_an = sim._fid(E, V.conj().T @ _dense(spynach.state(ss, "L+", "1H")) @ V, V.conj().T @ rho @ V)
    err = np.max(np.abs(fid_an - fid_ref)) / np.max(np.abs(fid_ref))
    fid_ref = fid_ref / (H.shape[0] / 2)
    total = sim._bin(fid_ref).sum()
    # where does the OCH2 quartet land?
    b = sim._bin(fid_ref)
    centre = (b * sim.bin_centres).sum() / b.sum()
    # the blocked algorithm (used for fragments > dense_max_spins) against the dense one, on the 7-spin fragment
    fp7 = max(truth_params(case), key=lambda f: len(f.shifts_ppm))
    tg = [float(np.mean(fp7.shifts_ppm[:2]))]
    sim.dense_max_spins = 99
    dense = sim.fragment_spectra(fp7, tg, [0.0, 0.04], binned=False)
    sim.dense_max_spins = 0
    blk = sim.fragment_spectra(fp7, tg, [0.0, 0.04], binned=False)
    sim.dense_max_spins = 8
    blocked_err = float(np.abs(blk - dense).max() / np.abs(dense).max())
    return {"fid_rel_err_vs_spynach_evolution": float(err),
            "blocked_vs_dense_spectrum_rel_err": blocked_err,
            "integral_protons": float(total), "expected_protons": int(ss.nspins),
            "intensity_weighted_centre_ppm": float(centre),
            "expected_centre_ppm": float(np.mean(fp.shifts_ppm))}


if __name__ == "__main__":
    import sys
    print(json.dumps(self_test(load_case(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "examples", "case_ethyl_butanoate.json"))), indent=1))
