"""Full-resolution spectra for the browser page's plots (display only; the statistics use the 0.01 ppm bins).

Re-simulates exactly the particles of build_library.py (same seeds) and the ground truths of
export_web_data.py with binned=False, and keeps the points of the Spynach ppm axis that fall in a
window around each measured multiplet.

Output: results/fine.npz with
    ppm     (P,)                                      ppm of the kept points (Spynach axis, zero-filled ZF times)
    mu      (n_candidates, n_particles, n_targets, n_mix, P)  protons per point
    truth   (n_candidates, n_targets, n_mix, P)
    windows (n_peaks, 2)                              ppm range of each window

Usage:  python build_fine.py case_ethyl_butanoate.json [--workers 4] [--seed 1] [--half-width 0.1]
"""
from __future__ import annotations

import argparse
import multiprocessing as mp
import os
import time

import numpy as np

import seltocsy

_SIM = _CASE = None


def _init(case_path):
    global _SIM, _CASE
    _CASE = seltocsy.load_case(case_path)
    _SIM = seltocsy.Simulator(_CASE)


ZF = 2   # display zero-filling: 0.37 Hz per point, about 4 points per 1.5 Hz linewidth


def _fine(frags, zf=ZF):
    targets = [_CASE["measured_peaks"][t]["ppm"] for t in _CASE["experiments"]["targets"]]
    mix = [m / 1000 for m in _CASE["experiments"]["mix_ms"]]
    return sum(_SIM.fragment_spectra(fp, targets, mix, binned=False, zf=zf) for fp in frags)


def _job(args):
    ci, seed = args
    frags = seltocsy.sample_candidate(_CASE, _CASE["candidates"][ci], np.random.default_rng(seed))
    return ci, _fine(frags)


def build(case_path, out_path, workers, seed, hw):
    case = seltocsy.load_case(case_path)
    K, M = case["design"]["particles_per_candidate"], len(case["candidates"])
    # same seeds and order as build_library.build
    jobs = [(ci, seed * 100003 + ci * 1009 + k) for ci in range(M) for k in range(K)]
    t0 = time.time()
    with mp.get_context("spawn").Pool(workers, initializer=_init, initargs=(case_path,)) as pool:
        results = pool.map(_job, jobs, chunksize=4)
    _init(case_path)
    ppm = _SIM.fine_axis(ZF)
    windows = np.array([[p["ppm"] - hw, p["ppm"] + hw] for p in case["measured_peaks"]])
    keep = np.zeros(ppm.shape, bool)
    for lo, hi in windows:
        keep |= (ppm >= lo) & (ppm <= hi)
    mu = np.zeros((M, K) + results[0][1].shape[:-1] + (int(keep.sum()),))
    count = [0] * M
    for ci, spec in results:
        mu[ci, count[ci]] = spec[..., keep]
        count[ci] += 1
    # ground truths, as export_web_data.py: case truth for its candidate, seed-12345 draw for the others
    truth = []
    for m, cand in enumerate(case["candidates"]):
        frags = (seltocsy.truth_params(case) if m == case["truth"]["candidate"]
                 else seltocsy.sample_candidate(case, cand, np.random.default_rng(12345)))
        truth.append(_fine(frags)[..., keep])
    truth = np.array(truth)
    # outside the windows the signal must be negligible, or the plots would hide something
    lib = np.load(os.path.join(os.path.dirname(out_path) or ".", "library.npz"))
    outside = np.abs(_fine(seltocsy.truth_params(case))[..., ~keep]).max() / np.abs(truth).max()
    full_tr = _fine(seltocsy.truth_params(case), zf=1)
    rebinned = np.zeros(lib["truth"].shape)
    idx = _SIM._bin_index
    ok = (idx >= 0) & (idx < rebinned.shape[-1])
    np.add.at(rebinned.reshape(-1, rebinned.shape[-1]).T, idx[ok], full_tr.reshape(-1, full_tr.shape[-1])[:, ok].T)
    np.savez_compressed(out_path, ppm=ppm[keep], mu=mu, truth=truth, windows=windows, zf=ZF)
    print(f"fine spectra: {mu.shape} in {time.time() - t0:.0f} s -> {out_path}; "
          f"max |signal| outside windows / max = {outside:.1e}; "
          f"rebinned truth vs library max diff = {np.abs(rebinned - lib['truth']).max():.1e}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("case")
    ap.add_argument("--out", default="results/fine.npz")
    ap.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1))
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--half-width", type=float, default=0.1)
    a = ap.parse_args()
    build(a.case, a.out, a.workers, a.seed, a.half_width)
