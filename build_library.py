"""Simulate every candidate experiment for every particle (draw of predicted spin parameters).

Output: results/library.npz with
    mu      (n_candidates, n_particles, n_targets, n_mix, n_bins)  binned spectra of the particles
    truth   (n_targets, n_mix, n_bins)                             binned spectra of the ground truth
    bins, targets_ppm, mix_s, candidate names
The particles approximate p(spectrum | candidate) under the prediction uncertainty in the case file.

Usage:  python build_library.py case_ethyl_butanoate.json [--workers 4] [--seed 1]
"""
from __future__ import annotations

import argparse
import multiprocessing as mp
import os
import time

import numpy as np

import seltocsy

_SIM = None
_CASE = None


def _init(case_path):
    global _SIM, _CASE
    _CASE = seltocsy.load_case(case_path)
    _SIM = seltocsy.Simulator(_CASE)


def _job(args):
    ci, seed = args
    rng = np.random.default_rng(seed)
    cand = _CASE["candidates"][ci]
    frags = seltocsy.sample_candidate(_CASE, cand, rng)
    targets = [_CASE["measured_peaks"][t]["ppm"] for t in _CASE["experiments"]["targets"]]
    mix = [m / 1000 for m in _CASE["experiments"]["mix_ms"]]
    return ci, _SIM.candidate_spectra(frags, targets, mix)


def build(case_path, out_path, workers=4, seed=1):
    case = seltocsy.load_case(case_path)
    K = case["design"]["particles_per_candidate"]
    M = len(case["candidates"])
    jobs = [(ci, seed * 100003 + ci * 1009 + k) for ci in range(M) for k in range(K)]
    t0 = time.time()
    ctx = mp.get_context("spawn")
    with ctx.Pool(workers, initializer=_init, initargs=(case_path,)) as pool:
        results = pool.map(_job, jobs, chunksize=4)
    _init(case_path)
    targets = [case["measured_peaks"][t]["ppm"] for t in case["experiments"]["targets"]]
    mix = [m / 1000 for m in case["experiments"]["mix_ms"]]
    mu = np.zeros((M, K) + results[0][1].shape)
    count = [0] * M
    for ci, spec in results:
        mu[ci, count[ci]] = spec
        count[ci] += 1
    truth = _SIM.candidate_spectra(seltocsy.truth_params(case), targets, mix)
    np.savez_compressed(out_path, mu=mu, truth=truth, bins=_SIM.bin_centres, targets_ppm=np.array(targets),
                        mix_s=np.array(mix), names=np.array([c["name"] for c in case["candidates"]]))
    print(f"library: {M} candidates x {K} particles x {len(targets)} targets x {len(mix)} mixing times "
          f"x {mu.shape[-1]} bins in {time.time() - t0:.0f} s -> {out_path}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("case")
    ap.add_argument("--out", default="results/library.npz")
    ap.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1))
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    build(a.case, a.out, a.workers, a.seed)
