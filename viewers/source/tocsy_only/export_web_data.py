"""Export the Spynach library and noise/time settings to JSON for the browser page.

Usage: python export_web_data.py case.json [--lib results/library.npz] [--fine results/fine.npz] [--out results/web_data.json]

Only bins where some particle or truth spectrum exceeds 1e-3 protons are kept; the other bins are
(numerically) zero for every hypothesis and only add the same noise term to every likelihood.
"""
import base64, gzip, json, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "loop"))
import seltocsy, design_loop

import argparse
ap = argparse.ArgumentParser()
ap.add_argument("case", nargs="?", default="case_ethyl_butanoate.json")
ap.add_argument("--lib", default="results/library.npz")
ap.add_argument("--fine", default="results/fine.npz")
ap.add_argument("--out", default="results/web_data.json")
a = ap.parse_args()
case = seltocsy.load_case(a.case)
lib = dict(np.load(a.lib))
sim = seltocsy.Simulator(case)
# ground truth for each candidate: case truth for its candidate, sampled draw (seed 12345) for the other(s)
truths = []
for m, cand in enumerate(case["candidates"]):
    if m == case["truth"]["candidate"]:
        truths.append(lib["truth"])
    else:
        frags = seltocsy.sample_candidate(case, cand, np.random.default_rng(12345))
        truths.append(sim.candidate_spectra(frags, list(lib["targets_ppm"]), list(lib["mix_s"])))
truths = np.array(truths)
act = (np.abs(lib["mu"]).max(axis=(0, 1, 2, 3)) > 1e-3) | (np.abs(truths).max(axis=(0, 1, 2)) > 1e-3)
r = lambda a: np.round(a[..., act], 4).tolist()
acq, ex = case["acquisition"], case["experiments"]
out = {
    "case": case["name"], "short": case.get("short", case["name"]), "prior_source": case.get("prior_source", ""),
    "truth_default": case["truth"]["candidate"], "source": case["source"], "prior_note": case["prior_note"],
    "candidates": [{"name": c["name"], "smiles": c["smiles"], "prior": c["prior"]} for c in case["candidates"]],
    "peaks": case["measured_peaks"],
    "bins_ppm": np.round(lib["bins"][act], 4).tolist(),
    "all_bins_ppm": [float(lib["bins"][0]), float(lib["bins"][-1]), case["acquisition"]["bin_ppm"][2]],
    "targets_ppm": lib["targets_ppm"].tolist(), "mix_ms": [round(1000 * m) for m in lib["mix_s"]],
    "ns": ex["ns"], "d1_s": ex["d1_s"], "sel_ms": ex["selective_pulse_ms"], "dummy": ex["dummy_scans"],
    "aq_s": acq["npoints"] / acq["sweep_Hz"],
    "sigma1_per_snr1": float(design_loop.noise_model({**case, "noise": {**case["noise"], "snr_1H_singlet_per_scan": 1.0}}, sim)),
    "snr": case["noise"]["snr_1H_singlet_per_scan"], "model_error": case["noise"]["model_error_per_bin"],
    "stop": case["design"]["stop_posterior"], "budget_s": case["design"]["time_budget_s"],
    "mu": r(lib["mu"]), "truth": r(truths),
}
def merged_windows(w):
    """Plot windows around the multiplets, overlapping ones merged: [[lo, hi], ...]."""
    out = []
    for lo, hi in sorted(map(tuple, w)):
        if out and lo <= out[-1][1]:
            out[-1][1] = max(out[-1][1], hi)
        else:
            out.append([lo, hi])
    return [[round(lo, 4), round(hi, 4)] for lo, hi in out]


# full-resolution spectra for the plots only (results/fine.npz from build_fine.py): int16, gzip, base64
if os.path.exists(a.fine):
    f = np.load(a.fine)
    ppm, d = f["ppm"], float(np.median(np.diff(f["ppm"])))
    lo_edge = case["acquisition"]["bin_ppm"][0]
    i0 = int(np.ceil((lo_edge - ppm[0]) / d - 1e-9))            # full uniform grid starts at ppm[0] + i0*d >= lo_edge
    grid_idx = np.round((ppm - ppm[0]) / d).astype(int) - i0
    assert np.allclose(ppm, ppm[0] + (grid_idx + i0) * d, atol=1e-7 * abs(d) + 1e-9)
    n_full = int(np.floor((case["acquisition"]["bin_ppm"][1] - (ppm[0] + i0 * d)) / d)) + 1
    runs = np.split(grid_idx, np.where(np.diff(grid_idx) != 1)[0] + 1)
    fine_truth = f["truth"]
    scale = np.maximum(np.abs(f["mu"]).max(axis=(0, 1, 4)), np.abs(fine_truth).max(axis=(0, 3)))   # (T, X)
    QMAX = 4095   # 12-bit: plenty for plotting, and it compresses about 2x better than 16-bit
    q = lambda a, sc: base64.b64encode(gzip.compress(np.round(a / sc[..., None] * QMAX).astype("<i2").tobytes(), 9)).decode()
    out["fine"] = {"ppm0": float(ppm[0] + i0 * d), "d_ppm": d, "n": n_full,
                   "runs": [[int(r[0]), len(r)] for r in runs],
                   "windows": merged_windows(f["windows"]), "zf": int(f["zf"]),
                   "scale": scale.tolist(), "qmax": QMAX, "mu": q(f["mu"], scale), "truth": q(fine_truth, scale),
                   "shape_mu": list(f["mu"].shape), "shape_truth": list(fine_truth.shape)}
out["hz_per_ppm"] = sim.hz_per_ppm
out["sel_bw_Hz"] = case["experiments"]["selective_bw_Hz"]
out["bin_lo_edge"] = case["acquisition"]["bin_ppm"][0]
json.dump(out, open(a.out, "w"), separators=(",", ":"))
print("active bins", int(act.sum()), "of", act.size)
