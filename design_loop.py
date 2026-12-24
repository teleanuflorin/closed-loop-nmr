"""Sequential Bayesian experiment design over selective 1D TOCSY experiments.

State of belief: weighted particles (candidate m, draw k of its predicted spin parameters).
    p(m) = sum_k W[m, k]
Each step:
  1. for every experiment e = (target multiplet, mixing time, number of scans) estimate the
     expected information gain about the candidate identity,
         EIG(e) = H[p(m)] - E_{y ~ p(y|e)} H[p(m | y, e)]      (bits, nested Monte Carlo)
     and its cost T(e) = (ns + dummy) * (d1 + selective pulse + mixing + acquisition)
  2. run the experiment with the highest EIG / T (here: simulate it from the ground truth + noise)
  3. Bayesian update  W[m, k] <- W[m, k] * N(y; mu[m, k, e], sigma^2(ns) I)
until max_m p(m) >= stop_posterior or the time budget is used.

Usage:  python design_loop.py case_ethyl_butanoate.json [--library results/library.npz]
                                [--truth-candidate 1] [--replicates 20] [--seed 0]
"""
from __future__ import annotations

import argparse
import csv
import json
import os

import numpy as np

import seltocsy

LOG2 = np.log(2.0)


# --------------------------------------------------------------------------- noise and cost

def noise_model(case, sim):
    """Per-bin noise standard deviation for ONE scan, in units of one proton's integral."""
    acq, nz = case["acquisition"], case["noise"]
    df = acq["sweep_Hz"] / acq["npoints"]                      # Hz per point
    h1 = 2.0 / (np.pi * acq["linewidth_Hz"]) * df              # 1-proton Lorentzian peak height, protons/point
    sigma_pt = h1 / nz["snr_1H_singlet_per_scan"]
    bin_hz = acq["bin_ppm"][2] * sim.hz_per_ppm
    return sigma_pt * np.sqrt(bin_hz / df)


def exp_time(case, mix_s, ns):
    e, acq = case["experiments"], case["acquisition"]
    aq = acq["npoints"] / acq["sweep_Hz"]
    return (ns + e["dummy_scans"]) * (e["d1_s"] + e["selective_pulse_ms"] / 1000 + mix_s + aq)


# --------------------------------------------------------------------------- Bayesian pieces

def entropy_bits(p, axis=-1):
    p = np.clip(p, 1e-300, 1.0)
    return -(p * np.log(p)).sum(axis=axis) / LOG2


def loglik(y, mu, var):
    """log N(y; mu_n, var I) up to a constant, for y (S, B) and mu (N, B) -> (S, N)."""
    d2 = (y ** 2).sum(1)[:, None] - 2 * y @ mu.T + (mu ** 2).sum(1)[None, :]
    return -0.5 * d2 / var


def marginal_over_candidates(logw, M, K):
    """logw (S, M*K) -> normalised p(m) (S, M)."""
    logw = logw - logw.max(axis=1, keepdims=True)
    w = np.exp(logw).reshape(-1, M, K).sum(axis=2)
    return w / w.sum(axis=1, keepdims=True)


def eig(logW, mu_e, sigma_n, sigma_m, idx, z):
    """Expected information gain (bits) about the candidate for one experiment.

    logW (M, K) current log weights; mu_e (M, K, B) particle spectra for this experiment;
    idx (S,) particle indices drawn from W; z (S, B) standard normal noise (common random numbers).
    The particle that generated a synthetic y is left out of its own likelihood sum, so the
    estimate is not biased upwards by exact self-matches.
    """
    M, K, B = mu_e.shape
    flat = mu_e.reshape(M * K, B)
    y = flat[idx] + sigma_n * z
    ll = loglik(y, flat, sigma_n ** 2 + sigma_m ** 2)
    ll[np.arange(len(idx)), idx] = -np.inf
    p_now = np.exp(logW - logW.max())
    p_now = (p_now / p_now.sum()).sum(axis=1)
    post = marginal_over_candidates(logW.reshape(1, -1) + ll, M, K)
    return entropy_bits(p_now) - entropy_bits(post).mean()


# --------------------------------------------------------------------------- the loop

def run(case, lib, truth_spec, rng, verbose=True, log_rows=None):
    mu = lib["mu"]
    M, K, T, X, B = mu.shape
    mix_s, ns_list = lib["mix_s"], case["experiments"]["ns"]
    sim = seltocsy.Simulator(case)
    s1 = noise_model(case, sim)
    s_model = case["noise"]["model_error_per_bin"]
    priors = np.array([c["prior"] for c in case["candidates"]], float)
    logW = np.log(np.repeat(priors[:, None] / priors.sum() / K, K, axis=1))
    S = case["design"]["eig_outer_samples"]
    stop, budget = case["design"]["stop_posterior"], case["design"]["time_budget_s"]

    history = [{"step": 0, "time_s": 0.0, "posterior": (np.exp(logW).sum(1) / np.exp(logW).sum()).tolist()}]
    clock, step = 0.0, 0
    while True:
        p = np.exp(logW - logW.max()); p /= p.sum(); pm = p.sum(1)
        if pm.max() >= stop or clock >= budget:
            break
        step += 1
        idx = rng.choice(M * K, size=S, p=p.ravel())
        z = rng.standard_normal((S, B))
        best = None
        for ti in range(T):
            for xi in range(X):
                for ns in ns_list:
                    g = eig(logW, mu[:, :, ti, xi], s1 / np.sqrt(ns), s_model, idx, z)
                    cost = exp_time(case, mix_s[xi], ns)
                    rate = g / (cost / 60)
                    if log_rows is not None:
                        log_rows.append({"step": step, "target_ppm": float(lib["targets_ppm"][ti]),
                                         "mix_ms": round(1000 * float(mix_s[xi])), "ns": ns,
                                         "eig_bits": round(float(g), 5), "time_s": round(cost, 1),
                                         "bits_per_min": round(float(rate), 5)})
                    if best is None or rate > best[0]:
                        best = (rate, g, cost, ti, xi, ns)
        rate, g, cost, ti, xi, ns = best
        sigma_n = s1 / np.sqrt(ns)
        y = truth_spec[ti, xi] + sigma_n * rng.standard_normal(B)        # the "measurement"
        logW = logW + loglik(y[None, :], mu[:, :, ti, xi].reshape(M * K, B),
                             sigma_n ** 2 + s_model ** 2).reshape(M, K)
        logW -= logW.max()
        clock += cost
        p = np.exp(logW); p /= p.sum(); pm = p.sum(1)
        rec = {"step": step, "time_s": clock, "target_ppm": float(lib["targets_ppm"][ti]),
               "mix_ms": round(1000 * float(mix_s[xi])), "ns": ns, "eig_bits": float(g),
               "bits_per_min": float(rate), "posterior": pm.tolist(), "y": y}
        history.append(rec)
        if verbose:
            post = ", ".join(f"{n}: {q:.4f}" for n, q in zip(lib["names"], pm))
            print(f"step {step}: selective TOCSY at {rec['target_ppm']:.2f} ppm, mix {rec['mix_ms']} ms, "
                  f"ns {ns} ({cost:.0f} s, EIG {g:.3f} bits, {rate:.3f} bits/min) -> {post}  [t = {clock / 60:.1f} min]")
    return history


# --------------------------------------------------------------------------- plots

def make_plots(case, lib, history, replicate_histories, truth_idx, outdir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    names = list(lib["names"])
    colors = ["#2a6fdb", "#e0782f", "#3a9e5c", "#9b59b6"]

    # 1. posterior of the true candidate vs experiment time
    fig, ax = plt.subplots(figsize=(6.4, 4.0), dpi=150)
    for h in replicate_histories:
        ax.step([r["time_s"] / 60 for r in h], [r["posterior"][truth_idx] for r in h], where="post",
                color="0.75", lw=0.8)
    for m, n in enumerate(names):
        ax.step([r["time_s"] / 60 for r in history], [r["posterior"][m] for r in history], where="post",
                color=colors[m], lw=2, label=f"p({n})")
    ax.axhline(case["design"]["stop_posterior"], color="k", ls=":", lw=0.8)
    ax.set_xlabel("experiment time (min)")
    ax.set_ylabel("posterior probability")
    ax.set_ylim(-0.02, 1.02)
    ax.set_title(f"Sequential design, truth = {names[truth_idx]}\n(grey: p(truth) in {len(replicate_histories)} noise replicates)",
                 fontsize=9)
    ax.legend(fontsize=8, loc="center right")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "posterior_vs_time.png"))
    plt.close(fig)

    # 2. the first chosen experiment: predicted (binned, nominal parameters) vs measured
    first = history[1] if len(history) > 1 else None
    if first is not None:
        sim = seltocsy.Simulator(case)
        M = len(case["candidates"])
        fig, axes = plt.subplots(M + 1, 1, figsize=(7.5, 1.9 * (M + 1)), dpi=150, sharex=True, sharey=True)
        axes[0].step(lib["bins"], first["y"], where="mid", color="k", lw=0.7)
        axes[0].set_title(f"Step 1: selective TOCSY at {first['target_ppm']:.2f} ppm, mixing {first['mix_ms']} ms, "
                          f"ns {first['ns']}", fontsize=9)
        axes[0].text(0.01, 0.85, "measured (simulated from the ground truth + noise)", transform=axes[0].transAxes, fontsize=8)
        for m, cand in enumerate(case["candidates"]):
            frags = [seltocsy.expand_fragment(case, f, [0.0] * len(f["groups"]), [j[2] for j in f["J"]])
                     for f in cand["fragments"]]
            spec = sim.candidate_spectra(frags, [first["target_ppm"]], [first["mix_ms"] / 1000])[0, 0]
            axes[m + 1].step(lib["bins"], spec, where="mid", color=colors[m], lw=1)
            axes[m + 1].text(0.01, 0.85, f"predicted: {cand['name']} (prior {cand['prior']:.2f})",
                             transform=axes[m + 1].transAxes, fontsize=8, color=colors[m])
        for ax in axes:
            ax.set_ylabel("protons / bin", fontsize=8)
            ax.axhline(0, color="0.8", lw=0.5)
        axes[-1].set_xlim(4.4, 0.7)
        axes[-1].set_xlabel("1H (ppm)")
        fig.tight_layout()
        fig.savefig(os.path.join(outdir, "first_experiment.png"))
        plt.close(fig)


def eig_heatmap(rows, lib, outdir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    tg, mx = list(lib["targets_ppm"]), [round(1000 * m) for m in lib["mix_s"]]
    grid = np.zeros((len(tg), len(mx)))
    nsbest = np.zeros_like(grid, dtype=int)
    for r in rows:
        if r["step"] != 1:
            continue
        i, j = tg.index(r["target_ppm"]), mx.index(r["mix_ms"])
        if r["bits_per_min"] > grid[i, j]:
            grid[i, j], nsbest[i, j] = r["bits_per_min"], r["ns"]
    fig, ax = plt.subplots(figsize=(5.6, 3.6), dpi=150)
    im = ax.imshow(grid, cmap="viridis", aspect="auto")
    for i in range(len(tg)):
        for j in range(len(mx)):
            ax.text(j, i, f"{grid[i, j]:.2f}\nns {nsbest[i, j]}", ha="center", va="center", fontsize=6,
                    color="w" if grid[i, j] < 0.6 * grid.max() else "k")
    ax.set_xticks(range(len(mx)), [f"{m} ms" for m in mx], fontsize=7)
    ax.set_yticks(range(len(tg)), [f"{t:.2f} ppm" for t in tg], fontsize=7)
    ax.set_xlabel("TOCSY mixing time")
    ax.set_ylabel("selectively excited multiplet")
    ax.set_title("Step 1: expected information gain per minute (bits/min, best ns)", fontsize=8)
    fig.colorbar(im, ax=ax, shrink=0.8)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "eig_per_minute_step1.png"))
    plt.close(fig)


# --------------------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("case")
    ap.add_argument("--library", default="results/library.npz")
    ap.add_argument("--truth-candidate", type=int, default=None,
                    help="simulate the measurements from this candidate instead of the case's ground truth")
    ap.add_argument("--replicates", type=int, default=20, help="extra runs with fresh noise, for robustness")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="results")
    ap.add_argument("--snr", type=float, default=None, help="override noise.snr_1H_singlet_per_scan")
    a = ap.parse_args()

    case = seltocsy.load_case(a.case)
    if a.snr is not None:
        case["noise"]["snr_1H_singlet_per_scan"] = a.snr
    lib = dict(np.load(a.library))
    os.makedirs(a.out, exist_ok=True)
    truth_idx = case["truth"]["candidate"]
    truth_spec = lib["truth"]
    if a.truth_candidate is not None and a.truth_candidate != truth_idx:
        truth_idx = a.truth_candidate
        sim = seltocsy.Simulator(case)
        frags = seltocsy.sample_candidate(case, case["candidates"][truth_idx], np.random.default_rng(12345))
        truth_spec = sim.candidate_spectra(frags, list(lib["targets_ppm"]), list(lib["mix_s"]))
    tag = f"truth{truth_idx}_snr{case['noise']['snr_1H_singlet_per_scan']:g}"
    print(f"ground truth: {lib['names'][truth_idx]}")

    rows = []
    rng = np.random.default_rng(a.seed)
    history = run(case, lib, truth_spec, rng, verbose=True, log_rows=rows)

    reps = []
    for r in range(a.replicates):
        reps.append(run(case, lib, truth_spec, np.random.default_rng(1000 + r), verbose=False))

    outdir = os.path.join(a.out, tag)
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, "eig_table.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        wr.writerows(rows)
    final = [h[-1] for h in reps]
    summary = {
        "ground_truth": str(lib["names"][truth_idx]),
        "prior": history[0]["posterior"],
        "steps": [{k: v for k, v in r.items() if k != "y"} for r in history[1:]],
        "final_posterior": history[-1]["posterior"],
        "total_time_min": history[-1]["time_s"] / 60,
        "replicates": {
            "n": len(reps),
            "reached_stop_and_correct": int(sum(h["posterior"][truth_idx] >= case["design"]["stop_posterior"] for h in final)),
            "converged_to_wrong_candidate": int(sum(max(h["posterior"]) >= case["design"]["stop_posterior"]
                                                    and h["posterior"][truth_idx] < 0.5 for h in final)),
            "median_time_min": float(np.median([h["time_s"] for h in final]) / 60) if final else None,
            "max_time_min": float(np.max([h["time_s"] for h in final]) / 60) if final else None,
            "median_steps": float(np.median([h["step"] for h in final])) if final else None,
        },
    }
    with open(os.path.join(outdir, "summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)
    make_plots(case, lib, history, reps, truth_idx, outdir)
    eig_heatmap(rows, lib, outdir)
    print(json.dumps(summary["replicates"], indent=1))
    print(f"wrote {outdir}/summary.json, eig_table.csv, posterior_vs_time.png, first_experiment.png, eig_per_minute_step1.png")


if __name__ == "__main__":
    main()
