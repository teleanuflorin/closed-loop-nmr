"""Figure for the taxane-004 stereo case: what each kind of experiment is worth, and what the four candidates
predict for the experiments that separate them. python fig_multi.py case.json outdir"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "loop"))
import design_multi as dm
import selexp
import seltocsy

case, out = seltocsy.load_case(sys.argv[1]), sys.argv[2]
lib = selexp.Library(case)
mu = np.load(f"{out}/library.npz")["mu"]
M, K = mu.shape[:2]
pr = np.array([c["prior"] for c in case["candidates"]])
logW = np.log(np.repeat(pr[:, None] / K, K, 1))
KC = {"tocsy": "#2a6fdb", "noesy": "#e0782f", "hsqc": "#3a9e5c", "hmbc": "#8e5bb5"}
CC = ["#2a6fdb", "#7fb0f0", "#e0782f", "#8a3b0c"]
names = [c["name"] for c in case["candidates"]]

# 1. best information per minute of every kind against sensitivity, first step
snrs, cache = [1, 3, 10, 30, 100, 1000], f"{out}/best_by_kind.json"        # delete the file to recompute
if not os.path.exists(cache):
    best = {k: [] for k in KC}
    for s in snrs:
        rows = dm.table(lib, mu, logW, s, range(len(lib.exps)), np.random.default_rng(0))
        for k in KC:
            r = next(r for r in rows if lib.exps[r[3]].kind == k)
            best[k].append((r[0], r[1], lib.exps[r[3]].label(), r[4]))
    json.dump({"snr": snrs, "best": best}, open(cache, "w"), indent=1, ensure_ascii=False)
best = json.load(open(cache))["best"]
fig, ax = plt.subplots(figsize=(5.6, 3.8), dpi=170)
for k in KC:
    y = [b[0] for b in best[k]]
    ax.loglog(snrs, y, "o-", color=KC[k], lw=1.8, ms=4)
    ax.annotate(k.upper(), (snrs[-1], y[-1]), xytext=(6, {"tocsy": 5, "noesy": 1, "hmbc": -5}.get(k, 0)), textcoords="offset points", color=KC[k], va="center", fontsize=9)
ax.set_xlabel("1H signal-to-noise of one proton in one scan")
ax.set_ylabel("expected information gain (bits/min)")
ax.set_xlim(0.8, 3500)
ax.set_ylim(3e-4, 20)          # below this the Monte Carlo estimate is zero within its error
ax.spines[["top", "right"]].set_visible(False)
ax.set_title("Best first experiment of each kind, taxane-004", fontsize=10, loc="left")
fig.tight_layout()
fig.savefig(f"{out}/information_by_kind.png")

# 2. full-resolution predicted spectra, nominal parameters
nom = json.loads(json.dumps(case))
u = nom["uncertainty"]
u.update(shift_ppm=0.0, conformer_kJ=0.0, r6_lognormal=0.0, tau_c_lognormal=1e-6)
for c in nom["candidates"]:
    for f in c["fragments"]:
        for j in f["J"]:
            j[3] = 0.0
    for x in c["JCH"]:
        x[3] = 0.0
    c["swaps"], c["swaps_C"] = [], []
draws = [selexp.sample(nom, c, np.random.default_rng(0)) for c in nom["candidates"]]
show = [selexp.Experiment("tocsy", 3, 5.31, 0.04), selexp.Experiment("noesy", 3, 5.31, 0.4)]
fig, axes = plt.subplots(len(show), 1, figsize=(9, 5.8), dpi=170, sharex=True)
for ax, x in zip(axes, show):
    S = [lib.spectrum(d, x, 2) for d in draws]
    ppm = S[0][0]
    off = (ppm < 5.2) | (ppm > 5.42)
    top = max(np.abs(s[off]).max() for _, s in S)
    for i, (_, s) in enumerate(S):
        ax.plot(ppm, np.clip(s / top, -1.15, 1.15) - 1.6 * i, color=CC[i], lw=0.7)
        ax.text(6.45, -1.6 * i + 0.25, names[i], color=CC[i], fontsize=8)
    ax.set_yticks([])
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.set_title(x.label() + "  (excited signal clipped)", fontsize=9, loc="left")
axes[-1].set_xlim(6.5, 0.6)
axes[-1].set_xlabel("1H (ppm)")
fig.tight_layout()
fig.savefig(f"{out}/predicted_spectra.png")

# 3. HSQC / HMBC with 1H inversion and detection: the 5.31 ppm signal against the 13C evolution time
t1 = np.linspace(0, 1e-3, 1001)
grid = case["experiment_menu"]["hmbc"]["t1_ms"]
fig, axes = plt.subplots(2, 1, figsize=(7.5, 5.6), dpi=170, sharex=True)
for ax, kind, dl in zip(axes, ("hsqc", "hmbc"), (0.00345, 0.06)):
    m = case["experiment_menu"][kind]
    for i, d in enumerate(draws):
        k = int(np.where(d.peak == 3)[0][0])
        w = selexp.gauss((d.shifts - 5.31) * lib.hz_1H, m["selective_bw_Hz"])
        f = lambda t: selexp.inept_amplitudes(d, dl, t, w, m["carrier_13C_ppm"], lib.hz_13C, m.get("onebond_leak"))[k]
        ax.plot(1e3 * t1, [f(t) for t in t1], color=CC[i], lw=1.1, label=names[i])
        ax.plot(grid, [f(g / 1e3) for g in grid], "o", color=CC[i], ms=3.5)
    ax.axhline(0, color="0.8", lw=0.6)
    ax.set_title(f"sel-{kind.upper()}, 1H 5.31 ppm inverted and detected, delay {1e3 * dl:g} ms", fontsize=9, loc="left")
    ax.set_ylabel("signal (protons)", fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
axes[0].legend(fontsize=7, frameon=False, ncol=4, loc="upper right")
axes[1].set_xlabel("13C evolution time t1 (ms); dots: values in the menu")
fig.tight_layout()
fig.savefig(f"{out}/hsqc_hmbc_t1.png")
