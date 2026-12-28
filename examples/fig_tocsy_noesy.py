"""Figure for design_tocsy_noesy.py: odds along one example run, and outcome of all runs. python fig_tocsy_noesy.py outdir [snr]"""
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

out, snr = sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "1000"
D = {s: json.load(open(f"{out}/{s.replace(' ', '_')}_snr{snr}.json")) for s in ("TOCSY then NOESY", "TOCSY only")}
names = D["TOCSY only"]["names"]
prior = [0.375, 0.375, 0.125, 0.125]
CC = ["#2a6fdb", "#7fb0f0", "#e0782f", "#8a3b0c"]
truth = next(i for i, n in enumerate(names) if "reported" in n)
runs = [r for r in D["TOCSY then NOESY"]["runs"] if r["truth"] == truth and r["sample"] == "as predicted"]
n = int(np.median([len(r["steps"]) for r in runs]))
run = next(r for r in runs if len(r["steps"]) == n and r["steps"][-1]["p"][truth] > 0.99)
fig, (a, b) = plt.subplots(1, 2, figsize=(11.5, 4.3), dpi=170, gridspec_kw={"width_ratios": [1, 1.35]})
P = np.array([prior] + [s["p"] for s in run["steps"]])
lab = ["ChefNMR2\nvotes"] + [s["experiment"].replace("sel-", "").replace(" 1H", "\n").replace(", ", "\n") for s in run["steps"]]
bot = np.zeros(len(P))
for i, nm in enumerate(names):
    a.bar(range(len(P)), P[:, i], bottom=bot, color=CC[i], width=0.62, label=nm)
    for x in range(len(P)):
        if P[x, i] > 0.06:
            a.text(x, bot[x] + P[x, i] / 2, f"{P[x, i]:.2f}" if P[x, i] < 0.995 else f"{P[x, i]:.3f}", ha="center", va="center", fontsize=8, color="k" if i == 1 else "w")
    bot += P[:, i]
a.set_xticks(range(len(P)), lab, fontsize=8)
a.set_ylabel("probability")
a.set_title(f"Example, real structure 5α-OAc, SNR {snr}", fontsize=9.5, loc="left")
a.legend(fontsize=7.5, frameon=False, ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.2), columnspacing=1, handlelength=1)
S = ["as predicted", "J off", "other conformer", "NOE off", "ring flipped"]
T = ["as predicted", "H-H couplings\noff by ~3 Hz", "different\nconformer", "distances and\ntumbling off", "ring C\nflipped"]
for k, (s, off) in enumerate((("TOCSY only", 0.2), ("TOCSY then NOESY", -0.2))):
    R = {r["sample"]: r for r in D[s]["rows"]}
    for j, q in enumerate(S):
        r = R[q]
        w, u = 100 * r["wrong"] / r["n"], 100 * (r["n"] - r["decided"]) / r["n"]
        x = j - off
        c = ["#9aa5b1", "#1b7f5c"][k]
        b.bar(x, 100 - w - u, width=0.36, color=c, label=f"{s}: right" if j == 0 else None)
        b.bar(x, u, width=0.36, bottom=100 - w - u, color="#e8e8e8", label="undecided" if j == 0 and k else None)
        b.bar(x, w, width=0.36, bottom=100 - w, color="#c8102e", label="wrong at > 99 %" if j == 0 and k else None)
        if w >= 1:
            b.text(x, 101, f"{w:.0f}%", ha="center", fontsize=7.5, color="#c8102e")
b.set_xticks(range(len(S)), T, fontsize=8)
b.set_ylabel("simulated samples (%)")
b.set_ylim(0, 108)
b.set_title(f"200 samples per group, SNR {snr}: how the sample differs from the prediction (red: wrong)", fontsize=9.5, loc="left")
b.legend(fontsize=7.5, frameon=False, ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.2), columnspacing=1, handlelength=1)
for ax in (a, b):
    ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(f"{out}/tocsy_then_noesy_snr{snr}.png", bbox_inches="tight")
print(json.dumps([[s["experiment"], s["ns"], np.round(s["p"], 4).tolist(), s["time_s"]] for s in run["steps"]], ensure_ascii=False))
