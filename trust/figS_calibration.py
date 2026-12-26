"""SI figure: what a stated probability is worth.
    python figS_calibration.py <calibration_data.json> <out dir>
calibration_data.json holds, for every simulated run, the final probability of the leading constitution and whether it was the right one."""
import json, os, sys
import numpy as np
from scipy.stats import beta
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator
D = json.load(open(sys.argv[1])); out = sys.argv[2]
BLUE, GREEN, ORANGE, GREY = "#0B5E8A", "#4F7A62", "#B8500F", "#5B646B"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "axes.linewidth": .7})
nines = lambda p: -np.log10(1 - np.minimum(p, 1 - 10 ** -4.6))              # 0.9 -> 1, 0.99 -> 2, 0.999 -> 3
cp = lambda k, n: (beta.ppf(.025, k, n - k + 1) if k else 0., beta.ppf(.975, k + 1, n - k) if k < n else 1.)
EDGES = np.array([.5, .7, .9, .99, .999, .9999, 1 + 1e-9]); TICKS = [.5, .9, .99, .999, .9999]
f, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.0))

g = np.linspace(.4, .99996, 4000); a.plot(nines(g), nines(g), color=GREY, lw=.8, ls=(0, (4, 3)), zorder=1, label="stated = observed")
for m, c, mk, dx, lab in (("known", BLUE, "o", -.035, "known"), ("averaged", GREEN, "s", 0., "uncertain, averaged over"), ("ignored", ORANGE, "^", .035, "uncertain, but ignored")):
    top, ok = np.array(D[m]["top"]), np.array(D[m]["right"], bool); X = []
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        q = (top >= lo) & (top < hi); n, k = int(q.sum()), int(ok[q].sum())
        if n >= 10: X.append((nines(np.median(top[q])), nines(k / n), *[nines(z) for z in cp(k, n)]))
    X = np.array(X); a.errorbar(X[:, 0] + dx, X[:, 1], yerr=np.maximum(0, [X[:, 1] - X[:, 2], X[:, 3] - X[:, 1]]), fmt=mk + "-", color=c, ms=4.5, lw=1, elinewidth=.9, capsize=2, zorder=3, label=lab)
a.axvline(2, color=GREY, lw=.7, ls=":", zorder=0); a.text(2.04, .1, "limit 0.99", fontsize=7, color=GREY)
a.legend(loc="upper left", frameon=False, fontsize=7, title="¹H assignment", title_fontsize=7, alignment="left", handlelength=1.6)
a.set_xlim(.2, 4.75); a.set_ylim(0, 4.75)
for ax in (a.xaxis, a.yaxis): ax.set_major_locator(FixedLocator(nines(np.array(TICKS)))); ax.set_minor_locator(NullLocator())
a.set_xticklabels([f"{t:g}" for t in TICKS]); a.set_yticklabels([f"{100 * t:g}%" for t in TICKS]); a.set_xlabel("probability stated for the leading constitution"); a.set_ylabel("share of runs in which it was right")
a.set_title("(a) Right structure among the candidates", loc="left")

x = np.linspace(.3, 4.5, 300)
for key, c, ls, lab, xy in (("listed", BLUE, "-", "right structure listed:\nright one accepted", (2.55, 95)), ("removed", ORANGE, "--", "right structure\nremoved: a wrong\none accepted", (1.12, 32))):
    case = np.array(D[key]["case"]); s = np.where(np.array(D[key]["hit"], bool), nines(np.array(D[key]["top"])), -1.); u = np.unique(case)
    y = np.array([(s >= t).mean() for t in x]) * 100; rng = np.random.default_rng(1); B = []
    num = np.array([[(s[case == q] >= t).sum() for t in x] for q in u]); den = np.array([(case == q).sum() for q in u])
    for _ in range(4000): i = rng.integers(0, len(u), len(u)); B.append(100 * num[i].sum(0) / den[i].sum())
    b.plot(x, y, color=c, ls=ls, lw=1.6); b.fill_between(x, *np.percentile(B, [2.5, 97.5], 0), color=c, alpha=.15, lw=0); b.text(*xy, lab, color=c, fontsize=7.5, va="center", ha="center" if key == "removed" else "left", linespacing=1.2)
b.axvline(2, color=GREY, lw=.7, ls=":", zorder=0); b.set_xlim(.3, 4.5); b.set_ylim(0, 104); b.set_xticks(nines(np.array(TICKS)), [f"{t:g}" for t in TICKS]); b.set_xlabel("limit for accepting a structure"); b.set_ylabel("runs that accept a structure (%)")
b.set_title("(b) Right structure on the list or not", loc="left")
f.tight_layout(w_pad=2.2); f.savefig(out + "/calibration.pdf"); f.savefig(os.environ.get("PNG", out + "/calibration.png"), dpi=200)
