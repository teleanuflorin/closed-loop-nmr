"""Figure: (a) every ring shape of the four CHOH epimers against the measured coupling and distance; (b) the measured NOEs of H7 against 7-alpha and 7-beta."""
import json, pathlib, sys
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
D = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(D))
import wide_score as W
S = json.load(open(D / "scores.json")); C = {"7-alpha": "#C8641B", "7-beta": "#1F6FB4"}; M = {"7-alpha": "s", "7-beta": "o"}; L = {"7-alpha": "7α-OH", "7-beta": "7β-OH"}


def draw():
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.9, 3.1), gridspec_kw={"wspace": .5, "width_ratios": [1.1, 1]})
    a.axhspan(2.55, 2.95, color="#DDDDDD", lw=0); a.axvspan(9.4, 11.4, color="#DDDDDD", lw=0)
    for n in ("7-alpha", "7-beta"):
        d = np.array([np.linalg.norm(np.array(X)[H["H7"][0]] - np.array(X)[H["H3"][0]]) for X, H in zip(W.SRC[n]["X"], W.SRC[n]["H"])]); J = W.JW[n][:, :2].max(1); k = W.NB[n][0]
        a.plot(J[k:], d[k:], M[n], color=C[n], ms=3.2, alpha=.45, mew=0); a.plot(J[:k], d[:k], M[n], color=C[n], ms=6.5, mec="k", mew=.8, label=L[n])
    a.set_xlabel("Larger H7–H6 coupling (Hz)"); a.set_ylabel("H7–H3 distance (Å)"); a.set_title("No 7α shape fits both values"); a.set_xlim(1, 13); a.set_ylim(1.8, 4.3)
    a.text(1.3, 2.72, "measured NOE", va="center", fontsize=plt.rcParams["legend.fontsize"]); a.text(9.2, 4.2, "measured J", ha="right", fontsize=plt.rcParams["legend.fontsize"]); a.legend(loc="lower left", bbox_to_anchor=(0, .02))
    P = [("X/H3", "H7 – H3"), ("X/Me19", "H7 – Me-19"), ("X/H5", "H7 – H5"), ("X/H9b", "H7 – H9 (1.78 ppm)"), ("H13/H3", "H13 – H3")]
    for i, (k, lab) in enumerate(P):
        for n, dy in (("7-beta", -.18), ("7-alpha", .18)):
            lo, med, hi = S["pred_90"][n][k]; b.plot([max(lo, 0), hi], [i + dy] * 2, color=C[n], lw=3, alpha=.45, solid_capstyle="butt"); b.plot(max(med, 0), i + dy, M[n], color=C[n], ms=5)
        o = S["obs"][k]; b.errorbar(o[0], i, xerr=o[1], fmt="D", color="k", ms=4, capsize=2.5, lw=1.2, label="Measured" if i == 0 else None)
    b.set_yticks(range(len(P)), [p[1] for p in P]); b.set_ylim(len(P) - .5, -.5); b.set_xlim(-.6, 16); b.set_xlabel("NOE (% of diagonal peak)"); b.set_title("The NOEs of H7 fit 7β-OH"); b.legend(loc="lower right")
    return fig


if __name__ == "__main__": draw().savefig(D / "j053_epimers.png", dpi=300, bbox_inches="tight")
