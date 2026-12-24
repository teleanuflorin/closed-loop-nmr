"""Figure: measured peaks against both candidates' predictions, and the odds after each spectrum."""
import json, pathlib, sys
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = pathlib.Path(__file__).resolve().parent
R = json.load(open(D / "results.json")); Q = json.load(open(D / "robustness.json"))
C = {"6-OH": "#C8641B", "7-OH": "#1F6FB4"}; M = {"6-OH": "s", "7-OH": "o"}
NAMES = {"COSY H5/CHOH": "COSY  H5 – CHOH", "COSY H5/CH2": "COSY  H5 – CH$_2$", "HMBC Me19/C-OH": "HMBC  Me-19 – CHOH", "HMBC Me19/CH2": "HMBC  Me-19 – CH$_2$",
         "NOESY CH/H5": "NOESY  CHOH – H5", "NOESY CH2/H5": "NOESY  CH$_2$ – H5", "NOESY CH/H3": "NOESY  CHOH – H3", "NOESY CH/Me19": "NOESY  CHOH – Me-19"}


def draw():
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.7, 3.5), gridspec_kw={"width_ratios": [1.55, 1], "wspace": .3})
    for i, (k, lab) in enumerate(NAMES.items()):
        for c, dy in (("7-OH", -.17), ("6-OH", .17)):
            p = R["predictive"][f"{k} | {c}"]
            a.plot([p["lo"], p["hi"]], [i + dy] * 2, color=C[c], lw=3, alpha=.45, solid_capstyle="butt")
            a.plot(p["med"], i + dy, M[c], color=C[c], ms=5, label=f"{c} predicted" if i == 0 else None)
        a.plot([p["obs"]] * 2, [i - .36, i + .36], color="k", lw=1.8, label="Measured" if i == 0 else None)
    a.set_xscale("log"); a.set_xlim(6e-4, 30); a.set_ylim(7.6, -.6); a.set_yticks(range(8), NAMES.values())
    a.set_xlabel("Peak intensity relative to a reference peak"); a.set_title("7 of 8 peaks in range for 7-OH, 1 of 8 for 6-OH")
    a.legend(loc="lower center", bbox_to_anchor=(.35, -.32), ncol=3, columnspacing=1, handletextpad=.4)
    x = np.arange(4)
    for pr, ls, mk, lab, off, ha in (("0.5", "-", "o", "Start 50 %", (-12, 5), "right"), ("0.05", "--", "^", "Start 5 %", (2, -38), "center")):
        o = np.array(Q["steps"]) + np.log(float(pr) / (1 - float(pr)))
        b.plot(x, o / np.log(10), ls, marker=mk, color=C["7-OH"], ms=5)
        b.annotate(lab, (3, o[3] / np.log(10)), xytext=off, textcoords="offset points", ha=ha, fontsize=plt.rcParams["legend.fontsize"])
    b.axhline(2, color="#6B6B6B", lw=.8, ls=":"); b.text(3.25, 1.85, "99 %", ha="right", va="top", color="#6B6B6B", fontsize=plt.rcParams["legend.fontsize"])
    b.set_xticks(x, ["Prior", "+ COSY", "+ HMBC", "+ NOESY"]); b.set_xlim(-.25, 3.3); b.set_ylim(-2, 10)
    b.set_yticks([-2, 0, 2, 4, 6, 8, 10], ["1:100", "1:1", "100:1", "10$^4$:1", "10$^6$:1", "10$^8$:1", "10$^{10}$:1"])
    b.set_ylabel("Odds of 7-OH against 6-OH"); b.set_title("Two spectra settle it")
    return fig


if __name__ == "__main__":
    draw().savefig(D / "j053_update.png", dpi=300, bbox_inches="tight")
