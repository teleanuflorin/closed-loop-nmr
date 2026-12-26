"""Main-text figure: right share against spectrometer time, loop and fixed set, SNR 100.
    python fig5_tradeoff.py <tradeoff_snr100.json> <out dir>      json: [median min (geometric mean of cases), right %, 95 % half-width, wrong %]"""
import json, os, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
T = json.load(open(sys.argv[1])); BLUE, PURPLE, GREY = "#0B5E8A", "#8A6BB0", "#5B646B"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "axes.linewidth": .7})
f, a = plt.subplots(figsize=(3.4, 1.42))
for m, full in (("known", True), ("aware", False)):
    v = [T[f"{m}|{k}"] for k in (1, 2, 4, 8, 16)]; l = T[f"{m}|adaptive"]
    a.errorbar([x[0] for x in v], [x[1] for x in v], yerr=[x[2] for x in v], fmt="s-" if full else "s--", color=PURPLE, mfc=PURPLE if full else "white", ms=4, lw=1, elinewidth=.8, capsize=1.8)
    a.errorbar(l[0], l[1], yerr=l[2], fmt="o", color=BLUE, mfc=BLUE if full else "white", ms=6, elinewidth=.8, capsize=1.8, zorder=4)
a.set_xscale("log"); a.set_xlim(1, 100); a.set_ylim(70, 100); a.set_xticks([1, 2, 5, 10, 20, 50, 100], ["1", "2", "5", "10", "20", "50", "100"]); a.minorticks_off(); a.grid(color="#E3E7EA", lw=.6); a.set_axisbelow(True)
a.set_xlabel("spectrometer time (min)"); a.set_ylabel("decided right (%)")
a.text(1.75, 96.2, "loop", color=BLUE, ha="center"); a.text(32, 74.5, "fixed set of\nexperiments", color=PURPLE, ha="center", va="center")
a.text(2.65, 93.3, "assignment\nknown", color=GREY, fontsize=7, va="center"); a.text(3.0, 86.4, "averaged\nover", color=GREY, fontsize=7, va="center")
f.tight_layout(pad=.3); f.savefig(sys.argv[2] + "/fig5_tradeoff.pdf"); f.savefig(os.environ.get("PNG", sys.argv[2] + "/fig5_tradeoff.png"), dpi=250)
