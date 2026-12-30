"""Corrected version of ../../j053_update.png (SI figure j053_update.pdf): same layout, corrected couplings and NOEs."""
import pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))
import json, matplotlib
matplotlib.use("Agg")
import make_figure as m
H = pathlib.Path(__file__).resolve().parent
m.R = json.load(open(H / "both_corrected/results.json")); m.Q = json.load(open(H / "both_corrected/robustness.json"))
def draw():
    f = m.draw(); f.axes[0].set_title("8 of 8 peaks in range for 7-OH, 1 of 8 for 6-OH"); return f
if __name__ == "__main__": f = draw(); f.savefig(H / "j053_update.pdf", bbox_inches="tight")
