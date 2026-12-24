"""The two figures of the summary, from cases/*/case.json and runs.json.

    python make_summary_figures.py <cases dir> <out dir>
"""
import json, os, sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
import make_case_figure as C
from make_case_figure import Fig, W, BLUE, ORANGE, GREEN, PURPLE, GREY, DARK, draw, aligned, choose

AI, EXP = "#ECE8F4", "#E4F0E8"
OK, BAD, UND = "#0B5E8A", "#B8500F", "#D5DADD"


def load(root, order):
    out = []
    for i in order:
        J, R = json.load(open(f"{root}/{i}/case.json")), json.load(open(f"{root}/{i}/runs.json")); out.append((i, J, R, np.array(R["cls"])))
    return out


def loop(F):
    F.letter(.08, .05, "a"); F.text(.3, .07, "The loop, same protocol as for taxane-004: selective TOCSY first, then NOESY", fontsize=8); H = 1.3
    b = F.ax(0, 0, W, H); b.set_xlim(0, W); b.set_ylim(H, 0); b.axis("off"); b.set_zorder(-1); ar = dict(arrowstyle="-|>", color=DARK, lw=1.1, shrinkA=0, shrinkB=0, mutation_scale=8)
    w, g, top, h = 1.27, .175, .23, .6; xs = [.07 + k * (w + g) for k in range(5)]
    cards = [("AI proposes", "ChefNMR2: measured\n1D peaks to\ncandidates, votes", AI), ("Choose", "simulate all (Spynach),\nmost information\nper minute", AI), ("Record", "selective 1D TOCSY\nor NOESY\n(simulated here)", EXP), ("Update", "Bayes: new odds\nfor every candidate", AI), ("Answer", "one structure above\n0.99, or undecided", "white")]
    for k, (x, (t, s, c)) in enumerate(zip(xs, cards)):
        b.add_patch(FancyBboxPatch((x + .03, top + .03), w - .06, h - .06, boxstyle="round,pad=.03", fc=c, ec="#8FA3B0", lw=.8)); F.text(x + .07, top + .05, t, fontsize=8, fontweight="bold"); F.text(x + .07, top + .2, s, linespacing=1.15)
        if k < 4: b.annotate("", (x + w + g, top + h / 2), (x + w, top + h / 2), arrowprops=ar)
    p, q, y = xs[1] + w / 2, xs[3] + w / 2, top + h + .1
    b.plot([q, q, p, p], [top + h, y, y, top + h + .06], color=DARK, lw=1.1); b.annotate("", (p, top + h), (p, top + h + .08), arrowprops=ar); b.text((p + q) / 2, y + .075, "TOCSY until the connectivity is settled (at most 4), then NOESY", ha="center", va="center")


def fig1(cases, out, short):
    """What was in doubt, what ChefNMR2 said, and what one typical run of the loop did, for the ten cases."""
    rh = .43; F = Fig(1.5 + rh * len(cases) + .16); loop(F); T = 1.17; F.letter(.08, T, "b"); F.text(.3, T + .02, "Ten cases without a clear winner: reported structure, strongest rival, votes, and one typical run (SNR 1000)", fontsize=8)
    T += .18
    for x, s, ha in ((1.02, "reported", "left"), (2.4, "strongest rival", "left"), (3.75, "ChefNMR2 votes", "left"), (4.95, "after the loop", "left"), (6.12, "experiments, time", "left")): F.text(x, T, s, color=GREY, ha=ha)
    for n, (i, J, R, cls) in enumerate(cases):
        y = T + .15 + n * rh; tr = R["truth"]; ct = cls[tr]; cons = J["constitutions"]; col = C.colours(cls.tolist(), tr); K = cls.max() + 1; v = np.array([c["votes"] for c in cons], float)
        F.f.add_artist(plt.Line2D([.1 / W, 7.1 / W], [1 - (y - .01) / F.H] * 2, color="#D5DADD", lw=.6)); F.text(.1, y + .02, short[i][0], fontsize=7, fontweight="bold"); F.text(.1, y + .14, short[i][1], color=GREY, linespacing=1.0)
        riv = max((k for k in range(K) if k != ct), key=lambda k: v[k]); ms = aligned([cons[ct]["smiles"], cons[riv]["smiles"]], cons[ct]["smiles"])
        for x, (m, hl), c in ((1.0, (ms[0][0], []), BLUE), (2.38, ms[1], col[riv])):
            a = F.ax(x, y + .01, 1.28, rh - .04); a.imshow(draw(m, hl, c, 1.28, rh - .04)); a.axis("off")
        ex, kind, nk, nt = choose(R, cls, tr); P = np.array(ex["steps"][-1]["p"] if ex["steps"] else ex["p0"]); post = [P[cls == k].sum() for k in range(K)]; od = [ct] + [k for k in np.argsort(-v) if k != ct]
        for x, val in ((3.75, v / v.sum()), (4.95, post)):
            a = F.ax(x, y + .015, 1.0, rh - .05); a.barh(range(K), [val[k] for k in od], color=[col[k] for k in od], height=.74); a.set_xlim(0, 1.22); a.set_ylim(3.6, -.6); a.axis("off")
            for r, k in enumerate(od): a.text(val[k] + .03, r, f"{val[k]:.2f}", va="center", fontsize=5.8, color=DARK)
        s = [q["experiment"] for q in ex["steps"]]; nT = sum("TOCSY" in q for q in s); t = ex["steps"][-1]["time_s"] if ex["steps"] else 0
        first = next((j for j, q in enumerate(ex["steps"]) if np.array(q["p"])[cls == ct].sum() >= .99), None)
        F.text(6.12, y + .02, f"{nT} TOCSY, {len(s) - nT} NOESY\n{t:.0f} s in all" if t < 600 else f"{nT} TOCSY, {len(s) - nT} NOESY\n{t / 60:.0f} min in all", linespacing=1.1)
        F.text(6.12, y + .27, "no stereo question" if (cls == ct).sum() == 1 else f"stereo {'right' if P.argmax() == tr else 'wrong'}: {P.max():.2f}" if P.max() >= .99 else f"stereo open: {P.max():.2f}", color=GREY)
    F.text(.1, F.H - .14, "Blue: reported structure. Other colours: rivals; the shaded part is what differs. Bars: share among the structures kept as hypotheses.", color=GREY)
    F.f.savefig(f"{out}/summary_figure_1_cases.png"); plt.close(F.f)


def fig2(cases, out, short):
    """How often the loop is right, over all simulated samples, and what an uncertain 1H assignment does to it."""
    F = Fig(3.75); n = len(cases); cond = [("known|1000", "SNR 1000"), ("known|100", "SNR 100"), ("known|30", "SNR 30"), ("unaware|100", "ignored"), ("aware|100", "averaged")]
    F.letter(.08, .05, "a"); F.text(.3, .07, "Structure decided (posterior above 0.99), % of simulated samples", fontsize=8)
    x0, ww, H = 1.0, .92, 2.55; F.text(x0 + 1.5 * (ww + .06) - .03, .27, "¹H assignment known", ha="center", color=GREY); F.text(x0 + 4 * (ww + .06) + .06, .27, "¹H assignment uncertain, SNR 100", ha="center", color=GREY)
    for k, (c, lab) in enumerate(cond):
        a = F.ax(x0 + k * (ww + .06) + (.1 if k > 2 else 0), .62, ww, H); tot = np.zeros(3)
        for r, (i, J, R, cls) in enumerate(cases):
            s = R["summary"][c]["all"]; v = np.array([s["right"], s["wrong"], s["undecided"]]) / s["n"] * 100; tot += v / n; left = 0
            for q, cc in zip(v, (OK, BAD, UND)): a.barh(r, q, left=left, color=cc, height=.72); left += q
        left = 0
        for q, cc in zip(tot, (OK, BAD, UND)): a.barh(n + .5, q, left=left, color=cc, height=.95); left += q
        a.text(3, n + .5, f"{tot[0]:.0f}", color="white", va="center", fontsize=7, fontweight="bold")
        if tot[1] >= .5: a.text(tot[0] + tot[1] / 2, n + 1.45, f"{tot[1]:.0f} wrong", color=BAD, va="center", ha="center" if tot[0] + tot[1] / 2 < 85 else "right", fontsize=7)
        a.set_xlim(0, 100); a.set_ylim(n + 1.9, -.6); a.set_xticks([0, 50, 100]); [t.set_ha(h) for t, h in zip(a.get_xticklabels(), ("left", "center", "right"))]; a.set_yticks([]); a.spines["left"].set_visible(False); a.set_title(lab, fontsize=7.5, pad=3); a.tick_params(pad=1.5)
        if k == 0:
            for r, (i, *_ ) in enumerate(cases): a.text(-5, r, short[i][0], ha="right", va="center")
            a.text(-5, n + .5, "mean", ha="right", va="center", fontweight="bold")
    for x, c, t in ((1.0, OK, "right"), (1.55, BAD, "wrong"), (2.15, UND, "undecided")): F.f.patches.append(Rectangle((x / W, 1 - 3.62 / F.H), .1 / W, .1 / F.H, fc=c, transform=F.f.transFigure)); F.text(x + .14, 3.51, t)
    F.letter(6.0, .05, "b"); F.text(6.2, .07, "Time", fontsize=8); a = F.ax(6.12, .62, 1.0, H)
    for r, (i, J, R, cls) in enumerate(cases):
        for m, snr, c, mk in (("known", 1000, DARK, "o"), ("known", 100, "#4F7A62", "s"), ("known", 30, PURPLE, "^")):
            dy = {1000: -.26, 100: 0, 30: .26}[snr]
            t = [next((s["time_s"] / 60 for s in q["steps"] if np.array(s["p"])[cls == cls[q["truth"]]].sum() >= .99), None) for q in R["runs"] if q["mode"] == m and q["snr"] == snr]; t = [q for q in t if q]
            if len(t) >= 5: a.plot(np.median(t), r + dy, mk, color=c, ms=3.6, clip_on=False)
    a.set_xscale("log"); a.set_xlim(.1, 100); a.set_ylim(n + 1.9, -.6); a.set_yticks([]); a.spines["left"].set_visible(False); a.set_xticks([.1, 1, 10, 100], ["0.1", "1", "10", "100"]); [t.set_ha(h) for t, h in zip(a.get_xticklabels(), ("left", "center", "center", "right"))]; a.minorticks_off(); a.tick_params(pad=1.5); a.grid(axis="x", color="#E3E7EA", lw=.6); a.set_axisbelow(True)
    for r, (c, mk, t) in enumerate(((DARK, "o", "SNR 1000"), ("#4F7A62", "s", "SNR 100"), (PURPLE, "^", "SNR 30"))): a.plot(.14, n + .1 + r * .75, mk, color=c, ms=3.6); a.text(.2, n + .1 + r * .75, t, va="center", fontsize=6.5)
    F.text(6.62, .3, "median min to right\n(right runs only)", ha="center", color=GREY, linespacing=1.05); F.text(3.5, 3.4, "% of samples", ha="center")
    F.f.savefig(f"{out}/summary_figure_2_performance.png"); plt.close(F.f)


if __name__ == "__main__":
    root, out = sys.argv[1:3]; short = {k: v for k, v in json.load(open(f"{root}/short_names.json")).items()}; cs = load(root, list(short)); fig1(cs, out, short); fig2(cs, out, short)
