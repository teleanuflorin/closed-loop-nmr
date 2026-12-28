"""Fig. 4 with intervals. Same drawing as fig3_fig4_ten_cases.py; new: whiskers on the right share.
    python fig4_with_intervals.py <spynach_bayes_design dir> <out dir> <fig4_intervals.json>
Thin whisker: exact 95 % binomial interval of that case. Whisker on a mean (upper row): 95 % interval with the ten cases drawn again with replacement, so it holds the spread between cases."""
import json, os, re, sys
root, out, scores = map(os.path.abspath, sys.argv[1:4]); code = root + "/chefnmr2_ten_cases/code"; os.environ.setdefault("SBD", root)
sys.path[:0] = [code, root + "/loop"]; os.chdir(root)
import matplotlib; matplotlib.use("Agg")
src = open(code + "/make_summary_figures.py").read().split('if __name__')[0]
def r(a, b):
    global src; assert a in src, a; src = src.replace(a, b)
r("F = Fig(1.5 + rh * len(cases) + .16); loop(F); T = 1.17; F.letter(.08, T, \"b\"); F.text(.3, T + .02, \"Ten cases without a clear winner: reported structure, strongest rival, votes, and one typical run (SNR 1000)\", fontsize=8)", "rh = .335; F = Fig(.38 + rh * len(cases)); T = -.14")
r('F.text(.1, F.H - .14, "Blue: reported structure. Other colours: rivals; the shaded part is what differs. Bars: share among the structures kept as hypotheses.", color=GREY)', "")
r('f"{val[k]:.2f}"', '(">0.99" if val[k] > .995 else "<0.01" if val[k] < .01 else f"{val[k]:.2f}")')
r("""{'right' if P.argmax() == tr else 'wrong'}: {P.max():.2f}\"""", """{'right' if P.argmax() == tr else 'wrong'}\"""")
r("fontsize=5.8", "fontsize=6.5"); r("fontsize=6.5)", "fontsize=7)")
r('/summary_figure_1_cases.png"', '/fig3.pdf"); F.f.savefig(f"{out}/fig3.png", dpi=280')
exec(src); plt.rcParams["pdf.fonttype"] = 42


def fig4(cases, out, short, S):
    F = Fig(2.76); n = len(cases); ids = [c[0] for c in cases]; x0, ww, gap, H = 1.0, .76, .06, 1.76
    v = lambda i, m, s: np.array(S[f"{m}|{s}"]["per_case"][i][:3]); mean = lambda m, s: np.array(S[f"{m}|{s}"]["mean"]); ci = lambda i, m, s: S[f"{m}|{s}"]["per_case"][i][4:6]; cm = lambda m, s: S[f"{m}|{s}"]["cases95"]
    F.letter(.08, .05, "a"); F.text(.3, .07, "Structure decided (posterior above 0.99), % of simulated samples", fontsize=8)
    def whisker(a, y, lo, hi, h, lw):
        if hi - lo > 0: a.plot([lo, hi], [y, y], color="#15181B", lw=lw, solid_capstyle="butt", zorder=4); [a.plot([z, z], [y - h, y + h], color="#15181B", lw=lw, zorder=4) for z in (lo, hi)]
    def bar(a, y, q, h, txt=False, w=None):
        left = 0
        for z, c in zip(q, (OK, BAD, UND)): a.barh(y, z, left=left, color=c, height=h); left += z
        if txt:
            a.text(4, y, f"{q[0]:.0f}", color="white", va="center", fontsize=7, fontweight="bold")
            if q[1] >= 10: a.text(q[0] + q[1] - 1.5, y, f"{q[1]:.0f}", color="white", va="center", ha="right", fontsize=7, fontweight="bold")
        if w is not None: whisker(a, y, *w, .3 if txt else .2, .9 if txt else .6)
    for g, (m, t) in enumerate((("known", "¹H assignment known"), ("aware", "¹H assignment uncertain, averaged over"))):
        F.text(x0 + g * .12 + (3 * g + 1.5) * (ww + gap) - gap / 2, .27, t, ha="center", color=GREY)
        for j, snr in enumerate((1000, 100, 30)):
            k = 3 * g + j; a = F.ax(x0 + k * (ww + gap) + .12 * g, .6, ww, H)
            for r, i in enumerate(ids): bar(a, r, v(i, m, snr), .72, w=ci(i, m, snr))
            bar(a, n + .5, mean(m, snr), .95, True, cm(m, snr))
            if g: bar(a, n + 1.75, mean("unaware", snr), .95, True)
            a.set_xlim(0, 100); a.set_ylim(n + 2.4, -.6); a.set_xticks([0, 50, 100]); [q.set_ha(h) for q, h in zip(a.get_xticklabels(), ("left", "center", "right"))]; a.set_yticks([]); a.spines["left"].set_visible(False); a.set_title(f"SNR {snr}", fontsize=7.5, pad=3); a.tick_params(pad=1.5)
            if k == 0:
                for r, i in enumerate(ids): a.text(-6, r, short[i][0], ha="right", va="center")
                a.text(-6, n + .5, "mean", ha="right", va="center", fontweight="bold")
            if k == 3: a.text(-10, n + 1.75, "mean if the uncertainty is ignored", ha="right", va="center", fontweight="bold")
    for x, c, t in ((1.0, OK, "right"), (1.55, BAD, "wrong"), (2.15, UND, "undecided")): F.f.patches.append(Rectangle((x / W, 1 - 2.72 / F.H), .1 / W, .1 / F.H, fc=c, transform=F.f.transFigure)); F.text(x + .14, 2.61, t)
    F.text(2.95, 2.61, "bars: % of samples; whiskers: 95% interval of the right share (caption)")
    F.letter(6.08, .05, "b"); F.text(6.26, .07, "Time", fontsize=8); a = F.ax(6.2, .6, .92, H)
    for r, (i, J, R, cls) in enumerate(cases):
        for snr, c, mk, dy in ((1000, DARK, "o", -.26), (100, "#4F7A62", "s", 0), (30, PURPLE, "^", .26)):
            t = [next((s["time_s"] / 60 for s in q["steps"] if np.array(s["p"])[cls == cls[q["truth"]]].sum() >= .99), None) for q in R["runs"] if q["mode"] == "known" and q["snr"] == snr]; t = [q for q in t if q]
            if len(t) >= 5: a.plot(np.median(t), r + dy, mk, color=c, ms=3.6, clip_on=False)
    a.set_xscale("log"); a.set_xlim(.1, 100); a.set_ylim(n + 2.4, -.6); a.set_yticks([]); a.spines["left"].set_visible(False); a.set_xticks([.1, 1, 10, 100], ["0.1", "1", "10", "100"]); [t.set_ha(h) for t, h in zip(a.get_xticklabels(), ("left", "center", "center", "right"))]; a.minorticks_off(); a.tick_params(pad=1.5); a.grid(axis="x", color="#E3E7EA", lw=.6); a.set_axisbelow(True)
    for r, (c, mk, t) in enumerate(((DARK, "o", "SNR 1000"), ("#4F7A62", "s", "SNR 100"), (PURPLE, "^", "SNR 30"))): a.plot(.14, n + .1 + r * .85, mk, color=c, ms=3.6); a.text(.2, n + .1 + r * .85, t, va="center", fontsize=7)
    F.text(6.66, .3, "median min to right\n(right runs only)", ha="center", color=GREY, linespacing=1.05)
    F.f.savefig(f"{out}/fig4.pdf"); F.f.savefig(os.environ.get("PNG", f"{out}/fig4.png"), dpi=220); plt.close(F.f)


cs = root + "/chefnmr2_ten_cases/cases"; short = json.load(open(cs + "/short_names.json")); c = load(cs, list(short)); fig4(c, out, short, json.load(open(scores)))
