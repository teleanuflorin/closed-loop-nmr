"""The AI-experiment loop, the taxane-004 example and the efficiency of the runs in one half-page figure. Everything is simulated.

    python make_taxane004_figure.py          # writes taxane004_protocol_results.png beside this script

Reads results/taxane004_tocsy_noesy/ (from design_tocsy_noesy.py). Uses the drawing helpers of make_summary_figure.py.
The spectra are made once (needs spynach) and kept in taxane004_tocsy_noesy_spectra.npz.
"""
import json, os, sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import make_summary_figure as M
from make_summary_figure import BLUE, LBLUE, ORANGE, LORANGE, GREY, DARK, SEL, CAND, HERE, ROOT, axes, text, letter

ORDER = [3, 2, 1, 0]                    # 5a, 5b, 7a, 7b
RES = ROOT / "results/taxane004_tocsy_noesy"
PAIR = ["sel-TOCSY 1H 5.17 ppm, 160 ms", "sel-NOESY 1H 5.31 ppm, 400 ms"]
PRIOR = [.375, .375, .125, .125]
AI, EXP = "#ECE8F4", "#E4F0E8"           # card tints: computer, spectrometer


def example():
    """A 5a sample 'as predicted' that took the usual one TOCSY and one NOESY: of those, the one whose two spectra lie nearest
    the median of all 50 samples, region by region, as for the predictions (2026-12-29; it used to be the first such run)."""
    runs = json.load(open(RES / "TOCSY_then_NOESY_snr1000.json"))["runs"]
    own = [r for r in runs if r["truth"] == 3 and r["sample"] == "as predicted"]
    pairs = [[s["experiment"] for s in r["steps"]] for r in own]
    assert max(map(pairs.count, pairs)) == pairs.count(PAIR)                            # the commonest sequence
    sys.path.insert(0, str(ROOT.parent / "loop")); cwd = os.getcwd(); os.chdir(ROOT)
    import selexp, seltocsy, design_tocsy_noesy as D
    case = seltocsy.load_case("case_taxane004_stereo.json"); os.chdir(cwd)
    tr = np.load(RES / "library.npz")["tr"][0, 3]
    lab = [e.label() for e in selexp.Library(D.sub(case, "tocsy")).exps] + [e.label() for e in selexp.Library(D.sub(case, "noesy")).exps]
    dist = 0
    for q in PAIR:
        m = tr[:, lab.index(q)]; p = np.percentile(m, [10, 50, 90], axis=0); w = np.maximum(p[2] - p[0], .1 * np.abs(p[1]).max()); dist = dist + (((m - p[1]) / w) ** 2).sum(1)
    n = min((i for i in range(len(own)) if pairs[i] == PAIR and own[i]["steps"][-1]["p"][3] > .99), key=lambda i: dist[i])
    return n, own[n]


def spectra(n):
    """Spectra of the example sample and of one typical prediction per candidate, and the spread of the predicted integrals."""
    f = HERE / "taxane004_tocsy_noesy_spectra.npz"
    if f.exists():
        return dict(np.load(f))
    sys.path.insert(0, str(ROOT.parent / "loop")); os.environ.setdefault("SPYNACH_NUMBA", "0"); cwd = os.getcwd(); os.chdir(ROOT)
    import design_tocsy_noesy as D, selexp, seltocsy
    case = seltocsy.load_case("case_taxane004_stereo.json"); z = np.load(RES / "library.npz")
    alt = json.load(open(D.ALT))["alternatives"]; os.chdir(cwd)
    T, N = selexp.Library(D.sub(case, "tocsy")), selexp.Library(D.sub(case, "noesy"))
    eT, eN = [e.label() for e in T.exps].index(PAIR[0]), [e.label() for e in N.exps].index(PAIR[1])
    rng = np.random.default_rng; job_order = lambda K: np.concatenate([np.arange(K)[i::4] for i in range(4)])
    d = D.truth_draw(case, 3, "as predicted", rng([13, 3, n])); y = np.concatenate([T.predict(d), N.predict(d)])
    assert np.allclose(y, z["tr"][0, 3, n])                                             # it is the sample of the saved run
    out = {"yT": y[eT], "yN": y[len(T.exps) + eN], "regions": np.array(T.regions)}
    out["ppm"], s = T.spectrum(d, T.exps[eT], 2); sT, sN = [s], [N.spectrum(d, N.exps[eN], 2)[1]]
    def typical(m):                                                                     # draw nearest the median of every region
        q = np.percentile(m, [10, 50, 90], axis=0); s = np.maximum(q[2] - q[0], .1 * np.abs(q[1]).max())
        return int((((m - q[1]) / s) ** 2).sum(1).argmin())
    for k, c in ((1, 2), (0, 0)):                                                       # 5-OAc, 7-OAc; J(HH) unknown, epimers identical
        m = z["muT"][k][:, eT]; i = typical(m); r = rng([11, c, job_order(len(m))[i]])
        d = selexp.sample(case, D.unknown_J(case["candidates"][c], r), r); assert np.allclose(T.predict(d)[eT], m[i]); sT.append(T.spectrum(d, T.exps[eT], 2)[1])
    for c in ORDER:
        m = z["muN"][c][:, eN]; i = typical(m); r = rng([12, c, job_order(len(m))[i]]); cd = case["candidates"][c]
        if r.random() < D.P_ALT: cd = {**cd, "conformers": [alt[c][r.integers(len(alt[c]))]]}
        d = selexp.sample(case, cd, r); assert np.allclose(N.predict(d)[eN], m[i]); sN.append(N.spectrum(d, N.exps[eN], 2)[1])
    pc = lambda m: np.percentile(m, [10, 50, 90], axis=0)
    out.update(sT=np.array(sT), sN=np.array(sN), qT=np.array([pc(z["muT"][k][:, eT]) for k in (1, 0)]), qN=np.array([pc(z["muN"][c][:, eN]) for c in ORDER]))
    np.savez_compressed(f, **out)
    return out


def loop(fig):
    letter(fig, .08, .05, "a"); text(fig, .3, .07, "The loop: AI proposes, simulation picks the next experiment, the spectrometer answers", fontsize=8)
    bg = axes(fig, 0, 0, M.W, 1.62); bg.set_xlim(0, M.W); bg.set_ylim(1.62, 0); bg.axis("off"); bg.set_zorder(-1)
    arrow = dict(arrowstyle="-|>", color=DARK, lw=1.1, shrinkA=0, shrinkB=0, mutation_scale=8)
    w, gap, top, h = 1.27, .175, .25, .72; xs = [.07 + k * (w + gap) for k in range(5)]
    cards = [("AI proposes", "ChefNMR2: 1D peaks\nto candidates\nwith odds", AI), ("Choose", "simulate all, take\nmost information\nper minute", AI), ("Record", "selective 1D\nTOCSY or NOESY,\nregion integrals", EXP),
             ("Update", "raise the odds of\ncandidates that\nfit (Bayes)", AI), ("Answer", "one structure\nabove 0.99, or\nundecided", "white")]
    for k, (x, (t, s, c)) in enumerate(zip(xs, cards)):
        bg.add_patch(FancyBboxPatch((x + .03, top + .03), w - .06, h - .06, boxstyle="round,pad=.03", fc=c, ec="#8FA3B0", lw=.8))
        text(fig, x + .09, top + .07, t, fontsize=8, fontweight="bold"); text(fig, x + .09, top + .25, s, linespacing=1.2)
        if k < 4: bg.annotate("", (x + w + gap, top + h / 2), (x + w, top + h / 2), arrowprops=arrow)
    a, b, y = xs[1] + w / 2, xs[3] + w / 2, top + h + .18
    bg.plot([b, b, a, a], [top + h, y, y, top + h + .08], color=DARK, lw=1.1); bg.annotate("", (a, top + h), (a, top + h + .1), arrowprops=arrow)
    bg.text((a + b) / 2, y + .1, "next round:  TOCSY until C5 or C7 is settled,  then NOESY until α or β is", ha="center", va="center", fontsize=7)
    for x, c, t in ((.1, AI, "computer"), (.86, EXP, "spectrometer")):
        bg.add_patch(plt.Rectangle((x, y + .05), .1, .1, fc=c, ec="#8FA3B0", lw=.8)); bg.text(x + .15, y + .1, t, va="center", fontsize=7)


def stack(fig, x, T, w, H, title, sub, ppm, S, rows, regions, segs, clip, scale):
    """Stacked spectra over the shaded regions that are integrated."""
    text(fig, x, T, title, fontsize=8); text(fig, x, T + .15, sub, color=GREY)
    n = len(rows); L = [a - b for a, b in segs]; g = .06; ww = [(w - g * (len(L) - 1)) * v / sum(L) for v in L]; xx = x
    for s, ((hi, lo), wi) in enumerate(zip(segs, ww)):
        ax = axes(fig, xx, T + .32, wi, H); m = (ppm < hi) & (ppm > lo); xx += wi + g
        for r0, r1 in regions:
            if r0 < hi and r1 > lo: ax.axvspan(max(r0, lo), min(r1, hi), color=SEL, lw=0, alpha=.75)
        for r, (lab, c) in enumerate(rows):
            ax.plot(ppm[m], np.clip(S[r][m] * scale, *clip) - r, color=c, lw=.8)
            if s == 0: ax.text(-.04, -r + .1, lab, color=c, ha="right", va="center", transform=ax.get_yaxis_transform(), fontsize=7)
        ax.set_xlim(hi, lo); ax.set_ylim(-n + .85 + min(clip[0], 0) * 1.15, clip[1] + .1); ax.set_yticks([]); ax.spines["left"].set_visible(False)
        ax.set_xticks([t for t in (5.3, 4.8, 2.7, 1.8, 1.4, .8) if lo + .02 < t < hi - .02]); ax.tick_params(pad=1.5)
    text(fig, x + w / 2, T + H + .49, "¹H (ppm)", ha="center")


def example_panels(fig, run, Z, T):
    M.header(fig, T, "Taxane-004", "The real (reported) structure is 5α-OAc. Samples are simulated; no measured data here."); t = T + .28
    letter(fig, .08, t - .02, "b"); text(fig, .3, t, "Where is the acetate?", fontsize=8)
    bg = axes(fig, .05, t + .15, .9, .74); bg.set_xlim(0, .9); bg.set_ylim(.74, 0); bg.axis("off")
    bg.add_patch(FancyBboxPatch((.04, .04), .82, .67, boxstyle="round,pad=.02", fc="#E3EEF5", ec=BLUE, lw=1)); bg.text(.45, .665, "real structure", color=BLUE, ha="center", va="center", fontsize=7)
    for k, (pos, beta, c, n) in enumerate(((5, False, BLUE, "5α"), (5, True, LBLUE, "5β"), (7, False, ORANGE, "7α"), (7, True, LORANGE, "7β"))):
        M.ring_c(axes(fig, .1 + .88 * (k % 2), t + .18 + .755 * (k // 2), .76, .58), pos, beta, c, n)
    ppm = Z["ppm"]; H = .9
    letter(fig, 1.98, t - .02, "c")
    stack(fig, 2.36, t, 1.98, H, "Round 1: TOCSY from =CH₂ (■)", "signal reaches CH–OAc: C5", ppm, Z["sT"], [("sample", DARK), ("C5", BLUE), ("C7", ORANGE)], Z["regions"],
          ((5.40, 4.68), (1.95, 1.14)), (0, .84), .8 / Z["sT"][:, (ppm < 1.95) & (ppm > 1.14)].max())
    letter(fig, 4.55, t - .02, "d")
    stack(fig, 4.95, t, 2.15, H, "Round 2: NOESY from CH–OAc (●)", "NOE to =CH₂, not to H3 (2.70): 5α", ppm, Z["sN"], [("sample", DARK)] + [(CAND[i][0][:2], CAND[i][1]) for i in ORDER], Z["regions"],
          ((5.40, 5.08), (2.80, 2.62), (1.95, 1.60), (.86, .70)), (-.84, .12), .8 / np.abs(Z["sN"][:, (ppm < 5.21) & (ppm > .7)]).max())


def outcomes(snr):
    """All 200 simulated samples 'as predicted': minutes until the run ended, number of experiments, right, decided."""
    x = [r for r in json.load(open(RES / f"TOCSY_then_NOESY_snr{snr}.json"))["runs"] if r["sample"] == "as predicted"]; assert len(x) == 200
    p = np.array([r["steps"][-1]["p"] for r in x]); dec = p.max(1) >= .99
    return np.array([r["steps"][-1]["time_s"] for r in x]) / 60, np.array([len(r["steps"]) for r in x]), dec & (p.argmax(1) == [r["truth"] for r in x]), dec


def bottom(fig, run, T):
    letter(fig, .08, T - .02, "e"); text(fig, .3, T, "Confidence, one example", fontsize=8); H = .68; y = T + .2
    ax = axes(fig, .55, y, 1.95, H); h = np.array([PRIOR] + [s["p"] for s in run["steps"]]); ax.plot([-.12, 1.95], [.99, .99], color=GREY, lw=.7, ls=":")
    for i, mk in ((0, "v"), (1, "s"), (2, "D"), (3, "o")): ax.plot(range(3), h[:, i], color=CAND[i][1], ls=CAND[i][2], marker=mk, ms=3.6 if i != 3 else 4.4, lw=1.4 if i % 2 else 1.1, clip_on=False, zorder=3 + (i == 3))
    assert h[2, 3] > .999 and h[2, :3].max() < .001 and h[1, :2].max() < .001 and abs(h[1, 3] - .5) < .001
    ax.text(.1, .45, "7α, 7β", color=ORANGE, ha="left"); ax.text(.93, .62, "5α, 5β", color=BLUE, ha="right"); ax.text(2.1, .99, "5α", color=BLUE, va="center"); ax.text(2.1, .05, "rest", color=GREY, va="center")
    ax.set_xlim(-.12, 2.4); ax.set_ylim(-.07, 1.07); ax.set_yticks([0, .5, 1]); ax.set_ylabel("Probability"); ax.tick_params(pad=1.5)
    ax.set_xticks(range(3), ["ChefNMR2\nvotes"] + [f"{t}\n{s['time_s']:.0f} s in all" for t, s in zip(("TOCSY", "NOESY"), run["steps"])])

    letter(fig, 2.78, T - .02, "f"); text(fig, 3.0, T, "Efficiency: 200 simulated samples at each signal-to-noise (SNR)", fontsize=8)
    ax = axes(fig, 3.3, y, 1.62, H); cols = (5.44, 5.98, 6.5, 6.95); C = {1000: (DARK, "-"), 100: ("#4F7A62", (0, (5, 1.5))), 30: ("#8A6BB0", (0, (1.5, 1.2)))}
    for x, s in zip(cols, ("median\nminutes", "median\nexperim.", "right\n(%)", "wrong\n(%)")): text(fig, x, y - .05, s, color=GREY, ha="center", linespacing=1.1)
    for k, snr in enumerate((1000, 100, 30)):
        t, n, ok, dec = outcomes(snr); v = np.sort(t[ok]); c, ls = C[snr]; yy = y + .28 + .17 * k
        ax.step(np.r_[.5, v, 220], np.r_[0, np.arange(1, len(v) + 1), len(v)] / 2, where="post", color=c, ls=ls, lw=1.4)
        for x, s in zip(cols, (f"{np.median(t):.2f}" if np.median(t) < 1 else f"{np.median(t):.1f}" if np.median(t) < 10 else f"{np.median(t):.0f}", f"{np.median(n):.0f}", f"{np.floor(ok.sum() / 2 + .5):.0f}", f"{(dec & ~ok).sum() / 2:.1f}".replace("0.0", "0"))): text(fig, x, yy, s, ha="center")
        fig.add_artist(plt.Line2D([5.0 / M.W, 5.16 / M.W], [1 - (yy + .05) / M.H] * 2, color=c, ls=ls, lw=1.4))
        ax.text(*{1000: (.8, 68), 100: (4.2, 66), 30: (16, 15)}[snr], f"{snr}", color=c, va="center", fontsize=7)
    ax.set_xscale("log"); ax.set_xlim(.5, 220); ax.set_ylim(0, 104); ax.set_yticks([0, 50, 100]); ax.set_xticks([1, 10, 100], ["1", "10", "100"]); ax.minorticks_off(); ax.set_ylabel("Right (%)"); ax.tick_params(pad=1.5)
    text(fig, 4.11, y + H + .19, "spectrometer time (min)", ha="center"); text(fig, 5.03, y + H + .19, "the remaining samples stay undecided", color=GREY)


def build():
    M.H = 4.55; M.style(); plt.rcParams["axes.facecolor"] = "none"; fig = plt.figure(figsize=(M.W, M.H))
    n, run = example(); M.check_wedges(); loop(fig); example_panels(fig, run, spectra(n), 1.4); bottom(fig, run, 3.27)
    return fig


if __name__ == "__main__":
    f = build(); f.savefig(HERE / "taxane004_protocol_results.png"); plt.close(f)
