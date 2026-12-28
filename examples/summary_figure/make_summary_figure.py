"""Summary figure: the design protocol, taxane-004 (all simulated) and J-053 (recorded spectra).

    python make_summary_figure.py            # writes bayes_nmr_summary.png beside this script

Every number is read from the saved outputs in the parent folder. The taxane spectra are recomputed with Spynach the first
time and kept in taxane_spectra.npz. Needs numpy, scipy, matplotlib, rdkit; spynach only when taxane_spectra.npz is missing.
"""
import json, sys
from pathlib import Path
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
J53 = ROOT.parent / "published_spectra/j053"
sys.path[:0] = [str(ROOT.parent / "loop"), str(J53)]

BLUE, LBLUE, ORANGE, LORANGE, GREY, DARK = "#0B5E8A", "#5B9DC2", "#B8500F", "#DD9058", "#6B6B6B", "#222222"
SEL = "#F3E3A3"                                   # shading of the spectral regions
W, H = 7.2, 10.3
CAND = [("7β-OAc", LORANGE, (0, (3, 1.5))), ("7α-OAc", ORANGE, "-"), ("5β-OAc", LBLUE, (0, (3, 1.5))), ("5α-OAc", BLUE, "-")]


def style():
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "font.size": 7, "axes.titlesize": 8, "axes.labelsize": 7,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "axes.linewidth": .7, "axes.titlelocation": "left",
                         "axes.spines.top": False, "axes.spines.right": False, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                         "xtick.major.width": .7, "ytick.major.width": .7, "savefig.dpi": 400, "savefig.bbox": "standard"})


# ---------------------------------------------------------------- data
def taxane_spectra():
    f = HERE / "taxane_spectra.npz"
    if not f.exists():
        import selexp, seltocsy
        case = seltocsy.load_case(str(ROOT / "case_taxane004_stereo.json")); lib = selexp.Library(case)
        nom = json.loads(json.dumps(case)); u = nom["uncertainty"]
        u.update(shift_ppm=0.0, conformer_kJ=0.0, r6_lognormal=0.0, tau_c_lognormal=1e-6)
        for c in nom["candidates"]:
            for g in c["fragments"]:
                for j in g["J"]:
                    j[3] = 0.0
            for x in c["JCH"]:
                x[3] = 0.0
        t = case["truth"]
        draws = [selexp.sample(nom, c, np.random.default_rng(0)) for c in nom["candidates"]]
        draws.append(selexp.sample(case, case["candidates"][t["candidate"]], np.random.default_rng(t["seed"])))     # the simulated sample
        run = json.load(open(ROOT / "results/taxane004_stereo/run_snr1000.json")); out = {}
        for k, h in enumerate(run["history"][1:], 1):
            x = lib.exps[h["e"]]; assert x.label() == h["experiment"]
            S = [lib.spectrum(d, x, 2) for d in draws]
            out["ppm"], out[f"s{k}"] = S[0][0], np.array([s for _, s in S])
        np.savez_compressed(f, **out)
    return np.load(f)


def check_wedges():
    """The ring C drawings (OAc and C19 wedged or hashed) must give the stereocentres of the candidates' SMILES."""
    from rdkit import Chem, Geometry
    from rdkit.Chem import AllChem, rdCIPLabeler
    case = json.load(open(ROOT / "case_taxane004_stereo.json"))
    q = Chem.MolFromSmarts("[CH2]=C1C(~*)CC(~*)C([CH3])C1")                    # C20 C4 C5 x C6 C7 y C8 C19 C3
    ok = {}
    for c in case["candidates"]:
        m = Chem.MolFromSmiles(c["smiles"]); rdCIPLabeler.AssignCIPLabels(m)
        pat = {"5": "[CH2]=C1C(OC(C)=O)CCC([CH3])C1", "7": "[CH2]=C1CCC(OC(C)=O)C([CH3])C1"}[c["name"][0]]
        a = m.GetSubstructMatch(Chem.MolFromSmarts(pat))
        lab = ["C20", "C4", "C5", "O", "", "", "", "C6", "C7", "C8", "C19", "C3"] if c["name"][0] == "5" else ["C20", "C4", "C5", "C6", "C7", "O", "", "", "", "C8", "C19", "C3"]
        at = {l: i for l, i in zip(lab, a) if l}
        xy = dict(RING); xy["O"] = OUT5 if c["name"][0] == "5" else OUT7
        site = "C" + c["name"][0]
        want = {k: m.GetAtomWithIdx(at[k]).GetProp("_CIPCode") for k in (site, "C8")}
        w = Chem.MolFromSmiles(c["smiles"]); Chem.RemoveStereochemistry(w)
        AllChem.Compute2DCoords(w, coordMap={at[k]: Geometry.Point2D(*xy[k]) for k in at}); cf = w.GetConformer()
        # neighbours outside the drawn ring: C9 on C8
        for n in w.GetAtomWithIdx(at["C8"]).GetNeighbors():
            if n.GetIdx() not in at.values():
                cf.SetAtomPosition(n.GetIdx(), Geometry.Point3D(*C9, 0))
        rw = Chem.RWMol(w)
        for s, e, dr in ((site, "O", Chem.BondDir.BEGINWEDGE if "β" in c["name"] else Chem.BondDir.BEGINDASH), ("C8", "C19", Chem.BondDir.BEGINWEDGE)):
            o = rw.GetBondBetweenAtoms(at[s], at[e]).GetBondType()
            rw.RemoveBond(at[s], at[e]); rw.AddBond(at[s], at[e], o); rw.GetBondBetweenAtoms(at[s], at[e]).SetBondDir(dr)
        Chem.SanitizeMol(rw); Chem.AssignChiralTypesFromBondDirs(rw)
        full = Chem.MolFromSmiles(c["smiles"])                                  # other centres as in the SMILES, these two from the drawing
        for k in (site, "C8"):
            src = rw.GetAtomWithIdx(at[k]); dst = full.GetAtomWithIdx(at[k])
            n1 = [b.GetOtherAtomIdx(at[k]) for b in src.GetBonds()]; n2 = [b.GetOtherAtomIdx(at[k]) for b in dst.GetBonds()]
            p = [n1.index(i) for i in n2]; odd = sum(p[i] > p[j] for i in range(len(p)) for j in range(i + 1, len(p))) % 2
            dst.SetChiralTag(src.GetChiralTag())
            if odd: dst.InvertChirality()
        rdCIPLabeler.AssignCIPLabels(full)
        got = {k: full.GetAtomWithIdx(at[k]).GetProp("_CIPCode") for k in want}
        ok[c["name"]] = (want, got); assert want == got, (c["name"], want, got)
    return ok


# ---------------------------------------------------------------- drawing helpers
def axes(fig, x, top, w, h, **k):
    return fig.add_axes([x / W, 1 - (top + h) / H, w / W, h / H], **k)


def text(fig, x, top, s, **k):
    k = {"va": "top", "ha": "left", "fontsize": 7, **k}
    return fig.text(x / W, 1 - top / H, s, **k)


def letter(fig, x, top, s):
    text(fig, x, top, s, fontsize=10, fontweight="bold")


def bond(ax, a, b, order=1, side=1, color=DARK, short=(0, 0), lw=1.1):
    a, b = np.array(a, float), np.array(b, float); d = b - a; n = np.array([-d[1], d[0]]) / np.hypot(*d); a, b = a + short[0] * d, b - short[1] * d
    ax.plot(*zip(a, b), color=color, lw=lw, solid_capstyle="round")
    if order == 2:
        o = side * .15 * n; e = .13 * d
        ax.plot(*zip(a + o + e, b + o - e), color=color, lw=lw, solid_capstyle="round")


def wedge(ax, a, b, up, color):
    a, b = np.array(a, float), np.array(b, float); d = b - a; n = np.array([-d[1], d[0]]) / np.hypot(*d)
    if up:
        ax.add_patch(Polygon([a, b + .13 * n, b - .13 * n], color=color, lw=0))
    else:
        for t in np.linspace(.18, 1, 6):
            p = a + t * d; ax.plot(*zip(p + .13 * t * n, p - .13 * t * n), color=color, lw=1.0)


S3 = 3 ** .5 / 2
RING = {"C7": (0, 1), "C6": (S3, .5), "C5": (S3, -.5), "C4": (0, -1), "C3": (-S3, -.5), "C8": (-S3, .5), "C20": (0, -2), "C19": (-S3, 1.45)}
OUT5, OUT7, C9 = (2 * S3 - .1, -.95), (0, 1.95), (-2 * S3, 1)


def ring_c(ax, pos, beta, color, name):
    p = RING
    for a, b in (("C7", "C6"), ("C6", "C5"), ("C5", "C4"), ("C4", "C3"), ("C3", "C8"), ("C8", "C7")):
        bond(ax, p[a], p[b])
    bond(ax, p["C4"], (0, -1.8), 2); bond(ax, p["C8"], C9); bond(ax, p["C3"], (-2 * S3, -1)); wedge(ax, p["C8"], p["C19"], True, DARK)
    for q, s in ((C9, 1), ((-2 * S3, -1), -1)):                                 # cut bonds
        t = np.linspace(-.32, .32, 40); ax.plot(q[0] + .5 * t * 1 + .05 * np.sin(20 * t) * S3, q[1] + s * -.866 * t + .05 * np.sin(20 * t) * .5 * s, color=GREY, lw=.7)
    c, o = (p["C5"], OUT5) if pos == 5 else (p["C7"], OUT7)
    wedge(ax, c, o, beta, color)
    if pos == 5: ax.text(o[0] + .14, o[1] - .06, "OAc", color=color, ha="left", va="center", fontsize=7)
    else: ax.text(o[0] + .06, o[1] + .02, "OAc", color=color, ha="center", va="bottom", fontsize=7)
    ax.plot(*c, "o", ms=5, color=color, mec="white", mew=.5, zorder=5); ax.plot(0, -1.88, "s", ms=4.4, color=DARK, mec="white", mew=.5, zorder=5)
    ax.set_xlim(-2.1, 2.9); ax.set_ylim(-2.2, 2.55); ax.set_aspect("equal"); ax.axis("off")
    ax.text(-2.05, 2.5, name, color=color, fontsize=8, va="top", ha="left") if pos == 5 else ax.text(-2.05, 2.5, name, color=color, fontsize=8, va="top", ha="left")


def ring_c_j053(ax, pos, color, name):
    """J-053: C4=C5 inside ring C, OH on C6 or C7. No wedge at the carbinol: both epimers are averaged."""
    p = RING
    for a, b in (("C7", "C6"), ("C6", "C5"), ("C4", "C3"), ("C3", "C8"), ("C8", "C7"), ("C4", "C20"), ("C8", "C19")):
        bond(ax, p[a], np.array(p[a]) + .8 * (np.array(p[b]) - p[a]) if b in ("C20",) else p[b])
    bond(ax, p["C5"], p["C4"], 2, -1); bond(ax, p["C8"], C9); bond(ax, p["C3"], (-2 * S3, -1))
    for q, k in ((C9, 1), ((-2 * S3, -1), -1)):
        t = np.linspace(-.32, .32, 40); ax.plot(q[0] + .5 * t + .05 * np.sin(20 * t) * S3, q[1] + k * -.866 * t + .05 * np.sin(20 * t) * .5 * k, color=GREY, lw=.7)
    c, m, o = (p["C7"], p["C6"], (0, 1.8)) if pos == 7 else (p["C6"], p["C7"], (2 * S3 - .15, .92))
    bond(ax, c, o, color=color); ax.text(o[0] + (.14 if pos == 7 else .05), o[1] + .03, "OH", color=color, ha="left", va="center", fontsize=7)
    for q, k in ((p["C5"], "H5"), (c, "CHOH"), (m, "CH2"), (p["C19"], "Me19")):
        ax.plot(*q, MARK[k], ms=5 if k != "Me19" else 4.6, color=color if k == "CHOH" else DARK, mec="white", mew=.5, zorder=5)
    ax.set_xlim(-2.1, 2.9); ax.set_ylim(-2.2, 2.55); ax.set_aspect("equal"); ax.axis("off"); ax.text(-2.05, 2.5, name, color=color, fontsize=8, va="top", ha="left")


MARK = {"H5": "^", "CHOH": "o", "CH2": "s", "Me19": "D"}


# ---------------------------------------------------------------- figure
def build():
    style(); fig = plt.figure(figsize=(W, H))
    run = json.load(open(ROOT / "results/taxane004_stereo/run_snr1000.json")); res = json.load(open(J53 / "results.json")); rob = json.load(open(J53 / "robustness.json"))
    lib = np.load(ROOT / "results/taxane004_stereo/library.npz")["mu"]; spec = taxane_spectra()
    print("stereo labels from SMILES and from the drawing:", check_wedges())
    protocol(fig); taxane(fig, run, lib, spec); j053(fig, res, rob)
    return fig


def protocol(fig):
    letter(fig, .08, .06, "a"); text(fig, .3, .08, "Protocol: spend spectrometer time only on what separates the candidates", fontsize=8)
    ax = axes(fig, .1, .3, 7.0, 1.2); ax.set_xlim(0, 7.0); ax.set_ylim(1.2, 0); ax.axis("off")
    box = [("Candidates", "2 to 4 structures\nthat fit the 1D ¹H\nand ¹³C, with odds"), ("Simulate", "selective TOCSY,\nNOESY, HSQC and\nHMBC, for each"),
           ("Choose", "the experiment\nexpected to give\nmost bits/minute"), ("Record", "integrate the\nregion of each\n¹H multiplet"), ("Update", "Bayes: new odds\nfor every\ncandidate"),
           ("Confirm", "from equal odds,\nwith another kind\nof experiment")]
    w, g = 1.03, .164
    for i, (t, s) in enumerate(box):
        x = i * (w + g)
        ax.add_patch(FancyBboxPatch((x + .03, .05), w - .06, .7, boxstyle="round,pad=.03", fc="#EFF3F6" if i < 5 else "white", ec="#8FA3B0", lw=.8))
        ax.text(x + .08, .15, t, fontsize=8, va="center"); ax.text(x + .08, .28, s, fontsize=7, va="top", color="#444444", linespacing=1.15)
        if i < 5: ax.annotate("", (x + w + g - .01, .4), (x + w + .01, .4), arrowprops=dict(arrowstyle="-|>", color=DARK, lw=.9, shrinkA=0, shrinkB=0, mutation_scale=7))
    x4, x2 = 4 * (w + g) + w / 2, 2 * (w + g) + w / 2
    ax.plot([x4, x4, x2], [.79, .98, .98], color=DARK, lw=.9); ax.annotate("", (x2, .78), (x2, .985), arrowprops=dict(arrowstyle="-|>", color=DARK, lw=.9, shrinkA=0, shrinkB=0, mutation_scale=7))
    ax.text((x2 + x4) / 2, 1.03, "repeat until one candidate passes 0.99", ha="center", va="top", fontsize=7)


def header(fig, top, name, sub):
    fig.add_artist(plt.Line2D([.1 / W, 7.1 / W], [1 - top / H] * 2, color="#B8C2C9", lw=.8))
    text(fig, .1, top + .06, name, fontsize=8, fontweight="bold"); text(fig, 1.62, top + .07, sub, color=GREY)


def taxane(fig, run, mu, spec, T=1.62, name="1  Taxane-004"):
    header(fig, T, name, "ChefNMR2 test set. Everything here is simulated; the sample is the reported 5α-OAc structure.")
    letter(fig, .08, T + .3, "b"); text(fig, .3, T + .32, "Where is the acetate?", fontsize=8)
    for k, (pos, beta, c, n) in enumerate(((5, False, BLUE, "5α"), (5, True, LBLUE, "5β"), (7, False, ORANGE, "7α"), (7, True, LORANGE, "7β"))):
        ring_c(axes(fig, .08 + .84 * (k % 2), T + .52 + .87 * (k // 2), .84, .82), pos, beta, c, n)
    a = axes(fig, .1, T + 2.24, 1.7, .3); a.axis("off"); a.set_xlim(0, 1.7); a.set_ylim(.3, 0)
    a.plot(.06, .07, "o", ms=5, color=GREY); a.text(.14, .07, "CH–OAc, 5.31 ppm", va="center"); a.plot(.06, .22, "s", ms=4.4, color=DARK); a.text(.14, .22, "=CH₂, 5.17 and 4.76", va="center")

    # spectra, two steps
    letter(fig, 1.92, T + .3, "c"); reg = np.array(run["regions_ppm"]); ppm = spec["ppm"]; x0s = (2.28, 4.12); cw = 1.66
    ttl = ["Step 1: TOCSY from 5.31 ppm", "Step 2: TOCSY from 5.17 ppm"]; sub = ["leaves 5α, 7α: weak at 1.2–1.9 ppm", "leaves 5α: weak at 1.2 and 1.8 ppm"]
    order = [3, 2, 1, 0]
    for k in (0, 1):
        S = spec[f"s{k + 1}"]; seg = ((5.40, 4.68), (1.99, 1.12)); f = (seg[0][0] - seg[0][1]) / sum(a - b for a, b in seg)
        text(fig, x0s[k] - (.1 if k == 0 else 0), T + .32, ttl[k], fontsize=8); text(fig, x0s[k] - (.1 if k == 0 else 0), T + .47, sub[k], color=GREY)
        q = (ppm < 1.99) & (ppm > 1.12); top = S[:, q].max() * (.5 if k == 0 else .8)
        ws = [(cw - .08) * f, (cw - .08) * (1 - f)]
        for s, (hi, lo) in enumerate(seg):
            ax = axes(fig, x0s[k] + (ws[0] + .08) * s, T + .66, ws[s], 1.62); m = (ppm < hi) & (ppm > lo)
            for r0, r1 in reg:
                if r0 < hi and r1 > lo: ax.axvspan(max(r0, lo), min(r1, hi), color=SEL, lw=0, alpha=.75)
            for row, i in enumerate([4] + order):
                c = DARK if i == 4 else CAND[i][1]
                ax.plot(ppm[m], np.clip(S[i][m] / top, 0, .84) - row, color=c, lw=.8)
                if k == 0 and s == 0: ax.text(-.06, -row + .1, "sample" if i == 4 else CAND[i][0][:2], color=c, ha="right", va="center", transform=ax.get_yaxis_transform(), fontsize=7)
            ax.set_xlim(hi, lo); ax.set_ylim(-4.15, .98); ax.set_yticks([]); ax.spines["left"].set_visible(False)
            ax.set_xticks([5.3, 4.9] if s == 0 else [1.8, 1.5, 1.2])
        text(fig, x0s[k] + cw / 2, T + 2.49, "¹H (ppm)", ha="center")

    # confirmation
    xc = 6.12; text(fig, xc - .08, T + .32, "Confirm: HMBC", fontsize=8); text(fig, xc - .08, T + .47, "agrees on 5α", color=GREY)
    for k, (h, r) in enumerate(zip(run["confirmation"]["history"][1:], (12, 2))):
        ax = axes(fig, xc + .14, T + .84 + .82 * k, .84, .47); P = mu[:, :, h["e"], r]
        assert reg[r][0] < float(h["experiment"].split("1H ")[1].split(" ")[0]) < reg[r][1]
        for row, i in enumerate(order):
            ax.errorbar(P[i].mean(), -row, xerr=P[i].std(), fmt="o", ms=3, color=CAND[i][1], lw=1); ax.text(-.06, -row, CAND[i][0][:2], transform=ax.get_yaxis_transform(), ha="right", va="center", color=CAND[i][1], fontsize=7)
        ax.axvline(h["y"][r], color=DARK, lw=1); ax.set_ylim(-3.6, .6); ax.set_yticks([]); ax.spines["left"].set_visible(False)
        ax.set_xlim((-2.4, 1.6) if k == 0 else (-.7, 2.1)); ax.set_xticks([-2, 0] if k == 0 else [0, 2])
        ax.set_title(("signal at 5.31 ppm", "signal at 1.22 ppm")[k], fontsize=7, pad=2, loc="left", x=-.1)
    text(fig, xc + .14, T + 2.49, "line: sample", color=DARK)

    # confidence
    y0 = T + 2.72; letter(fig, .08, y0 - .02, "d"); text(fig, .3, y0, "Confidence after\neach experiment", fontsize=8)
    ax = axes(fig, 1.5, y0 + .08, 5.6, 1.0); ax.set_xlim(1.5, 7.1); ax.set_ylim(-.04, 1.06)
    xs = [2.3, 3.4, 4.8]; xk = [5.6, 6.2, 6.8]; h1 = np.array([h["posterior"] for h in run["history"]]); h2 = np.array([h["posterior"] for h in run["confirmation"]["history"]])
    ax.axhline(.99, color=GREY, lw=.7, ls=":")
    mk = ["v", "s", "D", "o"]
    for i in (0, 2, 1, 3):
        for x, h in ((xs, h1), (xk, h2)): ax.plot(x, h[:, i], color=CAND[i][1], ls=CAND[i][2], marker=mk[i], ms=4 if i != 3 else 4.6, lw=1.4 if i % 2 else 1.1, clip_on=False, zorder=3 + (i == 3))
    ax.axvline(5.28, color="#B8C2C9", lw=.8)
    assert h1[2, 3] > .999; ax.text(xs[2], 1.05, "5α > 0.999", color=BLUE, ha="center", va="bottom", fontsize=7); ax.text(3.4, h1[1, 1] + .06, f"7α {h1[1, 1]:.2f}", color=ORANGE, ha="center", va="bottom")
    ax.text(3.36, h1[1, 3] + .07, f"5α {h1[1, 3]:.2f}", color=BLUE, ha="right", va="bottom"); ax.text(2.2, h1[0, 0], f"7α, 7β {h1[0, 0]:.3f}", color=ORANGE, va="center", ha="right"); ax.text(2.2, h1[0, 3], f"5α, 5β {h1[0, 3]:.3f}", color=BLUE, va="center", ha="right")
    ax.text(6.8, 1.05, f"5α {h2[2, 3]:.2f}", color=BLUE, ha="center", va="bottom")
    t1 = [h["time_s"] for h in run["history"]]; t2 = [h["time_s"] for h in run["confirmation"]["history"]]
    ax.set_xticks(xs + xk, ["ChefNMR2\nprior", f"TOCSY 5.31\n{t1[1]:.0f} s", f"TOCSY 5.17\n{t1[2]:.0f} s", "equal\nodds", f"HMBC 5.31\n+{t2[1]:.0f} s", f"HMBC 1.22\n+{t2[2]:.0f} s"])
    ax.set_yticks([0, .5, 1]); ax.set_ylabel("Probability")


def j053(fig, res, rob):
    import nmrproc as nm
    T = 5.82; header(fig, T, "2  J-053", "SpecDeck sample. Recorded spectra, added in an order fixed beforehand, not chosen by the loop above.")
    letter(fig, .08, T + .3, "e"); text(fig, .3, T + .32, "Where is the OH?", fontsize=8)
    for k, (pos, c, n) in enumerate(((7, BLUE, "7-OH"), (6, ORANGE, "6-OH"))): ring_c_j053(axes(fig, .08 + .84 * k, T + .52, .84, .82), pos, c, n)
    a = axes(fig, .1, T + 1.42, 1.7, .6); a.axis("off"); a.set_xlim(0, 1.7); a.set_ylim(.6, 0)
    for k, (m, t) in enumerate((("H5", "H5, 5.39 ppm"), ("CHOH", "CHOH, 3.43 / 75.4 ppm"), ("CH2", "CH₂, 2.09 / 31.3 ppm"), ("Me19", "CH₃-19, 0.90 ppm"))):
        a.plot(.06, .07 + .15 * k, MARK[m], ms=4.6, color=GREY if m == "CHOH" else DARK); a.text(.14, .07 + .15 * k, t, va="center")
    text(fig, .1, T + 2.2, "7-OH: H5 is next to CH₂,\nCH₃-19 is 3 bonds from\nCHOH", color=BLUE, linespacing=1.25); text(fig, .1, T + 2.67, "6-OH: H5 is next to\nCHOH, CH₃-19 is 3 bonds\nfrom CH₂", color=ORANGE, linespacing=1.25)

    # f: recorded regions (top) and the peak ratios used by the update (bottom)
    letter(fig, 1.92, T + .3, "f"); obs = res["observed"]; col = {"COSY": (2.42, 1.12), "HMBC": (4.25, .9), "NOESY": (5.95, 1.12)}
    ttl = {"COSY": ("COSY", "H5 sees CH₂, not CHOH"), "HMBC": ("HMBC", "CH₃-19 sees CHOH, not CH₂"), "NOESY": ("NOESY", "H5 near CH₂; CHOH near H3")}
    cs, c1, c2 = nm.proc_qf("series-01/02-COSY")[:3]; hs, h1, h2 = nm.proc_qf("series-01/05-HMBC")[:3]; nq, n1, n2 = nm.noesy_spectrum(); nq = -nq
    vc = nm.box(cs, c1, c2, 2.09, 3.43, .09, .03)[0]; vh = np.exp(np.mean([np.log(nm.box(hs, h1, h2, d, .90, 1., .015)[0]) for d in (42.5, 57.1, 36.2)]))
    vn = .6 * nm.box(nq, n1, n2, 2.09, 5.39, .115, .03)[0]
    # box: (1H, vertical, half widths, label, used as reference)
    P3, P2 = 3.43, 2.09
    maps = {"COSY": (cs, c1, c2, vc, ((5.52, 5.26), (3.56, 3.30)), (3.62, 1.82), [(5.39, P3, .03, .04, 0), (5.39, P2, .03, .09, 0), (P3, P2, .03, .09, 1)]),
            "HMBC": (hs, h1, h2, vh, ((1.02, .78),), (80, 26), [(.90, 75.4, .015, 1.6, 0), (.90, 31.3, .015, 1.6, 0), (.90, 57.1, .015, 1.6, 1), (.90, 42.5, .015, 1.6, 1), (.90, 36.2, .015, 1.6, 1)]),
            "NOESY": (nq, n1, n2, vn, ((5.52, 5.26), (3.56, 3.30)), (3.62, 1.82), [(5.39, P3, .03, .055, 0), (5.39, P2, .03, .115, 0), (P3, 3.31, .03, .055, 0)])}
    lab = {"H5/CHOH": "H5–CHOH", "H5/CH2": "H5–CH₂", "Me19/C-OH": "CH₃–CHOH", "Me19/CH2": "CH₃–CH₂", "CH/H5": "H5–CHOH", "CH2/H5": "H5–CH₂", "CH/H3": "CHOH–H3", "CH/Me19": "CHOH–CH₃"}
    for n, (x0, w) in col.items():
        text(fig, x0 - .3, T + .32, ttl[n][0], fontsize=8); text(fig, x0 - .3, T + .47, ttl[n][1], color=GREY)
        S, y, x, v, segs, (y1, y0), bxs = maps[n]; ws = (w - .08 * (len(segs) - 1)) / len(segs)
        for k, (hi, lo) in enumerate(segs):
            ax = axes(fig, x0 + k * (ws + .08), T + .68, ws, 1.1); i, j = np.where((y > y0) & (y < y1))[0], np.where((x > lo) & (x < hi))[0]
            dy, dx = abs(y[1] - y[0]) / 2, abs(x[1] - x[0]) / 2
            ax.imshow(S[np.ix_(i, j)] / v, extent=(x[j[0]] + dx, x[j[-1]] - dx, y[i[-1]] - dy, y[i[0]] + dy), aspect="auto", cmap="Greys", vmin=0, vmax=1, interpolation="nearest")
            ax.set_xlim(hi, lo); ax.set_ylim(y1, y0); ax.set_xticks([round((5.4 if hi > 5 else 3.4 if hi > 3 else .9), 1)])
            for bx, by, wx, wy, isref in bxs:
                if lo < bx < hi: ax.add_patch(Rectangle((bx - wx, by - wy), 2 * wx, 2 * wy, fc="none", ec=GREY if isref else "#C98A00", lw=.8 if isref else 1.1, ls=":" if isref else "-"))
            if k == 0: ax.set_yticks([3.4, 2.1] if n != "HMBC" else [75.4, 31.3], ["3.4", "2.1"] if n != "HMBC" else ["75", "31"]); ax.set_ylabel("¹H (ppm)" if n != "HMBC" else "¹³C (ppm)", labelpad=1)
            else: ax.set_yticks([]); ax.spines["left"].set_visible(False)
        text(fig, x0 + w / 2, T + 1.98, "¹H (ppm)", ha="center")
        K = list(obs[n]); q = axes(fig, x0, T + 2.24, w, .19 * len(K))
        for r, k in enumerate(K):
            for c, cl, d, m in (("7-OH", BLUE, -.17, "o"), ("6-OH", ORANGE, .17, "s")):
                z = res["predictive"][f"{n} {k} | {c}"]; q.plot([z["lo"], z["hi"]], [r + d] * 2, color=cl, lw=1.6, alpha=.5, solid_capstyle="butt"); q.plot(z["med"], r + d, m, ms=2.8, color=cl)
            q.plot([obs[n][k][0]] * 2, [r - .42, r + .42], color=DARK, lw=1.5)
        q.set_xscale("log"); q.set_xlim(6e-4, 30); q.set_ylim(len(K) - .5, -.5); q.set_yticks(range(len(K)), [lab[k] for k in K]); q.tick_params(axis="y", length=0); q.spines["left"].set_visible(False); q.minorticks_off(); q.set_xticks([.001, .1, 10], ["0.001", "0.1", "10"])
        if n == "HMBC": q.set_xlabel("Relative intensity", labelpad=1)
    text(fig, 1.98, T + 2.88, "Black line: recorded\nMarks: predicted, 90% range", color=GREY, linespacing=1.25)

    # g
    y0 = T + 3.42; letter(fig, .08, y0 - .02, "g"); text(fig, .3, y0, "Confidence after\neach spectrum", fontsize=8)
    ax = axes(fig, 1.5, y0 + .08, 5.6, .75); ax.set_xlim(1.5, 7.1); ax.set_ylim(-.05, 1.07); xs = [2.1, 2.98, 4.7, 6.51]; p5, p05 = rob["p7"]["0.5"], rob["p7"]["0.05"]
    ax.axhline(.99, color=GREY, lw=.7, ls=":")
    ax.plot(xs, p05, color=LBLUE, ls=(0, (3, 1.5)), marker="D", ms=4, lw=1.1, clip_on=False, zorder=3); ax.plot(xs, p5, color=BLUE, marker="o", ms=4.6, lw=1.4, clip_on=False, zorder=4)
    ax.text(2.02, .5, "even prior", color=BLUE, ha="right", va="center"); ax.text(2.02, .05, "5% prior", color="#3F7FA5", ha="right", va="center")
    assert min(p5[2:]) > .9999 and .9997 < p05[2] < .9998 and p05[3] > .9999
    ax.text(2.98, 1.08, f"{p5[1]:.3f}", color=BLUE, ha="center", va="bottom"); ax.text(3.06, p05[1] - .06, f"{p05[1]:.2f}", color="#3F7FA5", ha="left", va="top")
    for k in (2, 3): ax.text(xs[k], 1.08, "> 0.9999", color=BLUE, ha="center", va="bottom")
    ax.text(4.7, .87, f"{p05[2]:.4f}", color="#3F7FA5", ha="center", va="top"); ax.text(6.51, .87, "> 0.9999", color="#3F7FA5", ha="center", va="top")
    ax.set_xticks(xs, ["prior", "+ COSY", "+ HMBC", "+ NOESY"]); ax.set_yticks([0, .5, 1]); ax.set_ylabel("P(7-OH)", y=.36)
    print("panel g:", p5, p05)


if __name__ == "__main__":
    f = build(); f.savefig(HERE / "bayes_nmr_summary.png"); plt.close(f)
