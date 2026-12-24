"""One figure per case, in the style of taxane004_protocol_results.png: candidates, two spectra with the integrated regions, confidence, efficiency.

    python make_case_figure.py <case dir> [title]        reads case.json, runs.json, library.npz; writes figure.png
"""
import io, json, sys, os
import numpy as np
import engine as En
from engine import D, selexp, seltocsy
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from PIL import Image
from rdkit import Chem
from rdkit.Chem import AllChem, rdFMCS
from rdkit.Chem.Draw import rdMolDraw2D

BLUE, ORANGE, GREEN, PURPLE, GREY, DARK, SEL = "#0B5E8A", "#B8500F", "#3F7D5A", "#8A6BB0", "#6B6B6B", "#222222", "#F3E3A3"
COL = [BLUE, ORANGE, GREEN, PURPLE]                                  # reported structure always blue
W = 7.2
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.linewidth": .7,
                     "axes.spines.top": False, "axes.spines.right": False, "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.major.width": .7, "ytick.major.width": .7, "savefig.dpi": 300, "axes.facecolor": "none"})


class Fig:
    def __init__(s, H): s.H = H; s.f = plt.figure(figsize=(W, H))
    def ax(s, x, top, w, h): return s.f.add_axes([x / W, 1 - (top + h) / s.H, w / W, h / s.H])
    def text(s, x, top, t, **k): return s.f.text(x / W, 1 - top / s.H, t, **{"va": "top", "ha": "left", "fontsize": 7, **k})
    def letter(s, x, top, t): s.text(x, top, t, fontsize=10, fontweight="bold")


def colours(cls, tr):
    k = [cls[tr]] + [c for c in dict.fromkeys(cls) if c != cls[tr]]; return {c: COL[i % 4] for i, c in enumerate(k)}


def pct(k, n):
    """Percent, with a decimal where rounding would claim none or all."""
    v = 100 * k / n; return f"{v:.1f}" if 0 < v < 1 or 99 <= v < 100 else f"{v:.0f}"


def aligned(smiles, ref):
    """2D drawings of the constitutions, laid over the reported one as far as they share a skeleton; atoms outside the shared part are returned."""
    R = Chem.MolFromSmiles(ref); AllChem.Compute2DCoords(R); out = []
    for s in smiles:
        m = Chem.MolFromSmiles(s); z = None
        q = rdFMCS.FindMCS([R, m], timeout=10, ringMatchesRingOnly=True, completeRingsOnly=True, bondCompare=rdFMCS.BondCompare.CompareOrder)
        p = Chem.MolFromSmarts(q.smartsString) if q.numAtoms > 3 else None
        try:
            if p is None: raise ValueError
            AllChem.GenerateDepictionMatching2DStructure(m, R, refPatt=p); hit = m.GetSubstructMatch(p)
        except Exception:
            AllChem.Compute2DCoords(m); hit = m.GetSubstructMatch(p) if p else ()
        if len(hit) < .75 * m.GetNumAtoms():      # little in common ring by ring: mark what is left after the largest shared piece, rings cut or not
            z = rdFMCS.FindMCS([R, m], timeout=10, bondCompare=rdFMCS.BondCompare.CompareOrder); hit = m.GetSubstructMatch(Chem.MolFromSmarts(z.smartsString)) or hit
        w = Chem.MolFromSmarts(z.smartsString) if len(hit) and z is not None else p; g = m.GetSubstructMatch(w) if w else ()
        used = {frozenset((g[b.GetBeginAtomIdx()], g[b.GetEndAtomIdx()])) for b in w.GetBonds()} if g else set()
        m.SetProp("_cut", json.dumps([b.GetIdx() for b in m.GetBonds() if b.GetBeginAtomIdx() in g and b.GetEndAtomIdx() in g and frozenset((b.GetBeginAtomIdx(), b.GetEndAtomIdx())) not in used]))      # shared atoms, but joined by a bond the reported structure lacks
        out.append((m, [a.GetIdx() for a in m.GetAtoms() if a.GetIdx() not in hit]))
    return out


def draw(m, hl, color, w, h, hl_cut=True):
    d = rdMolDraw2D.MolDraw2DCairo(int(w * 400), int(h * 400)); o = d.drawOptions(); o.useBWAtomPalette(); o.bondLineWidth = 2.6; o.clearBackground = False; o.padding = .04; o.minFontSize = 26; o.maxFontSize = 30; o.fixedBondLength = 62
    o.setHighlightColour(tuple(int(color[i:i + 2], 16) / 255 * .45 + .55 for i in (1, 3, 5))); o.highlightBondWidthMultiplier = 9
    b = [x.GetIdx() for x in m.GetBonds() if x.GetBeginAtomIdx() in hl or x.GetEndAtomIdx() in hl]; b += [i for i in json.loads(m.GetProp("_cut")) if i not in b] if hl_cut and m.HasProp("_cut") else []
    d.DrawMolecule(m, highlightAtoms=hl, highlightBonds=b); d.FinishDrawing(); return Image.open(io.BytesIO(d.GetDrawingText()))


def spectrum(case, d, amp, sim, nmax=8):
    """Spectrum of one draw: every proton group with its multiplet from an exact Spynach simulation of the nmax spins closest to it."""
    ax, y = sim.fine_axis(1), 0.0
    for g in np.unique(d.group):
        k = np.flatnonzero(d.group == g)
        if np.abs(amp[k]).max() < 2e-3: continue
        fr = np.flatnonzero(d.frag == d.frag[k[0]]); gg = np.unique(d.group[fr], return_inverse=True)[1]; Jf = d.J[np.ix_(fr, fr)]; s = np.flatnonzero(d.group[fr] == g)
        c = En.cluster(Jf, gg, s, nmax) if np.any(Jf[s]) else s; w = np.zeros(len(c)); w[np.isin(c, s)] = amp[k]
        fp = seltocsy.FragmentParams(d.shifts[fr][c], np.triu(Jf[np.ix_(c, c)])); y = y + sim._spectrum(sim.fragment_fids_blocked(fp, [0.0], [0.0], weights=w)[0, 0], 1)
    return ax, y


def typical(m):
    q = np.percentile(m, [10, 50, 90], axis=0); s = np.maximum(q[2] - q[0], .1 * np.abs(q[1]).max()); return int((((m - q[1]) / s) ** 2).sum(1).argmin())


def choose(R, cls, tr):
    """The example: first sample of the reported structure (SNR 1000, assignment known) with the commonest outcome."""
    own = [r for r in R["runs"] if r["mode"] == "known" and r["snr"] == 1000 and r["reported"]]
    def o(r):
        p = np.array(r["steps"][-1]["p"] if r["steps"] else r["p0"]); c = p[cls == cls[tr]].sum(); return "full" if p[tr] >= .99 else "structure" if c >= .99 else "wrong" if max(p[cls == k].sum() for k in set(cls.tolist()) - {cls[tr]}) >= .99 else "undecided"
    v = [o(r) for r in own]; best = max(dict.fromkeys(v), key=v.count); return own[v.index(best)], best, v.count(best), len(v)


def panel(F, x, T, w, H, title, sub, regs, shade, ppm, rows, S, lab):
    F.text(x, T, title, fontsize=8); F.text(x, T + .15, sub, color=GREY); g = .07; ww = (w - g * (len(regs) - 1)) / len(regs); n = len(rows)
    tot = max(np.abs(s[(ppm < a[1]) & (ppm > a[0])]).max() for s in S for i, a in enumerate(regs) if not a[2]) or 1.0
    neg = min(0, min(s[(ppm < a[1]) & (ppm > a[0])].min() for s in S for a in regs if not a[2])) / tot; amp = .84 / (1 - neg)
    for i, (lo, hi, own) in enumerate(regs):
        a = F.ax(x + i * (ww + g), T + .34, ww, H); m = (ppm < hi) & (ppm > lo)
        for p, q in shade:
            if q > lo and p < hi: a.axvspan(max(p, lo), min(q, hi), color=SEL, lw=0, alpha=.75)
        for r, (name, c) in enumerate(rows):
            a.plot(ppm[m], np.clip(S[r][m] / tot, neg, 1) * amp - r, color=c, lw=.8)
            if i == 0: a.text(-.05, -r + .1 * amp, name, color=c, ha="right", va="center", transform=a.get_yaxis_transform(), fontsize=7)
        a.set_xlim(hi, lo); a.set_ylim(-n + 1 + neg * amp - .06, .95); a.set_yticks([]); a.spines["left"].set_visible(False); a.set_xticks([round((hi + lo) / 2, 2)]); a.tick_params(pad=1.5)
    F.text(x + w / 2, T + H + .5, "¹H (ppm)", ha="center")


def windows(lib, e, mu, k=5):
    """The selected multiplet and the regions where the candidates' median predictions differ most, as (low, high, is the selected one)."""
    r0 = lib.region_of[lib.exps[e].target]; med = np.array([np.median(m[:, e], 0) for m in mu]); sd = med.max(0) - med.min(0); sd[r0] = -1
    r = [r0] + [i for i in np.argsort(-sd)[:k - 1] if sd[i] > .02 * max(sd.max(), 1e-9)]
    if len(r) < 2: r += [int(np.argsort(-sd)[0])]
    out = []
    for i in r:
        lo, hi = lib.regions[i]; c, h = (lo + hi) / 2, max(.06, (hi - lo) / 2 + .02); out.append((c - h, c + h, i == r0))
    return sorted(out, reverse=True)


def main(d, title=None):
    J = json.load(open(f"{d}/case.json")); R = json.load(open(f"{d}/runs.json")); Z = np.load(f"{d}/library.npz"); case, cons, alts = J["case"], J["constitutions"], J["alternatives"]
    cls, tr, names = np.array(R["cls"]), R["truth"], R["names"]; col = colours(cls.tolist(), tr); K = cls.max() + 1; let = "ABCD"; votes = [c["votes"] for c in cons]
    L = {k: selexp.Library(D.sub(case, k)) for k in ("tocsy", "noesy")}; E = {x.label(): (k, i) for k, l in L.items() for i, x in enumerate(l.exps)}
    ex, kind, nk, nt = choose(R, cls, tr); st = ex["steps"]; H0 = 1.28 if K <= 3 else 1.1; F = Fig(4.76 + H0 - 1.28); T0 = .05
    F.text(.1, T0, title or J["case"]["id"], fontsize=8, fontweight="bold"); F.text(W - .1, T0 + .01, "ChefNMR2 candidates from the measured 1D peaks. Follow-up spectra are simulated.", color=GREY, ha="right")
    # a: candidates
    t = T0 + .22; F.letter(.08, t - .02, "a"); F.text(.3, t, "Which structure?", fontsize=8); ms = aligned([c["smiles"] for c in cons], cons[cls[tr]]["smiles"]); w = (W - .2) / K
    od = range(K)
    for i, k in enumerate(od):
        x = .1 + i * w; a = F.ax(x, t + .17, w - .08, H0)
        rep = k == cls[tr]; a.set_xlim(0, w - .08); a.set_ylim(0, H0); a.axis("off")
        a.add_patch(FancyBboxPatch((.03, .03), w - .14, H0 - .06, boxstyle="round,pad=.02", fc="#E3EEF5" if rep else "white", ec=col[k] if rep else "#C9D1D6", lw=1 if rep else .7))
        b = F.ax(x + .04, t + .37, w - .16, H0 - .25); b.imshow(draw(ms[k][0], ms[k][1] if not rep else [], col[k], w - .16, H0 - .25)); b.axis("off")
        a.text(.08, H0 - .06, let[k], color=col[k], fontsize=9, fontweight="bold", va="top"); a.text(.24, H0 - .075, f"{votes[k]} of {J['n_valid']} votes" if "n_valid" in J else f"{votes[k]} votes", va="top", color=DARK)
        if rep: a.text(w - .16, H0 - .075, "reported", color=col[k], ha="right", va="top")
    # b, c: the spectra of the first round and of the most telling later one
    T1 = t + .17 + H0 + .13; sim = seltocsy.Simulator({**case, "experiments": {"selective_bw_Hz": 30.0}}); q = ex["sample"]
    ds = En.draw("sample", case, cons, alts, tr, q, 0); post = [np.array(ex["p0"])] + [np.array(s["p"]) for s in st]
    gain = [np.abs(post[i + 1] - post[i]).sum() for i in range(len(st))]; show = [0] if st else []
    later = [i for i in range(1, len(st))]; noe = [i for i in later if "NOESY" in st[i]["experiment"]]
    if later: show.append(max(noe or later, key=lambda i: gain[i]))
    for pi, si in enumerate(show):
        k, e = E[st[si]["experiment"]]; lib = L[k]; x = lib.exps[e]; am = lambda dd, nm: En.tocsy_amps(lib, dd, nm)[e] if k == "tocsy" else selexp.amplitudes(lib.case, dd, [x], lib.hz_1H, lib.hz_13C)[0]
        ppm, s0 = spectrum(case, ds, am(ds, En.NMAX_SAMPLE), sim); S, rows = [s0], [("sample", DARK)]
        if k == "tocsy": hyp = [(c, int(np.flatnonzero(cls == c)[0]), let[c], Z["T0"][c]) for c in range(K)]
        else:
            alive = [int(i) for i in np.argsort(-post[si]) if post[si][i] > .005][:4]
            if len(alive) < 2: alive = [int(i) for i in np.argsort(-post[si])[:2]]
            if tr not in alive: alive = alive[:3] + [tr]
            hyp = [(cls[i], i, names[i], Z["N0"][i]) for i in sorted(alive)]
        for c, i, nm, mu in hyp:
            dd = En.draw(k, case, cons, alts, i, typical(mu[:, e]), 0); S.append(spectrum(case, dd, am(dd, 9), sim)[1]); rows.append((nm, col[c]))
        w0 = 3.05; X = .55 + pi * 3.55; F.letter(X - .47, T1 - .02, "bc"[pi]); reg = windows(lib, e, [h[3] for h in hyp])
        top = lambda p: ", ".join(f"{let[c]} {p[cls == c].sum():.2f}" for c in range(K) if p[cls == c].sum() > .005)
        tt = f"Round {si + 1}: {k.upper()} from {x.ppm:.2f} ppm, {1000 * x.delay_s:.0f} ms"; pp = post[si + 1]
        sub = "after it: " + (top(pp) if k == "tocsy" or pp[cls == cls[pp.argmax()]].sum() < .99 else f"{names[pp.argmax()]} {pp.max():.2f}")
        panel(F, X, T1, w0, 1.0, tt, sub, reg, lib.regions, ppm, rows, S, None)
    if len(show) == 1: F.letter(3.63, T1 - .02, "c"); F.text(4.1, T1, "Round 2: not needed", fontsize=8); F.text(4.1, T1 + .15, "one experiment settled it", color=GREY)
    # d: confidence
    T2 = T1 + 1.68; Hd = .72; F.letter(.08, T2 - .02, "d"); F.text(.3, T2, "Confidence, one example", fontsize=8); a = F.ax(.5, T2 + .2, 2.35, Hd); P = np.array(post); xx = np.arange(len(P))
    a.axhline(.99, color=GREY, lw=.7, ls=":"); ends = []
    for c in sorted(range(K), key=lambda c: c == cls[tr]):
        v = P[:, cls == c].sum(1); a.plot(xx, v, color=col[c], marker="o" if c == cls[tr] else "s", ms=3.6, lw=1.5, clip_on=False, zorder=3 + (c == cls[tr])); ends.append((v[-1], let[c], col[c]))
    if (cls == cls[tr]).sum() > 1:
        a.plot(xx, P[:, tr], color=col[cls[tr]], marker="o", mfc="white", ms=3, lw=1, ls=(0, (3, 1.5)), clip_on=False, zorder=5); ends.append((P[-1, tr], names[tr], col[cls[tr]]))
    hi = [q for q in ends if q[0] > .5]; lo = [q for q in ends if q[0] <= .5]; xe = xx[-1] + .06 * max(len(P) - 1, 1)
    for grp, y0, s in ((hi, 1.0, -1), (lo, .02, 1)):
        for i, (v, n, c) in enumerate(sorted(grp, key=lambda q: s * q[0])): a.text(xe, (v if len(grp) == 1 else y0 + s * i * .17), n, color=c, va="center")
    a.set_ylim(-.06, 1.06); a.set_yticks([0, .5, 1]); a.set_ylabel("Probability", labelpad=1); a.tick_params(pad=1.5); a.set_xlim(-.08 * max(len(P) - 1, 1), xx[-1])
    kinds = ["T" if "TOCSY" in s["experiment"] else "N" for s in st]; tm = lambda s: f"{s:.0f} s" if s < 100 else f"{s / 60:.0f} min" if s >= 600 else f"{s / 60:.1f} min"
    few = len(st) <= 3; a.set_xticks(xx, ["votes"] + [({"T": "TOCSY", "N": "NOESY"}[k] + "\n" + tm(s["time_s"])) if few else k for k, s in zip(kinds, st)])
    if not few: F.text(.5 + 2.35 / 2, T2 + .2 + Hd + .18, f"T: TOCSY, N: NOESY; {tm(st[-1]['time_s'])} in all", ha="center")
    # e: efficiency
    F.letter(3.2, T2 - .02, "e"); n = R["summary"]["known|1000"]["all"]["n"]; F.text(3.42, T2, f"Efficiency: {n} simulated samples per line, {n // K} of each structure", fontsize=8); a = F.ax(3.65, T2 + .26, 1.2, Hd - .06)
    SN = [("known", 1000, DARK, "-", "1000"), ("known", 100, "#4F7A62", (0, (5, 1.5)), "100"), ("known", 30, PURPLE, (0, (1.5, 1.2)), "30"), ("aware", 100, "#C0392B", (0, (4, 1, 1, 1)), "100 †")]
    cx = (5.72, 6.1, 6.46, 6.86); heads = ("median\nrun, min", "right\n%", "wrong\n%", "+stereo\n%")
    for x, h in zip(cx, heads): F.text(x, T2 + .17, h, ha="center", color=GREY, linespacing=1.05)
    F.text(5.2, T2 + .28, "SNR", color=GREY)
    for i, (m, snr, c, ls, lab) in enumerate(SN):
        rr = [r for r in R["runs"] if r["mode"] == m and r["snr"] == snr]; tt = []
        for r in rr:
            hit = next((s["time_s"] / 60 for s in r["steps"] if np.array(s["p"])[cls == cls[r["truth"]]].sum() >= .99), None); fin = r["steps"] and np.array(r["steps"][-1]["p"])[cls == cls[r["truth"]]].sum() >= .99
            if hit and fin: tt.append(hit)
        v = np.sort(tt); a.step(np.r_[.1, v, 300], np.r_[0, np.arange(1, len(v) + 1), len(v)] / len(rr) * 100, where="post", color=c, ls=ls, lw=1.3)
        s = R["summary"][f"{m}|{snr}"]["all"]; y = T2 + .45 + .135 * i
        F.f.add_artist(plt.Line2D([4.95 / W, 5.14 / W], [1 - (y + .05) / F.H] * 2, color=c, ls=ls, lw=1.3)); F.text(5.2, y, lab, linespacing=1.05)
        for x, val in zip(cx, (f"{s['median_min']:.1f}" if s["median_min"] < 10 else f"{s['median_min']:.0f}", *(pct(s[q], s["n"]) for q in ("right", "wrong", "full_right")))): F.text(x, y, val, ha="center")
    a.set_xscale("log"); a.set_xlim(.1, 300); a.set_ylim(0, 104); a.set_yticks([0, 50, 100]); a.set_xticks([.1, 1, 10, 100], ["0.1", "1", "10", "100"]); a.minorticks_off(); a.set_ylabel("Right (%)", labelpad=1); a.tick_params(pad=1.5)
    F.text(4.25, T2 + .26 + Hd + .11, "time to right structure (min)", ha="center"); F.text(4.95, T2 + .985, "† ¹H assignment uncertain, predictions\n   average over the plausible ones", color=GREY, linespacing=1.1)
    F.f.savefig(f"{d}/figure.png"); plt.close(F.f)
    return {"example_outcome": kind, "example_count": nk, "of": nt, "steps": [(s["experiment"], s["ns"], round(s["time_s"])) for s in st]}


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)))
