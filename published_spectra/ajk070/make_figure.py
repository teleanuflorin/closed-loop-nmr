"""ajk070_update.png: ring-proton HMBC traces against both candidates, and the odds after each analysis.  python make_figure.py [out.png]"""
import glob, json, os, sys
import numpy as np
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import hmbc
import nmrproc as nm


def traces(d, col_ppm, shifts, si=16384):
    """F2 trace of the ring H at each 13C position: F1 separated by least squares over the known carbons."""
    U = np.stack([np.exp(2j * np.pi * ((c + hmbc.F1_OFFSET) * d.bfc - d.o1c) * (d.t1 + d.t0)) for c in shifts], 1)
    s = np.linalg.lstsq(U, d.Y, rcond=None)[0]
    f0 = d.o1h - col_ppm * d.bfh
    s = s * np.exp(-2j * np.pi * f0 * d.t2 - np.pi * 1.0 * d.t2)
    f = np.fft.fftshift(np.fft.fftfreq(si, d.t2[1])); return -f, np.fft.fftshift(np.fft.fft(s, si, axis=1), axes=1)


def model(d, J, lw, si=16384):
    g = np.sin(np.pi * J * hmbc.D2) * np.sin(np.pi * J * (d.t2 + hmbc.TL)) * np.exp(-np.pi * (lw + 1.0) * d.t2)
    return np.fft.fftshift(np.fft.fft(g, si))


def main(out=os.path.join(HERE, "ajk070_update.png"), helpers=None):
    d = hmbc.Data(); R = json.load(open(f"{HERE}/results.json"))
    cs = [hmbc.C_SHIFT[k] for k in ("CO", "q163.4", "q162.5", "C5")]
    f, S = traces(d, hmbc.COLS["ringH"][0], cs)
    lw = 1.0; w = abs(f) < 25
    fit = [model(d, j, lw) for j in (2.7, 5.0, 14.2, 7.0)]                      # overall complex scale from all four carbons
    a = sum(np.vdot(m[w], s[w]) for m, s in zip(fit, S)) / sum(np.vdot(m[w], m[w]).real for m in fit)
    im = lambda x: (x / a).imag * -1
    top = max(abs(im(S[1][w])).max(), abs(im(S[2][w])).max())
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.7), gridspec_kw={"width_ratios": [1, 1, 1.15], "wspace": .16})
    colA, colB, grey = "#0B6E99", "#C4621B", "#6B6B6B"
    for q, i, t, ja, jb in ((ax[0], 1, "C bearing the vinyl", 6.3, 12.4), (ax[1], 2, "C bearing Cl", 14.0, 9.9)):
        q.plot(f[w], im(S[i])[w] / top, color="#9A9A9A", lw=1.6)
        q.plot(f[w], im(a * model(d, ja, lw))[w] / top, color=colA, lw=1.3)
        q.plot(f[w], im(a * model(d, jb, lw))[w] / top, color=colB, lw=1.3, ls=(0, (4, 2)))
        q.set_title(t); q.set_xlabel("Offset from the ring H (Hz)"); q.set_xlim(25, -25); q.set_ylim(-2.1, 2.9)
        q.text(.03, .97, f"A: J = {ja:g} Hz", color=colA, transform=q.transAxes, va="top", fontsize=8)
        q.text(.03, .88, f"B: J = {jb:g} Hz (dashed)", color=colB, transform=q.transAxes, va="top", fontsize=8)
        q.text(.03, .79, f"measured (grey): {(5.0, 14.2)[i - 1]:g} Hz", color=grey, transform=q.transAxes, va="top", fontsize=8)
    ax[0].set_ylabel("HMBC signal (scaled)"); ax[1].set_yticklabels([])
    q = ax[2]; q.set_position([q.get_position().x0 + .105, q.get_position().y0, q.get_position().width - .085, q.get_position().height])
    rows = [("Peak heights\n(planned)", R["heights"]["plan"]["main"]["posterior"]), ("Line shapes,\nplanned J ranges", R["coherent"]["plan_ranges"]["main"]["posterior"]),
            ("Line shapes,\nDFT J ranges", R["coherent"]["dft"]["main"]["posterior"])]
    for y, (n, p) in enumerate(rows):
        x = 0
        for k, c, h in (("A", colA, ""), ("B", colB, "////"), ("N", "#BDBDBD", "")):
            q.barh(y, p[k], left=x, color=c, hatch=h, edgecolor="white", lw=.6, height=.55)
            if p[k] > .1: q.text(x + p[k] / 2 + (.015 if k == "A" and p[k] < .4 else 0), y - (0 if p[k] > .3 else .4), f"{k} {p[k]:.2f}", ha="center", va="center", color="white" if p[k] > .3 else c, fontsize=8, bbox=dict(fc=c, ec="none", pad=.3) if k == "B" and p[k] > .3 else None)
            x += p[k]
    q.axvline(.95, color="black", lw=.8, ls=":"); q.set_ylim(2.6, -.75); q.text(.95, -.42, "0.95", ha="center", va="bottom", fontsize=8)
    q.set_yticks(range(3), [r[0] for r in rows], fontsize=8); q.set_xlim(0, 1); q.set_xticks([0, .5, 1]); q.set_xlabel("Probability"); q.set_title("No analysis reaches 0.95")
    if helpers: helpers(ax)
    fig.savefig(out); return fig


if __name__ == "__main__":
    main(*sys.argv[1:2])
