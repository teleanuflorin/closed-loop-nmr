"""Read a measured selective 1D spectrum and integrate it over the regions of the measured 1H multiplets.

Accepted input
  Bruker experiment folder (or its pdata/N)   the processed real spectrum 1r, phased and baseline-corrected in TopSpin
  text or csv, two columns, > 200 rows        a spectrum exported from another program: ppm, intensity
  text or csv, 2-3 columns, few rows          a table of integrals: ppm, integral[, sigma]
"""
import os, re
import numpy as np


def params(path):
    t = open(path, encoding="latin1").read()
    return {k: v.strip() for k, v in re.findall(r"^##\$(\w+)= *([^\n]*)", t, re.M)}


def read_bruker(d, procno=None):
    """(ppm descending, intensity, info). Intensities are per scan, so spectra with different ns can be compared."""
    d = os.path.normpath(d)
    if not os.path.exists(f"{d}/1r"):
        pd = f"{d}/pdata"
        if not os.path.isdir(pd): raise SystemExit(f"{d}: no processed spectrum. Process, phase and baseline-correct it in TopSpin first (pdata/1/1r).")
        d = f"{pd}/{procno or min((x for x in os.listdir(pd) if x.isdigit()), key=int, default='1')}"
    if not os.path.exists(f"{d}/1r"): raise SystemExit(f"{d}: file 1r not found. Is this a processed 1D experiment?")
    p = params(f"{d}/procs"); a = params(os.path.join(d, "..", "..", "acqus")); si = int(p["SI"])
    end = "<" if p.get("BYTORDP", "0") == "0" else ">"
    y = np.fromfile(f"{d}/1r", end + ("i4" if p.get("DTYPP", "0") == "0" else "f8")).astype(float)
    if len(y) != si: raise SystemExit(f"{d}: 1r has {len(y)} points, procs says {si}")
    y = y * 2.0 ** int(p.get("NC_proc", 0)); ns = int(a.get("NS", 1))
    ppm = float(p["OFFSET"]) - np.arange(si) * float(p["SW_p"]) / float(p["SF"]) / si
    return ppm, y / ns, {"ns": ns, "sf": float(p["SF"]), "pulprog": a.get("PULPROG", "").strip("<>"), "source": d}


def read_table(f):
    rows = []
    for l in open(f, encoding="utf-8-sig"):
        try: rows.append([float(x) for x in re.split(r"[,;\s]+", l.strip()) if x])
        except ValueError: continue                                      # header or comment
    rows = [r for r in rows if len(r) in (2, 3)]
    if not rows: raise SystemExit(f"{f}: no rows of numbers")
    n = min(len(r) for r in rows); return np.array([r[:n] for r in rows])


def windows(ppm, y, width, free):
    """Integrals of windows as wide as a region, all inside signal-free parts of the spectrum."""
    step = abs(ppm[1] - ppm[0]); n = max(1, int(round(width / step))); out, i = [], 0
    while i + n <= len(y):
        if free[i:i + n].all(): out.append(y[i:i + n].sum() * step); i += n
        else: i += max(1, n // 4)
    return np.array(out)


def baseline(y, free, orders=range(3, 10), bins=400):
    """Smooth baseline (Legendre polynomial) through the signal-free points. The order is the one that best predicts signal-free stretches left out of the fit,
    each as wide as the widest stretch covered by signals: a crowded region has no points of its own, so the fit must be good at bridging it.
    Also returns the error (height) of such a bridge beyond the noise."""
    L = np.polynomial.legendre; u = np.linspace(-1, 1, len(y)); f = free.copy(); order = min(orders)
    def binned(f):
        k = np.minimum((np.arange(len(y)) * bins) // len(y), bins - 1)[f]; n = np.bincount(k, minlength=bins); ok = n > 0
        return np.bincount(k, u[f], bins)[ok] / n[ok], np.bincount(k, y[f], bins)[ok] / n[ok], np.sqrt(n[ok])
    for _ in range(3):
        a, b, w = binned(f); gap = np.diff(a).max(); best = None; bridge = 0.0; h = (y[f][1:] - y[f][:-1]) / np.sqrt(2); noise2 = np.median(np.abs(h)) ** 2 * 1.4826 ** 2
        for o in orders:
            if len(a) < 4 * (o + 1): break
            e = []
            for lo in np.arange(a[0] + .02, a[-1] - gap, max(gap / 2, .05)):
                q = (a > lo) & (a < lo + gap)
                if q.any() and (~q).sum() > 3 * (o + 1): e.append((((b[q] - L.legval(a[q], L.legfit(a[~q], b[~q], o, w=w[~q]))) * w[q]) ** 2).sum() / (w[q] ** 2).sum() - noise2 * q.sum() / (w[q] ** 2).sum())
            v = np.mean(e) if e else np.inf; t = np.sqrt(max(v, 0) + noise2 / np.median(w) ** 2)
            if best is None or t < .9 * best: best, order, bridge = t, o, np.sqrt(max(v, 0)) if e else 0.0              # a higher order must be clearly better
        c = L.legfit(a, b, order, w=w); d = y - L.legval(u, c); f = free & (np.abs(d) < 4 * 1.4826 * np.median(np.abs(d[f])) + 1e-300)       # leave out what sticks out: small impurities
    return L.legval(u, c), bridge


def integrate(ppm, y, regions, skip=(), margin=.05):
    """(integral, sigma, thermal) per region, and the share of the signal that lies just outside the regions. A smooth baseline is removed with the signal-free points. sigma is the scatter of integrals
    over signal-free windows (noise and what is left of the baseline) plus the error of bridging the baseline under the signals. thermal is the part that changes from one window to the next, which more scans reduce."""
    ppm, y = np.asarray(ppm, float), np.asarray(y, float)
    if ppm[0] < ppm[-1]: ppm, y = ppm[::-1], y[::-1]
    step = abs(ppm[1] - ppm[0]); free = np.ones(len(ppm), bool); e = max(2, len(ppm) // 50); free[:e] = free[-e:] = False
    for a, b in list(regions) + list(skip): free &= ~((ppm > a - margin) & (ppm < b + margin))
    if free.sum() < 50: raise SystemExit("fewer than 50 signal-free points: the noise cannot be measured")
    base, bridge = baseline(y, free); y = y - base; I, S, H = [], [], []
    inside, near = np.zeros(len(ppm), bool), np.zeros(len(ppm), bool)
    for a, b in regions: inside |= (ppm >= a) & (ppm <= b); near |= (ppm > a - margin) & (ppm < b + margin)
    for a, b in skip: near &= ~((ppm > a - margin) & (ppm < b + margin))
    near &= ~inside; edge = np.abs(y[near]).sum() - near.sum() * np.abs(y[free]).mean(); edge = edge if edge > 10 * np.std(y[free]) * np.sqrt(near.sum()) else 0.0      # nothing if it could be noise
    outside = edge / (edge + max(np.abs(y[inside]).sum() - inside.sum() * np.abs(y[free]).mean(), 1e-300))
    for a, b in regions:
        q = (ppm >= a) & (ppm <= b)
        if not q.any(): I.append(np.nan); S.append(np.nan); H.append(np.nan); continue
        w = windows(ppm, y, b - a, free); I.append(y[q].sum() * step)
        s = np.sqrt(np.mean(np.clip(w, *np.percentile(w, [2, 98])) ** 2)) if len(w) >= 8 else np.std(y[free]) * step * np.sqrt(q.sum())
        S.append(np.hypot(s, bridge * q.sum() * step)); h = w[1:-1] - (w[:-2] + w[2:]) / 2 if len(w) >= 12 else []
        H.append(min(s, 1.4826 * np.median(np.abs(h)) / np.sqrt(1.5)) if len(h) else s)
    return np.array(I), np.array(S), np.array(H), float(outside)


def load(path, regions, skip=(), offset=0.0, noise=None, procno=None):
    """Integrals over the regions from any accepted input. offset (ppm) is added to the measured axis."""
    if not os.path.exists(path): raise SystemExit(f"{path} does not exist")
    if os.path.isdir(path):
        ppm, y, info = read_bruker(path, procno); I, S, info["thermal"], info["outside"] = integrate(ppm + offset, y, regions, skip); return I, S, info
    t = read_table(path); info = {"source": path, "ns": None, "pulprog": ""}
    if len(t) > 200:
        I, S, info["thermal"], info["outside"] = integrate(t[:, 0] + offset, t[:, 1], regions, skip); return I, S, info
    I, S = np.full(len(regions), np.nan), np.full(len(regions), np.nan)
    for r in t:
        k = [i for i, (a, b) in enumerate(regions) if a <= r[0] + offset <= b]
        if not k: raise SystemExit(f"{path}: {r[0]:g} ppm is in no region of this case")
        if not np.isnan(I[k[0]]): raise SystemExit(f"{path}: two integrals fall in the region {regions[k[0]][0]:.2f}-{regions[k[0]][1]:.2f} ppm. Give their sum")
        I[k[0]] = r[1]; S[k[0]] = r[2] if len(r) > 2 else (noise if noise is not None else np.nan)
    if np.isnan(S[~np.isnan(I)]).any(): raise SystemExit(f"{path}: give the noise of an integral, as a third column or with --noise")
    return I, S, info
