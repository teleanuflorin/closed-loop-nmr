"""Bruker raw data -> spectra. Magnitude (QF) COSY/HMBC and States-TPPI NOESY, plus the noise level."""
import os, re
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REF = 7.260 - 7.2864        # CHCl3 line in the 1D 1H of the same day
RAW = os.path.join(HERE, "raw", "nmr")


def par(path):
    t = open(path, encoding="latin1").read()
    return {k: v.strip() for k, v in re.findall(r"^##\$(\w+)= *([^\n]*)", t, re.M)}


def load(d):
    d = os.path.join(RAW, d)
    a = par(f"{d}/acqus"); two = os.path.exists(f"{d}/ser")
    x = np.fromfile(f"{d}/{'ser' if two else 'fid'}", "<i4" if a["BYTORDA"] == "0" else ">i4").astype(float)
    x = x[0::2] + 1j * x[1::2]
    td = int(a["TD"]) // 2
    b = par(f"{d}/acqu2s") if two else None
    if two:
        blk = -(-int(a["TD"]) // 256) * 256 // 2
        x = x.reshape(-1, blk)[: int(b["TD"]), :td]
    else:
        x = x[:td]
    return x, a, b


def axis(p, si, ref_shift=0.0):
    sw, bf, o1 = float(p["SW_h"]), float(p["BF1"]), float(p["O1"])
    return (o1 + (np.arange(si) / si - 0.5) * -sw) / bf + ref_shift       # descending ppm


def undigital(x, a):
    """Remove the Bruker digital-filter delay (group delay) as a linear phase."""
    n = x.shape[-1]; g = float(a["GRPDLY"])
    f = np.fft.fftfreq(n)
    y = np.fft.ifft(np.fft.fft(x, axis=-1) * np.exp(2j * np.pi * f * g), axis=-1)
    return y[..., : n - int(g) - 2]


def sine(n, ssb=0):
    t = np.arange(n) / n
    off = np.pi / ssb if ssb >= 2 else 0.0
    return np.sin((np.pi - off) * t + off)


def magnitude2d(fid2, si2, si1, win=sine):
    n1, n2 = fid2.shape
    s = np.fft.fft(fid2 * win(n2), si2, axis=1)
    s = np.fft.fft(s * win(n1)[:, None], si1, axis=0)
    return np.abs(np.fft.fftshift(s, axes=(0, 1)))


def proc_qf(d, si2=2048, si1=1024):
    x, a, b = load(d)
    x = np.conj(undigital(x, a))                       # Bruker sign -> descending ppm after conj + fftshift
    s = magnitude2d(x, si2, si1)
    s = np.roll(s[::-1], 1, axis=0)                    # N-type (echo) selection: F1 runs the other way
    f1, f2 = axis(b, si1), axis(a, si2)
    f2 = f2 + REF; f1 = f1 + (REF if b['NUC1'] == '<1H>' else 0.0)
    return s, f1, f2, a, b


def noise(s):
    """Robust noise: median of the lowest-intensity half of blocks (magnitude mode)."""
    m = s[: s.shape[0] // 16 * 16, : s.shape[1] // 16 * 16].reshape(s.shape[0] // 16, 16, s.shape[1] // 16, 16).std(axis=(1, 3))
    return float(np.percentile(m, 20))


def box(s, f1, f2, c1, c2, w1, w2):
    """Maximum of |s| within +-w1, +-w2 ppm of (c1, c2) and the ppm where it is."""
    i = np.where(abs(f1 - c1) <= w1)[0]; j = np.where(abs(f2 - c2) <= w2)[0]
    q = s[np.ix_(i, j)]; k = np.unravel_index(np.argmax(np.abs(q)), q.shape)
    return float(q[k]), float(f1[i[k[0]]]), float(f2[j[k[1]]])


def proc_noesy(d, si2=2048, si1=1024):
    """States-TPPI, cos^2 windows, phased on the diagonal (positive); NOE cross peaks are then negative."""
    x, a, b = load(d)
    x = np.conj(undigital(x, a))
    n = x.shape[1]; w2 = np.cos(np.pi / 2 * np.arange(n) / n) ** 2
    x[:, 0] *= 0.5
    s = np.fft.fftshift(np.fft.fft(x * w2, si2, axis=1), axes=1)
    c, q = s[0::2], s[1::2]
    m = min(len(c), len(q)); c, q = c[:m], q[:m]
    sg = (-1.0) ** np.arange(m)[:, None]                     # TPPI part of States-TPPI
    w1 = np.cos(np.pi / 2 * np.arange(m) / m)[:, None] ** 2
    f2, f1 = axis(a, si2) + REF, axis(b, si1) + REF

    def build(p0, p1):
        ph = np.exp(1j * (p0 + p1 * np.arange(si2) / si2))
        z = ((c * ph).real - 1j * (q * ph).real) * w1 * sg
        z[0] *= 0.5
        return np.fft.fftshift(np.fft.fft(z, si1, axis=0), axes=0)

    return build, f1, f2, a, b


NOESY_PHASE = (-1.15878975, -0.47456907, 4.6515166, -3.06864613)   # fitted on seven diagonal peaks only


def noesy_spectrum(d="series-02/02-NOESY"):
    build, f1, f2, a, b = proc_noesy(d)
    p = NOESY_PHASE
    q = (build(p[0], p[1]) * np.exp(1j * (p[2] + p[3] * np.arange(len(f1)) / len(f1)))[:, None]).real
    e = (f1 > 6.2) | (f1 < 0.3)                             # signal-free F1 strips: flat column offset
    q = q - np.median(q[e], axis=0)[None, :]
    return q, f1, f2


def volume(q, f1, f2, c1, c2, w1, w2):
    """Box sum above the local column baseline (median of the F1 strips just outside the box), and its noise."""
    j = abs(f2 - c2) <= w2
    i = abs(f1 - c1) <= w1
    o = (abs(f1 - c1) > w1) & (abs(f1 - c1) <= 2.2 * w1)
    base = np.median(q[np.ix_(o, j)], axis=0)
    return float((q[np.ix_(i, j)] - base).sum())
