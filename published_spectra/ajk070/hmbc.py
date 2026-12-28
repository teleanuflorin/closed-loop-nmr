"""AJK-070 HMBC: measured data and forward model (time domain, both recordings added coherently).

For one 1H multiplet (a "column") the model of the signal is
    s(t1, t2) = A sum_C sin(pi J_C D) sin(pi J_C (t2 + d)) exp(i w_C (t1 + t0)) prod_K cos(pi J_HH,K T) exp(i w_H t2 - pi lw t2)
D = 62.5 ms, t0 = fixed 13C evolution of the gradient echo, d = gradient block before detection, T = total time since the first pulse.
Pulse program hmbcgpl2ndqf (its text is stored with the J-053 data; the AJK-070 folder has only the parameters).
The columns are read from a non-zero-filled F2 transform, so the points have independent noise.
"""
import itertools, os, re
import numpy as np
import nmrproc as nm

HERE = os.path.dirname(os.path.abspath(__file__))
nm.RAW = os.path.join(HERE, "raw", "nmr")
nm.REF = 7.260 - 7.2855                       # CHCl3 in the 1D 1H
C_SHIFT = {"CO": 191.74, "q163.4": 163.43, "q162.5": 162.51, "C5": 127.85,        # 1D 13C, CDCl3 at 77.16
           "ringCH": 159.91, "aCH": 135.76, "aCH2": 133.88, "vCH": 130.72, "vCH2": 128.39}
F1_OFFSET = -0.155                            # HMBC F1 scale minus 1D 13C scale, ppm
# raw 1H shift (before referencing) and J(HH) of each multiplet, from the 1D 1H
COLS = {"ringH": (8.7009, []), "vCH": (6.99425, [16.75, 10.5]), "vCH2t": (6.86995, [16.75, 1.55]), "vCH2c": (5.87298, [10.5, 1.55]),
        "aCH": (6.8016, [17.4, 10.65]), "aCH2t": (6.2649, [17.4, 0.6]), "aCH2c": (6.20945, [10.65, 0.6])}
D2, TL = 0.0625, 1.208e-3


def arr(path, key):
    return re.search(r"^##\$" + key + r"= *\([^)]*\)\n([^#]*)", open(path, encoding="latin1").read(), re.M).group(1).split()


class Data:
    def __init__(s, which=("04-HMBC", "07-HMBC")):
        _, a, b = nm.load(which[0])
        s.Y = sum(np.conj(nm.undigital(*nm.load(d)[:2])) for d in which)
        s.n1, s.n2 = s.Y.shape
        s.t1, s.t2 = np.arange(s.n1) / float(b["SW_h"]), np.arange(s.n2) / float(a["SW_h"])
        s.fr = np.fft.fftfreq(s.n2, 1 / float(a["SW_h"]))
        s.o1h, s.bfh, s.o1c, s.bfc = float(a["O1"]), float(a["BF1"]), float(b["O1"]), float(b["BF1"])
        p = os.path.join(nm.RAW, which[0], "acqus"); P, D = arr(p, "P"), arr(p, "D")
        s.t0 = 2 * (7e-6 + float(P[16]) * 1e-6 + float(D[16])) + 2 * float(P[1]) * 1e-6 + 4 / np.pi * float(P[3]) * 1e-6
        ppm = (s.o1h - s.fr) / s.bfh
        q = ((ppm > 9.3) & (ppm < 10.3)) | ((ppm > 7.6) & (ppm < 8.5)) | ((ppm > 6.35) & (ppm < 6.7))
        s.sig = float(np.sqrt((abs(s.Y @ s.ft(np.where(q)[0])) ** 2).mean()))       # rms of the signal-free columns

    def ft(s, k):
        return np.exp(-2j * np.pi * np.outer(s.t2, s.fr[k])) / np.sqrt(s.n2)

    def column(s, lab, lw=1.3, half=30.0):
        return Column(s, lab, lw, half)


class Column:
    def __init__(s, d, lab, lw, half):
        ppm, JH = COLS[lab]; f0 = d.o1h - ppm * d.bfh
        s.d, s.lab = d, lab
        s.F = d.ft(np.where(abs(d.fr - f0) < half + sum(JH) / 2)[0])
        s.z = (d.Y @ s.F).ravel() / d.sig                       # data in units of the noise
        s.sg = [sum(j * q for j, q in zip(JH, c)) for c in itertools.product((1, -1), repeat=len(JH))]
        s.g0 = [np.exp(2j * np.pi * f0 * d.t2 - np.pi * lw * d.t2 + 1j * np.pi * q * d.t2) for q in s.sg]

    def vec(s, ppmC, J):
        d = s.d
        g = np.sin(np.pi * J * D2) * np.sin(np.pi * J * (d.t2 + TL))
        out = 0
        for q, h in zip(s.sg, s.g0):
            u = np.exp(2j * np.pi * ((ppmC + F1_OFFSET) * d.bfc - d.o1c) * (d.t1 + d.t0) + 1j * np.pi * q * (d.t1 + D2 + d.t0 + TL))
            out = out + u[:, None] * ((g * h) @ s.F)[None]
        return out.ravel() / len(s.sg) / d.sig

    def satellite(s, lab, ppmC, J1=160.0):
        """Residual one-bond line of the neighbouring multiplet `lab` (one line of the 1J doublet, no filter model)."""
        d = s.d; ppm, JH = COLS[lab]
        f0 = d.o1h - ppm * d.bfh - J1 / 2 * np.sign(COLS[s.lab][0] - ppm)
        out = 0
        for c in itertools.product((1, -1), repeat=len(JH)):
            q = sum(j * k for j, k in zip(JH, c))
            u = np.exp(2j * np.pi * ((ppmC + F1_OFFSET) * d.bfc - d.o1c) * (d.t1 + d.t0) + 1j * np.pi * q * (d.t1 + D2 + d.t0 + TL))
            out = out + u[:, None] * ((np.exp(2j * np.pi * f0 * d.t2 - np.pi * 1.5 * d.t2 + 1j * np.pi * q * d.t2)) @ s.F)[None]
        return out.ravel() / d.sig

    def grams(s, carbons, Jgrid):
        """b = <model|data>, G = <model|model> for every (carbon, J) pair."""
        B = np.stack([s.vec(C_SHIFT[c], j) for c in carbons for j in Jgrid], 1)
        return B.conj().T @ s.z, B.conj().T @ B
