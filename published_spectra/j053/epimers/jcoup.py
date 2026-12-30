"""3J(HH) by the Haasnoot-de Leeuw-Altona equation, and vinyl-allyl 3J by Garbisch."""
import numpy as np
P = (13.70, -0.73, 0.0, 0.56, -2.47, np.radians(16.9), 0.14)
CHI = {1: 0.0, 6: 0.40, 8: 1.30}


def dih(a, b, c, d):
    b0, b1, b2 = a - b, c - b, d - c
    b1 = b1 / np.linalg.norm(b1); v, w = b0 - b0 @ b1 * b1, b2 - b2 @ b1 * b1
    return np.arctan2(np.cross(b1, v) @ w, v @ w)


def hla(X, Z, nb, h1, c1, c2, h2, orient=1):
    phi = dih(X[h1], X[c1], X[c2], X[h2]); J = P[0] * np.cos(phi) ** 2 + P[1] * np.cos(phi)
    for ca, cb, h in ((c1, c2, h1), (c2, c1, h2)):
        for s in nb[ca]:
            if s in (cb, h) or Z[s] == 1: continue
            d = CHI[Z[s]] - P[6] * sum(CHI[Z[t]] for t in nb[s] if t != ca)
            # position of the substituent relative to its geminal H, looking from ca to cb
            t = np.degrees(dih(X[h], X[ca], X[cb], X[s]))
            xi = orient * (1 if t > 0 else -1)
            J += d * (P[3] + P[4] * np.cos(xi * phi + P[5] * abs(d)) ** 2)
    return J


def garbisch(phi):
    c, s = np.cos(phi) ** 2, np.sin(phi) ** 2
    return (6.6 if abs(phi) < np.pi / 2 else 11.6) * c + 2.6 * s


def neighbours(Z, X):
    R = {1: .31, 6: .76, 8: .66}; n = len(Z); D = np.linalg.norm(X[:, None] - X[None], axis=2)
    return [[j for j in range(n) if j != i and D[i, j] < 1.25 * (R[Z[i]] + R[Z[j]])] for i in range(n)]
