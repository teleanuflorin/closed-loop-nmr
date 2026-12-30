"""Full relaxation-matrix NOESY amplitudes (% of the diagonal) for a population-weighted set of conformers."""
import json, os
import numpy as np
from scipy.linalg import expm
HERE = os.path.dirname(os.path.abspath(__file__))
K, W0, TMIX = 5.69e10, 2 * np.pi * 500.3e6, 0.8


def names(carb):
    """Model label -> labels in conformers.json. 'X' is the CHOH proton, 'Y' the ring CH2 next to it (sum of both)."""
    c, y = (("H7", "H6") if carb == "C7" else ("H6", "H7"))
    return dict(X=[c], Y=[y + "p", y + "m"], H5=["H5"], H3=["H3"], H13=["H13"], H1=["H1"], H14=["H14p", "H14m"], Me18=["H18"], Me19=["H19"],
                Me20=["H20"], H9p=["H9p"], H9m=["H9m"], H10=["H10p", "H10m"])


def rinv6(X, H):
    """<r^-6> between proton groups (methyl protons one by one, averaged) for one conformer; all C-H protons."""
    g = [k for k in H if k[0] == "H"]; R = np.zeros((len(g), len(g)))
    for a, p in enumerate(g):
        for b, q in enumerate(g):
            d = np.linalg.norm(X[H[p]][:, None] - X[H[q]][None], axis=2)
            R[a, b] = np.mean(d ** -6.0) if a != b else (d[0, 1] ** -6 if len(H[p]) == 3 else 0)
    return g, np.array([len(H[k]) for k in g]), R


def matrix(R6, n, tc, leak, tmix=TMIX):
    J = lambda w: tc / (1 + (w * tc) ** 2)
    s, r = K * R6 * (6 * J(2 * W0) - J(0)), K * R6 * (J(0) + 3 * J(W0) + 6 * J(2 * W0))
    L = s * n[:, None]                                # dM_i/dt = -rho_i M_i - sum_j n_i s_ij M_j
    np.fill_diagonal(L, 0); rho = (r * n[None, :]).sum(1) - np.diag(r) * n + (n - 1) * np.diag(r) + leak
    A = expm(-(L + np.diag(rho)) * tmix)
    return A * n[None, :] / 1.0                       # A[i, j] n_j : magnetisation that started on j and is read on i


PAIRS = [("X", "H3"), ("X", "H5"), ("X", "Me19"), ("X", "H9b"), ("X", "Y"), ("Y", "H5"), ("H13", "H3"), ("H13", "Me18"), ("H5", "Me20"), ("H3", "Me20"), ("H1", "H14"), ("H3", "H5"), ("H3", "Me19"), ("X", "H13")]


def predict(c, carb, w, tc, leak, h9b="H9p"):
    """Dict pair -> NOE in % of the diagonal of the first proton of the pair (total amplitude on the second group)."""
    acc = 0
    for wi, X, H in zip(w, c["X"], c["H"]):
        if wi > 1e-4:
            g, n, r = rinv6(np.array(X), H); acc = acc + wi * r
    A = matrix(acc, n, tc, leak); N = names(carb); N["H9b"] = [h9b]; ix = lambda k: [g.index(q) for q in N[k]]
    out = {}
    for a, b in PAIRS:
        i, j = ix(a), ix(b)
        out[f"{a}/{b}"] = -100 * A[np.ix_(i, j)].sum() / sum(A[p, p] for p in i)
    return out


def observed():
    """Same quantities from the spectrum; both sides of the diagonal averaged where both proton windows are clean."""
    import noe_fit as nf
    v, e, info = nf.measured()
    col = lambda f2, rows: (-100 * sum(v[f2][r] for r in rows) / v[f2][f2], 100 * np.sqrt(sum(e[f2][r] ** 2 for r in rows)) / v[f2][f2])
    q = {"X/H3": [("H7", ["H3"]), ("H3", ["H7"])], "X/H5": [("H7", ["H5"]), ("H5", ["H7"])], "X/Me19": [("H7", ["Me19"])], "X/H9b": [("H7", ["H9b"]), ("H9b", ["H7"])],
         "X/Y": [("H7", ["H6a", "H6b"])], "Y/H5": [("H5", ["H6a", "H6b"])], "H13/H3": [("H13", ["H3"]), ("H3", ["H13"])], "H13/Me18": [("H13", ["Me18/H9a"])],
         "H5/Me20": [("H5", ["Me20"])], "H3/Me20": [("H3", ["Me20"])], "H1/H14": [("H1", ["H14a", "H14b"])], "H3/H5": [("H3", ["H5"]), ("H5", ["H3"])],
         "H3/Me19": [("H3", ["Me19"])], "X/H13": [("H7", ["H13"]), ("H13", ["H7"])]}
    out = {}
    for k, s in q.items():
        t = [col(*a) for a in s]; m = np.mean([a[0] for a in t]); err = np.sqrt(sum(a[1] ** 2 for a in t)) / len(t)
        out[k] = (float(m), float(max(err, abs(t[0][0] - t[-1][0]) / 2)), [float(a[0]) for a in t])
    return out, info


if __name__ == "__main__":
    obs, info = observed(); json.dump(dict(obs=obs, info=info), open(f"{HERE}/observed_noe.json", "w"), indent=1)
    d = json.load(open(f"{HERE}/conformers.json"))
    print("obs", {k: (round(v[0], 2), round(v[1], 2)) for k, v in obs.items()})
    for tc in (40e-12, 60e-12, 90e-12):
        print("tc", tc)
        for n, c in d.items():
            for i, E in enumerate(c["E"]):
                if E > 6.5 or (tc != 60e-12 and i): continue
                for h in ("H9p", "H9m"):
                    p = predict(c, "C7" if n[0] == "7" else "C6", np.eye(len(c["E"]))[i], tc, .1, h)
                    print(f"{n:8}{E:5.2f} {h}", " ".join(f"{k} {v:.1f}" for k, v in p.items()) if h == "H9p" else f"X/H9b {p['X/H9b']:.1f}")
