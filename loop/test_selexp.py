"""Checks of every forward model in selexp.py against direct Spynach simulations. Run: python test_selexp.py"""
import numpy as np
import scipy.linalg as sla
import spynach
from rdkit import Chem
from rdkit.Chem import AllChem

import selexp
import seltocsy
import structure

D = seltocsy._dense


def system(isotopes, ppm, J, form="zeeman-hilb", **extra):
    ss = spynach.create({"isotopes": isotopes, "magnet": 14.1},
                        {"zeeman": {"scalar": ppm}, "coupling": {"scalar": J}, **extra})
    return spynach.basis(ss, {"formalism": form, "approximation": "none"})


def test_tocsy():
    """Transfer matrix = density-matrix propagation with Spynach's coupling Hamiltonian."""
    J = np.zeros((5, 5))
    for i, j, v in ((0, 1, 7), (0, 2, 7), (1, 2, -14), (1, 3, 4), (2, 3, 12), (3, 4, 6)):
        J[i, j] = J[j, i] = v
    ss = system(["1H"] * 5, [0.0] * 5, np.triu(J).tolist())
    H = D(spynach.hamiltonian(spynach.assume(ss, "nmr", "couplings")))
    t = 0.05
    U = sla.expm(-1j * H * t)
    Lz = [D(spynach.state(ss, ["Lz"], [k])) for k in range(5)]
    ref = np.array([[np.trace(Lz[k] @ U @ Lz[j] @ U.conj().T).real for k in range(5)] for j in range(5)]) / 8
    err = np.abs(selexp.tocsy_transfer(J, [t])[0] - ref).max()
    assert err < 1e-9, err
    return err


def test_noesy():
    """Solomon transfer = Redfield relaxation superoperator (Spynach) on three protons."""
    X = np.array([[0, 0, 0], [2.4, 0, 0], [3.6, 2.3, 0]])
    out = {}
    for tau in (1.3e-10, 2e-9):
        ss = system(["1H"] * 3, [1.0, 2.0, 3.0], [[0] * 3] * 3, "sphten-liouv", coordinates=X.tolist(),
                    relaxation=["redfield"], equilibrium="zero", rlx_keep="secular", tau_c=[[tau]], temperature=298)
        R = D(spynach.relaxation(ss))
        L = [np.asarray(D(spynach.state(ss, ["Lz"], [k]))).ravel() for k in range(3)]
        r6 = np.array([[0 if i == j else np.linalg.norm(X[i] - X[j]) ** -6.0 for j in range(3)] for i in range(3)])
        for t in (0.2, 0.8):
            P = sla.expm(R * t)
            ref = np.array([[np.vdot(L[k], P @ L[j]).real / np.vdot(L[j], L[j]).real for k in range(3)] for j in range(3)])
            got = selexp.noe_transfer(r6, tau, 14.1, 0.0, [t])[0]
            out[f"tau_c {tau * 1e9:g} ns, {t} s"] = (float(np.abs(got - ref).max()), float(ref[0, 1]))
    assert max(v[0] for v in out.values()) < 0.02, out
    return out


def test_roesy():
    """Transverse rates of a pair against Spynach's Redfield superoperator (like spins, spin-locked)."""
    tau, r = 3e-10, 2.5
    ss = system(["1H", "1H"], [0.0, 0.0], [[0, 0], [0, 0]], "sphten-liouv", coordinates=[[0, 0, 0], [0, 0, r]],
                relaxation=["redfield"], equilibrium="zero", rlx_keep="labframe", tau_c=[[tau]], temperature=298)
    R = D(spynach.relaxation(ss))
    L = [np.asarray(D(spynach.state(ss, [op], [k]))).ravel() for k in range(2) for op in ("L+", "L-")]
    X = [L[0] + L[1], L[2] + L[3]]
    X = [L[0] - L[1], L[2] - L[3]] if np.vdot(X[0], X[0]).real < 1e-9 else X
    nn = np.vdot(X[0], X[0]).real
    rho, sig = -np.vdot(X[0], R @ X[0]).real / nn, -np.vdot(X[1], R @ X[0]).real / nn
    a, b = (v * r ** -6 for v in selexp.dipolar_rates(tau, 14.1, "rot"))
    assert np.allclose([rho, sig], [a, b], rtol=2e-3), (rho, sig, a, b)
    return dict(spynach=(rho, sig), formula=(float(a), float(b)))


def test_inept():
    """Selective 1H inversion, 1H -> 13C (t1) -> 1H on H-H-H-13C: formula vs full density matrix."""
    ppm, c0 = [5.3, 1.9, 1.2, 74.7], 70.0
    JHH, JCH = {(0, 1): 3.0, (0, 2): 11.0, (1, 2): -13.5}, [145.0, 4.0, 7.0]
    J = [[0.0] * 4 for _ in range(4)]
    Jm = np.zeros((3, 3))
    for (i, j), v in JHH.items():
        J[i][j] = Jm[i, j] = Jm[j, i] = v
    for i, v in enumerate(JCH):
        J[i][3] = v
    ss = system(["1H"] * 3 + ["13C"], ppm, J)
    H = D(spynach.hamiltonian(spynach.assume(ss, "nmr")))
    H = D(spynach.frqoffset(ss, H, {"spins": ["13C"], "offset": c0 * abs(ss.basefrqs[3]) / (2e6 * np.pi)}))
    hz = abs(ss.basefrqs[3]) / (2e6 * np.pi)
    op = lambda o, s: D(spynach.operator(ss, o, s))
    rot = lambda A, ang: sla.expm(-1j * A * ang)
    ap = lambda U, r: U @ r @ U.conj().T
    purge = lambda r: np.diag(np.diag(r))
    Hx, Hy, Cx = op("Lx", "1H"), op("Ly", "1H"), op("Lx", "13C")
    Lz = [D(spynach.state(ss, ["Lz"], [k])) for k in range(3)]
    odd = lambda m: 0.5 * (m - ap(rot(Cx, np.pi), m))                 # +-x phase cycle of a 13C 90
    res = {}
    for k, delta, t1 in ((0, 0.00345, 0.0), (0, 0.00345, 3e-4), (1, 0.06, 0.0), (2, 0.06, 5e-4), (2, 0.04, 1e-3)):
        kx = D(spynach.operator(ss, ["Lx"], [k]))
        U = sla.expm(-1j * H * delta / 2)
        echo = U @ rot(kx, np.pi) @ rot(Cx, np.pi) @ U
        # t1/2 - 180(1H) - t1/2: the 13C shift evolves, J(CH) does not
        Ut = sla.expm(-1j * H * t1 / 2)
        Ut = Ut @ rot(Hx, np.pi) @ Ut
        z = odd(purge(ap(rot(Hy, np.pi / 2), ap(echo, ap(rot(Hx, np.pi / 2), Lz[k])))))      # 2HzCz
        z = odd(purge(ap(rot(Cx, -np.pi / 2), ap(Ut, ap(rot(Cx, np.pi / 2), z)))))           # t1
        f = purge(ap(rot(Hy, np.pi / 2), ap(echo, ap(rot(Hx, np.pi / 2), z))))
        ref = np.array([np.trace(L @ f).real for L in Lz]) / 4
        d = selexp.Draw(None, None, None, None, Jm, np.array([74.7]), np.array([1]), np.array([JCH]), None, None, 0, 0)
        got = selexp.inept_amplitudes(d, delta, t1, np.eye(3)[k], c0, hz)
        ref = ref * np.sign(ref[k]) * np.sign(got[k])                 # overall sign: receiver phase
        res[f"H{k} {1000 * delta:g} ms t1 {1000 * t1:g} ms"] = (np.round(ref, 4).tolist(), np.round(got, 4).tolist())
        assert np.abs(ref - got).max() < 0.02, res
    return res


def test_karplus():
    """4-tert-butylcyclohexanols: H1 axial (trans) about 11 and 4.3 Hz, H1 equatorial (cis) about 3 and 3 Hz."""
    out = {}
    for n, smi in (("trans", "O[C@H]1CC[C@H](C(C)(C)C)CC1"), ("cis", "O[C@H]1CC[C@@H](C(C)(C)C)CC1")):
        m = Chem.AddHs(Chem.MolFromSmiles(smi))
        ids = AllChem.EmbedMultipleConfs(m, 20, randomSeed=1)
        e = [x[1] for x in AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=5000)]
        c = m.GetConformer(int(np.argmin(e)))
        h1 = next(a.GetIdx() for a in m.GetAtomWithIdx(1).GetNeighbors() if a.GetAtomicNum() == 1)
        out[n] = sorted(round(structure._hla(c, h1, 1, 2, h.GetIdx(), m), 1)
                        for h in m.GetAtomWithIdx(2).GetNeighbors() if h.GetAtomicNum() == 1)
    return out


if __name__ == "__main__":
    for f in (test_tocsy, test_noesy, test_roesy, test_inept, test_karplus):
        try:
            print(f.__name__, f())
        except Exception as e:
            import traceback; traceback.print_exc()
