"""(1) 80 distorted ring shapes per epimer: minima with two random heavy-atom pairs pulled or pushed by up to 25 % (MMFF, < 60 kJ/mol).
(2) 7-alpha with H7 pulled towards H3: xTB energy cost of a short distance."""
import json, os, sys
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from multiprocessing import Pool
import conformers as C
from rdkit import Chem
from rdkit.Chem import AllChem


def dist(a):
    n, c, seed = a; r = np.random.default_rng(seed); m = Chem.AddHs(Chem.MolFromSmiles(c["smiles"])); AllChem.EmbedMolecule(m, randomSeed=1); mp = AllChem.MMFFGetMoleculeProperties(m); out = []
    cf = m.GetConformer(); heavy = [i for i, z in enumerate(c["numbers"]) if z > 1]
    def setx(X): [cf.SetAtomPosition(i, [float(t) for t in p]) for i, p in enumerate(X)]
    ens = []
    for X in c["X"]: setx(X); f = AllChem.MMFFGetMoleculeForceField(m, mp); f.Minimize(maxIts=3000); ens.append(f.CalcEnergy())
    base = min(ens)
    for _ in range(400):
        if len(out) >= 20: break
        X0 = np.array(c["X"][r.integers(len(c["X"]))]); setx(X0); f = AllChem.MMFFGetMoleculeForceField(m, mp)
        for _ in range(2):
            i, j = r.choice(heavy, 2, replace=False); d = np.linalg.norm(X0[i] - X0[j]) * r.uniform(.75, 1.25); f.MMFFAddDistanceConstraint(int(i), int(j), False, d, d, 200.0)
        f.Minimize(maxIts=2000); e = AllChem.MMFFGetMoleculeForceField(m, mp).CalcEnergy() - base
        if e < 60 / 4.184: X = cf.GetPositions(); out.append((float(e), X.tolist(), C.labels(m, X, c["ix"])))
    return n, out


def pull(a):
    from ase import Atoms; from ase.optimize import LBFGS; from ase.constraints import Hookean; from tblite.ase import TBLite
    n, k, z, X, i, j, rt = a; m = Atoms(numbers=z, positions=X); m.calc = TBLite(method="GFN2-xTB", verbosity=0)
    m.set_constraint(Hookean(a1=i, a2=j, rt=rt, k=40.0)); LBFGS(m, logfile=None).run(fmax=.05, steps=250); m.set_constraint()
    return n, k, rt, m.get_potential_energy() * 23.0605, m.get_positions().tolist()


if __name__ == "__main__":
    D = json.load(open("conformers.json"))
    with Pool(4) as p:
        R = p.map(dist, [(n, c, 10 * s + 1) for n, c in D.items() for s in range(4)], chunksize=1); out = {n: [x for q, r in R for x in r if q == n] for n in D}
        print({n: len(v) for n, v in out.items()}, flush=True); json.dump(out, open("distorted.json", "w"))
        c = D["7-alpha"]; H = c["H"]
        T = p.map(pull, [("7-alpha", k, c["numbers"], c["X"][k], H[k]["H7"][0], H[k]["H3"][0], rt) for k in (0, 1, 3) for rt in (3.2, 2.8, 2.5)], chunksize=1)
    from jcoup import *
    e0 = C.xtb((c["numbers"], np.array(c["X"][0])))[0]; res = []
    for n, k, rt, e, X in T:
        X = np.array(X); nb = neighbours(c["numbers"], X); h = H[k]["H7"][0]; J = [hla(X, c["numbers"], nb, h, c["ix"]["C7"], c["ix"]["C6"], H[k]["H6" + s][0]) for s in "pm"]
        d = float(np.linalg.norm(X[h] - X[H[k]["H3"][0]])); res.append(dict(start=k, target=rt, d=d, cost=e - e0, J=[float(t) for t in J], X=X.tolist())); print(f"start {k} H7-H3 {d:.2f} A  cost {e-e0:.1f} kcal/mol  J {J[0]:.1f} {J[1]:.1f}", flush=True)
    json.dump(res, open("pull_7alpha.json", "w"))
