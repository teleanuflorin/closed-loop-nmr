"""Fermi-contact J(C,H) from DFT, used only to set the prior ranges of the ring couplings.

One proton is perturbed (finite field: +-lambda on the alpha/beta Hamiltonian at the nucleus) and the spin density at every
carbon is read off: J = K * gH * gC. B3LYP/pcJ-1 on MMFF94 geometries, Fermi contact only (the dominant term for J(CH)).
Checked against benzene and chlorobenzene.   python dft_j.py NAME     (see JOBS)
"""
import sys, json
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms
from pyscf import gto, dft, lib
import basis_set_exchange as bse

GH, GC, MUN, HZ, ALPHA = 5.5856947, 1.4048236, 1 / (2 * 1836.15267), 6.5796839e15, 1 / 137.035999
JOBS = {  # SMILES with atom maps: 9 = carbon carrying the perturbed proton
    "benzene": ("[cH:9]1ccccc1", 0), "chlorobenzene_H3": ("Clc1c[cH:9]ccc1", 0),
    "2-Cl-pyrimidine": ("Clc1n[cH:9]ccn1", 0), "4-Cl-pyrimidine": ("Clc1ncn[cH:9]c1", 0),
    # ring-vinyl CH next to C5, as in A, with H on the same side as C5 (syn) or opposite (anti); parent 4-vinylpyrimidine
    "vinyl_syn": ("[cH:8]1cncn[c:7]1[CH:9]=C", 1), "vinyl_anti": ("[cH:8]1cncn[c:7]1[CH:9]=C", -1),
}


def run(name, seed=7):
    smi, side = JOBS[name]
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    ids = AllChem.EmbedMultipleConfs(m, 20, randomSeed=seed)
    e = [x[1] for x in AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=5000)]
    at = {a.GetAtomMapNum(): a.GetIdx() for a in m.GetAtoms() if a.GetAtomMapNum()}
    if side:                                            # keep the lowest conformer with the wanted H-C-C-C5 orientation
        hh = next(n.GetIdx() for n in m.GetAtomWithIdx(at[9]).GetNeighbors() if n.GetAtomicNum() == 1)
        cosd = [np.cos(rdMolTransforms.GetDihedralRad(m.GetConformer(k), hh, at[9], at[7], at[8])) for k in ids]
        e = [x if c * side > 0.3 else 1e9 for x, c in zip(e, cosd)]
        assert min(e) < 1e8, "no such conformer"
    X = m.GetConformer(int(np.argmin(e))).GetPositions()
    sy = [a.GetSymbol() for a in m.GetAtoms()]
    mol = gto.M(atom=list(zip(sy, X.tolist())), basis={s: gto.basis.parse(bse.get_basis("pcJ-1", elements=[s], fmt="nwchem")) for s in set(sy)}, verbose=0)
    c = next(a for a in m.GetAtoms() if a.GetAtomMapNum() == 9)
    h = next(a.GetIdx() for a in c.GetNeighbors() if a.GetAtomicNum() == 1)
    ao = dft.numint.eval_ao(mol, mol.atom_coords())
    d = 0.5 * 8 * np.pi / 3 * ALPHA ** 2
    lam = 2e-3 / d
    r = dft.RKS(mol, xc="b3lyp").density_fit(); r.grids.level = 3; r.conv_tol = 1e-9; r.kernel()
    u = dft.UKS(mol, xc="b3lyp").density_fit(); u.grids = r.grids; u.conv_tol = 1e-10
    v = d * lam * np.outer(ao[h], ao[h]); veff0 = u.get_veff

    def veff(*a, **k):                                  # contact field: opposite sign for the alpha and beta electrons
        w = veff0(*a, **k)
        return lib.tag_array(np.asarray(w) + np.array([v, -v]), ecoul=w.ecoul, exc=w.exc, vj=w.vj, vk=w.vk)

    u.get_veff = veff
    dm = r.make_rdm1() / 2
    u.kernel(np.array([dm, dm]))
    D = u.make_rdm1(); s = np.einsum("ap,pq,aq->a", ao, D[0] - D[1], ao)
    J = d * s / lam * GH * GC * MUN ** 2 * HZ
    path = lambda i: len(Chem.GetShortestPath(m, i, h)) - 1
    return {"name": name, "nao": mol.nao, "converged": bool(u.converged), "E_RKS": float(r.e_tot), "E_MMFF": float(min(e)), "J": {f"{sy[i]}{i} ({'-'.join(sorted(n.GetSymbol() for n in m.GetAtomWithIdx(i).GetNeighbors()))}), {path(i)} bonds": round(float(J[i]), 2) for i in range(len(sy)) if sy[i] == "C" and path(i) <= 5}}


if __name__ == "__main__":
    print(json.dumps(run(sys.argv[1]), indent=1))
