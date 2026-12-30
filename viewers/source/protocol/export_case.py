"""Data of one step-by-step viewer page (TOCSY then NOESY): predictions, simulated samples, multiplets, stored runs, drawings.

    python viewers/source/protocol/export_case.py chefnmr2_ten_cases/cases/SpecTeach-190 [--workers 4]     writes viewers/data/SpecTeach-190.json
    python viewers/source/protocol/export_case.py taxane004                                                the 5-OAc / 7-OAc x alpha / beta case

The taxane page replays the run of Fig. 2 of the paper (sample 40, see FIG2 below), not the single run on the case's own ground-truth sample
that examples/results/taxane004_stereo_protocol/ holds; that one is still there and is quoted in examples/README.md.

The predictions are those of the published runs (assignment known, 1000 TOCSY and 1600 NOESY draws per hypothesis, same seeds), rounded to
1e-4 and 4e-5 protons (coarser only for the large integral of the excited signal), far below the model error. check_viewers.js repeats the stored updates with them and compares the odds.
"""
import argparse, base64, gzip, json, multiprocessing as mp, os, sys
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("SPYNACH_NUMBA", "0")
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "loop"), str(ROOT / "chefnmr2_ten_cases/code"), str(ROOT / "viewers/source/protocol")]
import engine as En, selexp, seltocsy, design_tocsy_noesy as D
import make_case_figure as F
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D
PER = 50                                             # simulated samples per constitution in run_case.py
FIG2 = 40                                            # the taxane page replays the sample of Fig. 2 of the paper: sample 40 of the 50
                                                     # "as predicted" samples (design_tocsy_noesy.truth_draw with seed [13, candidate, 40]),
                                                     # run again by examples/rerun_fig2_sample.py, which keeps the measured values
STEP = {"T": 1e-4, "N": 4e-5}
WIN = 0.11                                           # half width (ppm) kept around each multiplet


def pack(a, base):
    """int16, last axis = draws, bytes split into low and high planes, gzip, base64. One step per experiment and region (the two axes before the last)."""
    step = np.maximum(base, np.abs(a).max(axis=(*range(a.ndim - 3), a.ndim - 1), keepdims=True) / 32000) if a.ndim > 2 else np.full((1,) * a.ndim, base)
    step = np.array([float(f"{x:.4g}") for x in step.ravel()]).reshape(step.shape); q = np.round(a / step); assert np.abs(q).max() < 32767
    q = np.ascontiguousarray(q.astype("<i2")); b = np.frombuffer(q.tobytes(), "u1").reshape(-1, 2).T.tobytes()
    return {"shape": list(q.shape), "step": step.ravel().tolist(), "z": base64.b64encode(gzip.compress(b, 9, mtime=0)).decode()}


def svg(m, hl=(), color="#0B5E8A", w=300, h=200, cut=True):
    d = rdMolDraw2D.MolDraw2DSVG(w, h); o = d.drawOptions(); o.useBWAtomPalette(); o.clearBackground = False; o.padding = .05; o.bondLineWidth = 1.5
    o.setHighlightColour(tuple(int(color[i:i + 2], 16) / 255 * .45 + .55 for i in (1, 3, 5))); o.highlightBondWidthMultiplier = 9
    hl = list(hl); b = [x.GetIdx() for x in m.GetBonds() if x.GetBeginAtomIdx() in hl or x.GetEndAtomIdx() in hl]
    if cut and m.HasProp("_cut"): b += [i for i in json.loads(m.GetProp("_cut")) if i not in b]
    d.DrawMolecule(m, highlightAtoms=hl, highlightBonds=b); d.FinishDrawing(); s = d.GetDrawingText()
    return s[s.index("<svg"):].replace("\n", "")


def multiplets(case, sim, d, nmax=8):
    """The multiplet of every proton group of one draw (sum 1 per proton), exact Spynach simulation of the nmax closest spins, cut to a window."""
    ax = sim.fine_axis(1); out = []
    for g in np.unique(d.group):
        k = np.flatnonzero(d.group == g); fr = np.flatnonzero(d.frag == d.frag[k[0]]); gg = np.unique(d.group[fr], return_inverse=True)[1]
        Jf = d.J[np.ix_(fr, fr)]; s = np.flatnonzero(d.group[fr] == g); c = En.cluster(Jf, gg, s, nmax) if np.any(Jf[s]) else s
        fp = seltocsy.FragmentParams(d.shifts[fr][c], np.triu(Jf[np.ix_(c, c)])); w = np.isin(c, s).astype(float)
        y = sim._spectrum(sim.fragment_fids_blocked(fp, [0.0], [0.0], weights=w)[0, 0], 1) / len(k)       # per proton of the group
        i = np.flatnonzero(np.abs(ax - d.shifts[k[0]]) < WIN); out.append((int(i[0]), y[i[0]:i[-1] + 1]))
    return out


def job(a):
    """Spectra data of one draw: multiplets, and the amplitude of every group in every experiment of the kinds asked for."""
    cfg, kinds, what, ci, s = a; case = cfg["case"]; d = draw(cfg, what, ci, s); sim = seltocsy.Simulator({**case, "experiments": {"selective_bw_Hz": 30.0}})
    amp, nm = [], En.NMAX_SAMPLE if what == "sample" else En.NMAX
    for k in kinds:
        lib = selexp.Library(D.sub(case, k))
        amp.append(selexp.amplitudes(lib.case, d, lib.exps, lib.hz_1H, lib.hz_13C) if cfg["taxane"] or k == "noesy" else En.tocsy_amps(lib, d, nm))
    amp = np.concatenate(amp); G = [np.flatnonzero(d.group == g) for g in np.unique(d.group)]
    m = multiplets(case, sim, d); top = max(np.abs(y).max() for _, y in m)
    return {"i0": [i for i, _ in m], "len": [len(y) for _, y in m], "y": pack(np.concatenate([y for _, y in m]), top / 8000),
            "amp": np.round([amp[:, g].sum(1) for g in G], 5).T.tolist()}


def draw(cfg, what, ci, s):
    case = cfg["case"]
    if not cfg["taxane"]: return En.draw(what, case, cfg["cons"], cfg["alts"], ci, s, 0)
    cand = case["candidates"][ci]
    if what == "sample": return selexp.sample(case, cand, np.random.default_rng(s))
    r = np.random.default_rng([{"tocsy": 11, "noesy": 12}[what], ci, s])
    if what == "tocsy": return selexp.sample(case, D.unknown_J(cand, r), r)
    alt = cfg["alts"][ci]
    return selexp.sample(case, {**cand, "conformers": [alt[r.integers(len(alt))]]} if r.random() < D.P_ALT else cand, r)


def exps(lib, ma):
    return [{"kind": x.kind, "ppm": round(x.ppm, 4), "ms": round(1000 * x.delay_s), "region": lib.region_of[x.target], "dummy": lib.case["experiment_menu"][x.kind]["dummy_scans"],
             "per_scan_s": lib.time_s(i, 1) - lib.time_s(i, 0), "ma": float(ma[i]), "mr": float(lib.model_rel[i])} for i, x in enumerate(lib.exps)]


def typical(mu):
    """The draw closest to the median prediction over all experiments; used only to draw a spectrum."""
    m = mu.reshape(len(mu), -1); q = np.percentile(m, [10, 50, 90], axis=0); s = np.maximum(q[2] - q[0], .02); return int((((m - q[1]) / s) ** 2).sum(1).argmin())


def load_ten(d, pool, workers):
    J = json.load(open(d / "case.json")); R = json.load(open(d / "runs.json")); case, cons, alts = J["case"], J["constitutions"], J["alternatives"]
    lib = os.environ.get("LIBS") and Path(os.environ["LIBS"]) / f"{d.name}.npz"
    if lib and lib.exists(): z = np.load(lib); cls, T, N = z["cls"], z["T0"], z["N0"]
    else: cls, T, N, _ = En.library(pool, workers, case, cons, alts, 1000, 1600, 0)
    tr = R["truth"]; ex = F.choose(R, np.array(R["cls"]), tr)[0]; ids = [tr if k == cls[tr] else int(np.flatnonzero(cls == k)[i % (cls == k).sum()]) for k in range(cls.max() + 1) for i in range(PER)]
    seeds = {i: (ex["sample"] if i == tr else ids.index(i) if i in ids else 1000 + i) for i in range(len(cls))}
    col = F.colours(cls.tolist(), tr); ms = F.aligned([c["smiles"] for c in cons], cons[cls[tr]]["smiles"])
    names = json.load(open(d.parent / "short_names.json")); runs = [r for r in R["runs"] if r["mode"] == "known" and r["truth"] == tr and r["sample"] == ex["sample"]]
    info = {"id": d.name, "title": names[d.name][1].replace("\n", " "), "formula": J["input"]["formula"], "h": J["input"]["h"], "c": J["input"]["c"], "n_valid": J["n_valid"], "figure": f"../chefnmr2_ten_cases/figures/{d.name}.png",
            "cons": [{"name": "ABCD"[k], "smiles": c["smiles"], "votes": c["votes"], "color": col[k], "svg": svg(ms[k][0], [] if k == cls[tr] else ms[k][1], col[k])} for k, c in enumerate(cons)],
            "summary": {k: v["all"] for k, v in R["summary"].items()}}
    cfg = {"taxane": 0, "case": case, "cons": cons, "alts": alts}
    ma = np.array([En.TRUNC[round(x.delay_s, 3)] for x in selexp.Library(D.sub(case, "tocsy")).exps])
    return cfg, info, cls, T, N, tr, seeds, runs, [c["name"] for c in case["candidates"]], ma


def load_taxane(pool, workers):
    case = seltocsy.load_case(str(ROOT / "examples/case_taxane004_stereo.json")); cls = D.connectivity_classes(case); alts = json.load(open(D.alt_file(case)))["alternatives"]; tr = case["truth"]["candidate"]
    lib = os.environ.get("LIBS") and Path(os.environ["LIBS"]) / "taxane004.npz"
    if lib and lib.exists(): z = np.load(lib); T, N = z["muT"], z["muN"]
    else:
        split = lambda n: [list(range(n))[i::workers] for i in range(workers)]; reps = [int(np.flatnonzero(cls == k)[0]) for k in range(cls.max() + 1)]
        jobs = [("tocsy", case, c, None, s, 0) for c in reps for s in split(1200)] + [("noesy", case, c, None, s, D.P_ALT) for c in range(len(cls)) for s in split(1000)]
        r = pool.map(D._job, jobs, chunksize=1); r = [np.concatenate(r[i:i + workers]) for i in range(0, len(r), workers)]; T, N = np.array(r[:len(reps)]), np.array(r[len(reps):])
    # draws come back in the order 0, w, 2w, ... ; put them in seed order
    order = lambda n: np.argsort(np.concatenate([np.arange(n)[i::4] for i in range(4)])); T, N = T[:, order(T.shape[1])], N[:, order(N.shape[1])]
    flat = [Chem.MolToSmiles(Chem.MolFromSmiles(c["smiles"]), isomericSmiles=False) for c in case["candidates"]]; k0 = [int(np.flatnonzero(cls == k)[0]) for k in range(cls.max() + 1)]
    col = F.colours(cls.tolist(), tr); ms = F.aligned([flat[i] for i in k0], flat[tr]); runs = []
    for snr in (1000, 100):
        r = json.load(open(ROOT / f"examples/results/taxane004_tocsy_noesy/run_fig2_snr{snr}.json")); runs.append({"snr": snr, "steps": r["steps"]})
    votes = [3, 1] if case["candidates"][k0[0]]["prior"] > case["candidates"][k0[1]]["prior"] else [1, 3]
    info = {"id": "taxane-004", "title": "abeo-taxusin", "formula": "C28H40O9", "h": [[p["ppm"], p.get("nH", ""), p.get("mult", "")] for p in case["measured_peaks"]], "c": [p["ppm"] for p in case.get("measured_peaks_13C", [])], "n_valid": 19,
            "figure": "../examples/summary_figure/taxane004_protocol_results.png", "summary": None,
            "cons": [{"name": case["candidates"][i]["name"].split("-")[0][:1] + "-OAc", "smiles": flat[i], "votes": votes[k], "color": col[k], "svg": svg(ms[k][0], [] if k == cls[tr] else ms[k][1], col[k])} for k, i in enumerate(k0)]}
    cfg = {"taxane": 1, "case": case, "cons": None, "alts": alts}
    ma = selexp.Library(D.sub(case, "tocsy")).model_abs
    return cfg, info, cls, T, N, tr, {i: [13, i, FIG2] for i in range(len(cls))}, runs, [c["name"].replace(" (reported)", "") for c in case["candidates"]], ma


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("case"); ap.add_argument("--workers", type=int, default=4); a = ap.parse_args()
    with mp.get_context("fork").Pool(a.workers) as pool:
        cfg, info, cls, T, N, tr, seeds, runs, names, ma = load_taxane(pool, a.workers) if a.case == "taxane004" else load_ten(Path(a.case).resolve(), pool, a.workers)
        if any("added" in s for q in runs for s in q["steps"]): raise SystemExit("the pages measure every experiment at most once. Export a run made with --once")
        case = cfg["case"]; Lt, Ln = (selexp.Library(D.sub(case, k)) for k in ("tocsy", "noesy")); M, K = len(cls), int(cls.max()) + 1; k0 = [int(np.flatnonzero(cls == k)[0]) for k in range(K)]
        jobs = [(cfg, ("tocsy", "noesy"), "sample", i, seeds[i]) for i in range(M)] + [(cfg, ("tocsy",), "tocsy", k0[k], typical(T[k])) for k in range(K)] + [(cfg, ("noesy",), "noesy", i, typical(N[i])) for i in range(M)]
        r = pool.map(job, jobs, chunksize=1)
        if cfg["taxane"]:
            d = [draw(cfg, "sample", i, seeds[i]) for i in range(M)]; S = np.array([np.concatenate([Lt.predict(x), Ln.predict(x)]) for x in d])
        else: S = np.concatenate(pool.map(En.job, [("sample", case, cfg["cons"], cfg["alts"], i, [seeds[i]], 0) for i in range(M)], chunksize=1))
    prior = np.array([c["prior"] for c in case["candidates"]], float); prior /= prior.sum(); lab = {x.label(): i for l in (Lt, Ln) for i, x in enumerate(l.exps)}
    ax = seltocsy.Simulator({**case, "experiments": {"selective_bw_Hz": 30.0}}).fine_axis(1); mols = [Chem.MolFromSmiles(c["smiles"]) for c in case["candidates"]]
    for m in mols: AllChem.Compute2DCoords(m)
    out = {**info, "cands": [{"name": names[i], "cls": int(cls[i]), "prior": float(prior[i]), "smiles": case["candidates"][i]["smiles"], "svg": svg(mols[i], w=230, h=160)} for i in range(M)], "truth": int(tr),
           "regions": [[round(x, 4) for x in q] for q in Lt.regions], "ns": case["ns"], "sn1": Lt.noise_1scan(1.0)[0].tolist(), "hz": Lt.hz_1H, "bw": 30.0, "aq_s": case["acquisition"]["npoints"] / case["acquisition"]["sweep_Hz"],
           "T": exps(Lt, ma), "N": exps(Ln, Ln.model_abs), "muT": pack(np.moveaxis(T, 1, -1), STEP["T"]), "muN": pack(np.moveaxis(N, 1, -1), STEP["N"]), "samples": np.round(S, 6).tolist(),
           "axis": [float(ax[0]), float((ax[-1] - ax[0]) / (len(ax) - 1)), len(ax)], "spec": {"sample": r[:M], "T": r[M:M + K], "N": r[M + K:]},
           "runs": [{"snr": q["snr"], "steps": [{"stage": "T" if "TOCSY" in s["experiment"] else "N", "e": lab[s["experiment"]], "ns": s["ns"], "y": [round(v, 7) for v in s["y"]], "p": s["p"], "time_s": s["time_s"]} for s in q["steps"]]} for q in runs]}
    import add_assignment as AA                                                        # the proton assignment of every candidate, same fields as add_assignment.py
    tax = [AA.A.taxane_labels()[0][5 if c["name"].startswith("5") else 7] for c in case["candidates"]] if cfg["taxane"] else None
    for i, c in enumerate(out["cands"]):
        c["assign"] = AA.A.per_candidate(case, case["candidates"][i], mols[i], out["regions"], tax=tax[i] if tax else None)
        c["svg2"], c["xy"] = AA.draw(mols[i]); c["wh"] = [AA.W, AA.H]
    out["assign_note"] = "The two protons of a CH2 are drawn on their carbon, without saying which is which."
    o = ROOT / "viewers/data"; o.mkdir(parents=True, exist_ok=True); f = o / f"{out['id']}.json"; f.write_text(json.dumps(out, separators=(",", ":"))); print(f.name, round(f.stat().st_size / 1e6, 2), "MB", [(q["snr"], len(q["steps"])) for q in out["runs"]])


if __name__ == "__main__": main()
