"""The run shown in Fig. 2 of the paper, with the measured values of every step, for the viewer page.

    python rerun_fig2_sample.py            # from examples/, writes results/taxane004_tocsy_noesy/run_fig2_snr{1000,100}.json

Fig. 2 shows sample 40 of the 50 "as predicted" samples of the reported structure, the one nearest the median of all 50.
design_tocsy_noesy.py stores only the probabilities of those 1,000 runs per signal-to-noise, not the measured values, and the
viewer page needs them, so that one sample is run again here from the same library and the same seed. At SNR 1000 it takes the
two experiments of the figure in the same 14 and 39 s. The trailing digits differ a little from the stored run (0.9998 instead
of 0.9992 for 5-alpha), because in the study the first experiment of a run came from a cache filled by whichever run of the
1,000 reached the worker first, which a single run cannot repeat; at SNR 100 that also changes which proton is irradiated first.
"""
import json, os, sys
os.environ.setdefault("SPYNACH_NUMBA", "0")
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "loop"))
import numpy as np, seltocsy, design_tocsy_noesy as D

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "results", "taxane004_tocsy_noesy")
SCEN, CAND, SAMPLE = 0, 3, 40                        # "as predicted", the reported 5-alpha structure, the sample of Fig. 2

def main():
    case = seltocsy.load_case(os.path.join(HERE, "case_taxane004_stereo.json")); cls = D.connectivity_classes(case)
    z = np.load(os.path.join(OUT, "library.npz"))    # written by design_tocsy_noesy.py; not in Git (16 MB)
    prior = np.array([c["prior"] for c in case["candidates"]], float)
    D.ADD_SCANS = False                              # as in the stored study: every experiment at most once
    D._init({"case": case, "cls": cls, "prior": prior / prior.sum(), "muT": z["muT"], "muN": z["muN"], "muB": z["muB"], "add_scans": False})
    names = [c["name"] for c in case["candidates"]]
    for snr in (1000.0, 100.0):
        h, n1 = D.two_stage(z["tr"][SCEN, CAND, SAMPLE], snr, 1000 * SCEN + 100 * CAND + SAMPLE)
        print(f"SNR {snr:g}, sample {SAMPLE} of the reported structure:")
        for s in h: print(f"   {s['experiment']}, ns {s['ns']}, {s['time_s']:.1f} s -> " + ", ".join(f"{n}: {p:.4f}" for n, p in zip(names, s["p"])))
        f = os.path.join(OUT, f"run_fig2_snr{snr:g}.json")
        json.dump({"protocol": "tocsy-noesy", "truth": names[CAND], "snr": snr, "names": names, "n_tocsy": n1, "sample": SAMPLE,
                   "note": "sample 40 of the 50 'as predicted' samples of the reported structure: the run of Fig. 2 of the paper", "steps": h},
                  open(f, "w"), indent=1, ensure_ascii=False)
        print("  wrote", os.path.relpath(f, HERE))

if __name__ == "__main__": main()
