"""Diagnostic: same caryophyllene case with the conformer-energy jitter turned off (sample and predictions)."""
import sys, os, json, shutil
import os as _os, sys as _sys
_R = _os.environ.get("SBD", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", ".."))
_sys.path[:0] = [_os.path.join(_R, "real_sample"), _os.path.join(_R, "chefnmr2_ten_cases", "code")]
import numpy as np, real_sample as R
i, kJ = sys.argv[1], float(sys.argv[2]); tag = f"{i}_c{sys.argv[2]}"
os.makedirs(f"run/{tag}", exist_ok=True)
for n in ("blind.json", "sample.json"):
    o = json.load(open(f"run/{i}/{n}"))
    c = o["case"] if "case" in o else o
    c["uncertainty"]["conformer_kJ"] = kJ
    print(n, "uncertainty now", c["uncertainty"], flush=True)
    json.dump(o, open(f"run/{tag}/{n}", "w"))
shutil.rmtree(f"run/{tag}/with", ignore_errors=True)
R.main(["init", f"run/{tag}/with", f"run/{tag}/blind.json", "--snr", "1000", "--mhz", "599.86", "--no-add-scans"])
S = R.load(f"run/{tag}/with")
for k in ("tocsy", "noesy"):
    if S["lib"][k].exps: R.library(S, k, 4)
print("libraries built", flush=True)
