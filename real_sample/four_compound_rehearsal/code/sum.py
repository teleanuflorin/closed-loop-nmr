"""Summary table of all rehearsal runs: run/<id>/runs.jsonl -> REHEARSAL.md pieces."""
import json, statistics as st, collections as C
NAME = {"NMRShiftDB2-002": "alpha-humulene", "NMRShiftDB2-073": "(-)-trans-caryophyllene", "limonin": "limonin", "isopimpinellin": "isopimpinellin",
        "NMRShiftDB2-073_x4": "caryophyllene, 4x draws", "NMRShiftDB2-002_x4": "humulene, 4x draws"}
def loop(x): return "misfit" if x["bad"] else "open" if x["p"] < .99 else "right" if x["best"] == x["truth"] else "wrong"
def after(x):
    if x["bad"]: return "misfit"
    if not x["after"]: return "open"
    b, p, bad, _, _ = x["after"]; return "misfit" if bad else "open" if p < .999 else "right" if b == x["truth"] else "wrong"
def rows(i):
    R = [json.loads(l) for l in open(f"run/{i}/runs.jsonl")]; out = []
    for l in ("with", "without"):
        for s in (1000., 100.):
            r = [x for x in R if x["list"] == l and x["snr"] == s]
            if not r: continue
            a, e = C.Counter(map(loop, r)), C.Counter(map(after, r)); t = [sum(q[4] for q in x["steps"][:x["n_loop"]]) for x in r]
            out.append({"list": l, "snr": int(s), "n": len(r), "loop": dict(a), "after": dict(e), "stereo_right": sum(x["p_full"] >= .99 and x["best_full"] in x["stereo_truth"] and not x["bad"] for x in r),
                        "stereo_wrong": sum(x["p_full"] >= .99 and x["best_full"] not in x["stereo_truth"] and not x["bad"] for x in r),
                        "median_n": st.median(x["n_loop"] for x in r), "median_min": round(st.median(t), 1), "max_min": round(max(t), 1),
                        "wrong_structures": dict(C.Counter(x["structures"][x["best"]] for x in r if loop(x) == "wrong"))})
    k = C.Counter((q[0], q[1], q[2]) for x in R if x["list"] == "with" for q in x["steps"][:x["n_loop"]]); sc = C.Counter(q[3] for x in R if x["list"] == "with" for q in x["steps"][:x["n_loop"]])
    return {"id": i, "name": NAME.get(i, i), "rows": out, "chosen": k.most_common(10), "scans": dict(sorted(sc.items())), "kinds": dict(C.Counter(q[0] for x in R if x["list"] == "with" for q in x["steps"][:x["n_loop"]]))}
if __name__ == "__main__":
    import os, sys
    S = [rows(i) for i in sys.argv[1:] if os.path.exists(f"run/{i}/runs.jsonl")]; json.dump(S, open("run/summary.json", "w"), indent=1)
    for s in S:
        print(f"\n## {s['name']} ({s['id']})")
        for r in s["rows"]: print(" ", r["list"], r["snr"], r["n"], "loop", r["loop"], "after", r["after"], "stereo", r["stereo_right"], r["stereo_wrong"], "median", r["median_n"], "exp", r["median_min"], "min, max", r["max_min"])
        print("  chosen:", s["chosen"][:6], "kinds", s["kinds"], "scans", s["scans"])
