"""All tables of the four tests, as Markdown and csv.   python tables.py <results dir> <cases dir with runs.json, case.json> <out dir>

Reads the output of simulate.py (<test>/<case>.jsonl) or the stored ../results (<test>.jsonl.gz, all cases in one file)."""
import csv, gzip, json, os, sys
import numpy as np
CASES = ["NMRShiftDB2-064", "NMRShiftDB2-204", "NMRShiftDB2-289", "NMRShiftDB2-257", "NMRShiftDB2-247", "NMRexp-480", "NMRexp-110", "NMRexp-056", "NMRexp-462", "SpecTeach-190"]
res, cases, out = sys.argv[1:4]; os.makedirs(out, exist_ok=True); CLS = {c: np.array([h["constitution"] for h in json.load(open(f"{cases}/{c}/case.json"))["case"]["candidates"]]) for c in CASES}; ROWS, text = {}, []


def lines(f): return [json.loads(l) for l in open(f)] if os.path.exists(f) else []


STORED = {}
def runs_of(t, c):
    f = f"{res}/{t}.jsonl.gz"
    if t not in STORED:
        STORED[t] = {}
        for r in map(json.loads, gzip.open(f, "rt")) if os.path.exists(f) else (): STORED[t].setdefault(r["case"], []).append(r)
    return lines(f"{res}/{t}/{c}.jsonl") or STORED[t].get(c, [])


def score(c, truth, p, minutes, n):
    P = np.array(p, float); t = np.array(truth); cls = CLS[c]; C = np.array([P[:, cls == k].sum(1) for k in range(cls.max() + 1)]).T; d = C.max(1) >= .99; ok = C.argmax(1) == cls[t]; df = P.max(1) >= .99; of = P.argmax(1) == t
    return {"n": len(t), "right": int((d & ok).sum()), "wrong": int((d & ~ok).sum()), "open": int((~d).sum()), "full_right": int((df & of).sum()), "full_wrong": int((df & ~of).sum()), "median_min": float(np.median(minutes)), "mean_min": float(np.mean(minutes)), "median_n": float(np.median(n))}


def add(c, key, runs): ROWS[(c, *key)] = score(c, [r["truth"] for r in runs], [r["p"] for r in runs], [r["min"] for r in runs], [r["n"] for r in runs])


for c in CASES:
    G = {}
    for r in json.load(open(f"{cases}/{c}/runs.json"))["runs"]:
        s = r["steps"]; G.setdefault((r["mode"], r["snr"], "as predicted", "adaptive"), []).append({"truth": r["truth"], "p": s[-1]["p"] if s else r["p0"], "min": s[-1]["time_s"] / 60 if s else 0, "n": len(s)})
    for t in ("assignment", "stress", "policy"):
        for r in runs_of(t, c): G.setdefault((r["mode"], r["snr"], r["sample_kind"], r["policy"]), []).append(r)
    for k, v in G.items(): add(c, k, v)


def mean(key, f):
    v = [f(ROWS[(c, *key)]) for c in CASES if (c, *key) in ROWS]; return np.mean(v) if len(v) == len(CASES) else np.nan


pc = lambda q: lambda r: 100 * r[q] / r["n"]
def rwo(key): return " / ".join(f"{mean(key, pc(q)):.1f}" for q in ("right", "wrong", "open"))
def gmean(key): return float(np.exp(np.mean([np.log(max(ROWS[(c, *key)]["median_min"], .01)) for c in CASES if (c, *key) in ROWS])))
def table(title, head, rows): text.append(f"### {title}\n\n| " + " | ".join(head) + " |\n|" + "---|" * len(head) + "\n" + "\n".join("| " + " | ".join(map(str, r)) + " |" for r in rows) + "\n")
def case_table(title, keys, heads): table(title, ["case", *heads], [[c, *("/".join(f"{100 * ROWS[(c, *k)][q] / ROWS[(c, *k)]['n']:.3g}" for q in ("right", "wrong", "open")) if (c, *k) in ROWS else "-" for k in keys)] for c in CASES] + [["**mean**", *(rwo(k).replace(" ", "") for k in keys)]])


SN = (1000.0, 100.0, 30.0); A = ("as predicted", "adaptive")
text.append("## 4. Treatment of the 1H assignment\n\nConstitution, right / wrong / undecided in % of samples, mean of the ten cases.\n")
table("Mean", ["assignment", "SNR 1000", "SNR 100", "SNR 30"], [[l, *(rwo((m, s, *A)) for s in SN)] for l, m in (("known", "known"), ("uncertain, ignored", "unaware"), ("uncertain, averaged over", "aware"))])
case_table("Per case", [(m, s, *A) for m in ("unaware", "aware") for s in SN], [f"{l}, {s:g}" for l in ("ignored", "averaged") for s in SN])

KIND = [("as predicted", "as predicted"), ("J", "all vicinal J wrong by 3 Hz"), ("J, variable ones", "variable vicinal J wrong by 3 Hz (added later)"), ("conformer", "another predicted conformer"), ("distance", "distance errors and correlation time doubled"), ("shape, included", "high-energy shape, included in the predictions"), ("shape, not included", "high-energy shape, not included"), ("all", "J (all vicinal), conformer and distance together")]
text.append("## 1. Stress test\n\nConstitution, right / wrong / undecided in %, mean of the ten cases. Only the samples change.\n")
table("Mean", ["sample", "known, SNR 1000", "known, 100", "known, 30", "averaged, 100"], [[l, *(rwo((m, s, k, "adaptive")) for m, s in (("known", 1000.0), ("known", 100.0), ("known", 30.0), ("aware", 100.0)))] for k, l in KIND])
table("Constitution and configuration, right / wrong in %", ["sample", "known, SNR 1000", "known, 100", "known, 30", "averaged, 100"], [[l, *(f"{mean((m, s, k, 'adaptive'), pc('full_right')):.1f} / {mean((m, s, k, 'adaptive'), pc('full_wrong')):.1f}" for m, s in (("known", 1000.0), ("known", 100.0), ("known", 30.0), ("aware", 100.0)))] for k, l in KIND])
for m, s in (("known", 1000.0), ("known", 100.0), ("known", 30.0), ("aware", 100.0)): case_table(f"Per case, assignment {'known' if m == 'known' else 'averaged'}, SNR {s:g}", [(m, s, k, "adaptive") for k, _ in KIND], [k for k, _ in KIND])

POL = [("adaptive", "adaptive"), ("random experiment", "random experiment, best scans"), ("random experiment and scans", "random experiment and scans"), ("random experiment, typical scans", "random experiment, scans as in the adaptive runs (added later)")] + [(str(q), f"fixed set, {q}x the adaptive time") for q in (1, 2, 4, 8, 16)]
text.append("## 3. Choice of experiments\n\nConstitution, right / wrong / undecided in %, mean of the ten cases. In brackets the median time in minutes (geometric mean over cases).\n")
for m, l in (("known", "assignment known"), ("aware", "assignment averaged")): table(l, ["choice", "SNR 1000", "SNR 100", "SNR 30"], [[n, *(f"{rwo((m, s, 'as predicted', p))} ({gmean((m, s, 'as predicted', p)):.2f})" for s in SN)] for p, n in POL])
for m in ("known", "aware"):
    for s in SN: case_table(f"Per case, assignment {'known' if m == 'known' else 'averaged'}, SNR {s:g}", [(m, s, "as predicted", p) for p, _ in POL], [p if not p.isdigit() else f"fixed {p}x" for p, _ in POL])
    table(f"Median minutes per case, assignment {'known' if m == 'known' else 'averaged'}", ["case", *(f"{p if not p.isdigit() else 'fixed ' + p + 'x'}, {s:g}" for s in SN for p, _ in POL[:5])], [[c, *(f"{ROWS[(c, m, s, 'as predicted', p)]['median_min']:.2f}" if (c, m, s, "as predicted", p) in ROWS else "-" for s in SN for p, _ in POL[:5])] for c in CASES])

# ------------------------------------------------------------------ none of these
N = lines(f"{res}/none.jsonl"); BAD = .005; RULES = [("A, present (0.99)", None, "loop", .99), ("B, 0.999 after three more NOESY", None, "end", .999)] + [(f"C, N {q} in the list, 0.99", f"N {q}", "loop", .99) for q in (.25,)] + [(f"D, N {q}, 0.999 after three more NOESY", f"N {q}", "end", .999) for q in (.25, .1, .5)]


def verdict(r, prior, when, limit):
    """accepted constitution, or 'misfit', 'none', 'open'"""
    n = r["n_loop"]; h = r["odds"][prior or "without N"]; m = r["n_loop"] if when == "loop" else len(h); fits = r["fit"][:m]
    if r["stopped"] or any(f <= BAD for f in fits): return "misfit"
    if m == 0: q = [1.0] if r["n_structures"] == 1 and prior is None else [0.0] * r["n_structures"]; none = 0.0
    else: q, none = h[m - 1][:-1], h[m - 1][-1]
    if max(q) >= limit: return int(np.argmax(q))
    return "none" if none >= .9 else "open"


def tally(R, prior, when, limit):
    v = [(verdict(r, prior, when, limit), r["truth"]) for r in R]; a = [(x, t) for x, t in v if isinstance(x, int)]
    return {"right": sum(x == t for x, t in a), "wrong": sum(x != t for x, t in a), "none": sum(x == "none" for x, _ in v), "misfit": sum(x == "misfit" for x, _ in v), "open": sum(x == "open" for x, _ in v), "n": len(v)}


if N:
    N = [r for r in N if not (r["empty_peaks"] and isinstance(r["stopped"], str))]; two = ("NMRShiftDB2-289", "SpecTeach-190"); text.append("## 2. None of these\n\nNumber of runs. Runs in which the loop selected a peak without any C-H proton are left out. MISFIT is at or below 0.005.\n")
    for s in (1000.0, 100.0):
        for lab, f in (("right structure listed, ten cases", lambda r: r["list"] == "listed"), ("right structure missing, eight cases with 3 or 4 structures", lambda r: r["list"] == "missing" and r["case"] not in two), ("right structure missing, two cases with one structure left", lambda r: r["list"] == "missing" and r["case"] in two)):
            R = [r for r in N if r["snr"] == s and f(r)]; miss = "missing" in lab
            table(f"SNR {s:g}, {lab}", ["rule", *([] if miss else ["right accepted"]), "wrong accepted", "N at least 0.9", "MISFIT or refused", "undecided", "runs"], [[l, *([] if miss else [t["right"]]), t["wrong"], t["none"], t["misfit"], t["open"], t["n"]] for l, *q in RULES for t in [tally(R, *q)]])
    table("Per case, both SNR: missing = wrong accepted, listed = right accepted / wrong accepted", ["case", *(f"{l[0]}, {w}" for l, *_ in RULES[:4] for w in ("missing", "listed"))], [[c, *(z for _, *q in RULES[:4] for z in ((lambda a, b: (f"{a['wrong']} of {a['n']}", f"{b['right']} / {b['wrong']} of {b['n']}"))(tally([r for r in N if r["case"] == c and r["list"] == "missing"], *q), tally([r for r in N if r["case"] == c and r["list"] == "listed"], *q))))] for c in CASES])
open(f"{out}/TABLES.md", "w").write("# Tables\n\n" + "\n".join(text))
with open(f"{out}/simulated_runs_summary.csv", "w", newline="") as h:
    w = csv.writer(h); k = ["n", "right", "wrong", "open", "full_right", "full_wrong", "median_min", "mean_min", "median_n"]; w.writerow(["case", "assignment", "snr", "sample", "choice", *k]); [w.writerow([*key, *(round(v[q], 3) if isinstance(v[q], float) else v[q] for q in k)]) for key, v in ROWS.items()]
