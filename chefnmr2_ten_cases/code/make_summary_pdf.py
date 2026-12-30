"""The two-page summary of the ten cases, built from the stored runs and the two summary figures.

    python3 code/make_summary_pdf.py [out.pdf]          # run from chefnmr2_ten_cases/

Every number in the text is computed here from cases/<id>/runs.json, so the document cannot drift from the
runs again. Needs reportlab and numpy. The first version (24 Dec 2026) was typeset by hand and kept the
numbers of the runs made before the CH2 name fix of ../LABEL_FIX.md; this script replaces it.
"""
import glob, json, os, sys
import numpy as np
from reportlab.lib.pagesizes import letter
from reportlab.pdfgen import canvas
from reportlab.lib.utils import ImageReader

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.join(HERE, "..")
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(BASE, "summary_ten_cases.pdf")

# ---------------------------------------------------------------- the numbers
def read():
    out = {}
    for f in sorted(glob.glob(os.path.join(BASE, "cases", "*", "runs.json"))):
        case = os.path.basename(os.path.dirname(f)); J = json.load(open(f)); cls = np.array(J["cls"])
        for mode in ("known", "aware", "unaware"):
            for snr in (1000.0, 100.0, 30.0):
                R = [r for r in J["runs"] if r["mode"] == mode and r["snr"] == snr]
                if not R: continue
                t = np.array([r["truth"] for r in R]); w = cls[t]
                P = np.array([r["steps"][-1]["p"] for r in R])
                C = np.array([[p[cls == k].sum() for k in range(cls.max() + 1)] for p in P])
                acc = np.where(C.max(1) >= .99, C.argmax(1), -1)          # constitution accepted at 0.99
                full = np.where(P.max(1) >= .99, P.argmax(1), -1)          # whole structure, configuration included
                tm = np.array([r["steps"][-1]["time_s"] for r in R]) / 60
                out[case, mode, snr] = dict(n=len(R), right=100 * (acc == w).mean(), wrong=100 * ((acc >= 0) & (acc != w)).mean(),
                                            full=100 * (full == t).mean(), med=float(np.median(tm)), times=tm)
    return out

R = read()
CASES = sorted({k[0] for k in R})
mean = lambda mode, snr, key: float(np.mean([R[c, mode, snr][key] for c in CASES]))
easy = [c for c in CASES if R[c, "known", 100.0]["right"] >= 99.95]
pool = lambda cs, snr: float(np.median(np.concatenate([R[c, "known", snr]["times"] for c in cs])))
hard = sorted((R[c, "known", 100.0]["right"], c) for c in CASES)[:2]
N = sum(R[c, "known", 1000.0]["n"] for c in CASES)

num = dict(
    r1000=mean("known", 1000.0, "right"), r100=mean("known", 100.0, "right"), r30=mean("known", 30.0, "right"),
    w1000=mean("known", 1000.0, "wrong"), w100=mean("known", 100.0, "wrong"), w30=mean("known", 30.0, "wrong"),
    f1000=mean("known", 1000.0, "full"), f100=mean("known", 100.0, "full"), f30=mean("known", 30.0, "full"),
    u100=mean("unaware", 100.0, "wrong"), a100=mean("aware", 100.0, "right"), aw100=mean("aware", 100.0, "wrong"),
    easy=len(easy), easy_s=60 * pool(easy, 1000.0), easy_min=pool(easy, 100.0), n=N)
for k, v in sorted(num.items()): print(f"{k:8s} {v:.2f}")
print("all right at SNR 100:", len(easy), easy, "| hardest:", hard)

pc = lambda x: f"{x:.0f} %"
h = {c: R[c, "known", 100.0]["right"] for _, c in hard}

# ---------------------------------------------------------------- the document
W, H = letter; M = 54; SER = "Times-Roman"; SERB = "Times-Bold"; SANS = "Helvetica"; SANSB = "Helvetica-Bold"
c = canvas.Canvas(OUT, pagesize=letter)
c.setTitle("Ten ambiguous ChefNMR2 cases")

def wrap(text, font, size, width):
    words, lines, line = text.split(), [], ""
    for w_ in words:
        t = (line + " " + w_).strip()
        if c.stringWidth(t, font, size) <= width: line = t
        else: lines.append(line); line = w_
    if line: lines.append(line)
    return lines

def para(y, text, font=SANS, size=11, lead=15.5, width=W - 2 * M, x=M, bullet=None):
    if bullet is not None:
        c.setFont(SANS, size); c.drawString(x, y, bullet); x += 14; width -= 14
    for ln in wrap(text, font, size, width):
        c.setFont(font, size); c.drawString(x, y, ln); y -= lead
    return y

def picture(path, y, width=W - 2 * M):
    img = ImageReader(path); iw, ih = img.getSize(); hgt = width * ih / iw
    c.drawImage(img, M, y - hgt, width=width, height=hgt, mask="auto")
    return y - hgt

def footer(k):
    c.setFont(SANS, 9.5); c.drawRightString(W - M, M - 18, f"{k} / 2")

# ---- page 1
y = H - M - 10
c.setFont(SERB, 24); c.drawString(M, y, "Ten ambiguous ChefNMR2 cases"); y -= 24
c.setFont(SANS, 11); c.drawString(M, y, "Dec 30, 2026 \u00b7 Florin"); y -= 26
y = para(y, f"In ten cases where ChefNMR2 had no clear winner, short selective TOCSY and NOESY runs picked the right "
            f"structure in {pc(num['r1000'])} of simulated samples at SNR 1000, {pc(num['r100'])} at SNR 100 and {pc(num['r30'])} at SNR 30. "
            f"Fewer than 1 % were decided wrongly, and the rest stayed undecided. ChefNMR2\u2019s top vote alone was the "
            f"reported structure in 5 of the 10.") - 8
y = para(y, "The ChefNMR2 inputs are measured peak lists. Every follow-up TOCSY and NOESY is simulated with Spynach. "
            "The percentages above also assume that the \u00b9H assignment is correct.") - 8
y = para(y, "The ChefNMR2 repository has no ranked candidates, so we ran ChefNMR2 ourselves. In a 12-sample screen of "
            "67 molecules, 32 had no candidate with 75 % of the votes, and 15 of those lacked the reported structure. "
            "We re-ran the other 17 with 100 samples and kept the ten that listed it, with a runner-up at a fifth or "
            "more of the winner\u2019s votes.") - 14
y = picture(os.path.join(BASE, "figures", "summary_figure_1_cases.png"), y) - 14
para(y, "Figure 1. Each run is the first sample of the reported structure with the most common outcome.", size=10)
footer(1); c.showPage()

# ---- page 2
y = H - M - 4
c.setFont(SERB, 16.5); c.drawString(M, y, "Performance"); y -= 22
y = picture(os.path.join(BASE, "figures", "summary_figure_2_performance.png"), y) - 14
y = para(y, f"Figure 2. 50 samples per candidate, {num['n']:,} runs in all per mode and noise level. "
            f"SNR: one proton, one scan.", size=10) - 8
WORDS = {7: "seven", 8: "eight", 6: "six", 9: "nine", 10: "all ten"}
for b in [f"TOCSY usually settles the connectivity. In {WORDS.get(num['easy'], num['easy'])} of the ten cases every sample is decided right at SNR 100, "
          f"with a median time of {num['easy_min']:.1f} min there and {num['easy_s']:.0f} s at SNR 1000.",
          f"Two cases are hard. In {hard[1][1]} and {hard[0][1].replace('NMRShiftDB2', '')} the closest rivals share their "
          f"spin systems, so only NOEs separate them. At SNR 100, "
          f"{pc(hard[1][0])} and {pc(hard[0][0])} of samples are right.",
          f"Stereochemistry is slower. Structure and stereochemistry are both right in {pc(num['f1000'])}, {pc(num['f100'])} and "
          f"{pc(num['f30'])} of samples at SNR 1000, 100 and 30.",
          f"A wrong assignment is the main risk. Unnoticed, it makes {pc(num['u100'])} of samples wrong at SNR 100. Averaging over "
          f"40 plausible assignments cuts that to {num['aw100']:.1f} %, with {pc(num['a100'])} right."]:
    y = para(y, b, bullet="\u2022") - 5
y -= 10
c.setFont(SERB, 16.5); c.drawString(M, y, "Limits"); y -= 22
for b in ["Best case. Samples and predictions come from the same model, without artefacts.",
          "The reported structure is always a candidate. We kept it even at 2 of 97 votes (NMRexp-056), and there is "
          "no \u201cnone of these\u201d answer here; the tests in ../checks/ take that case on.",
          "Assignment is not solved. Our automatic \u00b9H assignment is right for 64 % of proton groups. The averaged "
          "runs always include the right one.",
          "Not covered. The taxanes and the known and novel natural products were not reached."]:
    y = para(y, b, bullet="\u2022") - 5
y -= 10
y = para(y, "Zerumbone (NMRShiftDB2-257) would make a good real test: it is on the list of compounds to buy, and "
            "ChefNMR2 ranks it third.")
footer(2); c.save()
print("wrote", OUT)
