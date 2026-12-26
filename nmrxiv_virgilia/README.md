# Our loop on the molecules Ailsa failed — Virgilia oroboides alkaloids (nmrXiv P124)

Run of 25 December 2026. Data: nmrXiv project P124 (CC BY-NC 4.0), samples S1256, S1257, S1259,
S1264, S1266, fetched from `https://s3.uni-jena.de/nmrxiv-public/archive/S<id>.zip`. Ailsa's own
answers: `github.com/steinbeck/ailsa-benchmark` (CC BY 4.0), `data/case/CASE<id>.json`.
Code of the loop: this repository, used unchanged; only the readers in `code/` here are new. Set `NMRXIV_DATA` to the
folder with the downloaded samples (one `x<sample>` folder each). The deposited spectra are not stored here.

**Short answer.** On the one case Ailsa missed and where a well-isolated proton exists
(2-exo-2-hydroxyvirgiboidine, CASE21), the measured through-space data take the deposited
structure from 0.20 to **0.96** and push every one of Ailsa's ranked answers to 0.003. On five of the six other
protons tried in CASE21 the same machinery favours a **wrong** structure instead, twice above 0.9.
On CASE23, the second case Ailsa failed, all three rows rank the deposited structure sensibly and
the best takes it to 0.918, short of the 0.99 the loop asks for. And ChefNMR2, our usual front end, never generated the right
constitution for any of the five alkaloids, so the loop cannot be run end to end on them.

## What was done

1. **Peak lists** (`run/lists.json`) from the deposited spectra: ¹H multiplets and proton counts
   from the deposited integral list of the 1D ¹H spectrum; ¹³C shifts from Ailsa's own curated list
   where its report gives one (CASE20, 21, 23, 27), checked against my own peak picking of the
   deposited ¹³C and edited HSQC spectra. For CASE29 (methanol-d4) only my own picks exist, with
   Ailsa's referencing correction of +1.393 ppm applied. The proton counts add up to the formula in
   all five.
2. **Candidates.** ChefNMR2 (10 released checkpoints, 100 samples, seed 0) on each peak list,
   `run/chef100.jsonl`. Then, for the two cases Ailsa failed, a hand-built list
   (`run/CASE2*_sample.json`): the deposited structure, Ailsa's top three ranked answers, and — for
   CASE21 — virgiline, a real isomer of the same formula from the same plant. Equal starting odds.
   Four diastereomers of each, so 20 (CASE21) or 16 (CASE23) hypotheses.
3. **Follow-up experiment.** P124 holds no selective 1D and no TOCSY. One row of the deposited 2D
   NOESY (`noesygpphpp`, 300 ms mixing, 500 MHz) at the irradiated proton stands in for the
   selective 1D the loop asks for (`code/noerow.py`); the symmetric column is a control
   (`code/noecol.py`).
4. **Update** with `real_sample.py add` of the repository, unchanged.

## ChefNMR2 on these five molecules

| case | compound | distinct candidates from 100 samples | top votes | right constitution in the list |
|---|---|---|---|---|
| CASE20 | 2-exo-2-methoxyvirgiboidine | 73 | 2 | no |
| CASE21 | 2-exo-2-hydroxyvirgiboidine | 51 | 9 | no |
| CASE23 | 2-exo-2-ethoxyvirgiline | 42 | 3 | no |
| CASE27 | 2-exo-2-ethoxyvirgiboidine | 60 | 2 | no |
| CASE29 | virgiline | 65 | 4 | no |

Ailsa ranked the right structure first in CASE20, CASE27 and CASE29. ChefNMR2 found it in none of
the five. These are bridged tetracyclic lupin-type alkaloids with 18–22 heavy atoms and no aromatic
ring, and the votes are spread over dozens of structures: a flat, useless prior. **The loop as a
whole therefore cannot be tested on P124** — what is tested below is its update and design step on
a candidate list that someone else supplied.

## CASE21, the case Ailsa missed

Ailsa's own report proposes **no** structure for CASE21: it calls all 24 solutions chemically
implausible, and each of its ranked candidates carries an N–O or N–N bond. So any answer at all is
an improvement; the question is whether ours is the right one.

Odds of the deposited constitution, starting from 0.20, after one NOESY row (one spectrum per
line, each from the 0.20 prior):

| irradiated proton | neighbours within 0.1 ppm | deposited structure | best wrong structure | misfit test |
|---|---|---|---|---|
| 6.267 (row) | none | **0.960** | 0.013 | 0.990 |
| 6.267 (column, control) | none | **0.960** | 0.013 | 0.995 |
| 3.821 | none | 0.044 | 0.808 (virgiline) | 0.910 |
| 2.493 | none | 0.017 | 0.940 (Ailsa rank 3) | 0.891 |
| 2.354 | 2.248 | 0.087 | 0.775 (Ailsa rank 2) | 0.428 |
| 2.009 | 2.094, 1.893 | 0.012 | 0.959 (Ailsa rank 2) | 0.244 |
| 2.009 (column, control) | as above | 0.045 | 0.326 | 0.005 → MISFIT |
| 5.748 | none | 0.292 | 0.311 | 0.478 |

Four rows added in sequence (6.267, 3.821, 2.493, 2.354) end at 0.765 for one of Ailsa's wrong
answers, with the misfit test falling 0.99 → 0.73 → 0.62 → 0.48 but never crossing the 0.005 alarm.

The 6.267 ppm proton is the N-acyl N,O-acetal CH, the only proton in the spectrum more than
0.4 ppm from any other. Its row and its column agree exactly, so the answer there is not an
artefact of t1 noise. At crowded shifts, row and column disagree (2.009: 0.244 against a MISFIT),
which says the stand-in itself is part of the problem — a 2D row at a crowded shift is not what a
selective pulse of 30 Hz would give. But at 2.493, where no proton is within 0.1 ppm, row and
column agree on the **same wrong** structure (0.940 and 0.932), and that cannot be blamed on the
substitution. The likely cause there is the forward model: the automatic ¹H assignment, averaged
over 40 plausible assignments, and predicted ring shapes for structures with N–O bonds the shift
table has barely seen.

## CASE23, the case Ailsa did not finish

Ailsa hit its time limit and never generated the right structure; its candidates have the wrong
skeleton. Our list: deposited structure + its top three. Three NOESY rows, each from the 0.25 prior:

| irradiated proton | deposited structure | best wrong structure | misfit test |
|---|---|---|---|
| 2.540 | **0.918** | 0.049 (Ailsa rank 1) | 0.174 |
| 4.266 | 0.547 | 0.226 (Ailsa rank 3) | 0.204 |
| 5.983 (N,O-acetal CH) | 0.306 | 0.364 (Ailsa rank 2) | 0.741 |

Here the loop points the right way in all three: the best row takes the deposited structure from
0.25 to 0.918, and no row favours a wrong structure by more than 0.36. None reaches the 0.99 rule,
so by the loop's own rule CASE23 stays **undecided** — but the ranking is right, where Ailsa
produced nothing. Note that the misfit test is low (0.17–0.20) on the two informative rows, which
says the model does not explain those spectra well even while ranking correctly.

The deposited 2D NOESY of S1259 carries a 1H axis 0.059 ppm off the 1D spectrum's. Our reader
refused all three rows until that was corrected (`init --offset` would do the same), which is the
reference check added on 2026-12-25 working as intended on real data.

## How much of the gain came from where (CASE21)

* **Wider candidate list alone:** including the deposited structure at all gives it 0.20. Ailsa gave
  it nothing, so this step alone already beats Ailsa's "no structure proposed".
* **The follow-up experiment:** 0.20 → 0.96, i.e. the experiment carries the factor of about 100 in
  the odds ratio against the best rival. It is the experiment, not the list, that singles the
  structure out — when the irradiated proton is isolated.
* **Against Ailsa's answers specifically:** each of its three ranked candidates ends at 0.003.
* **CASE23, same split:** the list alone gives the deposited structure 0.25, the best row 0.918, so
  again the experiment carries the weight — but not far enough to decide.

## Limits, stated plainly

* One row of a 2D NOESY is **not** a selective 1D NOESY. It mixes everything in the F1 band (±0.026
  ppm here, coarser than the ±0.03 ppm of a 30 Hz selective pulse because F1 has only 256 real
  points), and it carries the diagonal and t1 ridges. Every number above inherits that. The two
  controls (row against column) show the substitution is harmless for an isolated proton and
  unreliable for a crowded one.
* The TOCSY half of the protocol was not tested at all: P124 deposited COSY, HSQC, HMBC and NOESY,
  no TOCSY.
* Starting odds are equal by choice. Ailsa gives no calibrated votes, and ChefNMR2's own votes are
  useless here.
* Four diastereomers per constitution were kept (`--max-iso 4`); 12 to 14 were left out per
  candidate, and the deposited configuration is among those kept only if it is one of the four
  lowest in energy. Stereochemistry was never decided in any run, so this test is about
  constitution.
* Not blind: the deposited structures were known before the candidate lists were built.

## Files

* `code/nmr2.py` — Bruker 1D and 2D reader used for picking and for the rows.
* `code/noerow.py`, `code/noecol.py` — row and column of a deposited 2D NOESY as a text spectrum.
* `code/chef_run.py` — ChefNMR2 on the five peak lists.
* `run/lists.json` — the five peak lists. `run/chef100.jsonl` — ChefNMR2 output.
* `run/CASE21_sample.json`, `run/CASE23_sample.json` — candidate lists.
* `run/one21.log`, `run/col21.log`, `run/add21b.log`, `run/one23b.log` — the updates above.
* `run/s21b/session.json`, `run/one_6.267/session.json`, `run/s23_2.540/session.json` — sessions with
  the integrals of every spectrum, so each decision can be followed line by line.
* `run/s21b_noesy_6.267.txt`, `run/s21b_col_6.267.txt` — the two spectra behind the 0.96.
