# The CH2 name fix of 2026-12-29

## The fault

RDKit's atom index does not say which of the two protons of a CH2 (or which of the two methyls of a
CMe2, or which proton of a =CH2) is which: every embedded 3D model is free to place them either way
round. The code picked them by index and then averaged over the models, so for some CH2 groups it
mixed the two protons — the NOE of proton *a* in one model was averaged with the NOE of proton *b* in
the next.

It enters the **NOESY predictions and the simulated samples**. It does not touch the TOCSY
predictions, the ChefNMR2 votes, the measured peak lists, or any case whose couplings were typed in
by hand (the esters, the acetates, the two taxane regioisomers of the introductory table).

## The fix

`loop/labels.py` (new) names the two members of a geminal pair by a signed volume, and
`loop/structure.py` and `chefnmr2_ten_cases/code/gencase.py` exchange them, model by model, until the
same index means the same prochiral position in every conformer. Shapes and energies do not change,
only names. `gencase.py` keeps the old behaviour under `FIX_LABELS=0`.

## What is corrected in this repository

| | |
|---|---|
| `loop/labels.py`, `loop/structure.py`, `chefnmr2_ten_cases/code/gencase.py`, `examples/make_case_taxane004_stereo.py`, `examples/make_alternatives.py` | the corrected code |
| `examples/case_taxane004_stereo.json`, `examples/alternative_conformers_taxane004.json` | rebuilt with it |
| `examples/results/taxane004_stereo_protocol/`, `examples/results/taxane004_stereo/`, `examples/results/taxane004_tocsy_noesy/` | taxane-004 runs, repeated |
| `chefnmr2_ten_cases/cases/<id>/case.json`, `runs.json`, `log.txt` | all ten molecules rerun: 50 samples per constitution, assignment known, averaged and ignored, at signal-to-noise 1000, 100 and 30, with the engine, seeds and settings of the published runs |
| `viewers/*.html` | exported again from the corrected runs |
| `checks/extra_tests/` (tests 1, 3 and 4), `checks/ring_shapes/`, `checks/right_structure_missing/`, `checks/confidence/` | repeated on 2026-12-29 and 30 with the same rules, samples and seeds |
| `checks/convergence/`, `checks/relaxation/` | new checks, made with the corrected names from the start |
| `chefnmr2_ten_cases/figures/`, `examples/summary_figure/taxane004_protocol_results.png`, `figures/viewer_taxane004.png` | redrawn from the corrected runs with the repository's own scripts |
| `chefnmr2_ten_cases/summary_ten_cases.pdf` | rebuilt by the new `chefnmr2_ten_cases/code/make_summary_pdf.py`, which reads every number from `cases/*/runs.json` |
| `real_sample/ring_shapes.py`, `real_sample/make_case.py` | the program for **measured** samples, corrected on 30 December and tested in `checks/real_sample_names/` |

Nine of the ten molecules are affected; SpecTeach-190 is not (its two protons share a peak).

**The results before the fix are in the Git history, at commit `e060a75`** (`git show
e060a75:chefnmr2_ten_cases/cases/NMRexp-056/runs.json`), and the paper's published numbers are the
"paper" column of the tables below.

## What changes

Two runs of the same setting are never identical, because the loop can start with another, equally
good experiment; a repeat with the old names moves single counts by 0 to 4 of 200. The conclusions
hold. Mean over the ten molecules, right / wrong in %:

| | signal-to-noise 1000 | 100 | 30 |
|---|---|---|---|
| constitution, assignment known | 98 / 0.4 (was 98 / 0.2) | 93 / 0.5 (94 / 0.4) | 85 / 0.1 (86 / 0.2) |
| full structure, assignment known | 92 / 0.4 (92 / 0.3) | 81 / 0.6 (80 / 0.4) | 62 / 0.1 (64 / 0.1) |
| constitution, assignment averaged | 93 / 1.6 (94 / 1.5) | 87 / 1.5 (87 / 1.1) | 80 / 0.5 (79 / 0.2) |
| constitution, assignment wrong and unnoticed | 63 / 34 (63 / 33) | 60 / 33 (59 / 34) | 56 / 29 (56 / 30) |

The only mean whose 95 % range excludes zero is the constitution at signal-to-noise 30 with a known
assignment, −1.2 points. Single molecules move more, up to 10 points (NMRShiftDB2-289 at 30: 30 % to
21 % right).

Taxane-004 moves most at low signal: right in **56 %** of 200 runs at signal-to-noise 30 instead of
64 %, and the median time of the protocol runs is 2.4 and 18 min instead of 2.2 and 15 min. At 1000
and 100 it is unchanged (96 and 89 %). Wrong runs: 2 of 600, not 1.

## What still rests on the old names

These were **not** repeated. They say so in their own READMEs:

- `checks/twin_control/`: its runs were made with a driver that is not part of this repository (see its README), so they
  cannot be repeated with the code kept here. The control was repeated outside the repository: a twin passed 0.99 in 2 of
  100 NOESY runs with the corrected names, against 5 of 100 with the old ones, so the published eight runs that reached at
  most 0.955 were luck of eight runs.
- `real_sample/zerumbone_rehearsal/` and `real_sample/four_compound_rehearsal/`: rehearsals of planned measurements, kept as
  they were run. **Their case files hold the old names, as does every case file built with `real_sample/make_case.py` before
  30 December. Build the case again before a real measurement.** In 200 simulated samples the correction made no clear
  difference to what the program decides (`checks/real_sample_names/`).
- Test 2 of `checks/extra_tests/` (the "none of these" test with the old baseline fit, `results/none.jsonl`). Its successor,
  `checks/right_structure_missing/`, was repeated, and that is the version the paper quotes.

`examples/summary_figure/bayes_nmr_summary.png` is unaffected: it shows the TOCSY and HMBC panels of the first taxane study,
whose couplings were typed in by hand, and its "39 of 40 right" still matches the corrected runs.

The full comparison of the rerun, number by number, is in the working folder of the rerun (not in this repository):
`label_fix_2026-12-29/README.md`, `ten_cases/full_rerun/README.md` and the README of each test folder beside it.
