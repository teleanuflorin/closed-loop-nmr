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

The full comparison, number by number, is in the working folder of the rerun (not in this
repository): `label_fix_2026-12-29/README.md` and `ten_cases/full_rerun/README.md`.

## What still rests on the old names

These were **not** rerun. Their stored results, tables and figures come from runs made with the
faulty names, and they say so in their own READMEs:

- `checks/extra_tests/` (stress, choice of experiments, assignment, "none of these")
- `checks/ring_shapes/`, `checks/right_structure_missing/`, `checks/confidence/`, `checks/twin_control/`
- `real_sample/zerumbone_rehearsal/` and `real_sample/four_compound_rehearsal/`
- the figures in `chefnmr2_ten_cases/figures/`, `chefnmr2_ten_cases/summary_ten_cases.pdf` and
  `examples/summary_figure/`

So a table that mixes the two, for example the "as predicted" row of
`checks/extra_tests/TABLES.md` against the new `chefnmr2_ten_cases` numbers, no longer agrees to the
last point (93.5 against 93.0 % at signal-to-noise 100). `checks/extra_tests/code/tables.py` and
`checks/confidence/` read `chefnmr2_ten_cases/cases/<id>/runs.json`, so running them now gives
numbers for the corrected runs, not the stored ones.

Found while checking, and not caused by the names: the identical-twin control of
`checks/twin_control/` passed 0.99 on a twin in 5 of 100 runs with the old names and 2 of 100 with
the corrected ones. The eight published runs that reached at most 0.955 were luck of eight runs.
