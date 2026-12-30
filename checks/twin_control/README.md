# Identical-twin control: what the stopping rule and the estimator cannot see

> **The eight published runs below use the old proton names**, see [`LABEL_FIX.md`](../../LABEL_FIX.md). The control was repeated with the corrected names, outside this repository but with its results stored here in `corrected/`: in 100 NOESY runs a twin passed 0.99 twice, against 5 of 100 with the old names, so the published "never above 0.955" was luck of eight runs. In 100 runs the right constitution was still found 99 times, and the mean probability of the true twin was 0.44, close to the honest ceiling of 0.5.


`make_twins.py` duplicates a candidate exactly, so that **no experiment of any kind can tell the twins apart**. The honest
ceiling is then 0.5 for a single twin, and any run that passes 0.99 on one of them is an artefact.

    python make_twins.py ../../examples/case_taxane004_stereo.json case_taxane_twins.json --pick 0,3

- Taxane-004 twinned into two identical pairs, signal-to-noise 1000, eight runs per menu: neither menu passed 0.99. A
  NOESY-only menu reached 0.955 and a TOCSY-only menu 0.875 for one twin (`twins_noesy.json`, `twins_tocsy.json`).
  The rule is therefore not safe by construction, only in practice on these menus, which held six experiments.
- The information estimate shows the same in small (`twins_bias_ladder_120.json`): on twinned candidates it adds a spurious
  0.064 bit for TOCSY and 0.056 for NOESY on taxane-004, and 0.350 for NOESY on a 16-candidate case, falling to 0.139 with
  720 particles. Estimates at the level of the constitution are not affected.

**What is not here.** The runs were produced by a driver that also contains work on carbon-resolved experiments, which is not
part of this paper and is kept out of this repository, so the twin runs cannot be repeated with the code here as it stands;
the twin cases and the results of every run are stored instead. `make_twins.py` itself needs nothing but a case file.
Simulated data only.

## The repeat with the corrected names (`corrected/`)

Taxane-004 twinned as above, signal-to-noise 1000, one menu per file. `r100_new.json` and `r100_old.json` are 100 runs each with
a NOESY-only menu, corrected and old names; `new_*.json` and `old_*.json` are the eight-run sets and the sweeps of the whole menu.
Each file holds a summary and every run with its steps.

| | corrected names | old names |
|---|---|---|
| NOESY only, 100 runs: twin above 0.99 | 2 | 5 |
| the same: right constitution | 99 | 97 |
| the same: mean probability of the true twin (ceiling 0.5) | 0.44 | 0.47 |
| NOESY only, 8 runs: highest probability of a twin | 0.998 | 0.999 |
| TOCSY only, 8 runs: highest probability of a twin | 0.89 | 0.99 |

The eight-run sets are too small to compare; the 100-run pair is the one to read. These runs come from the same driver as the
published ones, which is not part of this repository.
