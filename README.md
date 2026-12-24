# Closing the loop between AI structure prediction and NMR experiments

[ChefNMR2](https://github.com/ml-struct-bio/chefnmr2) proposes candidate structures from 1D ¹H and ¹³C peak lists. When no candidate clearly wins, this code

1. takes the candidates and their votes as starting odds,
2. simulates what each candidate predicts for every selective 1D experiment in a menu, with [Spynach](https://github.com/ajerschow/spynach) by Alexej Jerschow,
3. chooses the experiment with the highest expected information per minute,
4. updates the odds with the result (Bayes' rule), and repeats until one structure passes 0.99.

By default, selective TOCSY decides the connectivity with unknown couplings, then selective NOESY decides the stereochemistry.

**What is measured and what is simulated.** The 1D inputs are experimental. All selective follow-up spectra are simulated. Measured 2D spectra were used in two tests, J-053 and AJK-070.

## See it run, step by step

GitHub does not display HTML pages. Download the repository (Code, Download ZIP), unzip it, and open **`viewers/index.html`** in a browser. Nothing to install, no network needed.

| page in `viewers/` | molecule | candidates | stored run at signal-to-noise 1000 |
|---|---|---|---|
| `taxane-004.html` | abeo-taxusin | 2 structures, 4 with stereochemistry | 2 TOCSY, 1 NOESY, 0.9 min: reported structure and stereochemistry |
| `NMRShiftDB2-064.html` | lignan lactone | 4 structures, 16 with stereochemistry | 1 TOCSY, 3 NOESY, 1.5 min: reported structure and stereochemistry |
| `NMRShiftDB2-204.html` | acetyl octalin diol | 3 structures, 12 with stereochemistry | 1 TOCSY, 2 NOESY, 1.0 min: reported structure and stereochemistry |
| `NMRShiftDB2-247.html` | altenuene-type lactone | 4 structures, 7 with stereochemistry | 2 TOCSY, 2 NOESY, 1.2 min: reported structure and stereochemistry |
| `NMRShiftDB2-257.html` | zerumbone | 4 structures, 16 with stereochemistry | 1 TOCSY, 1 NOESY, 0.6 min: reported structure and stereochemistry |
| `NMRShiftDB2-289.html` | dihydrofuran ester | 2 structures | 4 TOCSY, 2 NOESY, 1.8 min: reported structure |
| `NMRexp-056.html` | sulfinyl enamine | 4 structures, 12 with stereochemistry | 2 TOCSY, 1 NOESY, 0.9 min: reported structure and stereochemistry |
| `NMRexp-110.html` | piperidinyl cinnamamide | 4 structures, 8 with stereochemistry | 1 TOCSY, 1 NOESY, 0.6 min: reported structure and stereochemistry |
| `NMRexp-462.html` | maleimide | 3 structures | 1 TOCSY, 0.2 min: reported structure |
| `NMRexp-480.html` | OCF3-benzylamine | 3 structures | 3 TOCSY, 0.7 min: reported structure |
| `SpecTeach-190.html` | 2-ethylbutyl acetate | 2 structures | 1 TOCSY, 0.2 min: reported structure |
| `tocsy_only.html` | taxane-004, ethyl butanoate, SpecTeach-190 | 2, 2, 3 | first version with TOCSY only, full-resolution multiplets |

The stored run is an example with the most common outcome of its case, not an average. A page replays the stored Python runs, or computes a new run live for any true structure, signal-to-noise and noise seed. Every step shows the ranking of experiments, the spectra, the integrals and the new odds.

## Results

| test | data | outcome | where |
|---|---|---|---|
| Ten ambiguous ChefNMR2 cases, ¹H assignment known | simulated follow-up | right / wrong: 98 / 0.2 % at signal-to-noise 1000, 94 / 0.4 % at 100, 86 / 0.2 % at 30 | `chefnmr2_ten_cases/` |
| The same, assignment uncertain and averaged over | simulated, 100 | 87 / 1 % | same |
| The same, assignment wrong and unnoticed | simulated, 100 | 59 / 34 % | same |
| Taxane-004, 5-OAc or 7-OAc, α or β | simulated follow-up | 5α-OAc, the reported structure, in 3 experiments at 1000 | `results/taxane004_stereo_protocol/`, `summary_figure/` |
| Taxane J-053, 6-OH or 7-OH | measured COSY, HMBC, NOESY | 7-OH, as in the published revision. Not a blind test | `j053_realdata/` |
| AJK-070, 4-vinyl or 2-vinyl pyrimidine, or neither | measured HMBC | undecided | `ajk070_realdata/` |

The percentages are means over the ten cases and count the connectivity. The rest is undecided.

**Main limits.** The simulated samples come from the same model as the predictions, so real error rates will be higher. The right structure must be among the candidates: with it removed, a wrong structure passed 0.99 without a warning in 23 of 47 simulated samples (eight cases that keep at least two candidates, `real_sample/README.md`). Automatic ¹H assignment is right for only 64 % of proton groups.

## Run it

```bash
python3.11 -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt      # Spynach from the fork used for these runs, github.com/teleanuflorin/spynach
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

python seltocsy.py                                                            # check of the forward model against Spynach
python design_multi.py case_taxane004_stereo.json --out results/my_run        # taxane-004, TOCSY then NOESY
cp -r chefnmr2_ten_cases/cases/SpecTeach-190 my_case && python chefnmr2_ten_cases/code/run_case.py my_case    # one ChefNMR2 case
```

`run_case.py` overwrites `runs.json` in the folder it is given, so work on a copy.

- **Your own molecule:** `real_sample/README.md` goes from a peak list and ChefNMR2 candidates to the next experiment, and reads Bruker spectra. It has only been tested on synthetic files.
- **Rebuild a page:** `python web/protocol/export_case.py chefnmr2_ten_cases/cases/<id>` (or `taxane004`), then `python web/protocol/make_viewers.py`. This takes up to about 15 minutes per case. `node web/protocol/check_viewers.js` repeats the stored runs with the code inside the pages and compares the odds.

## Folders

| | |
|---|---|
| `viewers/` | the step-by-step pages |
| `seltocsy.py`, `selexp.py`, `structure.py` | forward models: TOCSY, NOESY, HSQC, HMBC, and couplings and distances from a structure |
| `design_loop.py`, `design_multi.py`, `design_tocsy_noesy.py` | choice of experiment, Bayesian update, default protocol |
| `chefnmr2_ten_cases/` | the ten cases: inputs, votes, all runs, figures, two-page summary, code |
| `chefnmr2_runs/` | ChefNMR2 runs behind the first examples |
| `real_sample/` | the loop for measured spectra |
| `j053_realdata/`, `ajk070_realdata/` | tests on published measured spectra |
| `results/`, `summary_figure/` | outputs of the first examples and taxane-004 |
| `web/` | source of the pages |

More detail: `README_tocsy_only.md` (first version), `README_selective_library.md` (all experiments and tests on taxane-004). Large prediction libraries (`library.npz`, `fine.npz`) are not stored, the scripts rebuild them.

Data sources and their licences: [DATA_SOURCES.md](DATA_SOURCES.md).
