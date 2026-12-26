# Closing the loop between AI structure prediction and NMR experiments

[ChefNMR2](https://github.com/ml-struct-bio/chefnmr2) proposes candidate structures from 1D ¹H and ¹³C peak lists. When no candidate clearly wins, this code

1. takes the candidates and their votes as starting odds,
2. simulates what each candidate predicts for every selective 1D experiment in a menu, with [Spynach](https://github.com/ajerschow/spynach) by Alexej Jerschow,
3. chooses the experiment with the highest expected information per minute,
4. updates the odds with the result (Bayes' rule), and repeats until one structure passes 0.99.

By default, selective TOCSY decides the connectivity with unknown couplings, then selective NOESY decides the stereochemistry.

**What is measured and what is simulated.** The 1D inputs are experimental. All selective follow-up spectra are simulated. Measured 2D spectra were used in three tests, J-053, AJK-070 and the *Virgilia* alkaloids.

## In pictures

All results in these figures are from simulated follow-up spectra, except where the caption says measured.

**The loop, and a worked example a reader can follow by hand.** Two esters that a 1D spectrum cannot separate; one selective
TOCSY on the ester CH₂ settles them. The panel on the right shows how the expected information per minute is worked out.

![The loop and the ester example](figures/fig1.png)

**A real ambiguous case: taxane-004.** ChefNMR2 ranks the 7-OAc isomer first and the reported 5-OAc second. Two selective TOCSY
and one NOESY, together under a minute of spectrometer time, give the reported 5α-OAc structure.

![Taxane-004](figures/fig2.png)

**Ten ambiguous cases from ChefNMR2.** One row per molecule: the candidates, what the loop chose, and where the odds ended.

![The ten cases](figures/fig3.png)

**How well it does, and how long it takes.** Share of right structures and spectrometer time against the signal-to-noise of
the sample, for a known ¹H assignment and for an assignment averaged over.

![Performance](figures/fig4.png)

**Choosing experiments against a fixed set of the same length.** A fixed TOCSY and NOESY set needs 8 to 16 times the loop's
mean time to reach the same share of right structures.

![The loop against a fixed set](figures/fig5_tradeoff.png)

**The step-by-step pages.** Every page replays a run in the browser: the ranking of experiments, the spectra, the integrals
and the new odds, step by step. This is `viewers/taxane-004.html` after the three experiments.

![A viewer page](figures/viewer_taxane004.png)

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
| The same, assignment uncertain and averaged over | simulated, 1000, 100, 30 | 94 / 1.5 %, 87 / 1.1 %, 79 / 0.3 % | same, `ten_case_extra_tests/` |
| The same, assignment wrong and unnoticed | simulated, 1000, 100, 30 | 63 / 33 %, 59 / 34 %, 56 / 30 % | same |
| Stress: couplings, conformer and distances wrong together | simulated, 1000, 100 | wrong 4.3 and 4.0 %, instead of 0.3 and 0.4 % | `ten_case_extra_tests/` |
| Chosen experiments or random ones with typical scan numbers | simulated, 1000, 100, 30 | right 98, 94, 86 % against 98, 85, 73 %. Median time 0.65, 2.0, 6.9 min against 1.4, 4.8, 9.4 min | same |
| Right structure missing from the candidates | simulated, 1000 and 100 | a wrong structure accepted in 85 of 152 runs (56 %). With a stricter rule 38 of 152 (25 %) | `none_of_these_new_baseline/` |
| What a stated probability is worth | simulated, all 14,850 runs | structures accepted at 0.99 were right in 99.8 % of runs with a known assignment, 98.8 % with averaged assignments, 63 % when the assignment uncertainty is ignored | `trust/` |
| Control in which a candidate is duplicated exactly | simulated, 1000 | neither menu passed 0.99 on a twin, but one reached 0.955, so the rule is not safe by construction | `twin_control/` |
| More 3D ring shapes per candidate | simulated, 1000 and 100 | wrong configurations when the true shape is not predicted: 4.5 and 4.2 %, against 11.0 and 7.5 % | `ring_shape_test/` |
| Rehearsal on four compounds that could be bought | simulated, 1000 and 100 | right in 6 to 10 of 10 runs per compound and noise level, except isopimpinellin at 100, which decides nothing | `real_sample/four_compound_rehearsal/` |
| Zerumbone, rehearsal of a first real measurement | simulated, 1000 and 100 | right in 20 of 20 runs. With zerumbone left out of the candidates, a wrong structure passed 0.99 in 7 of 20. Provisional: run with the older baseline fit and the older shape set | `real_sample/zerumbone_rehearsal/` |
| Taxane-004, 5-OAc or 7-OAc, α or β | simulated follow-up | 5α-OAc, the reported structure, in 3 experiments at 1000 | `results/taxane004_stereo_protocol/`, `summary_figure/` |
| Taxane J-053, 6-OH or 7-OH | measured COSY, HMBC, NOESY | 7-OH, as in the published revision. Not a blind test | `j053_realdata/` |
| AJK-070, 4-vinyl or 2-vinyl pyrimidine, or neither | measured HMBC | undecided | `ajk070_realdata/` |
| *Virgilia* alkaloids, two cases another tool failed | measured 2D NOESY rows | the deposited structure from 0.20 to 0.96 in one case, 0.918 and undecided in the other; five of six other protons tried favour a wrong structure | `nmrxiv_virgilia/` |

The percentages are means over the ten cases and count the connectivity. The rest is undecided.

**Main limits.**

- The simulated samples come from the same model as the predictions, so real error rates will be higher. The stress test changes couplings, conformers and distances, but not artefacts, impurities or wrong peak lists.
- **The right structure must be among the candidates.** With it left out from the start, the present rule (0.99) accepted a wrong structure in 85 of 152 runs (56 %, eight cases that keep at least two candidates). A stricter rule asks for 0.999 after three more NOESY scans and adds a "none of these" candidate. It still accepted a wrong one in 38 of 152 (25 %), and it accepts the right structure less often when that is listed (76 % instead of 88 %). The stricter rule is a test and is not the default in `real_sample/`. The same rehearsal on four other compounds gives the same picture.
- An earlier and smaller test in `real_sample/README.md` gives 21 of 47. It reused spectra chosen with the right structure listed, so the two counts are not the same test.
- Stereochemistry is weak when the true ring shape is missing from the predictions. With more shapes per candidate, the default since 2026-12-25, the configuration is wrong in 4.5 % of samples at signal-to-noise 1000 and 4.2 % at 100, against 11.0 and 7.5 % before, and the price is more undecided samples (`ring_shape_test/`).
- **Taken as a whole chain**, with the ChefNMR2 list as it comes, the estimate is 65 % right and 15 % wrong structures at 0.99, or 56 % and 6 % under the stricter rule (`trust/`). It is an estimate, not a result: the two rates behind it come from different sets of molecules.
- The ranking of experiments is itself noisy: in two of three decisions the best experiment leads by less than twice its standard error, so the loop finds the few good experiments rather than the single best one (`trust/ranking_noise/`). The probabilities are not affected.
- Automatic ¹H assignment is right for only 64 % of proton groups. A wrong assignment that goes unnoticed gives about a third wrong structures at every signal-to-noise, so the loop averages over plausible assignments.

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
| `ten_case_extra_tests/` | four more tests on the ten cases: stress, right structure missing, choice of experiments, assignment. Rules, code, every run |
| `none_of_these_new_baseline/` | the test with the right structure missing, repeated with the corrected baseline fit |
| `ring_shape_test/` | more 3D shapes per candidate, and what that is worth for stereochemistry |
| `trust/` | calibration, confidence intervals, whole-chain estimate and the noise of the ranking |
| `twin_control/` | the control in which a candidate is duplicated exactly |
| `ester_example/` | the worked example of the paper, with its two choices |
| `nmrxiv_virgilia/` | measured through-space data from nmrXiv, on two cases another tool failed |
| `figures/` | the figures shown above |
| `chefnmr2_runs/` | ChefNMR2 runs behind the first examples |
| `real_sample/` | the loop for measured spectra, with rehearsals on zerumbone and on four compounds |
| `j053_realdata/`, `ajk070_realdata/` | tests on published measured spectra |
| `results/`, `summary_figure/` | outputs of the first examples and taxane-004 |
| `web/` | source of the pages |

More detail: `README_tocsy_only.md` (first version), `README_selective_library.md` (all experiments and tests on taxane-004). Large prediction libraries (`library.npz`, `fine.npz`) are not stored, the scripts rebuild them.

## Licence

The code is under the MIT licence ([LICENSE](LICENSE)). Data from others keep their own terms, and some of them are
share-alike or non-commercial: see [DATA_SOURCES.md](DATA_SOURCES.md), which lists every source and the exceptions.
