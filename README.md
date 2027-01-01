# Beyond AI structure prediction: Resolving ambiguity with an adaptive Bayesian loop of NMR experiments

The code, results and step-by-step pages of the paper of that title, by Florin Teleanu, Kushal Seetharam, Haribabu Arthanari and
Alexej Jerschow: [arXiv:2612.48764](https://arxiv.org/abs/2612.48764).

[ChefNMR2](https://github.com/ml-struct-bio/chefnmr2) proposes candidate structures from 1D ¹H and ¹³C peak lists. When no candidate clearly wins, this code

1. takes the candidates and their votes as starting odds,
2. simulates what each candidate predicts for every selective 1D experiment in a menu, with [Spynach](https://github.com/ajerschow/spynach) by Alexej Jerschow,
3. chooses the experiment with the highest expected information per minute,
4. updates the odds with the result (Bayes' rule), and repeats until one structure passes 0.99.

By default, selective TOCSY decides the connectivity with unknown couplings, then selective NOESY decides the stereochemistry.

**What is measured and what is simulated.** The 1D inputs are experimental. All selective follow-up spectra are simulated. Measured 2D spectra were used in two tests, J-053 and AJK-070.

## Where to start

| you want to | go to |
|---|---|
| watch the loop decide between real candidates | download the repository and open `viewers/index.html` |
| see the results and their limits | [Results](#results) below, then `chefnmr2_ten_cases/` and `checks/` |
| run an example | [Run it](#run-it) below, then `examples/` |
| use it on your own sample | `real_sample/` |
| read or change the method | `loop/` |

## Folders

| | |
|---|---|
| `loop/` | the method: spectra predicted for each candidate, choice of experiment, Bayesian update |
| `examples/` | small cases to run and read first: two esters, SpecTeach-190, taxane-004 |
| `chefnmr2_ten_cases/` | the main result: ten ambiguous ChefNMR2 cases, with inputs, votes, all runs, figures, code and a two-page summary |
| `checks/` | how far the results can be trusted: wrong models, missing right structure, ring shapes, confidence, identical twins |
| `real_sample/` | the loop for measured spectra, with rehearsals on zerumbone and on four compounds |
| `published_spectra/` | tests on published measured spectra: J-053 and AJK-070 |
| `viewers/` | step-by-step pages for the browser. Their source is in `viewers/source/` |
| `figures/`, `licenses/` | the figures shown below, and the licence texts of others |

Every folder except the last two has its own README.

## In pictures

All results in these figures are from simulated follow-up spectra, except where the caption says measured.

**The loop, and a worked example a reader can follow by hand.** Two esters that a 1D spectrum cannot separate; one selective
TOCSY on the ester CH₂ settles them. The panel on the right shows how the expected information per minute is worked out.

![The loop and the ester example](figures/fig1.png)

**A real ambiguous case: taxane-004.** ChefNMR2 ranks the 7-OAc isomer first and the reported 5-OAc second. One selective TOCSY
and one NOESY, 39 s of spectrometer time in all, give the reported 5α-OAc structure.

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
and the new odds, step by step. This is `viewers/taxane-004.html` after the two experiments: the page replays the run of
Fig. 2 above, the same sample and the same experiments.

![A viewer page](figures/viewer_taxane004.png)

## See it run, step by step

GitHub does not display HTML pages. Download the repository (Code, Download ZIP), unzip it, and open **`viewers/index.html`** in a browser. Nothing to install, no network needed.

| page in `viewers/` | molecule | candidates | stored run at signal-to-noise 1000 |
|---|---|---|---|
| `taxane-004.html` | abeo-taxusin | 2 structures, 4 with stereochemistry | 1 TOCSY, 1 NOESY, 39 s: reported structure and stereochemistry (the run of Fig. 2) |
| `NMRShiftDB2-064.html` | lignan lactone | 4 structures, 16 with stereochemistry | 4 TOCSY, 2 NOESY, 1.8 min: reported structure and stereochemistry |
| `NMRShiftDB2-204.html` | acetyl octalin diol | 3 structures, 12 with stereochemistry | 1 TOCSY, 2 NOESY, 1.0 min: reported structure and stereochemistry |
| `NMRShiftDB2-247.html` | altenuene-type lactone | 4 structures, 7 with stereochemistry | 2 TOCSY, 2 NOESY, 1.2 min: reported structure and stereochemistry |
| `NMRShiftDB2-257.html` | zerumbone | 4 structures, 16 with stereochemistry | 1 TOCSY, 2 NOESY, 1.0 min: reported structure and stereochemistry |
| `NMRShiftDB2-289.html` | dihydrofuran ester | 2 structures | 4 TOCSY, 2 NOESY, 1.8 min: reported structure |
| `NMRexp-056.html` | sulfinyl enamine | 4 structures, 12 with stereochemistry | 2 TOCSY, 1 NOESY, 0.9 min: reported structure and stereochemistry |
| `NMRexp-110.html` | piperidinyl cinnamamide | 4 structures, 8 with stereochemistry | 1 TOCSY, 1 NOESY, 0.6 min: reported structure and stereochemistry |
| `NMRexp-462.html` | maleimide | 3 structures | 1 TOCSY, 0.2 min: reported structure |
| `NMRexp-480.html` | OCF3-benzylamine | 3 structures | 3 TOCSY, 0.7 min: reported structure |
| `SpecTeach-190.html` | 2-ethylbutyl acetate | 2 structures | 1 TOCSY, 0.2 min: reported structure |
| `tocsy_only.html` | taxane-004, ethyl butanoate, SpecTeach-190 | 2, 2, 3 | first version with TOCSY only, full-resolution multiplets |

The stored run is an example with the most common outcome of its case, not an average. A page replays the stored Python runs, or computes a new run live for any true structure, signal-to-noise and noise seed. Every step shows the ranking of experiments, the spectra, the integrals and the new odds.

Each step also shows **which proton is which**: every candidate is drawn with the irradiated proton filled in and the protons that should answer it ringed, numbered by the region they fall in, and the regions that should stay silent are listed beside it. The two protons of a CH₂ are drawn on their carbon, without saying which is which.

![The assignment panel of a page](figures/viewer_assignment.png)

## Results

| test | data | outcome | where |
|---|---|---|---|
| Ten ambiguous ChefNMR2 cases, ¹H assignment known | simulated follow-up | right / wrong: 98 / 0.4 % at signal-to-noise 1000, 93 / 0.5 % at 100, 85 / 0.1 % at 30 | `chefnmr2_ten_cases/` |
| The same, assignment uncertain and averaged over | simulated, 1000, 100, 30 | 93 / 1.6 %, 87 / 1.5 %, 80 / 0.5 % | same, `checks/extra_tests/` |
| The same, assignment wrong and unnoticed | simulated, 1000, 100, 30 | 63 / 34 %, 60 / 33 %, 56 / 29 % | same |
| Stress: couplings, conformer and distances wrong together | simulated, 1000, 100 | wrong 4.7 and 4.0 %, instead of 0.3 and 0.5 % | `checks/extra_tests/` |
| Chosen experiments or random ones with typical scan numbers | simulated, 1000, 100, 30 | right 98, 93, 85 % against 97, 86, 76 %. Median time 0.66, 1.9, 6.9 min against 1.4, 4.7, 10.2 min | same |
| Right structure missing from the candidates | simulated, 1000 and 100 | a wrong structure accepted in 86 of 153 runs (56 %). With a stricter rule 42 of 153 (27 %) | `checks/right_structure_missing/` |
| What a stated probability is worth | simulated, all 14,850 runs | structures accepted at 0.99 were right in 99.7 % of runs with a known assignment, 98.6 % with averaged assignments, 63 % when the assignment uncertainty is ignored | `checks/confidence/` |
| Control in which a candidate is duplicated exactly | simulated, 1000 | a twin passed 0.99 in 2 of 100 NOESY runs, so the rule is not safe by construction | `checks/twin_control/` |
| More 3D ring shapes per candidate | simulated, 1000 and 100 | wrong configurations when the true shape is not predicted: 3.4 and 4.0 %, against 9.3 and 6.7 % | `checks/ring_shapes/` |
| Relaxation during the TOCSY mixing, left out of the model | simulated, 1000, 100, 30 | right changes by at most 1.1 points, upwards | `checks/relaxation/` |
| New draws of the unknown parameters | simulated, 1000, 100, 30 | the means move by less than their intervals, single runs change in 2 to 12 % of cases | `checks/convergence/` |
| Rehearsal on four compounds that could be bought | simulated, 1000 and 100 | right in 6 to 10 of 10 runs per compound and noise level, except isopimpinellin at 100, which decides nothing | `real_sample/four_compound_rehearsal/` |
| Zerumbone, rehearsal of a first real measurement | simulated, 1000 and 100 | right in 20 of 20 runs. With zerumbone left out of the candidates, a wrong structure passed 0.99 in 7 of 20. Provisional: run with the older baseline fit and the older shape set | `real_sample/zerumbone_rehearsal/` |
| Taxane-004, 5-OAc or 7-OAc, α or β | simulated follow-up | 5α-OAc, the reported structure, in 3 experiments and 52 s at 1000 in the run of `examples/summary_figure/`, 2 experiments and 39 s in the run of Fig. 2. Right in 96, 89 and 56 % of 200 runs at 1000, 100 and 30 | `examples/results/taxane004_stereo_protocol/`, `examples/summary_figure/` |
| Taxane J-053, 6-OH or 7-OH, α or β | measured 1H, COSY, HMBC, NOESY | 7-OH, as in the published revision (ln Bayes factor 17.1), and 7β among the four epimers at 0.9998. Not a blind test | `published_spectra/j053/` |
| AJK-070, 4-vinyl or 2-vinyl pyrimidine, or neither | measured HMBC | undecided | `published_spectra/ajk070/` |

The percentages are means over the ten cases and count the connectivity. The rest is undecided.

Every row and every figure comes from runs repeated on 2026-12-29 and 30, after a fault in the naming of the two
protons of a CH₂ was corrected ([`LABEL_FIX.md`](LABEL_FIX.md)). The conclusions are unchanged; the largest move
is the full structure of taxane-004 at signal-to-noise 30, 64 % to 56 %. Three things still rest on the old
names and say so in their own place: the twin control, the two rehearsals in `real_sample/`, and the superseded
"none of these" test 2 of `checks/extra_tests/`. `LABEL_FIX.md` lists them.

**Main limits.**

- The simulated samples come from the same model as the predictions, so real error rates will be higher. The stress test changes couplings, conformers and distances, but not artefacts, impurities or wrong peak lists.
- **The right structure must be among the candidates.** With it left out from the start, the present rule (0.99) accepted a wrong structure in 86 of 153 runs (56 %, eight cases that keep at least two candidates). A stricter rule asks for 0.999 after three more NOESY scans and adds a "none of these" candidate. It still accepted a wrong one in 42 of 153 (27 %), and it accepts the right structure less often when that is listed (75 % instead of 89 %). The stricter rule is a test and is not the default in `real_sample/`. The same rehearsal on four other compounds gives the same picture.
- An earlier and smaller test in `real_sample/README.md` gives 21 of 47. It reused spectra chosen with the right structure listed, so the two counts are not the same test.
- Stereochemistry is weak when the true ring shape is missing from the predictions. With more shapes per candidate, the default since 2026-12-25, the configuration is wrong in 3.4 % of samples at signal-to-noise 1000 and 4.0 % at 100, against 9.3 and 6.7 % before, and the price is more undecided samples (`checks/ring_shapes/`).
- **Taken as a whole chain**, with the ChefNMR2 list as it comes, the estimate is 66 % right and 15 % wrong structures at 0.99, or 56 % and 8 % under the stricter rule (`checks/confidence/`). It is an estimate, not a result: the two rates behind it come from different sets of molecules.
- The ranking of experiments is itself noisy: in nearly two of three decisions the best experiment leads by less than twice its standard error, so the loop finds the few good experiments rather than the single best one (`checks/confidence/ranking_noise/`). The update does not use the shortened set of draws that the ranking uses.
- **A single run is not reproducible to the last digit.** With a new set of parameter draws the log-odds of the true structure moves by about 1.3 nats in the median, 2 to 12 % of runs end on another outcome, and 8 % of the structures accepted at 0.99 are left undecided. The means over the ten cases move by less than their intervals (`checks/convergence/`).
- Relaxation during the selective TOCSY mixing is left out of the model. Putting it in changes the mean share of right structures by at most 1.1 points, upwards, so the approximation does not flatter the results (`checks/relaxation/`).
- Automatic ¹H assignment is right for only 64 % of proton groups. A wrong assignment that goes unnoticed gives about a third wrong structures at every signal-to-noise, so the loop averages over plausible assignments.

## Run it

```bash
python3.11 -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt      # Spynach from the fork used for these runs, github.com/teleanuflorin/spynach
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

cd examples
python ../loop/seltocsy.py                                                    # check of the forward model against Spynach
python ../loop/design_multi.py case_taxane004_stereo.json --out results/my_run        # taxane-004, TOCSY then NOESY
cd ..
cp -r chefnmr2_ten_cases/cases/SpecTeach-190 my_case && python chefnmr2_ten_cases/code/run_case.py my_case    # one ChefNMR2 case
```

The loop may add scans to an experiment it has already measured. All stored results were made before that, with every experiment measured at most once: add `--once` to repeat them (`loop/README.md`).

`run_case.py` overwrites `runs.json` in the folder it is given, so work on a copy.

- **Your own molecule:** `real_sample/README.md` goes from a peak list and ChefNMR2 candidates to the next experiment, and reads Bruker spectra. It has only been tested on synthetic files.
- **Rebuild a page:** `python viewers/source/protocol/export_case.py chefnmr2_ten_cases/cases/<id>` (or `taxane004`), then `python viewers/source/protocol/make_viewers.py`. This takes up to about 15 minutes per case. `node viewers/source/protocol/check_viewers.js` repeats the stored runs with the code inside the pages and compares the odds. A page's data holds the runs of one export, so old and new runs are never mixed in one page; `python viewers/source/protocol/add_assignment.py` adds the assignment to a data file exported before it existed, and a new export writes it already.
- **Large files:** the prediction libraries (`library.npz`, `fine.npz`) are not stored. The scripts rebuild them.

## How to cite

Cite the paper: Florin Teleanu, Kushal Seetharam, Haribabu Arthanari and Alexej Jerschow, "Beyond AI structure prediction:
Resolving ambiguity with an adaptive Bayesian loop of NMR experiments", arXiv:2612.48764 (2026),
<https://arxiv.org/abs/2612.48764>. [CITATION.cff](CITATION.cff) holds the same in machine-readable form, and this repository
can be cited by its address.

## Licence

The code is under the MIT licence ([LICENSE](LICENSE)). Data from others keep their own terms, and some of them are
share-alike: see [DATA_SOURCES.md](DATA_SOURCES.md), which lists every source and the exceptions.
