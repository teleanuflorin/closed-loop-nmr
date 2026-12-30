# TOCSY then NOESY on a real sample

`real_sample.py` names the next selective 1D experiment, reads the spectrum you recorded, integrates it, and updates the odds of the ChefNMR2 candidates.
**Since 2026-12-25 the NOESY predictions use a larger set of 3D shapes by default.** To go back, see "3D shapes" below.
**Since 2026-12-30 the two protons of a CH2 group are named by geometry**, as in the rest of the repository ([`../LABEL_FIX.md`](../LABEL_FIX.md)).
A case file built before that date holds the old names: build it again with `make_case.py` before a real measurement. `make_case.py` stops if it
finds the old `gencase.py`. What the correction changes is tested in [`../checks/real_sample_names/`](../checks/real_sample_names/README.md): in 200
simulated samples it made no clear difference, but the old names mix two protons, so use the corrected program.

Every spectrum and its integrals stay in the session, so the evidence behind a decision can be followed line by line.

**Tested on synthetic Bruker spectra only.** No measured selective 1D spectrum was available. Treat the first real sample, best a known one, as a test.

## Steps
1. **Peak list and candidates.** Write a file like `example_sample.json`: 1H peaks (ppm, number of H, multiplicity), 13C shifts, candidates with ChefNMR2 votes.

       python make_case.py example_sample.json case.json

   It assigns the protons (40 plausible assignments per candidate), builds diastereomers and 3D shapes. Stereochemistry in the SMILES is ignored.
   The 4 diastereomers lowest in energy are kept. It warns when it leaves others out (`--max-iso` raises the number).
2. **Start** with the ordinary 1H spectrum of the same tube. Read the table it prints: a region marked `check` means that the peak list and the spectrum disagree.

       python real_sample.py init my_session case.json --h1 /data/sample/1 --mhz 600.13

3. **Loop.** The first `next` simulates all experiments (minutes on 4 cores), later calls take seconds.

       python real_sample.py next my_session
       python real_sample.py add  my_session /data/sample/12 --kind tocsy --ppm 7.19 --mix 80

   You need not record what `next` proposes. Any selected peak of the list and any mixing time work, those outside the menu take a little longer.
   `status` prints the odds again, `undo` takes the last spectrum out.

   `next` can also ask for more scans of an experiment you have already recorded, and says so. Record them as a new experiment and `add` it with the
   same `--kind`, `--ppm` and `--mix`. The recordings are averaged by their scans and count as one spectrum, `undo` takes only the last one out.
   A different receiver gain does not matter. `init ... --no-add-scans` gives the earlier rule, each experiment once, and sessions made before keep it.
4. **Stop** when it prints `Decided` (0.99), or `MISFIT`, or that no experiment helps any more.

Needs Python 3.11 with spynach, rdkit, scipy, lightgbm, and the folder `../chefnmr2_ten_cases/code`.

## 3D shapes
A badly predicted ring shape can favour a wrong stereoisomer. `make_case.py` therefore adds, for every candidate, all energy minima below 60 kJ/mol from a
longer search and 80 distorted shapes between them (`ring_shapes.py`). Half of the NOESY draws use the predicted conformers, a quarter each a minimum or a
distorted shape, 4000 draws instead of 1600. In simulations with a true shape that was not predicted, this lowered the wrong stereoisomers from 11.0 to 4.5 %
(signal-to-noise 1000) and from 7.5 to 4.2 % (100). The price is more undecided samples. Details: `../checks/ring_shapes/README.md`.

- **Old set for one session:** `real_sample.py init my_session case.json ... --shapes old`. The same case file works for both.
- **Old set in the case file:** `make_case.py sample.json case.json --shapes old`. This is also faster.
- Case files and sessions made before the change keep the old set and give the same odds as before. `init` prints which set is used.

## Spectra
- Bruker experiment folder with a processed spectrum (`pdata/1/1r`; `--procno` for another), or a two-column text export (ppm, intensity), or a table
  `ppm, integral, sigma` with one row per region. Text and tables carry no scan number, so they do not refine the signal-to-noise.
- Phase the spectrum and correct the baseline first. Keep signs: NOEs of small molecules are opposite to the selected peak. No magnitude mode.
- Reference all spectra like the peak list, or give the shift once with `init --offset`. 0.06 ppm off is enough to ruin the integrals.
- Use sequences with a zero-quantum filter. Antiphase zero-quantum signals are not modelled.
- `--bw` is the width of the selective pulse (default 30 Hz, full width at half height). `--skip` takes solvent and impurity lines, `--mask` regions to ignore.
- Regions that are probably OH or NH are left out automatically, because exchange is not modelled. `init` lists them.

## What a real spectrum needs beyond the simulated study
- **Scale.** Receiver gain and losses are unknown, so one free factor per spectrum is averaged over (lognormal, sigma 1).
- **Noise** comes from integrals over signal-free windows, so what is left of the baseline counts as noise. The error of bridging the baseline under signals is added.
- **Outliers.** Every spectrum has a 5 % chance to mislead. One spectrum alone can therefore hardly settle the question.
- **Misfit.** `fit` is the share of simulated spectra as unlikely as the measured one. At 0.005 or below it prints `MISFIT`, and the odds should not be used.

## Test results
`test_recordings.py` checks the averaging of several recordings and `undo`. The results below were made with each experiment recorded at most once
(`--once`). Adding scans has only been tried on three samples here, to check that it runs.

`test_real_sample.py` writes samples of known structure as Bruker folders (random gain, sign, baseline roll, noise, reference error of
0.002 ppm, unknown assignment) and lets the loop run, up to 12 experiments. The ten ambiguous ChefNMR2 cases, true structure rotated through the candidates.
SNR = signal-to-noise of one H in one scan. "Structure" counts the constitution; stereochemistry in brackets.

| program | SNR | samples | right | undecided or stopped | wrong |
|---|---|---|---|---|---|
| **present** (new baseline fit, larger shape set) | 1000 | 58 | 56 (56) | 2 (2) | 0 (0) |
| **present** | 100 | 38 | 35 (28) | 3 (10) | 0 (0) |
| old baseline fit, larger shape set | 1000 | 55 | 48 (45) | 7 (10) | 0 (0) |
| old baseline fit, larger shape set | 100 | 37 | 30 (23) | 7 (14) | 0 (0) |
| old baseline fit, old shape set | 1000 | 58 | 50 (43) | 7 (14) | 1 (1) |
| old baseline fit, old shape set | 100 | 38 | 33 (28) | 5 (10) | 0 (0) |

The rest up to 60 and 40 could not be finished, because the sample had no C-H proton at a peak the loop selected. No false `MISFIT` in 564 spectra with the present program.

**CH2 proton names, corrected 2026-12-30.** The table above was made with the old names, in samples that carried the same old names, so the
mix-up could not show in it. The corrected program was tested against the old one on samples made with the correct names, 200 per
signal-to-noise: no difference outside the noise of the test. Details and the raw runs: `../checks/real_sample_names/`.

**Baseline fit, corrected 2026-12-25.** The old fit (a cubic) left a curved rest. In a crowded region without signal-free points, for example 1 to 2.5 ppm of
caryophyllene, it moved all integrals the same way, by about 0.025 protons, which is as large as many NOEs. This caused false `MISFIT` warnings and undecided samples.
The new fit chooses the polynomial order that best bridges such regions, and adds the error of the bridge to the noise. Caryophyllene, 20 simulated runs with
the right structure listed: 12 false warnings in the rehearsal with the old fit, 3 with the new one, all at SNR 100. Stereochemistry was wrong in 2 of the 20 (old shape set).

Replays of the spectra of 59 finished samples at SNR 1000 (`test_failures.py`), present program:

| what is wrong | noticed | no decision | not noticed |
|---|---|---|---|
| right structure missing, eight cases with 3 or 4 structures | 18 | 8 | 21 of 47: a wrong structure was decided (old fit: 23 of 47) |
| right structure missing, two cases with 2 structures | 6 | - | 6 of 12: no misfit, but only one structure was left, so nothing was decided |
| every spectrum referenced 0.06 ppm off | 59 | 0 | 0 |

The last row relies on a new check: a spectrum with more than 30 % of its signal just outside the regions is refused. Without it, the new fit let 7 of 59 pass.

The replays reuse the spectra that the loop chose while the right structure was still a candidate, and end with the last of them. A loop without the right
structure would choose other experiments and could go on, so these are not rates for real use. A test where the loop chooses its own experiments without the right
structure accepted a wrong one in 85 of 152 runs, and in 38 of 152 with the stricter rule (`../checks/right_structure_missing/`, and `../checks/extra_tests/` test 2). Files: `test_results/new_baseline_fit/` (present),
`test_results/larger_shape_set/` and `test_results/` (earlier programs), one line per sample.

Text exports and integral tables give the same odds as the Bruker files (difference below 1e-7, for experiments recorded once. A table does not say how much of its
noise is left of the baseline, so averaged tables can differ by about 0.01). The Bruker reader agrees with nmrglue on every point.

## Limits
- **A missing right structure often goes unnoticed**, see the table. The stricter rule of `../checks/extra_tests/` lowers the rate but does not remove it. A decision means "best of the candidates given", not "proven". Look at the
  integrals, and keep all candidates ChefNMR2 proposes.
- **Baselines were simulated** as smooth curves of three kinds. Sharper distortions, for example near the solvent, were not tested. Correct the baseline first.
- Predictions put the whole intensity of a peak into its region. Wide multiplets lose 2 to 7 % of it to the neighbourhood, which is not modelled.
- The right 1H assignment may be missing from the 40. In the tests it was always among them.
- The test samples come from the same physical model as the predictions. Artefacts, impurities and exchange were not tested.
- The choice of the next experiment assumes a known scale, so the expected information is slightly optimistic.

## Rehearsals before a real measurement
- `four_compound_rehearsal/` humulene, caryophyllene, limonin and isopimpinellin, with the present program.
- `zerumbone_rehearsal/` the first one, provisional: older baseline fit and older shape set.

Both were run with the old CH2 proton names, and their case files still hold them. Build the case again with the present `make_case.py` before measuring.

Shift table: nmrshiftdb2 (nmrshiftdb2 Database License).
