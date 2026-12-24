# TOCSY then NOESY on a real sample

`real_sample.py` names the next selective 1D experiment, reads the spectrum you recorded, integrates it, and updates the odds of the ChefNMR2 candidates.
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
4. **Stop** when it prints `Decided` (0.99), or `MISFIT`, or that no experiment helps any more.

Needs Python 3.11 with spynach, rdkit, scipy, lightgbm, and the folder `../chefnmr2_ten_cases/code`.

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
- **Noise** comes from integrals over signal-free windows, so what is left of the baseline counts as noise.
- **Outliers.** Every spectrum has a 5 % chance to mislead. One spectrum alone can therefore hardly settle the question.
- **Misfit.** `fit` is the share of simulated spectra as unlikely as the measured one. At 0.005 or below it prints `MISFIT`, and the odds should not be used.

## Test results
`test_real_sample.py` writes samples of known structure as Bruker folders (random gain, sign, baseline roll, noise, reference error of
0.002 ppm, unknown assignment) and lets the loop run, up to 12 experiments.

The ten ambiguous ChefNMR2 cases, true structure rotated through the candidates. "Structure" counts the constitution; stereochemistry in brackets.

| signal-to-noise, one H in one scan | samples | right | undecided or stopped | wrong |
|---|---|---|---|---|
| 1000 | 58 | 50 (43) | 7 (14) | 1 (1) |
| 100 | 38 | 33 (28) | 5 (10) | 0 (0) |

Two more samples per row could not be tested, because the sample had no C-H proton at a peak the loop selected. The wrong one is NMRShiftDB2-247, decided at 0.994
between two structures with the same spin systems. One of 681 spectra gave a false `MISFIT`. At signal-to-noise 1000 the threshold was 0.01 during the
run, and three samples were stopped by it; at the present 0.005 they would have continued.

Replays of the spectra of 59 finished samples at 1000 (`test_failures.py`):

| what is wrong | noticed | no decision | not noticed |
|---|---|---|---|
| right structure missing, eight cases with 3 or 4 structures | 14 | 10 | 23 of 47: a wrong structure was decided |
| right structure missing, two cases with 2 structures | 7 | - | 5 of 12: no misfit, but only one structure was left, so nothing was decided |
| every spectrum referenced 0.06 ppm off | 57 | 2 | 0 |

The replays reuse the spectra that the loop chose while the right structure was still a candidate, and end with the last of them. A loop without the right
structure would choose other experiments and could go on, so these are not rates for real use. A later test lets the loop choose its own experiments without the right
structure: a wrong structure was accepted in 82 of 151 runs, and in 30 of 151 with a stricter rule (`../ten_case_extra_tests/`, test 2). Files: `test_results/` (one line per sample).

Text exports and integral tables give the same odds as the Bruker files (difference below 1e-7). The Bruker reader agrees with nmrglue on every point.

## Limits
- **A missing right structure often goes unnoticed**, see the table. The stricter rule of `../ten_case_extra_tests/` lowers the rate but does not remove it. A decision means "best of the candidates given", not "proven". Look at the
  integrals, and keep all candidates ChefNMR2 proposes.
- The right 1H assignment may be missing from the 40. In the tests it was always among them.
- The test samples come from the same physical model as the predictions. Artefacts, impurities and exchange were not tested.
- The choice of the next experiment assumes a known scale, so the expected information is slightly optimistic.

Shift table: nmrshiftdb2 (nmrshiftdb2 Database License).
