# Rules for the four extra tests, fixed before any run (2026-12-24, 15:37 UTC)

Common to all: the ten cases, candidates, priors, prediction libraries, noise, scan costs, stop rules (0.99, at most 4 TOCSY, no new experiment after 1 h)
and the 50 simulated samples per constitution of `../../chefnmr2_ten_cases`, unchanged. "Right" and "wrong" count the constitution, as in the main text.
The configuration is counted separately. All results are reported, whichever way they come out. Anything changed after seeing results is listed at the end.

## 1. Stress test
Only the simulated samples change. Predictions stay as they are.

| row | the sample |
|---|---|
| J | every vicinal coupling (also methyl, aromatic, olefinic) has an error of sigma 3 Hz. Same rule as for taxane-004. For methyl and ortho couplings this is harsher than reality |
| conformer | the molecule sits in one single predicted conformer other than the best one. With only one predicted conformer: the next higher shape |
| distance | NOE distance error (r^-6) and correlation time doubled |
| shape, included | the molecule sits in one shape 12 to 60 kJ/mol above the best. These shapes are among the 25 % extra shapes in the predictions, as for taxane-004. If there is none: any shape other than the best |
| shape, not included | same, but every second extra shape is taken out of the predictions of all candidates, and samples use only those taken out |
| all | J, conformer and distance errors together |

Assignment known at SNR 1000, 100 and 30; averaged over assignments (sample has another plausible assignment) at SNR 100.

## 2. "None of these"
Loop for measured spectra (`../../real_sample`): Bruker files written and read back, free scale, 5 % outlier chance, MISFIT at 0.005, at most 12 spectra.
10 new samples per case, true constitution rotated, SNR 1000 and 100, each run twice: right structure listed, and right constitution taken out *before* the
loop starts (the loop chooses its own experiments, unlike the earlier replays).

- After the loop, if the best constitution has at least 0.99 without MISFIT: three more NOESY scans fixed in advance, 400 ms, 32 scans, peaks not yet selected by
  NOESY first, then from high to low ppm.
- **N, "none of these"**, gets a prior of 0.25: the reported structure was absent from the ChefNMR2 list in 17 of our 67 screened molecules. Also shown: 0.10 and 0.50.
- N predicts each region on its own: half the weight on what all candidates together predict for that region, half on what they predict for any other region
  (per proton). So N allows the usual intensities, but no pattern that ties regions or spectra together. It gets the same free scale and outlier chance.
- N does not take part in choosing experiments.

| rule | accept a constitution when |
|---|---|
| A, present | at least 0.99 at the end of the loop, no MISFIT |
| B, zerumbone plan | at least 0.999 after the three extra scans, no MISFIT |
| C | 0.99 at the end of the loop with N in the list, no MISFIT |
| **D, main test** | at least 0.999 after the three extra scans with N in the list, no MISFIT |

"Noticed" = MISFIT or N at least 0.9. NMRShiftDB2-289 and SpecTeach-190 have one candidate left when the right one is taken out. Nothing can be decided
between candidates there, so rules A and B are not meaningful and the two are reported apart.

## 3. Is choosing adaptively worth it?
Same samples, same update, same stop rules. Assignment known and averaged, SNR 1000, 100, 30.

- **adaptive**: largest expected information per minute (the loop).
- **random experiment**: a random experiment of the stage (TOCSY, then NOESY), with the best number of scans for it.
- **random experiment and scans**: also a random number of scans from the menu, as in the present SI table.
- **fixed set**: one TOCSY (80 ms) and one NOESY (400 ms) on every peak of the menu, equal scans, all analysed together at the end. Total time = the mean time of the
  adaptive runs of that case and SNR, and 2, 4, 8, 16 times that. Two scans each is the minimum. Where that alone takes longer, the set gets the longer time.

## 4. Assignment
"Ignored" and "averaged" also at SNR 1000 and 30, 50 samples per constitution, as before at 100.

## Changes after seeing results
- Added after the first case (NMRexp-480, where row J gave 22 to 28 % wrong): a row "J, variable ones", in which only couplings that really vary by several Hz are
  wrong by sigma 3 Hz (vicinal between CH and CH2, CH to =CH, =CH to =CH). Ortho and methyl couplings, known to about 1 Hz for every molecule, keep their normal
  spread. Row J stays in the tables.
- Added after the first four cases of test 3: "random experiment, typical scans", a random experiment with the median number of scans that the adaptive loop used
  for that kind, case and SNR (known assignment). The "best number of scans" of an experiment that tells nothing is often the largest, so the
  first random row wastes time in a way no spectroscopist would. The new row is the fair one.
