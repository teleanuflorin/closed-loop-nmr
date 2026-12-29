# How far the numbers can be trusted

> **Old proton names.** These runs were made before the CH2 naming fault of [`LABEL_FIX.md`](../../LABEL_FIX.md) was corrected on 2026-12-29, and were not repeated. The ten-case runs in `chefnmr2_ten_cases/` were, so numbers taken from there no longer match the ones stored here to the last point.


The checks added for the paper's section on confidence. All of them reuse the stored runs of `../../chefnmr2_ten_cases/`
and `../right_structure_missing/`; no new spectra were simulated. Everything here is simulated data.

## What is here
- `calibration_data.json` and `figS_calibration.py`: the probability the loop states against the share of runs in which it
  was right, for the final state of all 14,850 runs. Structures accepted at 0.99 were right in 99.8 % of runs with a known
  assignment and 98.8 % with averaged assignments, so the loop is mildly overconfident. With the assignment uncertainty
  ignored, a stated probability means nothing: 63 % of accepted structures were right.
- `fig4_intervals.json` and `fig4_with_intervals.py`: the two kinds of interval for every mean over the ten cases, the error
  from the number of samples (at most 2.3 points) and the much wider interval from resampling the ten cases.
- `tradeoff_snr100.json` and `fig5_tradeoff.py`: the loop against a fixed set of experiments of the same spectrometer time.
- `ranking_noise/`: how much of the ranking of experiments is noise. `ester_eig.py` and `ester_seeds.py` for the worked
  example, `rebuild_libraries.py` and `replay_decisions.py` for 260 replayed decisions of the ten cases,
  `ranking_noise_all_steps.csv` for the result of every one.

## What it says about the ranking
The standard error of the leading expected information was 7.5 % in the median, and in two of three decisions the lead over
the second experiment was less than twice that. It costs little, because experiments that cannot be told apart are nearly
equally good: the chosen experiment gave 2.8 % fewer bits per minute than the best, against 64 % for an experiment drawn at
random. So the loop finds the few good experiments rather than the single most informative one. After a first TOCSY the gain
of the next TOCSY is overestimated about twofold, because the ranking uses 60 to 300 of the 1,000 to 1,600 draws. The
probabilities are not affected: the update always uses all draws.

Set `SBD` to the repository root if you run a script from elsewhere, and `EIG` to the folder with the rebuilt libraries.
