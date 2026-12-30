# How far the numbers can be trusted

> **Corrected proton names, 2026-12-29/30** ([`LABEL_FIX.md`](../../LABEL_FIX.md)). The calibration, the intervals and the fixed-set comparison are read again from
> the corrected runs, and the ranking was replayed on them (262 decisions instead of 260). All conclusions hold.


The checks added for the paper's section on confidence. All of them reuse the stored runs of `../../chefnmr2_ten_cases/`
and `../right_structure_missing/`; no new spectra were simulated. Everything here is simulated data.

## What is here
- `calibration_data.json` and `figS_calibration.py`: the probability the loop states against the share of runs in which it
  was right, for the final state of all 14,850 runs. Structures accepted at 0.99 were right in 99.7 % of runs with a known
  assignment and 98.6 % with averaged assignments, so the loop is mildly overconfident. With the assignment uncertainty
  ignored, a stated probability means nothing: 63 % of accepted structures were right.
- `fig4_intervals.json` and `fig4_with_intervals.py`: the two kinds of interval for every mean over the ten cases, the error
  from the number of samples (at most 2.3 points) and the much wider interval from resampling the ten cases.
- `tradeoff_snr100.json` and `fig5_tradeoff.py`: the loop against a fixed set of experiments of the same spectrometer time.
- `ranking_noise/`: how much of the ranking of experiments is noise. `ester_eig.py` and `ester_seeds.py` for the worked
  example, `rebuild_libraries.py` and `replay_decisions.py` for the replayed decisions of the ten cases,
  `ranking_noise_all_steps.csv` for the result of every one (262 decisions).

## What it says about the ranking
The standard error of the leading expected information was 7.6 % in the median, and in nearly two of three decisions (63 %)
the lead over the second experiment was less than twice that. It costs little, because experiments that cannot be told apart
are nearly equally good: the chosen experiment gave 3.3 % fewer bits per minute than the best (12 % where less than 0.1 bit
was left to gain), against 64 % for an experiment drawn at random, and in the median only 2 of 26 experiments are within 10 %
of the best. So the loop finds the few good experiments rather than the single most informative one. After a first TOCSY the
gain of the next TOCSY is overestimated by about half as much again, and those steps reach 77 % of the best rate (23 % lost),
because the ranking uses 60 to 300 of the 1,000 to 1,600 draws. The noise of the ranking does not enter the update, which always uses
all draws; the probabilities have a sampling error of their own, measured in `../convergence/`.

**Reading `ranking_noise/ranking_noise_all_steps.csv`.** `fullK_pick_rel` is the rate of the chosen experiment judged with all draws,
as a share of the best. Three of its 262 values are negative, because an experiment judged with all draws can have a negative
estimated gain; the largest is −34. The shares quoted above count such a value as zero, which is why the 73 later TOCSY steps give
77 % rather than the 28 % of a plain mean.

Set `SBD` to the repository root if you run a script from elsewhere, and `EIG` to the folder with the rebuilt libraries.
