# How much of a result is the finite number of parameter draws?

A reviewer asked whether the stated probabilities are a property of the data or of the few hundred to few thousand draws of
the unknown parameters (couplings, distances, correlation time, shifts) that the loop uses. Answer: **the conclusions of the
paper hold, but a single run is not reproducible to the last digit.** Simulated data only, all ten cases, corrected proton
names ([`LABEL_FIX.md`](../../LABEL_FIX.md)).

## What was done
1. **Replay** (`code/replay.py`, results in `results/replay/`). The stored measurements of 1,050 runs (assignment known,
   samples of the reported structure) are updated again with five independent sets of draws. Same data, same experiments,
   only the draws change. Library 0 repeats the published study and reproduces it.
2. **Rerun of the whole loop** with new draws, so that the experiments are chosen again as well: with the assignment known
   (`code/rerun.py`, `results/known/`, and `results/known0/` which repeats the stored draws as a control) and with the
   assignment averaged over 40 plausible ones (`code/rerun_averaged.py`, `results/averaged/`, control `results/averaged0/`).
3. The three comparisons (`code/an2.py`, `code/loopcmp.py`, `code/avgcmp.py`) write `comparison.txt`; `code/*.log` are the
   logs of the runs themselves.

## What it says
- **Single runs move.** The log-odds of the true structure against its best rival has a standard deviation of 1.3 nats in the
  median over the replayed runs, and 59 % of runs are above 1 nat. The reviewer's suggested limit was 1 nat, so this is the
  one point where the paper's numbers are weaker than asked.
- **A verdict at 0.99 survives in most runs but not in all:** 7.9 % of the runs accepted with the published draws are
  undecided with another set. Of 1,050 replayed runs, the share right is 87.2 % with the published draws and 80.7 to 82.6 %
  with the four new ones; the share wrong stays at or below 0.2 %.
- **The means that the paper quotes barely move.** Assignment known, right structure: 97.8 / 93.0 / 85.2 % becomes
  97.8 / 92.8 / 85.8 % at SNR 1000 / 100 / 30, and wrong stays at or below 0.5 %. Averaged assignments: 93.2 / 87.2 / 79.5 %
  becomes 92.6 / 87.2 / 78.6 %, wrong 1.6 / 1.5 / 0.5 % becomes 1.5 / 1.3 / 0.3 %. Every one of these changes has a 95 %
  interval (cases resampled) that contains zero. Median times change by less than 5 %.
- **Which runs change.** 2 to 6 % of the runs with a known assignment and 9 to 12 % with averaged assignments end on another
  outcome, and the two draws accept a different structure in up to 1.7 % of runs. The effective number of draws behind a
  TOCSY decision is small (median 52, below 10 in 31 % of the decisions), which is where the spread comes from.
- **One case is worth naming:** NMRShiftDB2-064 with averaged assignments ends on another outcome in 32 to 38 % of runs.
  Its candidates differ in one ring, and the averaging over assignments leaves little signal.

## Limits
The new draws are new seeds of the same prediction model, so this measures the Monte Carlo error, not an error of the model
itself. Run the scripts from the repository root, or set `SBD` to it; each library of the full rerun takes a few core-days.
