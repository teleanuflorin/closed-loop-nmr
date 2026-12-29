# Four extra tests on the ten ChefNMR2 cases

> **Old proton names.** These runs were made before the CH2 naming fault of [`LABEL_FIX.md`](../../LABEL_FIX.md) was corrected on 2026-12-29, and were not repeated. The ten-case runs in `chefnmr2_ten_cases/` were, so numbers taken from there no longer match the ones stored here to the last point.


All spectra are simulated. The rules were fixed before the runs in `PROTOCOL.md`; two rows added later are marked there and in the tables.
**Note, 2026-12-25:** test 2 ("none of these") below used a baseline fit that was later corrected. New numbers beside the old ones: `../right_structure_missing/README.md`.
Tests 1, 3 and 4 use exact integrals and are not affected. The ring shapes of test 1 were also revisited: `../ring_shapes/`.

`TABLES.md` has every table, mean and per case. "Right" and "wrong" count the constitution at the acceptance limit. The files of `../../chefnmr2_ten_cases` are unchanged.

## Results (mean of the ten cases, right / wrong / undecided in %)
**1. Stress, assignment known, SNR 1000 / 100.** As predicted 98.3/0.2/1.4 and 93.5/0.3/6.1. No single error of conformer, distance, ring shape or variable
coupling gives more than 1.2 % wrong structures. All vicinal couplings wrong by 3 Hz gives 2.9 and 3.2 % wrong, nearly all of it in NMRexp-480 (23 and 22 %),
which is decided by its aromatic couplings; that error is larger than real ones there. All errors together: 4.3 and 4.0 % wrong. With averaged assignments
(SNR 100) wrong rises from 1.1 to 6.2 %. **The weak point is stereochemistry:** if the true ring shape is missing from the predictions, the configuration is wrong in
11.0 % (SNR 1000) and 7.5 % (SNR 100), against 0.3 % as predicted.

**2. None of these.** Both SNR together.

| rule | right structure missing, 8 cases: wrong accepted | right structure listed, 10 cases: right accepted | wrong accepted |
|---|---|---|---|
| A, present (0.99) | 82 of 151 (54 %) | 159 of 192 (83 %) | 1 |
| C, N in the list, 0.99 | 54 (36 %) | 141 (73 %) | 1 |
| B, 0.999 after three more NOESY | 42 (28 %) | 124 (65 %) | 0 |
| D, both (main test) | 30 (20 %) | 117 (61 %) | 0 |

D cuts false acceptance from 54 to 20 % but does not remove it, and accepts fewer right structures. N itself reaches 0.9 in only 6 of the 151 runs: wrong candidates
are mostly close relatives of the right one and explain the spectra well. The prior of N (0.10 to 0.50) changes little (32 to 29 of 151). Where a single wrong
candidate is left (two cases), D accepts it in 1 of 40 runs, B in 21.

**3. Choice of experiments, assignment known, SNR 1000 / 100 / 30.** Adaptive: right 98.3 / 93.5 / 86.4 %, median 0.65 / 2.0 / 6.9 min (geometric mean over cases).
Random experiments with the same number of scans (the fair random row, added later): 97.7 / 85.1 / 73.4 %, 1.4 / 4.8 / 9.4 min. The two random choices set in advance
are far worse (55 to 66 % right), because they waste hours on long scans. A fixed TOCSY and NOESY set of equal time: 82.2 % at SNR 100 and 75.2 % at SNR 30. It needs 8 to 16
times the mean adaptive time to reach the adaptive share. At SNR 1000 even the shortest set takes about 5 min and gives 95.8 %.

**4. Assignment, SNR 1000 / 100 / 30.** Ignoring the uncertainty: 33.4 / 34.3 / 29.7 % wrong. Averaging over it: 1.5 / 1.1 / 0.2 % wrong and 93.5 / 87.1 / 79.0 % right.
More signal does not cure a wrong assignment.

## Files
- `PROTOCOL.md` rules, and what was added after seeing results
- `TABLES.md`, `simulated_runs_summary.csv` (tests 1, 3, 4: counts, configuration, times per case and condition)
- `results/` one line per simulated sample (`*.jsonl.gz`), test 2 in `none.jsonl`, its integrals in `none_spectra_integrals.tar.gz`
- `code/` `simulate.py` (tests 1, 3, 4), `none_of_these.py` (test 2), `tables.py`. The first two need `library.npz` from `run_case.py --all`, which is not stored because of its size.
  Run `simulate.py` with `assignment` before `policy`, which reads its output. `tables.py` also reads the stored results:
  `python code/tables.py results ../../chefnmr2_ten_cases/cases <out dir>`

## Limits
- Tests 1, 3 and 4 use integrals with a known scale. Only test 2 goes through Bruker files, free scale and outlier chance.
- The right assignment is always among the 40 averaged over. Artefacts, impurities, exchange and wrong peak lists are not tested.
- In test 2 the runs at SNR 1000 and 100 use the same 10 samples per case, so they are not independent. N was not tuned.
- Experiment ranking runs in single precision here. A check on 16 runs of NMRShiftDB2-064 gave the same experiments as before.
