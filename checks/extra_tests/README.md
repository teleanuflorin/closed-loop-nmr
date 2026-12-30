# Four extra tests on the ten ChefNMR2 cases

> **Corrected proton names, 2026-12-29/30.** Tests 1 and 3 were repeated with the corrected CH2 names ([`LABEL_FIX.md`](../../LABEL_FIX.md)), with the same
> samples, seeds and rules; test 4 now comes from the corrected runs in `chefnmr2_ten_cases/` themselves, which cover every mode and signal-to-noise, so the
> separate `results/assignment.jsonl.gz` was dropped. **Test 2 below was not repeated**; its successor with the corrected baseline fit was, in
> `../right_structure_missing/`.


All spectra are simulated. The rules were fixed before the runs in `PROTOCOL.md`; two rows added later are marked there and in the tables.
**Note, 2026-12-25:** test 2 ("none of these") below used a baseline fit that was later corrected. New numbers beside the old ones: `../right_structure_missing/README.md`.
Tests 1, 3 and 4 use exact integrals and are not affected. The ring shapes of test 1 were also revisited: `../ring_shapes/`.

`TABLES.md` has every table, mean and per case. "Right" and "wrong" count the constitution at the acceptance limit. The files of `../../chefnmr2_ten_cases` are unchanged.

## Results (mean of the ten cases, right / wrong / undecided in %)
**1. Stress, assignment known, SNR 1000 / 100.** As predicted 97.8/0.3/1.9 and 93.0/0.5/6.5. No single error of conformer, distance, ring shape or variable
coupling gives more than 1.6 % wrong structures. All vicinal couplings wrong by 3 Hz gives 3.0 and 3.0 % wrong, nearly all of it in NMRexp-480 (23 and 22 %),
which is decided by its aromatic couplings; that error is larger than real ones there. All errors together: 4.7 and 4.0 % wrong. With averaged assignments
(SNR 100) wrong rises from 1.5 to 6.2 %. **The weak point is stereochemistry:** if the true ring shape is missing from the predictions, the configuration is wrong in
9.3 % (SNR 1000) and 6.7 % (SNR 100), against 0.5 % as predicted.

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

**3. Choice of experiments, assignment known, SNR 1000 / 100 / 30.** Adaptive: right 97.8 / 93.0 / 85.2 %, median 0.66 / 1.9 / 6.9 min (geometric mean over cases).
Random experiments with the same number of scans (the fair random row, added later): 96.9 / 86.1 / 75.6 %, 1.4 / 4.7 / 10.2 min. The two random choices set in advance
are far worse (55 to 66 % right), because they waste hours on long scans. A fixed TOCSY and NOESY set of equal time: 82.1 % at SNR 100 and 75.0 % at SNR 30. It needs 8 to 16
times the mean adaptive time to reach the adaptive share at SNR 100, and 8 times at SNR 30. At SNR 1000 even the shortest set takes about 5 min and gives 95.0 %.

**4. Assignment, SNR 1000 / 100 / 30.** Ignoring the uncertainty: 33.6 / 33.2 / 29.2 % wrong. Averaging over it: 1.6 / 1.5 / 0.5 % wrong and 93.2 / 87.2 / 79.5 % right.
More signal does not cure a wrong assignment.

## Files
- `PROTOCOL.md` rules, and what was added after seeing results
- `TABLES.md`, `simulated_runs_summary.csv` (tests 1, 3, 4: counts, configuration, times per case and condition)
- `results/` one line per simulated sample (`*.jsonl.gz`), test 2 in `none.jsonl`, its integrals in `none_spectra_integrals.tar.gz`. Test 4 has no file of its own:
  it is read from the runs of `../../chefnmr2_ten_cases/cases/<case>/runs.json`
- `code/` `simulate.py` (tests 1, 3, 4), `none_of_these.py` (test 2), `tables.py`. The first two need `library.npz` from `run_case.py --all`, which is not stored because of its size.
  Run `simulate.py` with `assignment` before `policy`, which reads its output. `tables.py` also reads the stored results:
  `python code/tables.py results ../../chefnmr2_ten_cases/cases <out dir>`

## Limits
- Tests 1, 3 and 4 use integrals with a known scale. Only test 2 goes through Bruker files, free scale and outlier chance.
- The right assignment is always among the 40 averaged over. Artefacts, impurities, exchange and wrong peak lists are not tested.
- In test 2 the runs at SNR 1000 and 100 use the same 10 samples per case, so they are not independent. N was not tuned.
- Experiment ranking runs in single precision here. A check on 16 runs of NMRShiftDB2-064 gave the same experiments as before.
