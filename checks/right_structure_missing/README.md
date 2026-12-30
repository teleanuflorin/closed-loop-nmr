# "None of these" test, repeated with the corrected baseline fit

> **Repeated with the corrected CH2 names, 2026-12-29** ([`LABEL_FIX.md`](../../LABEL_FIX.md)): same code, samples and seeds; with the old names 8 of 8 repeated runs
> came out identical, so only the names differ. `none_new_baseline.jsonl.gz` holds the corrected runs. The conclusions hold and no change is outside its 95 % range;
> one thing is new: the strict rules now accept a wrong structure in 2 of 194 runs with the right structure listed (before 0 of 192), both NMRShiftDB2-064.

2026-12-25. Simulated. Same rules (`../extra_tests/PROTOCOL.md`, test 2), samples, seeds, candidates and predictions (old shape set). Only `spectra.py`, which
corrects the baseline and integrates the spectra, was changed. Before the change, 8 of the old runs were repeated and came out identical.
The old numbers are those of `../extra_tests` and of the preprint.

## Numbers quoted in the preprint
| | old fit | new fit | new fit, corrected names |
|---|---|---|---|
| right structure missing, a wrong one accepted, present rule (A) | 54 % (82 of 151) | 56 % (85 of 152) | **56 %** (86 of 153) |
| right structure missing, a wrong one accepted, strict rule with "none of these" (D) | 20 % (30 of 151) | 25 % (38 of 152) | **27 %** (42 of 153) |
| right structure missing, a wrong one accepted, strict rule without it (B) | 28 % | 27 % (41 of 152) | **31 %** (48 of 153) |
| right structure listed and accepted, present rule (A) | 83 % (159 of 192) | 88 % (168 of 192) | **89 %** (172 of 194) |
| right structure listed and accepted, strict rule (D) | 61 % (117 of 192) | 76 % (145 of 192) | **75 %** (145 of 194) |
| replays at SNR 1000 with the right structure removed, a wrong one decided | 23 of 47 | **21 of 47** (this one also with the larger shape set) | not repeated |

- Changes of the baseline fit, with 95 % intervals (samples resampled): A missing +1 point (-5 to +8), D missing +5 (-1 to +12), A listed +5 (+1 to +9), D listed +15 (+8 to +21).
- Changes of the names, same method: A missing 0 points (-7 to +7), B missing +4 (-3 to +11), C missing +1 (-5 to +8), D missing +3 (-3 to +9).
- The strict rule still halves the false acceptances, and now costs 14 points of right acceptances instead of 22.
- **"None of these" itself adds little.** The same strict rule without it (B) accepts a wrong structure in 31 % and the right one in 75 %. With it: 27 % and 75 %.
  With the old fit the difference looked larger (28 against 20 %).
- Whole chain (17 of 67 lists lack the structure): rule A 66 % right and 15 % wrong, rule D 56 % and 8 %; 19 % and 12 % of the accepted answers are wrong.
  13 of 400 runs are left out (empty peak list), where the paper left out 16.

## All results, number of runs
The two columns compare the old proton names with the corrected ones, both with the corrected baseline fit. `compare_none.py <old runs> <new runs> <out.md>` writes
this table; only the corrected runs are stored here (`none_new_baseline.jsonl.gz`), the ones with the old names are in Git history at commit `eb16476`.
`spectra_integrals.tar.gz` holds the integrated spectra of these runs.

| list, SNR | rule | names | right accepted | wrong accepted | N at least 0.9 | MISFIT or refused | undecided | runs |
|---|---|---|---|---|---|---|---|---|
| listed, 1000 | A, present (0.99) | old names | 89 | 1 | 0 | 5 | 1 | 96 |
| listed, 1000 | A, present (0.99) | corrected | 91 | 1 | 0 | 5 | 1 | 98 |
| listed, 1000 | B, 0.999 after three more NOESY | old names | 80 | 0 | 0 | 7 | 9 | 96 |
| listed, 1000 | B, 0.999 after three more NOESY | corrected | 81 | 1 | 0 | 6 | 10 | 98 |
| listed, 1000 | C, N 0.25 in the list, 0.99 | old names | 79 | 1 | 0 | 5 | 11 | 96 |
| listed, 1000 | C, N 0.25 in the list, 0.99 | corrected | 82 | 1 | 0 | 5 | 10 | 98 |
| listed, 1000 | D, N 0.25, 0.999 after three more NOESY | old names | 81 | 0 | 0 | 7 | 8 | 96 |
| listed, 1000 | D, N 0.25, 0.999 after three more NOESY | corrected | 81 | 1 | 0 | 6 | 10 | 98 |
| listed, 100 | A, present (0.99) | old names | 79 | 0 | 0 | 4 | 13 | 96 |
| listed, 100 | A, present (0.99) | corrected | 81 | 2 | 0 | 4 | 9 | 96 |
| listed, 100 | B, 0.999 after three more NOESY | old names | 64 | 0 | 0 | 4 | 28 | 96 |
| listed, 100 | B, 0.999 after three more NOESY | corrected | 64 | 1 | 0 | 4 | 27 | 96 |
| listed, 100 | C, N 0.25 in the list, 0.99 | old names | 69 | 0 | 0 | 4 | 23 | 96 |
| listed, 100 | C, N 0.25 in the list, 0.99 | corrected | 77 | 2 | 0 | 4 | 13 | 96 |
| listed, 100 | D, N 0.25, 0.999 after three more NOESY | old names | 64 | 0 | 0 | 4 | 28 | 96 |
| listed, 100 | D, N 0.25, 0.999 after three more NOESY | corrected | 64 | 1 | 0 | 4 | 27 | 96 |
| missing, 1000 | A, present (0.99) | old names | 0 | 42 | 0 | 27 | 7 | 76 |
| missing, 1000 | A, present (0.99) | corrected | 0 | 45 | 0 | 29 | 3 | 77 |
| missing, 1000 | B, 0.999 after three more NOESY | old names | 0 | 21 | 0 | 29 | 26 | 76 |
| missing, 1000 | B, 0.999 after three more NOESY | corrected | 0 | 22 | 0 | 30 | 25 | 77 |
| missing, 1000 | C, N 0.25 in the list, 0.99 | old names | 0 | 22 | 3 | 27 | 24 | 76 |
| missing, 1000 | C, N 0.25 in the list, 0.99 | corrected | 0 | 25 | 4 | 29 | 19 | 77 |
| missing, 1000 | D, N 0.25, 0.999 after three more NOESY | old names | 0 | 20 | 3 | 29 | 24 | 76 |
| missing, 1000 | D, N 0.25, 0.999 after three more NOESY | corrected | 0 | 19 | 4 | 30 | 24 | 77 |
| missing, 100 | A, present (0.99) | old names | 0 | 43 | 0 | 19 | 14 | 76 |
| missing, 100 | A, present (0.99) | corrected | 0 | 41 | 0 | 20 | 15 | 76 |
| missing, 100 | B, 0.999 after three more NOESY | old names | 0 | 20 | 0 | 23 | 33 | 76 |
| missing, 100 | B, 0.999 after three more NOESY | corrected | 0 | 26 | 0 | 21 | 29 | 76 |
| missing, 100 | C, N 0.25 in the list, 0.99 | old names | 0 | 29 | 0 | 19 | 28 | 76 |
| missing, 100 | C, N 0.25 in the list, 0.99 | corrected | 0 | 28 | 2 | 20 | 26 | 76 |
| missing, 100 | D, N 0.25, 0.999 after three more NOESY | old names | 0 | 18 | 0 | 23 | 35 | 76 |
| missing, 100 | D, N 0.25, 0.999 after three more NOESY | corrected | 0 | 23 | 2 | 21 | 30 | 76 |

Both SNR together, in %:

| list | rule | right accepted, old names / corrected | wrong accepted, old names / corrected | MISFIT or refused, old names / corrected | runs, old names / corrected |
|---|---|---|---|---|---|
| listed | A, present (0.99) | 88 / 89 | 1 / 2 | 5 / 5 | 192 / 194 |
| listed | B, 0.999 after three more NOESY | 75 / 75 | 0 / 1 | 6 / 5 | 192 / 194 |
| listed | C, N 0.25 in the list, 0.99 | 77 / 82 | 1 / 2 | 5 / 5 | 192 / 194 |
| listed | D, N 0.25, 0.999 after three more NOESY | 76 / 75 | 0 / 1 | 6 / 5 | 192 / 194 |
| missing | A, present (0.99) | 0 / 0 | 56 / 56 | 30 / 32 | 152 / 153 |
| missing | B, 0.999 after three more NOESY | 0 / 0 | 27 / 31 | 34 / 33 | 152 / 153 |
| missing | C, N 0.25 in the list, 0.99 | 0 / 0 | 34 / 35 | 30 / 32 | 152 / 153 |
| missing | D, N 0.25, 0.999 after three more NOESY | 0 / 0 | 25 / 27 | 34 / 33 | 152 / 153 |
