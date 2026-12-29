# "None of these" test, repeated with the corrected baseline fit

> **Old proton names.** These runs were made before the CH2 naming fault of [`LABEL_FIX.md`](../../LABEL_FIX.md) was corrected on 2026-12-29, and were not repeated. The ten-case runs in `chefnmr2_ten_cases/` were, so numbers taken from there no longer match the ones stored here to the last point.


2026-12-25. Simulated. Same rules (`../extra_tests/PROTOCOL.md`, test 2), samples, seeds, candidates and predictions (old shape set). Only `spectra.py`, which
corrects the baseline and integrates the spectra, was changed. Before the change, 8 of the old runs were repeated and came out identical.
The old numbers are those of `../extra_tests` and of the preprint.

## Numbers quoted in the preprint
| | old | new |
|---|---|---|
| right structure missing, a wrong one accepted, present rule (A) | 54 % (82 of 151) | **56 %** (85 of 152) |
| right structure missing, a wrong one accepted, strict rule with "none of these" (D) | 20 % (30 of 151) | **25 %** (38 of 152) |
| right structure listed and accepted, present rule (A) | 83 % (159 of 192) | **88 %** (168 of 192) |
| right structure listed and accepted, strict rule (D) | 61 % (117 of 192) | **76 %** (145 of 192) |
| replays at SNR 1000 with the right structure removed, a wrong one decided | 23 of 47 | **21 of 47** (this one also with the larger shape set) |

- Changes with 95 % intervals (samples resampled): A missing +1 point (-5 to +8), D missing +5 (-1 to +12), A listed +5 (+1 to +9), D listed +15 (+8 to +21).
- The strict rule still halves the false acceptances, and now costs 12 points of right acceptances instead of 22.
- **"None of these" itself adds little.** The same strict rule without it (B) accepts a wrong structure in 27 % and the right one in 75 %. With it: 25 % and 76 %.
  With the old fit the difference looked larger (28 against 20 %).

## All results, number of runs
| list, SNR | rule | baseline | right accepted | wrong accepted | N at least 0.9 | MISFIT or refused | undecided | runs |
|---|---|---|---|---|---|---|---|---|
| listed, 1000 | A, present (0.99) | old | 82 | 0 | 0 | 4 | 10 | 96 |
| listed, 1000 | A, present (0.99) | new | 89 | 1 | 0 | 5 | 1 | 96 |
| listed, 1000 | B, 0.999 after three more NOESY | old | 63 | 0 | 0 | 5 | 28 | 96 |
| listed, 1000 | B, 0.999 after three more NOESY | new | 80 | 0 | 0 | 7 | 9 | 96 |
| listed, 1000 | C, N 0.25 in the list, 0.99 | old | 72 | 0 | 0 | 4 | 20 | 96 |
| listed, 1000 | C, N 0.25 in the list, 0.99 | new | 79 | 1 | 0 | 5 | 11 | 96 |
| listed, 1000 | D, N 0.25, 0.999 after three more NOESY | old | 58 | 0 | 0 | 5 | 33 | 96 |
| listed, 1000 | D, N 0.25, 0.999 after three more NOESY | new | 81 | 0 | 0 | 7 | 8 | 96 |
| listed, 100 | A, present (0.99) | old | 77 | 1 | 0 | 6 | 12 | 96 |
| listed, 100 | A, present (0.99) | new | 79 | 0 | 0 | 4 | 13 | 96 |
| listed, 100 | B, 0.999 after three more NOESY | old | 61 | 0 | 0 | 8 | 27 | 96 |
| listed, 100 | B, 0.999 after three more NOESY | new | 64 | 0 | 0 | 4 | 28 | 96 |
| listed, 100 | C, N 0.25 in the list, 0.99 | old | 69 | 1 | 0 | 6 | 20 | 96 |
| listed, 100 | C, N 0.25 in the list, 0.99 | new | 69 | 0 | 0 | 4 | 23 | 96 |
| listed, 100 | D, N 0.25, 0.999 after three more NOESY | old | 59 | 0 | 0 | 8 | 29 | 96 |
| listed, 100 | D, N 0.25, 0.999 after three more NOESY | new | 64 | 0 | 0 | 4 | 28 | 96 |
| missing, 1000 | A, present (0.99) | old | 0 | 42 | 0 | 24 | 10 | 76 |
| missing, 1000 | A, present (0.99) | new | 0 | 42 | 0 | 27 | 7 | 76 |
| missing, 1000 | B, 0.999 after three more NOESY | old | 0 | 23 | 0 | 24 | 29 | 76 |
| missing, 1000 | B, 0.999 after three more NOESY | new | 0 | 21 | 0 | 29 | 26 | 76 |
| missing, 1000 | C, N 0.25 in the list, 0.99 | old | 0 | 27 | 4 | 24 | 21 | 76 |
| missing, 1000 | C, N 0.25 in the list, 0.99 | new | 0 | 22 | 3 | 27 | 24 | 76 |
| missing, 1000 | D, N 0.25, 0.999 after three more NOESY | old | 0 | 18 | 4 | 24 | 30 | 76 |
| missing, 1000 | D, N 0.25, 0.999 after three more NOESY | new | 0 | 20 | 3 | 29 | 24 | 76 |
| missing, 100 | A, present (0.99) | old | 0 | 40 | 0 | 22 | 13 | 75 |
| missing, 100 | A, present (0.99) | new | 0 | 43 | 0 | 19 | 14 | 76 |
| missing, 100 | B, 0.999 after three more NOESY | old | 0 | 19 | 0 | 22 | 34 | 75 |
| missing, 100 | B, 0.999 after three more NOESY | new | 0 | 20 | 0 | 23 | 33 | 76 |
| missing, 100 | C, N 0.25 in the list, 0.99 | old | 0 | 27 | 3 | 22 | 23 | 75 |
| missing, 100 | C, N 0.25 in the list, 0.99 | new | 0 | 29 | 0 | 19 | 28 | 76 |
| missing, 100 | D, N 0.25, 0.999 after three more NOESY | old | 0 | 12 | 2 | 22 | 39 | 75 |
| missing, 100 | D, N 0.25, 0.999 after three more NOESY | new | 0 | 18 | 0 | 23 | 35 | 76 |

Both SNR together, in %:

| list | rule | right accepted, old / new | wrong accepted, old / new | MISFIT or refused, old / new | runs, old / new |
|---|---|---|---|---|---|
| listed | A, present (0.99) | 83 / 88 | 1 / 1 | 5 / 5 | 192 / 192 |
| listed | B, 0.999 after three more NOESY | 65 / 75 | 0 / 0 | 7 / 6 | 192 / 192 |
| listed | C, N 0.25 in the list, 0.99 | 73 / 77 | 1 / 1 | 5 / 5 | 192 / 192 |
| listed | D, N 0.25, 0.999 after three more NOESY | 61 / 76 | 0 / 0 | 7 / 6 | 192 / 192 |
| missing | A, present (0.99) | 0 / 0 | 54 / 56 | 30 / 30 | 151 / 152 |
| missing | B, 0.999 after three more NOESY | 0 / 0 | 28 / 27 | 30 / 34 | 151 / 152 |
| missing | C, N 0.25 in the list, 0.99 | 0 / 0 | 36 / 34 | 30 / 30 | 151 / 152 |
| missing | D, N 0.25, 0.999 after three more NOESY | 0 / 0 | 20 / 25 | 30 / 34 | 151 / 152 |
