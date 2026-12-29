# More ring shapes per candidate: does it prevent wrong stereoisomers?

> **Old proton names.** These runs were made before the CH2 naming fault of [`LABEL_FIX.md`](../../LABEL_FIX.md) was corrected on 2026-12-29, and were not repeated. The ten-case runs in `chefnmr2_ten_cases/` were, so numbers taken from there no longer match the ones stored here to the last point.


All samples are simulated. Rules fixed before the runs: `PROTOCOL.md`. All tables: `TABLES.md`, per condition `summary.csv`.

## Answer
It helps clearly at SNR 1000, but less at SNR 100, and it does not remove the problem. **The success rule set beforehand was not met**: it was met at SNR 1000 and narrowly missed at SNR 100.

| true shape not in the predictions, configuration wrong | SNR 1000 | SNR 100 | SNR 100, assignment averaged |
|---|---|---|---|
| old predictions | 11.0 % | 7.5 % | 10.1 % |
| more minima and distorted shapes | 4.5 % | 4.2 % | 5.9 % |
| needed by the rule (half) | 5.5 % | 3.75 % | not in the rule |

| shapes as predicted, configuration right (the price) | SNR 1000 | SNR 100 | SNR 100, assignment averaged |
|---|---|---|---|
| old predictions | 91.8 % | 80.4 % | 69.1 % |
| more minima and distorted shapes | 89.5 % | 75.1 % | 63.9 % |
| allowed by the rule | loss below 5 points | loss below 5 points (was 5.3) | not in the rule |

## What to know when using these numbers
- Part of the gain comes from using 4000 instead of 1600 draws: with the old shapes and 4000 draws the wrong share is 9.1 / 6.8 / 7.5 %. Against that row the new shapes lower it by 4.6 points (95 % interval 1.9 to 7.8) at SNR 1000, 2.7 (0.3 to 5.3) at SNR 100, and 1.6 (-0.7 to 4.1) with averaging, which is not significant.
- With true shapes from another force field (UFF), wrong falls from 8.0 to 3.8 % (SNR 1000), 5.7 to 3.7 % (SNR 100) and 9.8 to 6.1 % (averaged). Against the old shapes with 4000 draws only the SNR 1000 change is significant.
- What is left: when no predicted shape is within 1 A of the true one, 7.2 % are wrong at SNR 1000; when one is, about 1 %.
- NMRShiftDB2-247 is the worst case (31.0 to 23.5 % at SNR 1000). Its candidates have only 4 to 8 minima each, so a longer search finds nothing new.
- A 99 % verdict on configuration is therefore still wrong more often than 1 % when the ring shape is badly predicted.

## Limits
- The held-out shapes lie 12 to 60 kJ/mol above the best one, so they are deliberately unfavourable, and each sample sits in a single shape. Real samples are usually easier.
- The first runs of NMRShiftDB2-247 were discarded and repeated. The draws had been stored in blocks and the loop ranks experiments with the first few hundred only, so it did not see the new shapes. The draws are now mixed.

## Files
`code/shapes.py` makes the shapes, `code/ring_test.py` the predictions and runs, `code/tables.py` the tables. `results/` has every simulated sample and the shape sets. The prediction arrays (1.2 GB) are not kept here; `ring_test.py library` makes them again in about 4 minutes.
