# More ring shapes per candidate: does it prevent wrong stereoisomers?

> **Repeated with the corrected CH2 names, 2026-12-29/30** ([`LABEL_FIX.md`](../../LABEL_FIX.md)). 49,200 runs, the same rules, samples and seeds. The shape sets
> were rebuilt with the corrected names; in nine of the ten cases the lists came out the same as before, only with other names. **NMRShiftDB2-257 (zerumbone) is the
> exception:** it has a CMe2 group, whose two methyls the correction also renames, and duplicate shapes are dropped by comparing carbon positions, so its lists differ
> by 0 to 2 shapes per candidate and by at most one held-out shape. Some of its samples therefore have another true shape than in the paper. The numbers below are the
> corrected ones; the paper's are kept beside them.


All samples are simulated. Rules fixed before the runs: `PROTOCOL.md`. All tables: `TABLES.md`, per condition `summary.csv`.

## Answer
It helps clearly at SNR 1000, but less at SNR 100, and it does not remove the problem. **The success rule set beforehand was not met**: it was met at SNR 1000 and missed at SNR 100.

| true shape not in the predictions, configuration wrong | SNR 1000 | SNR 100 | SNR 100, assignment averaged |
|---|---|---|---|
| old predictions | 9.3 % | 6.7 % | 9.3 % |
| more minima and distorted shapes | 3.4 % | 4.0 % | 5.6 % |
| needed by the rule (half) | 4.65 % | 3.35 % | not in the rule |

| shapes as predicted, configuration right (the price) | SNR 1000 | SNR 100 | SNR 100, assignment averaged |
|---|---|---|---|
| old predictions | 91.7 % | 80.6 % | 67.8 % |
| more minima and distorted shapes | 89.5 % | 76.3 % | 64.3 % |
| allowed by the rule | loss below 5 points | loss below 5 points (4.3) | not in the rule |

## What to know when using these numbers
- Part of the gain comes from using 4000 instead of 1600 draws: with the old shapes and 4000 draws the wrong share is 8.1 / 6.8 / 7.5 %. Against that row the new shapes lower it by 4.7 points (95 % interval 0.7 to 9.3) at SNR 1000 and 2.7 (0.4 to 5.5) at SNR 100; with averaging the change is 1.0 point, which is not significant.
- With true shapes from another force field (UFF), wrong falls from 7.1 to 3.7 % (SNR 1000) and 5.2 to 3.2 % (SNR 100). Against the old shapes with 4000 draws only the SNR 1000 change is significant.
- What is left: when no predicted shape is within 1 A of the true one, 7.1 % are wrong at SNR 1000; when one is, 0.9 %.
- NMRShiftDB2-247 is still the worst case with the wider shapes (11.0 % at SNR 1000, NMRShiftDB2-204 next with 10.0 %). Its candidates have only 4 to 8 minima each, so a longer search finds nothing new.
- A 99 % verdict on configuration is therefore still wrong more often than 1 % when the ring shape is badly predicted.

## Limits
- The held-out shapes lie 12 to 60 kJ/mol above the best one, so they are deliberately unfavourable, and each sample sits in a single shape. Real samples are usually easier.
- The first runs of NMRShiftDB2-247 were discarded and repeated. The draws had been stored in blocks and the loop ranks experiments with the first few hundred only, so it did not see the new shapes. The draws are now mixed.

## Files
`code/shapes.py` makes the shapes, `code/ring_test.py` the predictions and runs, `code/tables.py` the tables. `results/` has every simulated sample and the shape sets. The prediction arrays (1.2 GB) are not kept here; `ring_test.py library` makes them again in about 4 minutes.
