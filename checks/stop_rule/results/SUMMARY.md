# Ten cases: more parameter draws and the corrected stop rule

10 of 10 cases: NMRShiftDB2-064, NMRShiftDB2-204, NMRShiftDB2-247, NMRShiftDB2-257, NMRShiftDB2-289, NMRexp-056, NMRexp-110, NMRexp-462, NMRexp-480, SpecTeach-190.
Draws per hypothesis (TOCSY, NOESY): published setting, known: 1,000 / 1,600; stop rule corrected, known: 1,000 / 1,600.

## 1H assignment known, SNR 1000

| loop | cases | right | wrong | stereo right | stereo wrong | change in right | change in stereo right | median, min | mean, min |
|---|---|---|---|---|---|---|---|---|---|
| paper | 10 | 97.8 | 0.4 | 91.7 | 0.4 |  |  | 0.66 | 0.93 |
| published setting | 10 | 98.0 | 0.4 | 91.8 | 0.4 |  |  | 0.66 | 0.93 |
| stop rule corrected | 10 | 98.1 | 0.4 | 92.2 | 0.4 | +0.1 (+0.0 to +0.4) | +0.4 (+0.1 to +0.7) | 0.66 | 0.95 |

| how the loop ended, % of runs | decided | no gain left | budget | menu used up | fewer than 5 effective draws after TOCSY |
|---|---|---|---|---|---|
| published setting | 92.3 | 7.5 | 0.0 | 0.2 | 28.8 |
| stop rule corrected | 92.6 | 7.1 | 0.0 | 0.2 | 28.8 |

## 1H assignment known, SNR 100

| loop | cases | right | wrong | stereo right | stereo wrong | change in right | change in stereo right | median, min | mean, min |
|---|---|---|---|---|---|---|---|---|---|
| paper | 10 | 93.0 | 0.5 | 80.6 | 0.6 |  |  | 1.94 | 7.55 |
| published setting | 10 | 92.7 | 0.4 | 80.1 | 0.5 |  |  | 1.94 | 7.80 |
| stop rule corrected | 10 | 92.8 | 0.4 | 81.3 | 0.5 | +0.1 (+0.0 to +0.4) | +1.2 (+0.8 to +1.7) | 2.02 | 8.73 |

| how the loop ended, % of runs | decided | no gain left | budget | menu used up | fewer than 5 effective draws after TOCSY |
|---|---|---|---|---|---|
| published setting | 80.6 | 14.1 | 1.3 | 4.0 | 26.4 |
| stop rule corrected | 81.9 | 12.5 | 1.7 | 4.0 | 26.5 |

## 1H assignment known, SNR 30

| loop | cases | right | wrong | stereo right | stereo wrong | change in right | change in stereo right | median, min | mean, min |
|---|---|---|---|---|---|---|---|---|---|
| paper | 10 | 85.2 | 0.1 | 62.2 | 0.1 |  |  | 6.86 | 31.14 |
| published setting | 10 | 85.4 | 0.1 | 62.3 | 0.2 |  |  | 6.91 | 30.68 |
| stop rule corrected | 10 | 86.7 | 0.1 | 65.0 | 0.2 | +1.3 (+0.7 to +2.0) | +2.7 (+1.8 to +3.5) | 7.39 | 33.09 |

| how the loop ended, % of runs | decided | no gain left | budget | menu used up | fewer than 5 effective draws after TOCSY |
|---|---|---|---|---|---|
| published setting | 62.5 | 12.9 | 14.4 | 10.2 | 18.3 |
| stop rule corrected | 65.2 | 7.8 | 15.6 | 11.3 | 18.6 |

## Choice of experiments, assignment known, SNR 1000

right / wrong in %, median time in min

| | paper | published setting | stop rule corrected |
|---|---|---|---|
| loop | 97.8 / 0.4, 0.659 | 98.0 / 0.4, 0.659 | 98.1 / 0.4, 0.659 |
| fixed set, 1 times the loop's mean time | 95.0 / 0.3, 4.99 | 95.0 / 0.3, 4.99 | 95.0 / 0.3, 4.99 |
| fixed set, 2 times the loop's mean time | 95.0 / 0.3, 4.99 | 95.0 / 0.3, 4.99 | 95.0 / 0.3, 4.99 |
| fixed set, 4 times the loop's mean time | 95.1 / 0.3, 5.16 | 95.1 / 0.3, 5.16 | 95.5 / 0.3, 5.32 |
| fixed set, 8 times the loop's mean time | 96.3 / 0.3, 6.94 | 96.3 / 0.3, 6.88 | 96.4 / 0.3, 7.11 |
| fixed set, 16 times the loop's mean time | 96.7 / 0.3, 12.2 | 96.7 / 0.3, 12.2 | 96.7 / 0.3, 12.4 |
| random experiment, same scans | 96.9 / 1.0, 1.43 | 97.0 / 0.9, 1.45 | 97.0 / 0.9, 1.45 |
| **fixed set reaches the loop's right share at, times the loop's mean time** | more than 16 | more than 16 | more than 16 |
| **random, same scans: median time over the loop's** | 2.17 | 2.20 | 2.20 |

## Choice of experiments, assignment known, SNR 100 (Fig. 5)

right / wrong in %, median time in min

| | paper | published setting | stop rule corrected |
|---|---|---|---|
| loop | 93.0 / 0.5, 1.94 | 92.7 / 0.4, 1.94 | 92.8 / 0.4, 2.02 |
| fixed set, 1 times the loop's mean time | 82.1 / 1.2, 7.29 | 82.7 / 1.1, 7.43 | 84.2 / 0.9, 7.98 |
| fixed set, 2 times the loop's mean time | 86.3 / 0.6, 10.8 | 87.4 / 0.5, 11.1 | 87.9 / 0.5, 12 |
| fixed set, 4 times the loop's mean time | 89.6 / 0.4, 17.9 | 89.9 / 0.4, 18.1 | 90.4 / 0.4, 19.6 |
| fixed set, 8 times the loop's mean time | 91.8 / 0.3, 29.2 | 91.8 / 0.3, 29.8 | 92.0 / 0.3, 32 |
| fixed set, 16 times the loop's mean time | 94.1 / 0.4, 51.4 | 94.2 / 0.4, 52.2 | 94.5 / 0.4, 56.4 |
| random experiment, same scans | 86.1 / 0.5, 4.74 | 85.5 / 0.4, 4.94 | 85.5 / 0.4, 4.94 |
| **fixed set reaches the loop's right share at, times the loop's mean time** | 11.6 (between 8 and 16) | 10.2 (between 8 and 16) | 10.0 (between 8 and 16) |
| **random, same scans: median time over the loop's** | 2.44 | 2.54 | 2.44 |

## Choice of experiments, assignment known, SNR 30

right / wrong in %, median time in min

| | paper | published setting | stop rule corrected |
|---|---|---|---|
| loop | 85.2 / 0.1, 6.86 | 85.4 / 0.1, 6.91 | 86.7 / 0.1, 7.39 |
| fixed set, 1 times the loop's mean time | 75.0 / 1.8, 20.5 | 74.9 / 1.8, 20.3 | 75.4 / 1.8, 21.3 |
| fixed set, 2 times the loop's mean time | 78.1 / 1.1, 33.5 | 78.1 / 1.1, 33.2 | 78.7 / 1.0, 34.9 |
| fixed set, 4 times the loop's mean time | 82.1 / 0.5, 54.6 | 81.9 / 0.5, 54 | 83.7 / 0.7, 60 |
| fixed set, 8 times the loop's mean time | 85.3 / 0.2, 91.8 | 84.9 / 0.2, 89.5 | 87.9 / 0.5, 105 |
| fixed set, 16 times the loop's mean time | 89.2 / 0.4, 163 | 88.7 / 0.4, 159 | 92.0 / 0.3, 187 |
| random experiment, same scans | 75.6 / 0.2, 10.2 | 75.4 / 0.2, 10.5 | 75.4 / 0.2, 10.5 |
| **fixed set reaches the loop's right share at, times the loop's mean time** | 7.8 (between 4 and 8) | 8.8 (between 8 and 16) | 6.5 (between 4 and 8) |
| **random, same scans: median time over the loop's** | 1.49 | 1.52 | 1.42 |
