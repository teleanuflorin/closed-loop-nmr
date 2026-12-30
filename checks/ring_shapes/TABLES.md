# Several ring shapes per candidate: results

Full configuration right / wrong at 99 %, in % (mean of the ten cases); the rest is undecided. Simulated samples.

## Sample: as predicted

| predictions | SNR 1000 | SNR 100 | SNR 100, assignment averaged |
|---|---|---|---|
| old | 91.7 / 0.4 | 80.6 / 0.6 | 67.8 / 2.9 |
| old shapes, 4000 draws | 91.5 / 0.1 | 78.7 / 0.4 | 69.2 / 0.9 |
| more minima | 90.2 / 0.2 | 77.0 / 0.3 | 68.3 / 0.9 |
| more minima and distorted | 89.5 / 0.4 | 76.3 / 0.4 | 64.3 / 1.6 |

## Sample: true shape removed

| predictions | SNR 1000 | SNR 100 | SNR 100, assignment averaged |
|---|---|---|---|
| old | 79.1 / 9.3 | 73.4 / 6.7 | 60.0 / 9.3 |
| old shapes, 4000 draws | 80.5 / 8.1 | 72.6 / 6.8 | 61.1 / 6.6 |
| more minima | 77.4 / 5.7 | 69.7 / 5.0 | 59.4 / 6.2 |
| more minima and distorted | 79.2 / 3.4 | 70.6 / 4.0 | 57.9 / 5.6 |

## Sample: independent shape

| predictions | SNR 1000 | SNR 100 | SNR 100, assignment averaged |
|---|---|---|---|
| old | 80.8 / 7.1 | 72.9 / 5.2 | 59.9 / 10.0 |
| old shapes, 4000 draws | 79.1 / 7.0 | 71.8 / 4.3 | 58.9 / 7.2 |
| more minima | 78.6 / 5.7 | 72.0 / 3.8 | 59.4 / 6.8 |
| more minima and distorted | 80.9 / 3.7 | 72.5 / 3.2 | 59.1 / 5.5 |

## By case, sample with the true shape removed

Old predictions, then more minima and distorted.

| case | SNR 1000 | SNR 100 | averaged, SNR 100 |
|---|---|---|---|
| NMRShiftDB2-064 | 48.0 / 19.0 → 37.5 / 3.5 | 31.5 / 11.5 → 33.0 / 4.5 | 15.0 / 22.5 → 14.0 / 12.0 |
| NMRShiftDB2-204 | 54.7 / 31.3 → 74.0 / 10.0 | 61.3 / 18.0 → 62.7 / 8.0 | 34.7 / 19.3 → 32.7 / 13.3 |
| NMRShiftDB2-247 | 69.0 / 19.5 → 79.5 / 11.0 | 50.5 / 21.0 → 52.5 / 17.0 | 47.5 / 10.5 → 49.0 / 6.5 |
| NMRShiftDB2-257 | 91.0 / 1.5 → 83.0 / 0.0 | 91.5 / 0.5 → 79.0 / 0.5 | 53.0 / 9.0 → 54.5 / 6.0 |
| NMRShiftDB2-289 | 93.0 / 4.0 → 91.0 / 5.0 | 83.0 / 4.0 → 75.0 / 4.0 | 70.0 / 2.0 → 64.0 / 3.0 |
| NMRexp-056 | 60.0 / 15.0 → 54.0 / 3.5 | 52.5 / 10.0 → 49.0 / 3.0 | 47.0 / 13.0 → 36.5 / 7.5 |
| NMRexp-110 | 76.0 / 3.0 → 73.5 / 1.0 | 64.5 / 1.5 → 55.5 / 3.5 | 38.0 / 15.0 → 36.0 / 7.0 |
| NMRexp-462 | 100.0 / 0.0 → 100.0 / 0.0 | 100.0 / 0.0 → 100.0 / 0.0 | 100.0 / 0.0 → 100.0 / 0.0 |
| NMRexp-480 | 99.3 / 0.0 → 99.3 / 0.0 | 99.3 / 0.0 → 99.3 / 0.0 | 94.7 / 1.3 → 92.0 / 0.7 |
| SpecTeach-190 | 100.0 / 0.0 → 100.0 / 0.0 | 100.0 / 0.0 → 100.0 / 0.0 | 100.0 / 0.0 → 100.0 / 0.0 |

Independent shapes with a match within 0.4 A in the predictions: old 18 %, more minima 25 %, more minima and distorted 30 %.

## Change from the old shapes (4000 draws) to more minima and distorted, points, 95 % interval (cases and samples resampled)

| sample | assignment, SNR | wrong | right |
|---|---|---|---|
| as predicted | known, 1000 | +0.2 (+0.0 to +0.7) | -2.0 (-4.2 to +0.0) |
| as predicted | known, 100 | +0.1 (-0.2 to +0.4) | -2.4 (-4.9 to +0.0) |
| as predicted | averaged, 100 | +0.7 (-0.1 to +1.7) | -4.9 (-8.5 to -1.7) |
| true shape removed | known, 1000 | -4.7 (-9.3 to -0.7) | -1.4 (-5.9 to +3.3) |
| true shape removed | known, 100 | -2.7 (-5.5 to -0.4) | -2.0 (-5.7 to +1.2) |
| true shape removed | averaged, 100 | -1.0 (-3.0 to +0.7) | -3.2 (-6.9 to -0.1) |
| independent shape | known, 1000 | -3.3 (-7.7 to -0.4) | +1.8 (-0.6 to +4.7) |
| independent shape | known, 100 | -1.2 (-3.8 to +0.8) | +0.7 (-1.8 to +3.1) |
| independent shape | averaged, 100 | -1.6 (-3.9 to +0.8) | +0.2 (-3.1 to +3.6) |
