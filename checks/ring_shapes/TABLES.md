# Several ring shapes per candidate: results

Full configuration right / wrong at 99 %, in % (mean of the ten cases); the rest is undecided. Simulated samples.

## Sample: as predicted

| predictions | SNR 1000 | SNR 100 | SNR 100, assignment averaged |
|---|---|---|---|
| old | 91.8 / 0.3 | 80.4 / 0.4 | 69.1 / 2.2 |
| old shapes, 4000 draws | 90.3 / 0.1 | 79.8 / 0.3 | 67.2 / 1.1 |
| more minima | 90.9 / 0.4 | 78.8 / 0.1 | 67.6 / 1.4 |
| more minima and distorted | 89.5 / 0.4 | 75.1 / 0.1 | 63.9 / 0.9 |

## Sample: true shape removed

| predictions | SNR 1000 | SNR 100 | SNR 100, assignment averaged |
|---|---|---|---|
| old | 76.9 / 11.0 | 71.3 / 7.5 | 60.6 / 10.1 |
| old shapes, 4000 draws | 79.4 / 9.1 | 71.8 / 6.8 | 60.4 / 7.5 |
| more minima | 76.2 / 6.8 | 70.1 / 5.2 | 59.0 / 6.3 |
| more minima and distorted | 78.5 / 4.5 | 70.5 / 4.2 | 58.8 / 5.9 |

## Sample: independent shape

| predictions | SNR 1000 | SNR 100 | SNR 100, assignment averaged |
|---|---|---|---|
| old | 80.7 / 8.0 | 71.7 / 5.7 | 60.5 / 9.8 |
| old shapes, 4000 draws | 78.7 / 7.2 | 72.1 / 4.3 | 58.5 / 7.3 |
| more minima | 77.9 / 5.1 | 71.7 / 3.6 | 60.4 / 6.4 |
| more minima and distorted | 80.7 / 3.8 | 71.4 / 3.7 | 58.2 / 6.1 |

## By case, sample with the true shape removed

Old predictions, then more minima and distorted.

| case | SNR 1000 | SNR 100 | averaged, SNR 100 |
|---|---|---|---|
| NMRShiftDB2-064 | 42.0 / 22.5 → 39.0 / 5.5 | 35.5 / 14.5 → 29.5 / 6.0 | 14.5 / 20.0 → 16.5 / 13.5 |
| NMRShiftDB2-204 | 55.3 / 27.3 → 68.0 / 10.0 | 55.3 / 18.7 → 62.0 / 8.0 | 28.7 / 26.7 → 36.0 / 13.3 |
| NMRShiftDB2-247 | 60.5 / 31.0 → 69.5 / 23.5 | 50.5 / 22.5 → 49.0 / 18.0 | 49.5 / 16.0 → 50.0 / 7.0 |
| NMRShiftDB2-257 | 83.5 / 5.0 → 83.5 / 0.0 | 91.5 / 1.0 → 81.5 / 0.5 | 57.0 / 9.0 → 53.5 / 6.0 |
| NMRShiftDB2-289 | 96.0 / 3.0 → 96.0 / 2.0 | 72.0 / 3.0 → 75.0 / 4.0 | 72.0 / 3.0 → 70.0 / 5.0 |
| NMRexp-056 | 60.0 / 16.0 → 55.5 / 4.0 | 50.5 / 12.0 → 47.5 / 3.0 | 48.0 / 13.5 → 41.5 / 5.5 |
| NMRexp-110 | 72.0 / 5.0 → 73.5 / 0.0 | 58.0 / 3.5 → 61.0 / 2.0 | 42.5 / 12.0 → 33.0 / 8.0 |
| NMRexp-462 | 100.0 / 0.0 → 100.0 / 0.0 | 100.0 / 0.0 → 100.0 / 0.0 | 100.0 / 0.0 → 100.0 / 0.0 |
| NMRexp-480 | 100.0 / 0.0 → 100.0 / 0.0 | 99.3 / 0.0 → 99.3 / 0.0 | 94.0 / 0.7 → 87.3 / 0.7 |
| SpecTeach-190 | 100.0 / 0.0 → 100.0 / 0.0 | 100.0 / 0.0 → 100.0 / 0.0 | 100.0 / 0.0 → 100.0 / 0.0 |

Independent shapes with a match within 0.4 A in the predictions: old 18 %, more minima 25 %, more minima and distorted 29 %.

## Change from the old shapes (4000 draws) to more minima and distorted, points, 95 % interval (cases and samples resampled)

| sample | assignment, SNR | wrong | right |
|---|---|---|---|
| as predicted | known, 1000 | +0.2 (-0.1 to +0.8) | -0.8 (-2.7 to +0.9) |
| as predicted | known, 100 | -0.1 (-0.6 to +0.1) | -4.7 (-8.2 to -1.7) |
| as predicted | averaged, 100 | -0.1 (-0.9 to +0.6) | -3.2 (-6.7 to -0.2) |
| true shape removed | known, 1000 | -4.6 (-7.8 to -1.9) | -0.9 (-3.9 to +2.1) |
| true shape removed | known, 100 | -2.7 (-5.3 to -0.3) | -1.3 (-4.2 to +1.3) |
| true shape removed | averaged, 100 | -1.6 (-4.1 to +0.7) | -1.6 (-4.4 to +1.1) |
| independent shape | known, 1000 | -3.4 (-6.8 to -0.8) | +1.9 (-0.1 to +4.3) |
| independent shape | known, 100 | -0.6 (-2.9 to +1.2) | -0.7 (-3.5 to +2.0) |
| independent shape | averaged, 100 | -1.2 (-3.0 to +0.5) | -0.3 (-3.1 to +2.3) |
