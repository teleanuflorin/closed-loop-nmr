# Rules for the ring-shape test, fixed before any run (2026-12-24, 22:37 UTC)

Question: in the stress test (`../ten_case_extra_tests`), 11.0 % (SNR 1000) and 7.5 % (SNR 100) of the samples got a wrong configuration when the true shape was not
in the predictions. Does it help to include many more shapes and average over them?

Everything else is unchanged: ten cases, candidates, TOCSY predictions, noise, costs, stop rules, 50 samples per constitution, seeds. Only the NOESY predictions change.

## Predictions compared
| name | shapes of each candidate | weight of the extra shapes | draws per candidate |
|---|---|---|---|
| old | conformers up to 12 kJ/mol, averaged, plus up to 40 other force-field minima below 60 kJ/mol from 40 starts | 25 % | 1600 |
| more minima | the same conformers, plus all minima below 60 kJ/mol from 240 starts (half of them without the usual torsion preferences) | 25 % | 4000 |
| **more minima and distorted (main test)** | also 80 distorted shapes between minima: two random atom pairs pulled or pushed by up to 25 %, energy below 60 kJ/mol | 25 % minima + 25 % distorted | 4000 |

## Samples compared
| name | true shape | can it be in the predictions? |
|---|---|---|
| as predicted | conformer average, as in the main study | yes, normal case: shows what the wider predictions cost |
| **true shape removed (main test)** | the *same samples* as in the 11.0 / 7.5 % row | no: the true shapes and every shape within 0.4 A of one (largest change of any heavy-atom distance) are taken out of all predictions |
| independent shape | one shape 12 to 60 kJ/mol above the best, from another force field (UFF) and other random starts | not guaranteed. The share that has a match within 0.4 A is reported |

Assignment known at SNR 1000 and 100, averaged at SNR 100.

## Verdict, for the main test
It helps if, at both SNR 1000 and 100 with known assignment, the wrong configurations in "true shape removed" fall to half or less, and the right configurations in
"as predicted" drop by less than 5 points. All results are reported either way.

## Added before any run (22:44 UTC), after the shape sets were made
- A fourth prediction set, "old shapes, 4000 draws" (the old shapes at 25 %), separates the effect of more draws from that of more shapes.
- When a drawn shape has to be taken out, it is replaced by another draw of the same kind (minimum or distorted), so the weights stay as in the table.
- Two candidates (NMRShiftDB2-289 no. 0, NMRShiftDB2-247 no. 3) have no shape above 12 kJ/mol. As in the stress test their held-out shapes are conformers, which stay in the conformer average.
- One candidate without an independent shape (NMRShiftDB2-247 no. 0) is left out of the "independent shape" samples.
- Every shape of a set is equally likely, as before. Energies are not used for the extra shapes.
