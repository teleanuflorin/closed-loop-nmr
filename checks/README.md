# Checks

How far the results can be trusted. Everything here is simulated.

| folder | question |
|---|---|
| `extra_tests/` | what happens when the model is wrong, the right structure is missing, experiments are picked at random, or the assignment is wrong |
| `right_structure_missing/` | the test with the right structure missing, repeated with the corrected baseline fit |
| `ring_shapes/` | what more 3D shapes per candidate are worth for stereochemistry |
| `confidence/` | what a stated probability is worth: calibration, intervals, a fixed set of experiments for comparison, noise of the ranking |
| `twin_control/` | two exactly identical candidates, which no experiment may separate |

All of them use the ten cases in `../chefnmr2_ten_cases/`, except `twin_control/` (taxane-004) and the ester scripts in `confidence/ranking_noise/`.
