# Checks

How far the results can be trusted. Everything here is simulated.

| folder | question |
|---|---|
| `extra_tests/` | what happens when the model is wrong, the right structure is missing, experiments are picked at random, or the assignment is wrong |
| `right_structure_missing/` | the test with the right structure missing, repeated with the corrected baseline fit |
| `ring_shapes/` | what more 3D shapes per candidate are worth for stereochemistry |
| `confidence/` | what a stated probability is worth: calibration, intervals, a fixed set of experiments for comparison, noise of the ranking |
| `twin_control/` | two exactly identical candidates, which no experiment may separate |
| `convergence/` | how much of a result comes from the finite number of parameter draws |
| `relaxation/` | what the missing relaxation during the TOCSY mixing costs |
| `real_sample_names/` | the corrected CH2 proton names in the program for measured samples |

All of them use the ten cases in `../chefnmr2_ten_cases/`, except `twin_control/` (taxane-004) and the ester scripts in `confidence/ranking_noise/`.
`real_sample_names/` uses them too, but through `../real_sample/`, which reads spectra as a spectrometer writes them.

All of them were repeated with the corrected CH2 proton names of [`LABEL_FIX.md`](../LABEL_FIX.md), except `twin_control/`, whose runs cannot be repeated with the
code kept here; its README says what the correction does to its numbers. Test 2 of `extra_tests/` is the superseded version of `right_structure_missing/` and keeps
the old names on purpose. `real_sample_names/` is the correction itself, tested in the program for measured samples.
