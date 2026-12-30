# The loop: forward models, choice of experiment, update

| | |
|---|---|
| `seltocsy.py` | Spynach model of the selective TOCSY, full spectra |
| `selexp.py` | all selective experiments: TOCSY, NOESY, HSQC, HMBC, ROESY |
| `structure.py` | couplings and distances from a structure |
| `design_tocsy_noesy.py` | the default protocol: TOCSY for connectivity, then NOESY for stereochemistry |
| `design_multi.py` | the loop over the whole menu. It calls the default protocol when candidates differ in stereochemistry |
| `design_loop.py`, `build_library.py`, `build_fine.py` | the first version, TOCSY only, on full spectra |
| `test_selexp.py` | every model against direct Spynach simulation |
| `test_add_scans.py` | scans added in steps give the same odds as one long measurement |

Run the commands below from `../examples/`, where the case files and `results/` are.

## Selective 1D experiment library

Extends the TOCSY-only design loop to a menu of selective 1D experiments, all in one list and compared in
bits of information per minute.

| kind | selects | transfer | tells apart | model |
|---|---|---|---|---|
| `tocsy` | 1H multiplet | J(HH), isotropic mixing | H-H connectivity, and epimers through 3J(HH) | exact, Spynach coupling Hamiltonian |
| `noesy` | 1H multiplet | cross-relaxation, r^-6 | stereoisomers, through space | Solomon equations over all C-H protons (spin diffusion included) |
| `hsqc` | 1H multiplet | 1J(CH) | which H on which C | selective 1H inversion in both INEPT echoes, fixed 13C evolution time t1 |
| `hmbc` | 1H multiplet | 2,3J(CH) | C-H connectivity across quaternary C and O | same, long delay, one-bond signals suppressed |
| `roesy` | 1H multiplet | as noesy, spin-locked | as noesy | implemented, not in the default menu |

HSQC and HMBC use **1H inversion and 1H detection**: one 1H multiplet is inverted selectively
inside the INEPT echoes together with a hard 13C 180, and the same multiplet is detected. Only the J(CH) of that
proton evolve, and its J(HH) are refocused. Since the detected proton is the selected one, the partner carbons are
encoded by the 13C evolution time t1, as in the 2D experiments but at one fixed value per 1D:
signal = sum over carbons of sin^2(pi J delta) cos(2 pi (nu_C - carrier) t1). The design picks proton, delay and t1.
At t1 = 0 the signal only measures the sum over the J(CH). Detection is refocused and decoupled.
Spynach ships 2D `noesy` and `hsqc` and Redfield relaxation; it has no HMBC, TOCSY or selective 1D versions, so
those are written here on top of its operators and Hamiltonians.

## Use

```bash
python ../loop/test_selexp.py                                        # each model against direct Spynach simulation (~2 s)
python make_case_taxane004_stereo.py                         # SMILES -> J's, distances, conformers (needs rdkit)
python ../loop/design_multi.py case_taxane004_stereo.json            # one run. Default for stereoisomers: TOCSY then NOESY (~1.5 min)
python ../loop/design_multi.py case_taxane004_stereo.json --protocol mixed   # all kinds compete, then a check with another kind
python ../loop/design_multi.py case_taxane004_stereo.json --replicates 40 [--stress] [--snr 30] [--kinds noesy]
python fig_multi.py case_taxane004_stereo.json results/taxane004_stereo
```

- `structure.py`: stereo-SMILES to a candidate entry (RDKit/MMFF conformers, 3J(HH) Haasnoot-Altona, J(CH),
  distances). `stereoisomers(smiles)` expands a flat ChefNMR2 SMILES.
- `selexp.py`: the experiments. `design_multi.py`: design loop, confirmation, calibration.
- Case files: the old keys are unchanged. New: `measured_peaks_13C`, `experiment_menu`, `readout`, `ns`, and per
  candidate `carbons`, `JCH`, `conformers`, `swaps`, `swaps_C`. The old scripts and cases are untouched, except that
  `seltocsy.fragment_fids_blocked` has a new optional argument (`weights`).

**Data used by the update:** integrals over the region of each 1H multiplet, not 0.01 ppm bins. At realistic sensitivity,
bins would mostly test whether a predicted shift is right to 2 Hz. Overlapping multiplets are merged into one region.

## Checks against Spynach (`test_selexp.py`)

| model | reference | largest difference (per proton) |
|---|---|---|
| tocsy | density matrix, 5 spins | 3e-12 |
| noesy | Redfield superoperator, 3 protons, to 800 ms | 5e-4 at tau_c 0.13 ns, 0.012 at 2 ns |
| roesy | Redfield transverse rates, 2 protons | relative 3e-6 |
| hsqc/hmbc | density matrix, 3 H + 13C, 3.45 / 40 / 60 ms, t1 0 to 1 ms | 0.002 |
| 3J(HH) | 4-tert-butylcyclohexanols | trans 10.6 / 4.4, cis 2.9 / 2.6 Hz, as expected for axial / equatorial H1 |

## Example: taxane-004, OAc at C5 or C7, alpha or beta

40 synthetic samples per row, 600 MHz, stop at 0.99. "SNR" = one proton, one scan. The structure is drawn from the
prior and its parameters from the uncertainty model. In the stress rows the truths come from a worse world: J and distance errors doubled, tau_c doubled,
while the predictions stay as they were.

| menu | SNR | decided | right among decided | median time |
|---|---|---|---|---|
| all | 1000 | 40 | 39 | 0.4 min |
| tocsy only | 1000 | 40 | 39 | 0.4 min |
| noesy only | 1000 | 39 | 39 | 0.4 min |
| hsqc + hmbc only | 1000 | 40 | 40 | 0.7 min |
| all, stress | 1000 | 40 | **37** | 0.4 min |
| noesy only, stress | 1000 | 28 | **26** | 0.8 min |
| hsqc + hmbc only, stress | 1000 | 40 | 40 | 0.7 min |
| all | 30 | 40 | 38 | 0.7 min |
| noesy only | 30 | 28 | 28 | 22 min |
| hsqc + hmbc only | 30 | 4 | 4 | 40 min |

"Median time" is until the decision or until the loop gave up. Every row is read from `../examples/results/taxane004_stereo/replicates_*.json`.

- **1H-selected HMBC** separates all four candidates at good signal. t1 values such as 1 ms make the partner carbons
  interfere differently for each candidate (`hsqc_hmbc_t1.png`).
- **HSQC** carries almost no information here: 5.31 ppm sits on the 74.7 ppm carbon in every candidate.
- **Confirmation with a different kind.** After a decision, `confirm()` starts again from equal odds using only kinds not yet
  used. At SNR 1000 it contradicted the one wrong decision of the normal runs and agreed with all 39 right ones; in the stress
  runs it contradicted 2 of the 3 wrong decisions, agreed with the third, and wrongly contradicted 2 of the 37 right ones.
  Median extra time 0.7 min (normal), 0.5 min (stress).
- **Overconfidence.** 1 to 3 wrong in 40 is more than a 0.99 threshold should give.
  With TOCSY alone, 5 times more parameter draws (1500 instead of 300) gave 38/39 right at SNR 30 and 39/40 at SNR 1000,
  against 40/40 and 39/40: the number of draws is not the main cause, and 40 samples are too few to measure an error rate of 1 to 5 %.
- **tau_c.** An earlier version with a narrow prior (30 %) made NOESY alone confidently wrong in 11 of 40 stress runs. The prior
  is now a factor of 2 wide.

## TOCSY then NOESY, without relying on predicted J(HH)

`design_tocsy_noesy.py`: TOCSY decides C5 or C7, NOESY decides alpha or beta.

**This is the default protocol for stereoisomers.** `design_multi.py` uses it whenever two or more
candidates have the same SMILES once stereochemistry is dropped. This needs RDKit. All other cases keep the
mixed menu, as do `--protocol mixed`, `--kinds`, `--replicates` and `--stress`.

A new case should name a file of other ring shapes in `alternative_conformers`, or the run prints a warning. To make one, call
`structure.build_candidate(..., n_embed=50, window_kJ=70, max_conf=40)` per candidate and store
`{"alternatives": [conformers of candidate 1, of candidate 2, ...]}`.

- **TOCSY stage.** Vicinal J(HH) are treated as unknown (uniform 0.5-13 Hz, allylic 0 to -3 Hz) with the same draws for both
  epimers, so TOCSY cannot move the alpha/beta odds. What remains is which protons are connected at all.
- **NOESY stage.** Its integrals do not depend on J. It uses predicted distances, with a quarter of the draws in a random other
  ring shape (`../examples/alternative_conformers_taxane004.json`, up to 70 kJ/mol).

**The stop rule.** A run ends at 0.99 for one structure, after the time budget, or when the experiment **ranked first** by bits per minute
promises less than 0.005 bit (`design_multi.py`, `design_tocsy_noesy.py`, and the viewers' `engine.js`). The other options are not checked,
so a run can end while a lower-ranked experiment would still have been worth recording: that happens in about 3 % of the ten-case runs, and
checking the whole menu raises the share of right constitutions by 0.1 to 1.3 points (`../checks/stop_rule/`). Every result stored in this
repository was made with the rule as it stands, so do not change the default without repeating the runs.

**Adding scans.** The loop may go back to an experiment it has already measured and add scans to it. The model error is the same in every scan
of an experiment, so only the thermal noise averages, and 2 + 8 + 32 scans give exactly the same odds as 42 at once (`test_add_scans.py`).
This is the default of TOCSY then NOESY. `--once` restores the earlier rule, every experiment at most once, and repeats earlier runs exactly.
**All results stored in this repository were made with the earlier rule**, the table below included. The mixed menu always uses it.

In the ten ChefNMR2 cases (assignment known, 1H relaxation during the TOCSY included, simulated), adding scans raised the share of samples with the
right constitution from 93.2 to 96.5 % at SNR 100 and from 85.8 to 92.2 % at 30, and with the right configuration from 79.8 to 85.8 % and from 63.4 to
77.8 %. At SNR 1000 nothing changed. These samples have no error beyond the model's own, so a real gain can be smaller. The code of that run is not in this repository.

200 simulated samples per row (50 per candidate), stop at 0.99, at most 1 h. The predictions are the same in all rows, only the sample changes.
Cells: right / **wrong** / undecided.

| SNR | sample | TOCSY only (trusts J) | min | TOCSY then NOESY | min |
|---|---|---|---|---|---|
| 1000 | as predicted | 199 / **1** / 0 | 0.5 | 192 / **0** / 8 | 0.7 |
| 1000 | every vicinal J(HH) drawn with 3 Hz error instead of 1 | 164 / **36** / 0 | 0.5 | 191 / **0** / 9 | 0.7 |
| 1000 | sits in another predicted conformer | 185 / **15** / 0 | 0.5 | 185 / **1** / 14 | 0.7 |
| 1000 | distance errors and tau_c doubled | 200 / **0** / 0 | 0.5 | 181 / **2** / 17 | 0.7 |
| 1000 | ring C in its other form | 6 / **194** / 0 | 0.5 | 177 / **2** / 21 | 0.7 |
| 100 | as predicted | 196 / **4** / 0 | 0.5 | 176 / **1** / 23 | 2.2 |
| 100 | every vicinal J(HH) drawn with 3 Hz error instead of 1 | 143 / **57** / 0 | 0.5 | 176 / **1** / 23 | 2.3 |
| 100 | sits in another predicted conformer | 188 / **12** / 0 | 0.5 | 162 / **1** / 37 | 2.1 |
| 100 | distance errors and tau_c doubled | 194 / **5** / 1 | 0.5 | 156 / **1** / 43 | 3.2 |
| 100 | ring C in its other form | 9 / **191** / 0 | 0.5 | 149 / **7** / 44 | 3.7 |
| 30 | as predicted | 194 / **6** / 0 | 0.7 | 127 / **0** / 73 | 15.2 |
| 30 | every vicinal J(HH) drawn with 3 Hz error instead of 1 | 160 / **40** / 0 | 0.7 | 130 / **1** / 69 | 16.7 |
| 30 | sits in another predicted conformer | 182 / **16** / 2 | 0.7 | 113 / **4** / 83 | 16.6 |
| 30 | distance errors and tau_c doubled | 197 / **3** / 0 | 0.7 | 118 / **0** / 82 | 16.8 |
| 30 | ring C in its other form | 0 / **199** / 1 | 0.7 | 100 / **3** / 97 | 20.7 |

- Without the extra ring shapes, a flipped ring also misled TOCSY then NOESY: 81 wrong of 191 decided at SNR 1000.
  With them, 2 wrong of 179. The flipped shapes used for the samples are members of the added set, so this is a best case.
- The flipped forms are 17-33 kJ/mol above the best conformer in MMFF94s, so a flip is a stress test, not an expectation.
- At SNR 1000 most decisions take one TOCSY and one NOESY. At SNR 100 the median is 4 experiments, at SNR 30 about 11.
- Idealised: no zero-quantum artefacts in NOESY, which in practice appear between coupled neighbours.

## Assumptions to revisit

- Everything is simulated: the truths come from the same family of models as the predictions.
- All 1H and 13C assignments are taken as correct. They are not from the literature. The HMBC sum needs every
  carbon, so these were assigned too: 27.4 C2 and C16, 27.0 C6 and the ring CH2 at C5 or C7, 24.6 C17, 21.3 / 20.8 acetyl CH3,
  170.9 / 169.4 / 168.4 acetyl C=O.
- Epimers share their regioisomer's ChefNMR2 vote equally. The reported multiplicity of 5.31 (a narrow t) already
  favours the alpha isomers but is not used.
- Pulses, filters and gradients are ideal, and there is no relaxation during TOCSY mixing or INEPT delays. In particular, 2-scan
  HSQC/HMBC assume perfect suppression of the 99 % 12C-bound protons.
- INEPT amplitudes use weak coupling. J(CH) over two bonds is a typical value, +-2 Hz.
- The OH proton (2.42 ppm) is left out. Model errors per experiment (`model_abs`, `model_rel`) are guesses.
- Reusing related experiments (same target, other delay) treats their model errors as independent.
