# J-053: is the hydroxyl at C7 alpha or beta? (2026-12-29)

**7-beta, as SpecDeck assigned**: 0.9999 with the xTB conformers, 0.9998 with a much wider set of ring shapes (four candidates, equal start).
`j053_epimers.png` is the figure, `PLAN.md` says what was fixed beforehand.

- `conformers.py`, `wide.py`, `distort.py`: shapes. `fit_multiplet.py`: CHOH couplings (run `cut_1h_slices.py` first; both use /tmp/w).
- `noe_fit.py`: NOESY amplitudes by a linear fit along t1. `relax.py`: relaxation-matrix predictions. `jcoup.py`: Haasnoot-Altona, checked on cyclohexanol.
- `score.py`, `wide_score.py`: odds and sensitivity (`scores.json`, `scores_wide.json`). `recheck_6_vs_7/`: the 6-OH / 7-OH test of `..` with the two corrected inputs, each alone and together (17.1 instead of 19.4), and the corrected figure of that test.

Two errors of the first test (`..`), both ours: (1) the CHOH-H3 volume (2.4x reference) used a baseline strip lying on the CHOH diagonal; it is
0.93 +- 0.28x. (2) CH2 protons were not labelled consistently between conformers when J was averaged. 7-OH over 6-OH is unaffected.

Departures from the plan: NOEs are scaled to the diagonal, not to a fitted overall scale; tau_c and leakage are drawn from ranges, not fitted;
the wide shape set was added at Florin's request after the first result.

Limits: not blind; the reading of H9 as 1.78 ppm = either C9 proton is averaged over; geminal NOEs (H14a/b, H10a/b) are not used (H14a/b is about half of the
prediction, probably J-coupling effects); xTB energies are gas phase. With a 2.5 kcal/mol energy error 7-beta stays at 0.9999; lowest value in any
sensitivity test 0.998.


The scripts marked `/tmp/w` write their intermediate slices there. The couplings and NOE amplitudes they produce are stored in this folder, so `score.py` and `wide_score.py` run without them.
