# J-053 on real spectra: 6-OH (thesis) vs 7-OH (SpecDeck revision)

First use of our Bayesian update on measured data. Result: 7-OH, by a wide margin (`j053_update.png`).

| After | ln Bayes factor | p(7-OH), prior 0.5 | p(7-OH), prior 0.05 |
|---|---|---|---|
| COSY | 5.2 | 0.995 | 0.909 |
| + HMBC | 11.2 | > 0.9999 | 0.9997 |
| + NOESY | 17.1 | > 0.9999 | > 0.9999 |

Each spectrum alone also favours 7-OH: ln BF 5.2 (COSY), 5.9 (HMBC), 5.3 (NOESY). These numbers allow a 5 % chance
that any peak, and any whole spectrum, is misleading. The whole-spectrum allowance was added after seeing the first
result (plan version, per-peak only: 6.6, 15.6, 22.4). It lowers the odds. Treat the last digits as model-dependent.

**Two inputs of ours were corrected on 2026-12-29**, and the table, the figure and `epimers/recheck_6_vs_7/` hold the corrected
values. The CHOH–H3 volume had been overestimated, 2.4 instead of 0.9 times the reference peak, because its baseline strip lay on
the CHOH diagonal peak 0.12 ppm away; all amplitudes are now fitted along t1 at the known shifts. The two CH₂ protons had also
been interchanged between conformers when their couplings were averaged (the same fault as in [`../../LABEL_FIX.md`](../../LABEL_FIX.md)).
Only the last step moves: ln BF 17.1 instead of 19.4. 7-OH over 6-OH is unaffected, and all eight peaks now lie inside the 90 %
ranges predicted for 7-OH, one of eight inside those for 6-OH.

**The configuration at C7: 7β, the one SpecDeck assigned, at 0.9998.** Four candidates with equal starting probabilities, the 7β
and 7α alcohols and both 6-OH epimers, judged on the couplings of the CHOH multiplet (10.4, 5.4 and 4.1 Hz) and on fourteen NOE
amplitudes with a full relaxation-matrix model: 0.9999 with the xTB conformers and 0.9998 with a much wider set of ring shapes.
Couplings alone give 0.91 and 0.82, NOEs alone 0.994 and 0.991. See [`epimers/`](epimers/README.md).

## Method
- `ANALYSIS_PLAN.md`: written before the raw data were opened. The paper had been read, so this is **not a blind test**.
- `geometry.py`: RDKit/MMFF conformers of both epimers of each candidate -> 3J(HH) and NOE distances.
- `nmrproc.py`: raw Bruker data -> COSY, HMBC (magnitude) and NOESY (phase-sensitive).
- `bayes_update.py`: 200 coupling draws per epimer. COSY uses a Spynach spin system (6 protons) and the real acquisition and
  processing settings; `check_cosy.py` reproduces `spynach.cosy` to 3e-8 (relative). HMBC uses the analytic sin(pi J t)
  transfer with broad J ranges, and NOESY uses r^-6: these two are **not** Spynach simulations.
- `robustness.py`: whole-spectrum failure, synthetic data, fit per epimer. `make_figure.py`: the figure.

Run order: geometry.py, bayes_update.py, robustness.py, make_figure.py (about 90 s in total on 4 cores). These files and
`results.json`, `robustness.json`, `particles.npz` and `geometry.json` are the **uncorrected** state: they reproduce 5.2, 11.2 and
19.4. `epimers/recheck_6_vs_7/recheck.py` runs the same code with each input corrected, one at a time and together, and writes
`as_published/`, `J_corrected/`, `NOE_corrected/` and `both_corrected/` with `recheck.json` beside them. `j053_update.png` is the
corrected figure (`epimers/recheck_6_vs_7/make_figure.py`); the uncorrected one is kept beside it as `j053_update_as_published.png`.

## Limits
- Only two constitutions are compared, sharing one signal assignment (3.43/75.4 = CHOH, 2.13+2.05/31.3 = CH2). No explicit "none of these" candidate.
- Peaks and references were chosen knowing the paper's argument. The agent's revision is not an independent proof of the structure.
- The CHOH-H3 NOE is 0.93 +- 0.28 times the reference after the correction above, inside the pooled 90 % range of 7-OH. The superseded value, 2.4 times, came from a baseline strip on the CHOH diagonal.
- Two planned NOESY peaks (CH2-H3, CH2-Me19) were dropped: the two sides of the diagonal disagree in sign (baseline artefact).
- The CHOH signal (3.43) overlaps residual diethyl ether (3.48).
- Synthetic data drawn from either candidate was always classified correctly (300 each), but with the same model that made it.
- It tests the update, not the experiment choice: no selective 1D spectra exist for this sample.

Data: `raw/`, from https://doi.org/10.5281/zenodo.24841458 (CC BY 4.0), SHA-256 checked. 500 MHz, CDCl3.
