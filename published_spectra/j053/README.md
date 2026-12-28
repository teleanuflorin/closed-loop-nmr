# J-053 on real spectra: 6-OH (thesis) vs 7-OH (SpecDeck revision)

First use of our Bayesian update on measured data. Result: 7-OH, by a wide margin (`j053_update.png`).

| After | ln Bayes factor | p(7-OH), prior 0.5 | p(7-OH), prior 0.05 |
|---|---|---|---|
| COSY | 5.2 | 0.995 | 0.905 |
| + HMBC | 11.2 | > 0.9999 | 0.9997 |
| + NOESY | 19.4 | > 0.9999 | > 0.9999 |

Each spectrum alone also favours 7-OH: ln BF 5.2 (COSY), 5.9 (HMBC), 7.9 (NOESY). These numbers allow a 5 % chance
that any peak, and any whole spectrum, is misleading. The whole-spectrum allowance was added after seeing the first
result (plan version, per-peak only: 6.4, 15.4, 26.4). It lowers the odds. Treat the last digits as model-dependent.

## Method
- `ANALYSIS_PLAN.md`: written before the raw data were opened. The paper had been read, so this is **not a blind test**.
- `geometry.py`: RDKit/MMFF conformers of both epimers of each candidate -> 3J(HH) and NOE distances.
- `nmrproc.py`: raw Bruker data -> COSY, HMBC (magnitude) and NOESY (phase-sensitive).
- `bayes_update.py`: 200 coupling draws per epimer. COSY uses a Spynach spin system (6 protons) and the real acquisition and
  processing settings; `check_cosy.py` reproduces `spynach.cosy` to 3e-8 (relative). HMBC uses the analytic sin(pi J t)
  transfer with broad J ranges, and NOESY uses r^-6: these two are **not** Spynach simulations.
- `robustness.py`: whole-spectrum failure, synthetic data, fit per epimer. `make_figure.py`: the figure.

Run order: geometry.py, bayes_update.py, robustness.py, make_figure.py (about 90 s in total on 4 cores).

## Limits
- Only two constitutions are compared, sharing one signal assignment (3.43/75.4 = CHOH, 2.13+2.05/31.3 = CH2). No explicit "none of these" candidate.
- Peaks and references were chosen knowing the paper's argument. The agent's revision is not an independent proof of the structure.
- CHOH-H3 NOE is 2.4x the reference: outside the pooled 90 % range of 7-OH (0.03-1.3), just inside for the 7-beta epimer (0.23-2.6).
- Two planned NOESY peaks (CH2-H3, CH2-Me19) were dropped: the two sides of the diagonal disagree in sign (baseline artefact).
- The CHOH signal (3.43) overlaps residual diethyl ether (3.48).
- Synthetic data drawn from either candidate was always classified correctly (300 each), but with the same model that made it.
- It tests the update, not the experiment choice: no selective 1D spectra exist for this sample.

Data: `raw/`, from https://doi.org/10.5281/zenodo.24841458 (CC BY 4.0), SHA-256 checked. 500 MHz, CDCl3.
