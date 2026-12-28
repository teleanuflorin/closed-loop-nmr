# AJK-070 on real spectra: 4-vinyl (accepted) vs 2-vinyl (agent) vs "none of these"

**Result: undecided.** The recorded HMBC does not settle the structure by our rule (one candidate above 0.95, and above 0.90 in every check).
"None of these" stays below 1 % at the main settings.

- A, accepted: 2-chloro-4-vinyl-5-acryloylpyrimidine. B, the agent's proposal: 4-chloro-2-vinyl-5-acryloylpyrimidine.
- N, "none of these": the 10 other regioisomers (half) and an unstructured alternative, any coupling from 0 to 16 Hz (half).

| Analysis | A | B | N | ln BF (A/B) |
|---|---|---|---|---|
| 1. Peak heights (the plan) | 0.35 | 0.64 | 0.009 | -0.6 |
| 2. Line shapes, planned J ranges | 0.31 | 0.69 | 0.002 | -0.8 |
| 3. Line shapes, J of the ring proton from DFT | 0.87 | 0.13 | 0.0004 | +1.9 |

Prior 0.45 / 0.45 / 0.10. **Only row 1 was planned.** Rows 2 and 3 were added after seeing the spectra, so row 3 is a lead, not a verdict.
With a prior of 0.05 for A, row 1 gives A 0.03 and row 3 gives 0.27.

## What the spectra say (`ajk070_update.png`)
- The peak expected to decide, vinyl CH to C5 (3 bonds in A, 5 in B), cannot be read. It lies 0.5 ppm from the vinyl's own CH2 carbon and under a
  one-bond satellite. After modelling both, it is 0.24 +- 0.15 of the vinyl CH to C4 peak: neither present nor absent.
- The ring proton is clearer. Its couplings, fitted to the line shapes (`ring_couplings.py`):

| Ring H to | AJK-070 | AJK-071 (known 2-Cl product) | A, DFT | B, DFT |
|---|---|---|---|---|
| C-Cl | 14.2 +- 0.2 Hz | 14.0 | 14.0 | 9.9 |
| the other substituted ring C | 5.0 +- 0.2 Hz | 4.9 | 6.3 | 12.4 |

  This fits A and not B. Errors are noise only. DFT: B3LYP/pcJ-1, Fermi contact only, on 2- and 4-chloropyrimidine (`dft_j.py`), not on A and B.
- Why row 3 still stops at 0.87: each column of peaks has a 5 % chance of being misleading, which caps what the ring proton can contribute, and the
  other columns lean mildly to B. The two disagree: ring proton alone 0.99 for A, everything without it 0.99 for B.

## Checks
- Row 1: A 0.26 to 0.41 for longer-range J up to 2.5 Hz, doubled errors, or a 1 % or 20 % outlier allowance.
- Row 3: A 0.97 / 0.60 with a 1 % / 20 % outlier allowance. Each recording alone 0.95 to 0.96. Other seed 0.875. Model error 0.2 or 0.8: 0.85, 0.90.
- N rises to 0.08 only when its prior is 0.5 (row 1).
- Synthetic data (100 sets drawn from the row 3 model at the real noise level): A decided correctly in 40 of 40, B in 39 of 40, "none" in 9 of 20
  with the rest left undecided. No wrong decision. So the model expects this HMBC to be enough, and the real data are not. Something in the real
  spectra is missing from the model (overlap, artefacts or wrong J ranges for the vinyl groups), and that is why row 3 should not be pushed further.

## Which selective 1D experiment would settle it (simulation, `../../examples/single_experiment_ajk070.py`)
Equal odds for A and B. Sensitivity as in the real sample (SNR 40 per scan for one proton) or ten times higher. Right / wrong = share of simulated cases past 0.95.

| Experiment | SNR 40 | SNR 400 |
|---|---|---|
| Selective HMBC, ring H (8.68 ppm), 62.5 ms, t1 4 ms | 29 min: 49 % / 0.2 % | 2 min: 67 % / 0 % |
| Selective NOESY, acryloyl CH (6.78 ppm), 800 ms | 57 min: 48 % / 0.4 % | |
| Selective NOESY, ring-vinyl CH (6.97 ppm), 1500 ms | | 16 min: 91 % / 0.2 % |
| That HMBC and the acryloyl CH NOESY (800 ms), 512 / 32 scans each | 86 min: 82 % / 0 % | 6 min: 95 % / 0 % |
| The same pair when the predicted J, distances and tau_c are worse than assumed | 86 min: 63 % / 4 % | 6 min: 79 % / 7 % |

- The NOE is vinyl CH to acryloyl CH: 2.8 A in the lowest conformer of A, over 4.5 A in B. It does not rest on J predictions, so it checks the HMBC.
- Selective TOCSY and HSQC carry no information here: both candidates have the same spin systems.
- A step-by-step run (truth A, SNR 40, `../../examples/results/ajk070/run_snr40.json`) chose the same two experiments, reached 0.96 and missed its 0.99 target.

## Limits
- **Not blind**: the paper was read first, and it says A is the accepted structure.
- The planned J ranges are from general knowledge. No literature values were found for these pyrimidines.
- The assignments are taken as correct. No NOESY and no selective 1D spectrum exists for this sample.
- Synthetic and simulated data come from the same model that analyses them (except the last table row), so real error rates will be higher.
- HMBC and NOE here are analytic models, not Spynach simulations. The HMBC pulse program is assumed to be the one stored with J-053.
- In the simulation N is represented by only two other regioisomers, and the table above compares A with B alone.

## Files
`ANALYSIS_PLAN.md` (before opening the data), `hmbc.py` (HMBC model), `bayes_update.py` (candidates, J ranges, update), `run_all.py` (`results.json`,
`synthetic.json`), `ring_couplings.py`, `dft_j.py`, `make_figure.py`. Simulation, from `examples/`: `make_case_ajk070.py`, then `../loop/design_multi.py case_ajk070.json --out results/ajk070`, then `single_experiment_ajk070.py 40` (or 400).
Data: `raw/`, `raw_AJK-071/`, from https://doi.org/10.5281/zenodo.24841458, SHA-256 checked. 600 MHz, CDCl3.
