# Does relaxation during the TOCSY mixing change the results?

The simulations of the paper leave relaxation out of the selective TOCSY mixing: the transfer is computed from the couplings
alone, and the NOESY model carries the relaxation. A reviewer asked what that approximation costs. Answer: **about one point
at most, and in the direction of slightly better results, so the paper's numbers are not flattered by the approximation.**
Simulated data only, all ten cases, corrected proton names ([`LABEL_FIX.md`](../../LABEL_FIX.md)).

Florin ran this on the Torch cluster, 2026-12-29/30. Four runs per case and mode: the main model (no relaxation),
relaxation in the simulated samples only, relaxation in both samples and predictions, and the corrected main runs of
`../../chefnmr2_ten_cases/` for comparison.

## What it says
`results/SUMMARY.md` has every table, `results/summary.csv` the same per case and condition.

| assignment known | SNR 1000 | SNR 100 | SNR 30 |
|---|---|---|---|
| main model, right | 98.0 % | 92.8 % | 85.4 % |
| relaxation in both, right | 98.1 % | 93.8 % | 85.8 % |
| change (95 % interval over the cases) | +0.1 (-0.3 to +0.7) | **+1.1 (+0.1 to +2.2)** | +0.4 (-0.8 to +1.6) |

- No mean share moves by more than 1.3 points, and the configuration ("stereo right") behaves the same way. The only
  interval that does not contain zero is the +1.1 points of the constitution at SNR 100 with the assignment known.
- With averaged assignments the changes are between -0.6 and +0.9 points and every interval contains zero.
- Median times are unchanged to within a few per cent, so relaxation does not make the experiments slower to pay off.
- Relaxation in the samples alone (the honest test of the approximation: the loop predicts without it, the sample has it)
  changes nothing beyond the same range, which is the result that matters for the paper.

## Files
`ten_cases_relaxation_corrected.tar.gz` is the whole package that was run, with its own README, the corrected case files,
`setup_torch.sh`, `submit.sh`, `case.sbatch` and the code, including `relax_engine.py`, `relax_tocsy.py` and `test_relax.py`
(the check of the relaxation model against an explicit Redfield simulation of DIPSI-2). Its copies of `engine.py`,
`selexp.py`, `structure.py` and `design_*.py` were flattened into one folder for the cluster and differ from the modules in
`../../loop/`, so the package is kept whole rather than merged into the repository.
