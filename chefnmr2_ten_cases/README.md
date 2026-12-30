# Ten ambiguous ChefNMR2 cases, TOCSY then NOESY

**What is measured and what is simulated.** The inputs to ChefNMR2 (1H peaks, 13C shifts, formula) are the experimental test sets of the
ChefNMR2 repository. Every follow-up TOCSY and NOESY here is simulated with Spynach. No follow-up spectrum was recorded.

> **Corrected proton names, 2026-12-29.** `cases/<id>/case.json`, `runs.json` and `log.txt` are the runs repeated after the CH2
> naming fault of [`LABEL_FIX.md`](../LABEL_FIX.md) was corrected; the runs before it are in the Git history at commit `e060a75`.
> The figures in `figures/` were redrawn from the corrected runs with `code/make_case_figure.py` and `code/make_summary_figures.py`,
> and `summary_ten_cases.pdf` with the new `code/make_summary_pdf.py`, which computes every number in it from `cases/*/runs.json`
> (needs reportlab). The first version of that summary, typeset by hand on 2026-12-24, quoted 98 / 94 / 86 % right.

## Default for real samples: average over the 1H assignment
The loop treats the 1H assignment as uncertain by default. `code/run_case.py` therefore runs only the `aware` mode
unless told otherwise: every prediction averages over the plausible assignments of each candidate (`alt` in `case.json`, 40 per candidate).

    python code/run_case.py <case dir>            # default: assignment uncertain, SNR 1000, 100 and 30
    python code/run_case.py <case dir> 4 1000 1600 50 --all    # the comparison in the summary: known, wrong and unnoticed, averaged

- The loop may add scans to an experiment it has already measured. The stored runs were made before that. Add `--once` to work as they did, for
  the figure scripts and the viewers too.
- The results, figures and summary in this folder come from `--all` runs and are unchanged. The figure scripts need `--all` runs.
- A repeated run can pick a different, equally good first experiment, so single runs may differ while the counts agree.
- `run_case.py` still works on simulated samples only. For measured spectra use `../real_sample/`.
- The right assignment can be missing from the 40 for a real sample. That was never the case in the simulations.

## Folders
- `figures/` one taxane-004 style figure per case, plus the two summary figures
- `inputs_and_rankings/`
  - the input peak lists of all screened molecules are in the [ChefNMR2 repository](https://github.com/ml-struct-bio/chefnmr2/tree/main/data)
  - `ten_cases_ranked_candidates.csv` inputs and full ranked candidate list of the ten cases
  - `screen_12_samples.jsonl` 67 molecules, 12 ChefNMR2 samples each; `ranking_100_samples.jsonl` the 17 ambiguous ones, 100 samples
- `cases/<id>/` `case.json` (hypotheses, spin systems, shifts, geometries), `runs.json` (every simulated run and the counts), `log.txt`
- `code/` everything needed to repeat it, including `make_case_figure.py`, `make_summary_figures.py` and `make_summary_pdf.py`,
  which writes the two-page `summary_ten_cases.pdf` from the stored runs and the two summary figures (`python3 code/make_summary_pdf.py`, needs reportlab)

## How the ten were chosen
1. The repository holds no ranked candidates, so ChefNMR2 was run here (public checkpoints, CPU, bfloat16).
2. Pool: 270 molecules from nmrexp, nmrshiftdb2 and specteach (24 to 62 atoms with H, sp3 carbon fraction at least 0.3, at least 7 1H peaks), random
   order, with four molecules already known to be ambiguous put first. 67 were screened before stopping for time.
   The taxanes and the known and novel natural products were not reached.
3. The 17 with a top candidate below 75 % and the reported structure in the list were re-run with 100 samples from all 10 checkpoints.
4. Kept: runner-up with at least one fifth of the winner's votes, reported structure proposed. Exactly ten passed.
5. Hypotheses: candidates with at least 5 % of the votes (2 to 4), and the reported one always. This uses the known answer. A real
   run could miss the right structure, and there is no "none of these" option here.

## Model
- TOCSY: isotropic mixing with the exact Spynach Hamiltonian in the 9 nearest spins (10 for the simulated samples). Vicinal couplings unknown (wide prior).
- NOESY: full relaxation matrix, unknown correlation time, 25 % weight on other conformers.
- Data: integrals of multiplet regions, with noise. SNR is that of a one-proton singlet in one scan (`noise_1scan` in `../loop/selexp.py`), as for taxane-004.
- At most 4 TOCSY, then NOESY. Stops at 0.99 for one stereoisomer; no new experiment is started after 1 h. A stage also ends when
  the experiment **ranked first** by bits per minute promises less than 0.005 bit; the other options are not checked, which ends about 3 % of
  the runs earlier than a full check would (`../checks/stop_rule/`). Every stored result rests on this rule.
- Up to 4 stereoisomers per structure, votes split equally. The reported one is always included.
- Three ways to treat the 1H assignment: `known` (correct, the main result), `unaware` (the sample has another plausible assignment and the
  predictions ignore that), `aware` (predictions average over 40 plausible assignments, the right one always among them).
- 1H shift model trained on nmrshiftdb2 without any ChefNMR2 test molecule: mean error 0.21 ppm. Automatic assignment with it is right for 64 % of
  proton groups, and for all groups of a molecule in 15 of 103 molecules.

## Limits
- The samples come from the same model as the predictions, which is a best case. No zero-quantum artefacts, no impurities.
- The number of model draws in `aware` mode (4000) was set after seeing too many wrong decisions with 1000 on NMRShiftDB2-064.

## Sources
ChefNMR2: https://github.com/ml-struct-bio/chefnmr2. nmrshiftdb2 data: nmrshiftdb2 Database License (its text is in the ChefNMR2 repository).
