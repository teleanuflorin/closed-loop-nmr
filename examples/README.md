# Examples

> **Corrected proton names, 2026-12-29.** The taxane-004 case, its other ring shapes and the runs in `results/taxane004*` were
> remade after the CH2 naming fault of [`LABEL_FIX.md`](../LABEL_FIX.md) was corrected, and `summary_figure/taxane004_protocol_results.png`
> was redrawn from them. `summary_figure/bayes_nmr_summary.png` shows the first taxane study, whose couplings were typed in by hand, and is unaffected.


Three small cases that show the loop step by step: two esters, SpecTeach-190 and taxane-004, here with TOCSY only. Run every command
from this folder. The programs are in `../loop/`.

| | |
|---|---|
| `case_*.json`, `make_case_*.py` | the cases and the scripts that write them |
| `alternative_conformers_taxane004.json` | other ring shapes of taxane-004, for the NOESY step |
| `results/` | outputs of the runs |
| `ester/` | the worked example of the paper, with its two choices |
| `summary_figure/` | protocol and taxane-004 figures, with captions |
| `fig_multi.py`, `fig_tocsy_noesy.py` | figures of the taxane-004 runs in `results/` |
| `single_experiment_ajk070.py` | which single experiment would settle AJK-070 (see `../published_spectra/ajk070/`) |
| `chefnmr2_runs/` | the ChefNMR2 runs behind the starting odds |

Taxane-004 with NOESY, HSQC and HMBC is described in `../loop/README.md`.

## The loop with TOCSY only

A worked example of the loop

1. 1D 1H and 13C spectra are measured,
2. an LLM/generative tool (ChefNMR2) proposes candidate structures with probabilities,
3. we **design the next short experiment** that maximises expected information gain about
   *which candidate is right* per minute of spectrometer time,
4. run it (here: simulate it), update the odds with Bayes' rule, and repeat until one
   candidate passes 0.99.

All spin dynamics use **Spynach** (https://github.com/ajerschow/spynach, the Python port of
Spinach), in the `zeeman-hilb` formalism.

## Quick start

```bash
pip install "spynach @ git+https://github.com/teleanuflorin/spynach.git" matplotlib
export OPENBLAS_NUM_THREADS=4          # see Spynach README: avoids BLAS oversubscription
python ../loop/seltocsy.py                     # self-test against spynach.evolution (~1 s)
python ../loop/build_library.py case_ethyl_butanoate.json    # ~1 min on 4 cores
python ../loop/design_loop.py case_ethyl_butanoate.json                       # truth = ethyl butanoate, SNR 2
python ../loop/design_loop.py case_ethyl_butanoate.json --snr 0.3             # very dilute sample
python ../loop/design_loop.py case_ethyl_butanoate.json --truth-candidate 1   # truth = propyl propanoate
```

Each run writes `results/truth<i>_snr<x>/` with `summary.json`, `eig_table.csv` (every
experiment's EIG, time and bits/min at every step), `posterior_vs_time.png`,
`first_experiment.png` and `eig_per_minute_step1.png`. The results from my run are included.

## Browser version

Open `../viewers/tocsy_only.html` in any browser (it works offline and needs no install). The Spynach spectra library is
embedded in the page. The design (EIG per minute over every target, mixing time and scan
count) and the Bayesian updates run live in JavaScript (`../viewers/source/tocsy_only/engine.js`, a port of
`design_loop.py`; `node ../viewers/source/tocsy_only/test_engine.js` checks it against the Python numbers). You can
choose the ground truth, the SNR, the prior, the stop threshold and the noise seed. You can
click any cell of the heat map to run a different experiment from the one recommended.
The spectra panel shows the full-resolution Spynach spectra (2x zero-filled, 0.37 Hz per
point), zoomed on each multiplet, so the splittings are visible; a toggle switches to the
0.01 ppm bins that the statistics actually use, and to the whole ppm range. For predictions it
draws each candidate's most probable parameter draw, with the next most probable draws faint
(a weighted mean would smear the multiplets). The full-resolution measured trace is the truth
plus white noise drawn conditional on the binned data, so its bin sums equal the data `y`.
Rebuild it after changing the case with:
`python ../loop/build_library.py case.json && python ../loop/build_fine.py case.json && python ../viewers/source/tocsy_only/export_web_data.py case.json && python ../viewers/source/tocsy_only/make_html.py`
(`build_fine.py` is optional: without `results/fine.npz` the page shows the bins only).

## The case

ChefNMR2's repository ships its test sets (`data/*.jsonl`: formula, SMILES, 1H/13C peak
lists) but no candidate lists, and running the model needs a GPU and 11.5 GB of checkpoints,
so I did **not** run ChefNMR2. I took **SpecTeach-059** (C6H12O2, reported structure ethyl
butanoate) and built the classic ambiguity for its peak list:

| candidate | SMILES | prior (assumed) |
|---|---|---|
| ethyl butanoate (truth) | `CCCC(=O)OCC` | 0.53 |
| propyl propanoate | `CCC(=O)OCCC` | 0.47 |

Both explain the same five multiplets (4.12 2H, 2.28 2H, 1.66 2H, 1.25 3H, 0.95 3H) and the
same 13C count. With multiplicities reported as "m", 1D peak lists can't separate them; the
connectivity can. **The priors are illustrative ChefNMR2-style vote fractions**; replace them
with `out["candidates"][i]["vote_fraction"]` from `ChefNMR2.elucidate()` once you run it.

Everything about the case lives in `case_ethyl_butanoate.json`: candidates as spin fragments
(groups of equivalent protons, each assigned to a measured multiplet, plus predicted J's),
prediction uncertainty, ground truth, acquisition, the experiment menu, noise and stopping rule.

## How it works

**Forward model (`seltocsy.py`, Spynach).** Each candidate is a set of isolated spin fragments
(ester O and C=O break the J network): ethyl (5 spins) + butanoyl (7) or propyl (7) +
propanoyl (5). For each fragment Spynach builds the spin system at 14.1 T, the full
strong-coupling Hamiltonian (`assume "nmr"`) and the pure-J Hamiltonian
(`assume "nmr","couplings"`) used for isotropic mixing. The experiment is an idealised
**z-filtered selective 1D TOCSY**:

`selective Gaussian 90 (30 Hz) on one multiplet -> isotropic mixing tau_m -> z-filter with ideal ZQ suppression -> 90 -> acquire`

Mixing time 0 is plain selective excitation. Acquisition is done analytically in the
eigenbasis of H and checked against `spynach.liquid`/`spynach.evolution` (relative error
1e-12, `python ../loop/seltocsy.py`). Spectra are normalised to 1 per proton and integrated into
0.01 ppm bins, the data vector `y` used by the statistics.

**Prediction uncertainty → particles (`build_library.py`).** For each candidate we draw 48
parameter sets (shift jitter 0.004 ppm around the assigned multiplet, J ± 0.5 Hz) and simulate
all 5 targets × 5 mixing times. That gives `p(y | candidate, experiment)` as a mixture of
Gaussians around the particles, with noise variance `sigma_noise^2/ns + sigma_model^2`.

**Design (`design_loop.py`).** The belief is weights `W[m,k]` over (candidate, particle). For
each experiment e = (target, mixing, ns) we estimate

`EIG(e) = H[p(m)] - E_y H[p(m | y, e)]`

by nested Monte Carlo (600 synthetic outcomes, common random numbers across experiments, the
generating particle left out of its own likelihood), divide by the experiment time
`(ns + 2 dummy) × (d1 + selective pulse + tau_m + aq)`, run the best one, and update
`W ← W · N(y; mu_e, sigma^2)`. Measurements are simulated from a ground-truth parameter set
that is *not* one of the particles (its J's differ from the predictions), so the model is
never exactly right, as in reality.

## Results

| scenario | design picks (step 1) | steps to p > 0.99 | time | 20 noise replicates |
|---|---|---|---|---|
| truth ethyl butanoate, SNR 2 | sel-TOCSY 1.25 ppm, 40 ms, ns 2 | 2 | 0.4 min | 20/20 correct, median 0.4 min |
| truth ethyl butanoate, SNR 0.3 | sel-TOCSY 1.25 ppm, 40 ms, ns 16 | 7 | 9.8 min | 20/20 correct, median 8.1 min, max 15 min |
| truth propyl propanoate, SNR 2 | same | 2 | 0.4 min | 20/20 correct |
| truth propyl propanoate, SNR 0.3 | same | 5 | 6.0 min | 20/20 correct, median 8.1 min, max 26 min |

SNR = peak height / RMS noise of a one-proton singlet in a single scan (mass-limited sample).

Why the design picks the 1.25 ppm methyl at 40 ms: in ethyl butanoate it is the OCH2**CH3**
and relays to 4.12 ppm; in propyl propanoate it is C(=O)CH2**CH3** and relays to 2.28 ppm.
One selective experiment therefore lights up a *different* multiplet under each hypothesis,
and the methyl's 3H gives the most magnetisation to start with. Exciting 4.12 ppm (the
"obvious" choice) is second best; 1.66 ppm is nearly useless because the CH2 couples to
something at 2.28 or 4.12 *and* to 0.95 in both structures; 0 ms (selective excitation only)
carries almost no information at these 0.01 ppm bins. 40 ms is enough for one-bond-step
transfer; longer mixing spreads magnetisation further and costs time
(`eig_per_minute_step1.png`).

## Assumptions to revisit (all marked in the case file)

- **Priors** are assumed, not from a ChefNMR2 run. Also, ChefNMR2 already used the 1D data,
  so the existing 1D is not re-used as evidence (that would double count).
- **Shifts/J's**: shifts tied to the measured multiplets via an assignment per candidate; J's
  are textbook vicinal values. For real candidates you need a shift/J predictor (e.g. DFT
  GIAO + J, or an ML predictor) and an automatic proton-to-multiplet assignment.
- **Idealised sequence**: perfect selective pulse acting on each spin by its chemical shift
  (not line by line), ideal isotropic mixing (no DIPSI offset effects, no ROE/NOE or
  relaxation during mixing), perfect zero-quantum suppression, full relaxation between scans.
- **Noise**: white and independent per 0.01 ppm bin; known absolute intensity scale (no free
  receiver-gain or T1-saturation factor). A per-bin model error (0.002 proton) guards against
  overconfidence.
- **Experiment menu** is only selective 1D TOCSY. Spynach already has NOESY, HSQC and
  Redfield relaxation, so selective 1D NOESY/ROESY and selective HSQC-type experiments are the
  natural additions (they are needed for stereo/regio-isomers that share a spin network).

## Files

- `case_ethyl_butanoate.json`: the case (candidates, priors, uncertainty, truth, menu, noise).
- `../loop/seltocsy.py`: Spynach forward model and self-test.
- `../loop/build_library.py`: particle simulations → `results/library.npz`.
- `../loop/design_loop.py`: EIG/time design, simulated measurement, Bayesian update, plots.
- `results/`: outputs of the runs above.


## Second example: SpecTeach-190, with real ChefNMR2 priors

`case_specteach190_acetates.json`, results in `results/specteach190/`. Here ChefNMR2 was actually
run (CPU, the 10 released checkpoints, 100 samples, seed 0; `chefnmr2_runs/run_chefnmr2.py`).
For the SpecTeach-190 peak list it proposes

| candidate | SMILES | ChefNMR2 vote fraction (= prior) |
|---|---|---|
| 2-ethylbutyl acetate (reported structure, truth) | `CCC(CC)COC(C)=O` | 0.6566 |
| 2-methylpentyl acetate | `CCCC(C)COC(C)=O` | 0.3131 |
| 2,3-dimethylbutyl acetate | `CC(=O)OCC(C)C(C)C` | 0.0303 |

It was found by screening 25 simple SpecTeach molecules at 20 samples
(`chefnmr2_runs/screen_20samples.jsonl`): ChefNMR2 gives 1.0 to almost all of them, including
SpecTeach-059 (so the first example's 0.53/0.47 priors are illustrative only).

Each candidate is an acetyl singlet plus one 13-spin fragment. Fragments above 8 spins use
`Simulator.fragment_fids_blocked` (Mz-block diagonalisation, Walsh-Hadamard form of the z-filtered
state, FFT of a fine frequency grid; agrees with the dense path to 3e-5, see `python ../loop/seltocsy.py`).
The library uses 24 parameter draws per candidate (about 25 min on 4 cores, and the same again for
`build_fine.py`). Shifts of groups that share a measured multiplet get fixed offsets (`dppm`) in the
case file: these are my assumptions, not predictions.

```bash
python ../loop/build_library.py case_specteach190_acetates.json --out results/specteach190/library.npz
python ../loop/build_fine.py case_specteach190_acetates.json --out results/specteach190/fine.npz
python ../viewers/source/tocsy_only/export_web_data.py case_specteach190_acetates.json --lib results/specteach190/library.npz \
       --fine results/specteach190/fine.npz --out results/specteach190/web_data.json
python ../viewers/source/tocsy_only/make_html.py      # picks up results/web_data.json and results/*/web_data.json
```

## Third example (opens first): taxane-004, ChefNMR2's two regioisomers

`case_taxane004_abeotaxusin.json` (written by `make_case_taxane004.py`), results in `results/taxane004/`.
15-Hydroxy-11(15→1)abeo-taxusin, C28H40O9, from ChefNMR2's `data/taxanes.jsonl`. ChefNMR2 (CPU, 100
samples, seed 0; only 19 samples gave a structure, about 12 min) ranks the 7-OAc regioisomer first
(0.158) and the reported 5-OAc structure second (0.053); the ChefNMR2 web page shows 22 % / 7.6 % for the
same pair. Priors: the two renormalised, 0.75 / 0.25.

Only ring C differs (C4(=CH2)-C5H(OAc)-C6H2-C7H2-C8 vs C4(=CH2)-C5H2-C6H2-C7H(OAc)-C8), so the model is
one 10-spin fragment (H20a/b, H3, H2a/b and ring C), the H9/H10 and H13/H14 systems and the methyl
singlets. The assignment of the reported multiplets and all couplings (with per-coupling sigmas) are my
assumptions; see the docstring of `make_case_taxane004.py`. The truth is the reported structure with its
parameters drawn once from its own uncertainty model (seed 2024).

The page's "Decision workflow, step by step" card shows, for every step: the odds before, the five best
experiments by bits per minute, the measurement (spectra below, predictions with the odds before the
step), the Bayes factor and the new odds. Click a step to see it.

## Selective NOESY, HSQC and HMBC (since 2026-12-22)

The experiment menu now goes beyond TOCSY: see `../loop/README.md` (`selexp.py`, `structure.py`,
`design_multi.py`, example `case_taxane004_stereo.json`). The scripts and cases above work as before.
