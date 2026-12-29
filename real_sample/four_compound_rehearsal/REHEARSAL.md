# Rehearsing the closed loop on four compounds

> **Old proton names.** Run before the CH2 naming fault of [`LABEL_FIX.md`](../../LABEL_FIX.md) was corrected on 2026-12-29, and not repeated.


What a real run would look like for four compounds, all simulated, before any spectrum is recorded.
The sessions and the ChefNMR2 output file are not stored here, only the result of every run
(`run/<id>/runs.jsonl`) and the code. Cost and purchase notes are kept outside this repository.

Simulated rehearsal for α-humulene, (−)-trans-caryophyllene, limonin and isopimpinellin — the same
exercise already done for zerumbone, run before anything is ordered. Everything here is simulated:
no spectrum was measured.

All numbers below are from the **corrected spectrum reader** of 2026-12-25 (the new `spectra.py`
and `real_sample.py` in `spynach_bayes_design/real_sample/`). An earlier version of this document
reported higher "no candidate fits" rates; those came from the old cubic baseline fit and are
superseded. The old records are kept in `run/<id>/runs.jsonl`, the corrected ones in
`run/<id>_b/runs.jsonl`.

## How the rehearsal was run

1. ChefNMR2 (the 10 released checkpoints, 100 samples, seed 0) on each compound's **published**
   1H/13C peak list. Every structure with at least 2 valid votes becomes a candidate; the real
   structure is never added by hand.
2. Up to four diastereomers per candidate, 3D shapes from ETKDG + MMFF94s.
3. The 1H assignment is treated as unknown and averaged over 40 plausible assignments, TOCSY first
   with vicinal couplings unknown, then NOESY.
4. 10 simulated samples per cell, at signal-to-noise 1000 and 100 for one proton in one scan. Each
   is run twice: with the real structure among the candidates, and with it removed.
5. At most 12 spectra chosen by expected information per minute, decided at posterior 0.99, then
   three fixed confirmation NOESY (400 ms, 32 scans) and a 0.999 threshold.

## What ChefNMR2 alone gives

| compound | votes for the real structure / valid votes | candidates kept | nearest rival |
|---|---|---|---|
| isopimpinellin | 44 / 99 | 4 | furan-reversed isomer, 43 votes |
| (−)-trans-caryophyllene | 65 / 88 | 20 | ring-contracted isomer, 7 votes |
| α-humulene | 58 / 84 | 24 | double-bond-shifted isomer |
| limonin | 36 / 72 | 28 | — |

## Loop outcomes, 10 simulated samples per cell

`loop` = verdict at 0.99; `after` = after the three confirmation NOESY at 0.999.

### With the real structure among the candidates

| compound | SNR | loop | after | stereochemistry right / wrong | median spectra | median min |
|---|---|---|---|---|---|---|
| α-humulene | 1000 | **right 10** | right 9, misfit 1 | 10 / 0 | 5 | 3.6 |
| α-humulene | 100 | **right 10** | right 9, misfit 1 | 9 / 1 | 8 | 6.4 |
| caryophyllene | 1000 | **right 10** | right 7, open 3 | 6 / 2 | 6 | 4.1 |
| caryophyllene | 100 | right 7, misfit 3 | right 5, misfit 3, open 2 | 3 / 1 | 10 | 8.2 |
| limonin | 1000 | right 6, open 2, wrong 1, misfit 1 | right 3, open 6, misfit 1 | 0 / 5 | 11 | 7.8 |
| limonin | 100 | **right 9**, open 1 | right 6, open 4 | 0 / 8 | 10 | 7.3 |
| isopimpinellin | 1000 | right 8, open 2 | right 8, open 2 | 8 / 0 | 7 | 4.9 |
| isopimpinellin | 100 | not decided 10 | not decided 10 | 0 / 0 | 10.5 | 10.6 |

### With the real structure removed

| compound | SNR | loop | after |
|---|---|---|---|
| α-humulene | 1000 | wrong 8, misfit 2 | wrong 3, misfit 3, not decided 4 |
| α-humulene | 100 | wrong 8, misfit 2 | wrong 6, misfit 4 |
| caryophyllene | 1000 | wrong 7, not decided 2, misfit 1 | wrong 3, not decided 6, misfit 1 |
| caryophyllene | 100 | wrong 7, misfit 2, not decided 1 | wrong 6, not decided 2, misfit 2 |
| limonin | 1000 | wrong 5, not decided 4, misfit 1 | wrong 3, not decided 6, misfit 1 |
| limonin | 100 | wrong 4, not decided 4, misfit 2 | not decided 8, misfit 2 |
| isopimpinellin | 1000 | wrong 10 | **not decided 10** |
| isopimpinellin | 100 | wrong 2, not decided 8 | **not decided 10** |

**This is now the main weakness.** When the right structure is not among ChefNMR2's candidates,
the loop accepts a wrong one in most runs at 0.99, and the confirmation step catches only part of
it: 3 to 6 of 10 wrong answers survive for humulene and caryophyllene. For isopimpinellin and (at
SNR 100) limonin the confirmation catches everything. In the four compounds here ChefNMR2 does
list the real structure, so this is a risk for unknowns, not for these four — but it is the
number to quote, and it is worse than it looked while the false misfits were
masking it.

![Outcome of the loop and time used](loop_outcomes.png)

## Which experiments to expect

The loop asks for more selective NOESY than TOCSY, almost always at 8 scans. Each compound starts
with one or two selective TOCSY on a crowded aliphatic proton to fix the spin systems, then spends
the rest on NOESY at 400 and 800 ms.

| compound | TOCSY chosen | NOESY chosen | what the loop asks for first |
|---|---|---|---|
| isopimpinellin | 80 | 102 | NOESY 8.11 and 6.99 ppm, 800 ms; TOCSY 160 ms on the same two |
| α-humulene | 34 | 97 | TOCSY 1.89 ppm 40 ms, then NOESY 2.49 / 1.62 / 1.41 ppm |
| caryophyllene | 46 | 116 | TOCSY 1.47 ppm 40 ms, then NOESY 1.47 ppm |
| limonin | 69 | 121 | NOESY 0.98 ppm 400 ms, TOCSY 2.58 and 1.84 ppm 40 ms |

TOCSY mixing is 20–40 ms on the aliphatic compounds and 160 ms on isopimpinellin; NOESY mostly 400
and 800 ms. Set up selective 1D TOCSY and NOESY with a zero-quantum filter on those protons before
the sample goes in.

## How long it takes

Median spectrometer time is **4 to 11 minutes** per sample, with a worst case of 21 minutes
(isopimpinellin at SNR 100). This is the time of the recorded spectra alone; shimming, locking, the
1D 1H/13C and PSYCHE for the ChefNMR2 input, and the shaped-pulse calibrations are on top. Budget
an hour of instrument time per compound for the whole loop.

## Compound by compound

### α-humulene — best of the four
Right in 10 of 10 at both noise levels with the structure listed, the right ring shape in 10 and 9
of 10, and the fastest: median 3.6 and 6.4 minutes. Nothing to watch except conformational exchange (below).

### (−)-trans-caryophyllene — good
Right in 10 of 10 at SNR 1000 and 7 of 10 at SNR 100, median 4 to 8 minutes.
Stereochemistry is less certain than humulene's (6 of 10, then 3 of 10). The 3 remaining "no
candidate fits" at SNR 100 are the residue of the baseline problem described below; they are not a
reason to skip it.
Real caryophyllene populates three conformers, 48 / 28 / 24 %, with slow ββ exchange (Hübner,
Rissom & Fitjer, *Helv. Chim. Acta* 1997), which our model does not represent, so expect doubled
1H signals in the real spectrum.

### limonin — good for constitution, not for configuration
Right in 9 of 10 at SNR 100 and 6 of 10 at SNR 1000. But the **configuration is wrong in 5 to 8 of
10 runs**, because the real stereoisomer is 80th of 214 by MMFF energy (74 kJ/mol above the
lowest) and the candidate builder never lists it unless it is forced in. Raise the diastereomer
limit before a real run, or limonin will confidently return the wrong cage.
Solubility in acetone is not documented (Cayman: ~10 mg/mL in DMSO, ~25 mg/mL in
DMF). If it will not dissolve at 25 mM in acetone-d6, the fallback is 19 mM from one pack, or
DMSO-d6.

### isopimpinellin — only decidable on a concentrated sample
This is a reversal of what I said earlier, and the baseline fix is why. At signal-to-noise 1000 it
is now right in 8 of 10 with the correct ring positions, in 4.9 minutes. At signal-to-noise 100 it
still decides nothing in 10 of 10. So it is decidable, but only on a strong sample: ChefNMR2 splits
44 to 43 between it and the furan-reversed isomer, the molecule is flat with 6 peaks, and both
OCH3 groups sit as one 6H singlet at δ 4.16 in CDCl3 (*Molecules* 2014, **19**, 12031), so the
evidence is thin and needs good statistics.
In its favour: 20 mg in 0.55 mL is about 148 mM, far above the 20–50 mM target, so a high
signal-to-noise sample is easy to make. Against it: the only peak list we have comes
from one unreviewed preprint (rs-3073212) whose phellopterin list looks wrong. A selective HMBC
(whether H-4 and the furan H-3' correlate to the same carbon) would settle it outright, but HMBC
is not in the loop's menu.

## The false "no candidate fits", and how it was found

The first pass of this rehearsal rejected caryophyllene in 14 of 20 runs and humulene in 10 of 20,
with the right structure listed. The cause was in our own spectrum reader, not in the chemistry:
the baseline correction fitted a cubic, which cannot follow the baseline roll the simulated
recording adds. In caryophyllene's crowded 1–2.5 ppm region there are almost no signal-free points,
so every integral there shifted together by about 0.025 protons, and the code treated that common
shift as independent noise in each region. NOESY cross peaks are that small, so they took the hit.

Excluded along the way, each with 20 runs: the number of model draws (4× made it worse, 17 of 20),
the conformer-energy jitter (σ = 0 instead of 4 kJ/mol: 15 of 20), the NOE-distance spread (0.05:
17 of 20; 0.4: 17 of 20), and spin-cluster truncation (the cluster size only enters the TOCSY
prediction, while 21 of 23 misfitting spectra were NOESY). The corrected reader now gives no false
misfit in 564 spectra across the ten reference cases.

## Before measuring

- Set the diastereomer limit so the real stereoisomer is among the candidates (limonin: it is 80th
  by energy; zerumbone needed `--max-iso 8`).
- Check for exchange peaks before trusting NOESY on humulene and caryophyllene: both are
  conformationally mobile and their spectra are temperature dependent
  (Dev et al., *JACS* 1968, **90**, 1246).
- Run ChefNMR2 with nothing else on the machine; other jobs beside it make it about 5× slower.

## Files

One JSON line per run. Corrected reader: `run/<id>_b/runs.jsonl` and `summary_b.json`. First pass,
old baseline fit: `run/<id>/runs.jsonl`, plus the diagnostic sets `NMRShiftDB2-073_x4` (4× draws),
`_c0.0` (no conformer jitter) and `_r0.05`, `_r0.4` (NOE-distance spread). Code in `code/`.
