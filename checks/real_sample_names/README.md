# The CH2 proton names in the program for measured samples

The fix of [`../../LABEL_FIX.md`](../../LABEL_FIX.md) was made for the simulated studies. The program that reads **measured**
spectra, `../../real_sample/`, had the same fault: it built its 3D shapes through `chefnmr2_ten_cases/code/gencase.py`, and
`ring_shapes.py` added more of them without naming their protons. This folder is the test of the correction.

**Result: in 200 simulated samples per signal-to-noise, the correction made no clear difference.** Use the corrected program
anyway, because the old one mixes two protons and this test cannot exclude an effect of a few points.

## What was corrected

| file | change |
|---|---|
| `../../chefnmr2_ten_cases/code/gencase.py` | already corrected on 29 December (names the two protons of a CH2 by geometry) |
| `../../real_sample/ring_shapes.py` | the extra 3D shapes get the same names, two lines in `measure()` |
| `../../real_sample/make_case.py` | it picks no protons itself, it uses `gencase.py`; it now stops with a message if `gencase.py` is the version before the fix |

`FIX_LABELS=0` restores the old names, as everywhere else.

**Case files built before 30 December hold the old names and must be built again**, including the rehearsal files of
`../../real_sample/zerumbone_rehearsal/` and `../../real_sample/four_compound_rehearsal/`. Build the case for a real
measurement with the corrected files.

## The test

Ten cases, 20 simulated samples each, at two signal-to-noise values. Every sample was made with the correct names, as nature
would, and was then read by the old program and by the corrected one. In 15 of 200 samples a selected peak carries no C-H
proton; these are left out, which leaves 185. "Full" means constitution and relative configuration. Ranges are 95 %, paired by
sample (`code/cmp_real.py`, bootstrap of the per-sample difference).

| | old | corrected | change, points |
|---|---|---|---|
| **signal-to-noise 1000**, constitution right | 173 | 173 | 0.0 (−3.2 to +3.2) |
| constitution wrong | 2 | 3 | +0.5 (−1.1 to +2.7) |
| full structure right | 165 | 171 | +3.2 (−0.5 to +7.0) |
| full structure wrong | 7 | 4 | −1.6 (−4.9 to +1.6) |
| **signal-to-noise 100**, constitution right | 153 | 154 | +0.5 (−3.2 to +4.3) |
| constitution wrong | 1 | 1 | 0.0 (−1.6 to +1.6) |
| full structure right | 133 | 134 | +0.5 (−3.8 to +4.3) |
| full structure wrong | 2 | 1 | −0.5 (−1.6 to 0.0) |

No range excludes zero. Spectra per sample (5.24 and 5.16 at 1000; 7.04 and 7.12 at 100) and the quality of the fits are the
same as well. The remaining samples were left open or flagged as fitting no candidate.

These counts are **not** comparable with the test in `../../real_sample/README.md` (56 of 58 and 35 of 38 constitutions right).
There the samples carried the same old names as the program, so a mix-up could not show. Here the samples are always right and
the program may be wrong, which is the situation of a real measurement.

## Further checks

- 963 newly built shapes, 1,713 exchanges of names: naming shapes one at a time and all together gave the same names every
  time (`code/chk_names.py`).
- Old and corrected shape lists have the same number of shapes and the same energies in nine of the ten cases. The exception
  is NMRShiftDB2-257 (zerumbone), which has a CMe2 group: the corrected names also apply to its two methyl carbons, and the
  program compares carbon positions to drop duplicate shapes, so it keeps a slightly different list. With duplicates judged
  before the renaming, the two candidates checked gave the old list exactly (`code/v257.py`).

## Limits

The samples are simulated with the program's own physics. The ten cases are the paper's, and the test says nothing about a
molecule in which one CH2 decides the answer.

## Files

| | |
|---|---|
| `comparison.txt` | the document above, written by `code/cmp_real.py` from `results/` |
| `results/results_{old,new}_{1000,100}.jsonl` | one line per sample, 800 lines in all |
| `code/test_mixed.py` | the test driver: a variant of `../../real_sample/test_real_sample.py` that always draws the samples from the corrected cases (`NATURE`), whatever the program under test uses. It predates `--once` and counts spectra, not recordings |
| `code/chain.sh`, `chain.log` | how the twelve runs were started, and when each finished |
| `code/mkshapes.py`, `code/chk_names.py`, `code/v257.py` | the two sets of case files, the naming check and the zerumbone shape list |

`code/cmp_real.py` runs from this folder. The other scripts carry the paths of the machine they ran on; `mkshapes.py` needs
RDKit 2025.9.6 to rebuild the published shapes.
