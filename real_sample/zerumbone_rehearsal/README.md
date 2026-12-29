# Zerumbone rehearsal, all spectra simulated

> **Old proton names.** These runs were made before the CH2 naming fault of [`LABEL_FIX.md`](../../LABEL_FIX.md) was corrected on 2026-12-29, and were not repeated. The ten-case runs in `chefnmr2_ten_cases/` were, so numbers taken from there no longer match the ones stored here to the last point.


**Provisional (2026-12-25).** These runs used the older baseline fit and the older set of 3D shapes. Both have since changed
(`../README.md`), and the numbers below have not been produced again. The rehearsal on four other compounds,
`../four_compound_rehearsal/`, uses the present program.
- Input: published peak list and the six ChefNMR2 structures with at least 2 of 73 valid votes (`sample_rehearsal.json`), 600 MHz, up to 4 stereoisomers each.
- Sample: always zerumbone (E,E,E). 10 samples x SNR 1000 and 100 (one proton, one scan) x two candidate lists: with zerumbone (`b6`) and without (`b5`).
- `base.py` prepares the sessions, `reh.py` runs the loop (at most 12 spectra), `conf.py` adds three fixed NOESY scans to every decided run without MISFIT.
- `reh.jsonl`, `conf.jsonl`: one line per run. "p" is the odds of the best structure (stereoisomers summed).
- With zerumbone: 20 of 20 right at 0.99, and all at least 0.999 after the three extra scans. Stereochemistry decided right at 0.99 in 18.
- Without: a wrong structure at 0.99 in 7 of 20, 6 MISFIT, 7 undecided. After the three extra scans, 3 of 20 still at 0.999 or more.
- The 0.999 rule was chosen after seeing these runs. Same physical model for samples and predictions, so this is a best case.
- Run `base.py`, `reh.py 0 10`, `conf.py` in this order from an empty working folder. They write to `./run` there.
