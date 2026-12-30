# The stop rule: only the option ranked first is compared with the limit

A run ends when a structure passes 0.99, when the time budget is spent, or when the next experiment promises too little
information. The published loop applies that last test to **one** option only: every experiment and number of scans is ranked
by information per minute, and the run ends if the winner promises less than 0.005 bit (`../../loop/design_multi.py`,
`../../loop/design_tocsy_noesy.py`, and the viewers' `engine.js`). A two-scan option that promises almost nothing can take
first place and end a run although a longer one would still have helped.

This folder measures what that costs. **Every number published in this repository and in the paper rests on the rule as it
stands**, so do not change the default without repeating the runs.

## Result

The ten-case study with a known assignment was run twice on the same 1,650 samples per signal-to-noise: once with the
published rule, once with every option below 0.005 bit left out before the ranking, so that the run ends only when none is
left. **Of 4,950 pairs of runs, 146 (3 %) went differently**, nearly all of them longer.

| | signal-to-noise 1000 | 100 | 30 |
|---|---|---|---|
| right constitution, published rule | 98.0 % | 92.7 % | 85.4 % |
| right constitution, every option checked | 98.1 % | 92.8 % | 86.7 % |
| right full structure, published rule | 91.8 % | 80.1 % | 62.3 % |
| right full structure, every option checked | 92.2 % | 81.3 % | 65.0 % |
| median time, published rule | 0.66 min | 1.9 min | 6.9 min |
| median time, every option checked | 0.66 min | 2.0 min | 7.4 min |

The shares of wrong constitutions do not change (0.4, 0.4 and 0.1 %). The fixed set of `../confidence/` still needs between 8
and 16 times the mean time of the loop at signal-to-noise 100. So the published numbers are slightly pessimistic, by 0.1 to
1.3 points, and nothing in the paper's conclusions turns on it.

Not covered: averaged and ignored assignments, taxane-004, and the stress, ring-shape and "none of these" tests. The program
behind `../right_structure_missing/` already compares every experiment with the limit.

These runs also come from the package below, whose "published" arm reproduces the paper's runs within sampling error but not
run by run: its first TOCSY has its own random numbers, so that no result depends on how the work was spread over the cores.

## Files

| | |
|---|---|
| `results/SUMMARY.md` | the tables above and the choice-of-experiments tables, written by `code/summarise.py` |
| `results/summary.csv` | the same numbers as a table |
| `results/runs.tar.gz` | 69,300 lines, one per simulated run: `fin/<case>/runs.jsonl` |
| `code/published.py` | the two arms: the loop as published, and the same loop with only the stop rule corrected |
| `code/run.py`, `code/policies.py`, `code/summarise.py` | the study, the fixed set and the random choices, and the tables |
| `ten_cases_draws_and_stop_rule.tar.gz` | the whole package that was run, with the case files, the paper's runs for comparison and the Slurm scripts |

To repeat the tables from the stored runs, unpack both archives beside each other and run `summarise.py` on the unpacked
`fin/` folder; I checked that it reproduces `SUMMARY.md` and `summary.csv` exactly. The package also holds a third arm, with
sixteen times the parameter draws, which has not been run.
