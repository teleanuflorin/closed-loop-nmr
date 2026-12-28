# The worked example of the paper: two esters

`esterloop.py` is the loop of `../../loop/design_loop.py` with the two choices made for the worked example:
at least eight scans in every experiment, and, among experiments within 2 % of the best rate, the one whose
expected transferred signal is largest, so that a chemist can check the deciding peak by eye. Both choices
were made so that the peak can be seen, not to improve the result.

    # from the repository root, after building the library (examples/README.md, Quick start)
    python examples/ester/ester_repeats.py . 5 200 200      # repeats at signal-to-noise 5: adaptive and random choice

The case itself is `../case_ethyl_butanoate.json` (ethyl butanoate against propyl propanoate, assumed starting odds
0.53 / 0.47). Simulated spectra only. The noise of the ranking in this example is in `../../checks/confidence/ranking_noise/`.
