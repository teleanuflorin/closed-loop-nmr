# The worked example of the paper: two esters

`esterloop.py` is the loop of `../design_loop.py` with the two choices made for the worked example:
at least eight scans in every experiment, and, among experiments within 2 % of the best rate, the one whose
expected transferred signal is largest, so that a chemist can check the deciding peak by eye. Both choices
were made so that the peak can be seen, not to improve the result.

    cd ..                                   # the scripts run from the repository root
    python ester_example/ester_repeats.py . 5 200 200      # repeats at signal-to-noise 5: adaptive and random choice

The case itself is `../case_ethyl_butanoate.json` (ethyl butanoate against isopropyl propanoate, starting odds
0.53 / 0.47 from ChefNMR2). Simulated spectra only. The noise of the ranking in this example is in `../trust/ranking_noise/`.
