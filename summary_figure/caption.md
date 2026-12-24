# Caption: bayes_nmr_summary.png

**Bayesian choice of short NMR experiments, on a simulated and a recorded taxane case.** (a) The protocol.
(b-d) Taxane-004, all simulated. (b) Ring C of the four candidates. (c) Predicted selective TOCSY spectra (600 MHz; 40 ms, then
160 ms mixing) and the simulated sample, drawn without noise; tall peaks are clipped and each step has its own scale. The update uses the
integrals over the shaded regions. Right: HMBC integrals, mean +- 1 SD of 300 parameter draws; line, simulated sample. (d) Probabilities after each
experiment. The ChefNMR2 votes (7-OAc 0.75, 5-OAc 0.25) were split equally over the epimers, an assumption. The confirmation
starts again from equal odds and stops at 0.95. Times assume a signal-to-noise of 1000 per scan for one proton. This is one run; in 40
simulated runs, all were decided and 39 were right.
(e-g) J-053, recorded spectra (500 MHz, CDCl3; doi 10.5281/zenodo.24841458). (e) Ring C of the two candidates; both
epimers of the new carbinol are averaged. (f) Top: regions read (solid boxes) and reference peaks (dotted). The NOESY reference
(H13-H3) and the CHOH-CH3 region are not shown. Bottom: peak ratios, recorded and predicted (median, 90 % range). CHOH-H3 lies outside the
7-OH range when both epimers are pooled. (g) Probability of 7-OH, allowing a 5 % chance that any peak or whole spectrum misleads; the
whole-spectrum allowance was added after the first result. Dotted line, 0.99.
J-053 tests the updating, not the choice of experiment, and was not blind: the paper was read first. It has no "none of these" candidate.
