# Caption: taxane004_protocol_results.png

**An AI-experiment loop picks short selective NMR experiments and settles the structure of taxane-004 (all simulated).**

(a) ChefNMR2 proposes candidates once, from the 1D peaks. The loop then simulates every available experiment for every candidate, runs the one
with the most expected information per minute, and updates the odds. TOCSY runs first (at most 4) and decides C5 or C7; the vicinal H-H couplings
are treated as unknown, so it cannot move the α/β odds. NOESY then decides α or β from H-H distances in 3D models. The loop stops when one
candidate is above 0.99. It gives up when nothing informative is left, and starts no new experiment after 1 h. In this work the spectrometer step
is simulated too.

(b) Ring C of the four candidates. Square: =CH2 (5.17 and 4.76 ppm). Circle: CH-OAc (5.31 ppm). The real structure is 5α-OAc, the one reported.

(c, d) The two experiments of the example (600 MHz; TOCSY 160 ms, NOESY 400 ms mixing, 2 scans each): the sample and one typical prediction per
candidate, drawn without noise. Tall peaks, including the selected one, are clipped. Shading: regions that are integrated for the update.

(e) Probability after each round, with the total time. The ChefNMR2 votes (7-OAc 0.75, 5-OAc 0.25) were split equally over the epimers, an
assumption. Dotted line: 0.99. The example is the simulated 5α sample whose two spectra lie nearest the median of all 50, among those that needed one TOCSY and one NOESY, at signal-to-noise 1000.

(f) Share of samples decided correctly within a given spectrometer time. 200 simulated samples (50 per candidate) at each signal-to-noise, which is
that of one proton in one scan. Medians include undecided samples, up to the end of their run. Runs can pass 1 h because the last experiment may be
long. "Wrong" means a wrong candidate above 0.99. The samples come from the same model as the predictions, so these numbers are a best case.
When the sample's couplings were off by about 3 Hz (signal-to-noise 1000), 188 of 200 were right, none wrong and 12 undecided.

The NOESY model has no zero-quantum artefacts.
