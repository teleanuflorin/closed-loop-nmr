# J-053: analysis plan, fixed before the raw spectra were opened (2026-12-22)

Caveat: we had already read the paper, so we knew which answer it reaches and which peaks it cites.
The plan limits how much that can leak into the numbers; it does not make the test blind.

**Candidates** 6-OH (6,13-diol) and 7-OH (7,13-diol), each averaged over both epimers of the new carbinol.
Main prior 0.5 / 0.5. The peak lists are not reused as evidence (a ChefNMR2 prior would already contain them).

**Common assignment** Both candidates contain CHOH (3.43 / 75.4), CH2 (2.13, 2.05 / 31.3), H5 5.39, Me-19 0.90, Me-20 1.48.
They differ only in the order: 7-OH is H5-CH2-CHOH-C8; 6-OH is H5-CHOH-CH2-C8.

**Evidence**, one spectrum at a time, always as an intensity relative to a reference peak in the same spectrum
that both candidates predict:
1. COSY: H5/CHOH and H5/CH2 cross peaks, relative to CHOH/CH2. Simulated with Spynach from J(geometry).
2. HMBC: Me-19 to 75.4 and Me-19 to 31.3, relative to Me-19 to C8/C9/C3.
3. NOESY: CHOH and CH2 to H5, H3 and Me-19, relative to a reference NOE, from r^-6 of the 3D models.

**Uncertainty** J(HH) sigma 1.5 Hz; 3J(CH) 1-8 Hz and 4J(CH) 0-1 Hz; NOE model error a factor of about 2; measured noise per spectrum.
**Robustness** (a) every peak has a 5 % chance of being uninformative (artefact, overlap, misassignment), which caps
the Bayes factor any one peak can give; (b) leave-one-spectrum-out; (c) prior 0.95 / 0.05 for the thesis structure;
(d) a "none of these" check: is the winning candidate's own predicted data compatible with what was measured?
