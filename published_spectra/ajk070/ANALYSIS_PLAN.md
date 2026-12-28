# AJK-070: analysis plan, written before any spectrum was opened (2026-12-22)

Seen so far: the SpecDeck paper (accepted structure, the agent's wrong one, and that it called its HMBC evidence weak),
the sample README and the acquisition parameters. No peak list, no spectrum, no agent report for this sample. **Not blind.**

**Candidates** (all C9H7ClN2O)
- A, accepted: 2-chloro-4-vinyl, 5-acryloyl pyrimidine. A = ring vinyl next to the acryloyl group.
- B, proposed by the agent: 4-chloro-2-vinyl, 5-acryloyl pyrimidine. Vinyl between the two N.
- N, "none of these": half on the other 10 ways to put acryloyl, vinyl, Cl and H on the four pyrimidine carbons, half on an
  unstructured alternative in which every measured peak is equally likely anywhere in the range the spectrum can show.

**Prior** A 0.45, B 0.45, N 0.10. Also reported: 0.05 for A (as for J-053), and N 0.02 to 0.5.

**Evidence** HMBC only (two recordings, averaged; they share one chance of misleading). COSY and HSQC give assignments that
are the same for every candidate. There is no NOESY. 13C shifts are not evidence (they are in a ChefNMR2 prior already).
- Columns: ring H; ring-vinyl CH and =CH2; acryloyl CH and =CH2. Rows: the four carbons without H (C=O, three ring carbons).
- Each column gets a free overall scale, so only the pattern within a column counts. Not-seen peaks count, at the noise level.
- Carbons closer than the F1 resolution are one box; predicted intensities are added there.
- Which ring carbon is which peak is not assumed: all orders are averaged, weighted with rough predicted shifts (sigma 6 ppm), and
  the weights are normalised within each candidate, so shifts help to assign but do not vote for a candidate.

**What should decide** ring-vinyl CH to C5: three bonds in A, five in B. Ring H to C-Cl against C-vinyl: in A the C-Cl is C2
(between the N), in B it is C4; 3J(C2,H6) is usually larger than 3J(C4,H6).

**J(CH) ranges, Hz** (wide, from general knowledge, not looked up): 2J 0-7 (ring H to C5 3-10); 3J in the ring 3-13, C2/H 7-13 and C4/H 3-8;
3J vinyl CH to ring CH-type position 2-7; 3J to =CH2 5-14; 4J 0-1.5; 5J 0-0.7. Transfer sin(pi J 62.5 ms) and the t2 evolution, as for J-053.

**Uncertainty** ln intensity error 0.5; 5 % chance per peak and 5 % for the whole spectrum of being uninformative.
**Decision** "decided" only if one hypothesis passes 0.95 at the main settings and stays above 0.90 in the checks; else "undecided".
**Checks** outlier 1 / 20 %, error x2, 4J up to 2.5 Hz, each recording alone, leave-one-column-out, synthetic data from A, B and N,
and whether the winner's own predictions cover what was measured.

**Then, simulation** the selective 1D library ranks which experiment would best separate A, B (and the closest of N) per minute.
