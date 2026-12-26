# Unresolved questions and missing results

## Missing results

1. Trace-Walk on the chamber 5/2 cm mesh (`chamber_h5p2_W_np1_nt1`): stopped deliberately
   after about 2 h; no result. The ratio of TW to TH on that mesh is not measured.
2. Trace-Hull on one process on the duct meshes T1r and T1rr: never requested, not run. The
   ratio of TW to TH cannot be formed there, although TW exists (156.7 s, 1591.9 s).
3. Trace-Hull without the correction on 2, 4 and 8 processes exists only for the duct T2r;
   for the chamber the counts are 1, 16 and 32.
4. Error maps of A and C at 49d968252: the figures of the repository are from 42fea7481. They
   were not regenerated, because existing figures were to be kept.

## Questions for the author

1. The new TW times are single runs. The campaign's three TW runs on T2r were 645, 573 and
   486 s (33% apart), while every other TW triple agrees within 7%. Is the T2r value of 486 s
   to be trusted as it stands, or should that case be repeated?
2. The exact reference for the random materials (`blocks_random.csv`) is new. It reproduces
   the checkerboard errors to round-off, but the author has not reviewed it.
3. The rule for a duct cell "cut by a shadow boundary" is new (the four nodes do not see the
   duct boxes through the same faces). The chamber rule is the existing one.
4. `cases_followup_*.json` marks the TW runs with `timing_rule_met: false` and
   `single_run: true`. A table script that prints a dash when `timing_rule_met` is false will
   hide them; the manuscript must decide how to show single runs.

## Points that could affect the manuscript

1. In the chamber the conservation correction makes the air cells that are not cut by a beam
   edge 20 to 80 times less accurate, and leaves the other regions unchanged.
2. On one process SW is faster than TH on the tetrahedral meshes except T1.
3. The ratio of TW to TH grows with refinement; it is not a constant of the method.
4. In parallel runs the phase times are those of rank 0 and do not add up to the solver time;
   rank 0 waits for slower ranks outside its phases.
5. The 10/2 cm and 5/2 cm chamber meshes have about 830,000 negative nodal values (7% and 4% of
   the nodes), the same number with and without the correction and with TW. No sample of
   `chamber_lines_h10p2.csv` is negative.
