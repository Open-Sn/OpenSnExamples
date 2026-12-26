# Volumetric source of Kobayashi problem 3 with the source box of OpenSn pull request 1368

OpenSn `51815830b` (`main` of 2026-12-22) merged with `f6666e67b`, the head of pull request 1368
of `github.com/Open-Sn/opensn` on 2026-12-24. The pull request changes only the volumetric
source: a direction whose ray misses the bounding box of the source and of its images is left
out, and the other rays end a hundredth of the bounding radius past the box.

Runs: `kobayashi_benchmark/run_kobayashi3_real.sh` with `NS=" " VARIANTS=" "` (the cube as a
volumetric source on the three meshes, then the collided solves of case ii), 32 processes, one
run each, 2026-12-24. `summary.json`, `case_i.md` and `case_ii.md` are written by
`kobayashi_benchmark/compare_kobayashi3_real.py`.

Case i, time of the solver and largest difference of the flux at a node from the run of
`51815830b`, relative to the largest flux:

| Mesh | `49d968252` (s) | `51815830b` (s) | with the pull request (s) | ratio | flux difference |
|---|---:|---:|---:|---:|---:|
| T1 | 44.3 | 43.5 | 28.4 | 0.65 | 1.9e-15 |
| T2 | 144.0 | 146.0 | 93.8 | 0.64 | 7.6e-15 |
| T3 (T2r in the manuscript) | 1435.9 | 1436.2 | 939.7 | 0.65 | 9.2e-15 |

The errors against Table 4 and the balance are those of `data/kobayashi3_real_51815830b/` to the
digits printed. `data/volumetric_box_followup_2026-12-20/` holds the same comparison at the
commits of the manuscript (T2r: 1428 s at `b94b0784a`, 934 s at `32b531923`, ratio 0.65).
