# Additional numerical campaign for Section 6: summary

Date of the runs: 2026-12-19 and 2026-12-20. This package answers `TH_RUN_REQUEST.md` (branch
`manuscript-revisions`) and the author's later request, made after that file was written, for five Trace-Walk (TW)
runs, one run each. That request replaces the line "Do not run additional Trace-Walk (TW)
cases" of the file.

All paths below are relative to the folder `data/section6_followup_49d968252/` of this package
unless they start with `figures/` or `scripts/`. The package repeats the paths of the
repository and can be unpacked over a clone.

## 1. Names

| In the data | In the manuscript |
|---|---|
| strategy A | Sweep-Walk (SW) |
| strategy W | Trace-Walk (TW), with the conservation correction |
| strategy C | Trace-Hull (TH) with the conservation correction |
| strategy U | Trace-Hull (TH) without the conservation correction |
| mesh T3, T3r | T2r, T2rr |
| h10, h7, h5, h10p2, h5p2 | chamber 10, 7, 5, 10/2, 5/2 cm |
| TU, TH (Kobayashi files) | TH without, with the correction |

## 2. Conditions

- OpenSn `49d968252`, Intel oneAPI 2026.2.0 (icpx), Release: the executable of the campaign of
  `data/*_49d968252/`, not rebuilt.
- Same machine (2 x 16-core AMD EPYC 9115, 250 GB), same inputs, one thread per process.
- One case at a time. Before each repetition the launcher waited until other processes used
  less than 0.5 processor; it recorded their use during the repetition. A repetition is valid
  when it returned 0 and that use stayed below 0.5 before and during it (the rule of the
  campaign).
- Five cases of the campaign were run again as a control. Shortest of three against the
  campaign: +0.9%, +0.3%, -1.6%, +0.5%, -2.2%. New and old times can be compared within
  about 2%.
- The flux file of each of the 32 new TH and control cases is identical, bit for bit, to a
  flux file of the campaign with the same mesh and strategy (`flux_checks.csv`).

## 3. What was done (`case_inventory.csv`)

| Group | Cases | Status |
|---|---|---|
| TH timings, essential | 4 | completed, 3 valid repetitions each |
| TH timings, next | 11 | completed, 3 valid repetitions each (2 cases needed 5 runs) |
| TH timings, optional (32 processes) | 12 | completed, 3 valid repetitions each |
| Controls (campaign cases run again) | 5 | completed, 3 valid repetitions each |
| TW, one run each | 5 | 4 completed; `chamber_h5p2_W_np1_nt1` stopped deliberately |
| Kobayashi case ii, TU | 8 | 6 new solves, 2 from the production runs |
| Cell balance without the correction | 2 | completed (instrumented build, untimed) |
| Profiles, convergence, error map, random materials | 6 items | recovered from existing files |

None of the requested timing cases existed before (no record, log or flux file), so none was
reused. Never launched: nothing. Stopped: `chamber_h5p2_W_np1_nt1`, by the author, after about
2 h of an expected 11 to 13 h; it has no result and is not to be restarted.

Excluded repetitions: 0 and 1 of `chamber_h10p2_U_np1_nt1` and of `chamber_h10p2_C_np1_nt1`
(other processes used 0.56 to 1.09 processor); repetitions 3 and 4 replace them.

## 4. Timings

Files: `times_dogleg.csv`, `times_chamber.csv` (every case of the campaign and of the
follow-up, in the columns of `data/<set>_49d968252/times.csv`, followed by the source, the
protocol, the time of every repetition and the launch command), `timing_comparisons.csv`
(ratios), `th_scaling.csv` (speed-ups), `cases_followup_{dogleg,chamber}.json` (the new cases
with the keys of `cases.json`; `timing_rule_met` is false and `single_run` is true for TW),
`timings.csv` and `timing_records.jsonl` (raw records of the follow-up).

Definitions, the same for every case:

- `solver_seconds`: wall time of `solver.Execute()` on rank 0, without mesh reading and
  partitioning. Shortest valid repetition, except TW cases of the follow-up (one run).
- Phase times (`material_hull`, `cell_ordering`, `ray_tracing`, `conservation_correction`,
  `bulk_sweep`, ...): wall time of rank 0 in each phase.
- On one process the phases add up to the solver time. On several processes they do not:
  rank 0 also waits for the slower ranks, and that wait is in no phase (column
  `solver_minus_phase_sum`). Example, chamber 5/2 cm on 16 processes: phases 34.6 s, solver
  52.4 s. Local times of each process exist only for the instrumented chamber run
  (`per_process_times_chamber_h5p2_np16.csv`: ray tracing 22.0 to 43.1 s, mean 30.9 s) and in
  `data/diagnostics_49d968252/load_ranks.csv` of the repository.
- `peak_memory_gb`: "Total peak host memory usage" of the log, all processes together.

### One process, solver time (s)

| Mesh | Cells | Hull triangles | SW | TW | TH without corr. | TH with corr. |
|---|---:|---:|---:|---:|---:|---:|
| Duct T1 | 4,826 | 1,960 | 0.354 | 23.47 | 0.285 | 0.291 |
| Duct T2 | 13,909 | 4,461 | 0.763 | 61.83 | 0.849 | 0.870 |
| Duct T2r | 111,272 | 17,844 | 5.805 | 486.5 | 6.724 | 6.975 |
| Duct T2rr | 890,176 | 71,376 | 50.48 | 5916.7 (one run) | 56.57 | 58.37 |
| Duct P | 9,024 | 21,276 | 29.63 | 135.5 | 3.525 | 3.547 |
| Chamber 10 cm | 374,528 | 50,588 | 20.20 | 1390.5 | 22.60 | 23.57 |
| Chamber 7 cm | 1,019,148 | 100,938 | 50.95 | 4567.8 (one run) | 62.86 | 66.45 |
| Chamber 5 cm | 2,735,658 | 193,879 | 129.0 | 14,901.3 (one run) | 177.96 | 187.13 |
| Chamber 10/2 cm | 2,927,083 | 156,517 | 134.5 | 25,723.0 (one run) | 263.63 | 274.63 |
| Chamber 5/2 cm | 5,054,120 | 279,621 | 242.1 | not available | 406.31 | 438.56 |

TW on T1r and T1rr (156.7 s, 1591.9 s) exists in the campaign; TH on one process was not run
on those two meshes.

### Ratios on one process (`timing_comparisons.csv`)

| Mesh | TW / TH with corr. | SW / TH without corr. | TH with / without corr. |
|---|---:|---:|---:|
| Duct T1 | 80.6 | 1.25 | 1.023 |
| Duct T2 | 71.1 | 0.90 | 1.025 |
| Duct T2r | 69.7 | 0.86 | 1.037 |
| Duct T2rr | 101.4 | 0.89 | 1.032 |
| Duct P | 38.2 | 8.41 | 1.006 |
| Chamber 10 cm | 59.0 | 0.89 | 1.043 |
| Chamber 7 cm | 68.7 | 0.81 | 1.057 |
| Chamber 5 cm | 79.6 | 0.72 | 1.052 |
| Chamber 10/2 cm | 93.7 | 0.51 | 1.042 |
| Chamber 5/2 cm | not available | 0.60 | 1.079 |

### Several processes

Correction overhead (TH with over TH without, same processes): duct T2r 1.04, 1.04, 1.04,
1.07, 1.11, 1.18 on 1, 2, 4, 8, 16, 32 processes; chamber 5/2 cm 1.08, 1.12, 1.11 on 1, 16, 32.

Speed-up against the same method on one process (`th_scaling.csv`):

| Mesh | Method | 2 | 4 | 8 | 16 | 32 |
|---|---|---:|---:|---:|---:|---:|
| Duct T2r | TH without corr. | 1.77 | 3.34 | 5.40 | 9.41 | 17.4 |
| Duct T2r | TH with corr. | 1.76 | 3.32 | 5.23 | 8.80 | 15.3 |
| Duct T2rr | TH without corr. | | | | 9.63 | 18.3 |
| Duct T2rr | TH with corr. | | 3.22 | | 9.07 | 16.0 |
| Chamber 10 cm | TH without corr. | | | | 9.91 | 18.7 |
| Chamber 10 cm | TH with corr. | | | | 9.09 | 16.0 |
| Chamber 5 cm | TH without corr. | | | | 10.7 | 19.2 |
| Chamber 5 cm | TH with corr. | | | | 9.75 | 16.4 |
| Chamber 10/2 cm | TH without corr. | | | | 8.70 | 16.2 |
| Chamber 10/2 cm | TH with corr. | | | | 8.33 | 14.9 |
| Chamber 5/2 cm | TH without corr. | | | | 8.75 | 15.3 |
| Chamber 5/2 cm | TH with corr. | | | | 8.45 | 14.9 |

Nothing is extrapolated. An empty cell means no measurement.

## 5. TW against TH with the correction (`tw_vs_th.csv`)

TW also applies the conservation correction, so the two fluxes should agree to round-off.
Cells are matched by global id; the nodes of a cell are in the same order in both files.

| TW case | Largest abs. difference | Over the largest flux | Largest nodal relative difference | Same, cell averages | Relative L2 difference |
|---|---:|---:|---:|---:|---:|
| Duct T2rr | 7.9e-14 | 2.2e-16 | 3.4e-12 | 1.1e-12 | 1.4e-15 |
| Chamber 7 cm | 1.2e-17 | 1.2e-16 | 7.7e-8 | 2.2e-10 | 6.4e-16 |
| Chamber 5 cm | 1.7e-17 | 8.8e-17 | 1.8e-7 | 1.9e-10 | 5.0e-16 |
| Chamber 10/2 cm | 8.0e-18 | 1.6e-16 | 1.9e-5 | 8.6e-11 | 7.5e-15 |

The relative difference is |TW - TH| / |TH| at every node; no node has a zero reference. The
largest values are at nodes of cells at shadow edges where the nodal values nearly cancel: on
the 10/2 cm mesh the worst node holds -1.1e-14 in a cell whose largest nodal value is 3.7e-8,
and 4 nodes of 11.7 million exceed 1e-6. Over the nodes above 1e-6 of the largest value of
their own cell the maximum is 2.0e-6. No discrepancy of significance was found. The number of
negative nodal values is the same in both files.

Cost: the ratio of TW to TH grows with refinement in both geometries (duct T2, T2r, T2rr: 71,
70, 101; chamber 10, 7, 5, 10/2 cm: 59, 69, 80, 94). From T2r to T2rr the cells increase 8
times, TW 12.2 times, TH 8.4 times. This supports the existing interpretation (the cell walk
pays for every cell crossed, the hull only for hull faces) and shows that the advantage of the
hull increases with refinement. Caveat: the three repetitions of TW on T2r in the campaign
were 645, 573 and 486 s; all other TW triples agree within 1 to 7%.

## 6. Balance of the cells without the correction (`cell_balance/`)

Two untimed runs of an instrumented build (`cell_balance/opensn_hull_diag_49d968252.patch`,
log lines and one optional file; `cell_balance/run_diag.sh`). The terms are read before the
correction scales anything; the corrected flux of both runs is identical, bit for bit, to the
campaign.

For each cell K, with uncorrected quantities throughout,

    R_K = Q_K + incoming leakage - outgoing leakage - collision rate

- Q_K: part of the point source emitted into K.
- Incoming leakage: uncorrected outgoing leakage of the upwind cells through the incoming
  faces of K. Outgoing leakage: uncorrected leakage of K through its outgoing faces.
- Collision rate: sigma_t of K times the integral over K of the projected flux.
- Unit: particles per second, as the source strength S (1000 for the duct, 1 for the
  chamber). Only one eighth of S is emitted into the meshed octant.
- "Entering" = Q_K + incoming leakage.
- Check: the sum of R_K equals the global imbalance of the U runs of the campaign.

| | Duct T2r | Chamber 5/2 cm |
|---|---:|---:|
| Cells | 111,272 | 5,054,120 |
| Source strength S | 1000 | 1 |
| Largest \|R_K\| | 4.04e-3 | 9.71e-7 |
| Largest \|R_K\| / S | 4.0e-6 | 9.7e-7 |
| Global imbalance, sum of R_K | -1.247e-4 | -2.494e-8 |
| Global imbalance / S | -1.25e-7 | -2.5e-8 |
| Sum of \|R_K\| / S | 7.0e-5 | 9.3e-4 |
| Median of \|R_K\| / S | 1.4e-15 | 8.0e-14 |
| 99th percentile of \|R_K\| / S | 6.7e-9 | 4.8e-9 |
| Largest \|R_K\| / entering | 1.27% | 16.9% |
| Cells with \|R_K\| / entering above 1% | 3 | 96,223 (1.9%) |
| Cells with \|R_K\| / entering above 10% | 0 | 113 |

Location and material (`cell_balance/largest_cells_*.csv`, `residual_by_region_*.csv`):

- The largest absolute residuals are next to the source: duct, a cell of the source region
  3.4 cm from the source; chamber, a cell of the chamber void 2.7 cm from the source. They are
  not cut by any material edge; they come from the 1/r^2 flux in the first cells.
- The largest relative residuals are far from the source, in cells crossed by a shadow
  boundary: duct, a shield cell 64 cm away; chamber, an air cell 571 cm away.
- Chamber: every one of the 96,223 cells above 1% is cut by a beam edge (rule of the existing
  reduction). Cut cells are 21.6% of the cells and hold 98.1% of the sum of |R_K|. In cells
  that are not cut the largest relative residual is 1.9e-4.
- Duct: a cell is counted as cut when the paths from the source to its four nodes do not cross
  the same faces of the duct boxes (definition in `scripts/update_49d968252/section6_balance.py`).
  Cut cells are 20% of the cells and hold 61% of the sum of |R_K|; the source region holds
  38%; the remaining cells 0.6%. The three cells above 1% are cut.

Residual and scale factor are different quantities. In the chamber 162,616 cells have a scale
factor more than 1% from one, 96,223 cells have a relative residual above 1%, and 55,642 cells
have both. In the duct three cells are above 1% for each, and none is common. The scale factor
includes the corrections of the upwind cells.

## 7. Data for figures and convergence with TH without the correction

| File | Content |
|---|---|
| `chamber_lines_h10p2.csv` | the samples of `data/chamber_49d968252/lines_h10p2.csv` with the signed column `phi_U` (1013 samples, none negative, smallest 3.8e-10) |
| `dogleg_lineout_<mesh>.csv` | the samples of `data/dogleg_49d968252/lineout_<mesh>.csv` with `phi_U` (9 meshes, none negative) |
| `dogleg_convergence_U.csv` | the rows of `convergence.csv` for U: families T1, T2 and K |
| `chamber_convergence_U.csv` | errors behind the figure `chamber_convergence`, for C and U |
| `figures/dogleg_error_T3_U_z5.png`, `_z35.png`, `dogleg_error_map_T3.csv` | error map of U on T2r, rendered as the maps of A and C |
| `th_scaling.csv` | every available time of U and C with its speed-up |

Sample locations, error definitions and normalizations are those of the existing files.
Negative values are kept as they are.

Findings:

- Duct: the errors of U and C agree to three or four digits (T2r, outside the source region:
  1.0446e-2 and 1.0446e-2; T2rr: 3.1352e-3 and 3.1356e-3), with the same orders. The cell
  errors differ by at most 1.6e-3; 206 cells exceed 10% with either.
- Chamber, all air cells: U and C agree (10/2 cm: 3.850e-2 and 3.859e-2).
- Chamber, air cells not cut by a beam edge: U is 20 to 80 times more accurate than C
  (10/2 cm: 2.1e-5 against 4.6e-4; 5/2 cm: 1.6e-5 against 4.6e-4; 7 cm: 8.4e-5 against 4.6e-3;
  5 cm: 4.0e-5 against 3.3e-3). The correction carries the error of the cut cells downwind.
- The existing maps `dogleg_error_T3_{A,C}_z*.png` come from the runs of 42fea7481; the U map
  comes from 49d968252.

## 8. Kobayashi problem 3, case ii

Files: `kobayashi3_case_ii_runs.csv` (one row per solve: largest and mean absolute relative
error at the 20 points outside the source, signed error at the source center (5,5,5), GMRES
iterations, balance), `kobayashi3_case_ii_points.csv` (21 points: uncollided, collided and
total flux of TH and TU), `kobayashi3_case_ii_TU_vs_TH.csv` (differences).
Reference: GMVP values of Table 4 of NEA/NSC/DOC(2000)4.

Largest absolute relative error at the 20 points (%), TH with / without the correction:

| Point sources | 4x8 | 8x16 | 16x32 | 24x96 |
|---|---:|---:|---:|---:|
| 8 (n = 2) | 159.62 / 159.62 | 14.05 / 14.04 | 6.46 / 6.46 | 2.29 / 2.30 |
| 512 (n = 8) | 156.76 / 156.76 | 14.38 / 14.37 | 6.81 / 6.81 | 1.57 / 1.57 |

- Uncollided flux at the points: TU and TH differ by at most 1.9e-4 (n = 2) and 9.2e-5 (n = 8).
- Collided flux: at most 7.9e-5. Total flux: at most 1.2e-4 at the points, 3.9e-4 on the lines.
- Error at the source center: it changes by 7e-5 (n = 2) and 3e-5 (n = 8) at every
  quadrature (at 24x96: -37.03% and -4.05% with either).
- GMRES iterations: identical (19 at 4x8, 20 otherwise).

Omitting the correction changes no conclusion of the benchmark comparison: every entry of the
table above is the same to one decimal.

## 9. Random materials in the cube of two materials (`blocks_random.csv`)

The reduction had no reference for `cubes_side_cm = 0`. An exact one was written
(`scripts/update_49d968252/section6_random_blocks.py`): the mesh cuts every 1 cm box into six
tetrahedra by the order of the local coordinates, so a path from the source changes
tetrahedron only at the planes x, y, z = integer and x - y, y - z, x - z = integer; the path is
cut there and each piece takes the cross section of its tetrahedron, read from the flux file.
It uses no mesh connectivity and no OpenSn tracer. Check: with the checkerboard meshes of 1 cm
and 3 cm cubes it reproduces the errors of `blocks.csv` to round-off (relative difference
2e-16, 0, 0).

| Strategy | Processes | Relative L2 error |
|---|---:|---:|
| TH with correction | 1 and 16 | 3.5784e-2 |
| TH without correction | 16 | 3.5751e-2 |
| TW | 1 | 3.5784e-2 |

For comparison, the checkerboard of 1 cm cubes gives 3.117e-2 (C) and 3.112e-2 (U).
This reference is new and has not been reviewed by the author.

## 10. Conclusions for the manuscript

Confirmed:

- The correction costs little on one process: 1% to 8% of the solver time.
- TW and TH with the correction give the same flux to round-off on four more meshes.
- The hull is 38 to 101 times faster than the cell walk on one process.
- Without the correction the global imbalance is small (1.25e-7 and 2.5e-8 of the source).
- Kobayashi case ii is unchanged without the correction, for all four quadratures.
- Duct errors and convergence orders are the same with and without the correction.

Need modification or qualification:

- The ratio of TW to TH is not constant: it grows with refinement, from about 60 to 70 on the
  coarser meshes to 94 (chamber 10/2 cm) and 101 (duct T2rr). A single figure for the
  speed-up should name its mesh.
- On one process SW is faster than TH on every tetrahedral mesh except T1 (SW / TH = 0.51 to
  0.90); TH is faster on the polyhedral mesh (8.4 times) and through its parallel execution.
- The overhead of the correction grows with the number of processes: 18% on the duct T2r and
  11 to 23% on the chamber at 32 processes. TH without the correction scales better (17.4
  against 15.3 on T2r, 15.3 against 14.9 on the 5/2 cm chamber at 32 processes).
- Local balance without the correction: small in absolute terms (at most 4e-6 of the source in
  a cell), but up to 17% of what enters a cell in chamber cells cut by a beam edge. A statement
  that the uncorrected cell imbalance is small needs this distinction.
- In the chamber the correction does not improve accuracy: in the air cells not cut by a beam
  edge it is 20 to 80 times less accurate than no correction.
- In parallel runs the phase times of rank 0 do not add up to the solver time.

Uncertain:

- TW on the chamber 5/2 cm mesh: not measured.
- The new TW times are single runs. In the campaign one TW triple (T2r) spread by 33%.
- The reference for the random materials is new (Section 9).
