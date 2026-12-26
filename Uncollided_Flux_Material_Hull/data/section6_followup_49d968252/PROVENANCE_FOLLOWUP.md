# Provenance of the additional campaign for Section 6

Every result of this package comes from OpenSn `49d968252` (full hash
`49d968252ab620cee9686d529862650e8139392d`), built with Intel oneAPI 2026.2.0 (icpx), Release,
on nuen-class03 (2 x 16-core AMD EPYC 9115, 250 GB, RHEL 9.8). The executable is the one of the
campaign of `data/*_49d968252/`, last built on 2026-12-06:
`~/repo/opensn-hull-unfold/build-oneapi/python/opensn`. The source tree was clean. The two
instrumented runs use a second tree, `~/repo/opensn-hull-diag`, which is the same commit plus
`cell_balance/opensn_hull_diag_49d968252.patch`, built with the same compiler and options.

Environment of every run: `module purge; module load opensn/oneapi/2026.2.0`,
`OPENSN_NUM_THREADS=1`. Inputs: `~/repo/hull-upstream-gates/paper_inputs/` (identical to
`inputs/` of the repository). Meshes: `meshes/` of the repository and, for the duct meshes T1,
T2, T3 and P, `~/repo/opensn-hull-final-campaign/test/assets/mesh/kobayashi/`.

Paths of raw output are on the campaign machine. "RAW" stands for
`~/repo/hull-upstream-gates/paper_runs/paper_update_49d968252_oneapi/` (the campaign, read
only) and "NEW" for `~/repo/opensn-hull-paper/runs/section6_49d968252/` (not tracked).

## Timings

| Result | Script | Input | Raw output |
|---|---|---|---|
| `timing_records.jsonl`, `timings.csv` | `scripts/update_49d968252/section6_timing.py` (launcher), `section6_summary.py` | `kobayashi_dog_leg.py`, `target_chamber.py` | NEW/`<set>/<case>.rep<i>.log`, `<case>.h5`; NEW/`timing.jsonl` |
| `times_dogleg.csv`, `times_chamber.csv`, `cases_followup_*.json`, `timing_comparisons.csv`, `th_scaling.csv` | `section6_consolidate.py` | `data/{dogleg,chamber}_49d968252/cases.json`; RAW/`timing.jsonl`; NEW | as above |
| `flux_checks.csv` | `section6_flux_check.py` | NEW/`*/*.h5` against RAW/`*/*.h5` | |
| `tw_vs_th.csv` | `section6_tw_accuracy.py` | NEW TW flux files against RAW corrected TH | |
| `per_process_times_chamber_h5p2_np16.csv` | `section6_package.py` | `cell_balance/diag_chamber_h5p2_C_np16.log` | NEW/`diag/` |

The exact command of every case is in `timing_records.jsonl` (key `command`) with its template
case; the launch prefix is in the column `launch` of `times_*.csv`. Form of a command:

    taskset -c 0 mpiexec -n 1 -bind-to none <executable> -i <inputs>/target_chamber.py \
        --suppress-color --py 'strategy="U"' --py 'mesh_file="<meshes>/target_chamber_h10p2.msh"' \
        --py 'prefix="chamber_h10p2_U_np1_nt1"'

Launch prefixes: one process, `taskset -c N mpiexec -n 1 -bind-to none` (N is the core of the
template case of the campaign, or 0 when the template ran on more processes), except the two
5/2 cm chamber cases on one process, `mpiexec -n 1 -bind-to core`, as their template; several
processes, `mpiexec -n P -bind-to core`.

Sets of NEW: `dogleg`, `scaling`, `scaling_large`, `chamber`, `chamber_walk`, as the set of the
template case. Logs of the queues: NEW/`chain.log`, `driver_*.log`.

## Cell balance

| Result | Script | Raw output |
|---|---|---|
| `cell_balance/*.csv` | `section6_balance.py` | NEW/`diag/<case>_residual.bin`, `<case>.h5`, `<case>_diagnostics.h5` |
| `cell_balance/diag_*.log`, `run_diag.sh`, patch | | NEW/`diag/` |

Commands: `cell_balance/run_diag.sh` (duct T3 on one process, chamber h5p2 on 16 processes,
strategy C, with `OPENSN_DIAG_RESIDUAL_FILE` set).

## Recovered from existing files

| Result | Script | Source |
|---|---|---|
| `dogleg_convergence_U.csv`, `chamber_convergence_U.csv` | `section6_recover.py convergence` | `data/dogleg_49d968252/cases.json`, `data/chamber_49d968252/cases.json` |
| `dogleg_lineout_<mesh>.csv` | `section6_recover.py lineouts` | RAW/`{dogleg,nested}/dogleg_<mesh>_U_np16_nt1_lineout.csv` |
| `chamber_lines_h10p2.csv` | `section6_recover.py chamber_lines` | RAW/`chamber/chamber_h10p2_U_np16_nt1.h5` |
| `dogleg_error_map_T3.csv`, `vtk/dogleg_T3_U.vtk` | `section6_recover.py error_map` | RAW/`scaling/dogleg_T3_U_np1_nt1.h5`, RAW/`dogleg/dogleg_T3_{A,C}_np1_nt1.h5` |
| `figures/dogleg_error_T3_U_z{5,35}.png` | `VISIT_FIGURES=dogleg_U visit -cli -nowin -s scripts/visit_figures.py` (VisIt 3.5.0) | `vtk/dogleg_T3_U.vtk` |
| `blocks_random.csv` | `section6_random_blocks.py` | RAW/`blocks/blocks_b{0,1,3}_*.h5` |

`figures/dogleg_error_T3_{A,C}_z5.png` are the existing figures of the repository (runs of
42fea7481), copied for comparison only.

## Kobayashi problem 3, case ii

| Result | Script | Raw output |
|---|---|---|
| six collided solves on the TU uncollided flux | `scripts/kobayashi_real/run_tu_T3_quadratures.sh` (input `scripts/kobayashi_real/kobayashi3_real.py`, 32 processes, `mode="collided"`, `uncollided_file` = the TU flux file of the production run) | `scripts/kobayashi_real/runs/real_tu_quadratures/T3/k3r_T3_n{2,8}_TU_ii_{4x8,8x16,24x96}.log`, `_case_ii.json`; `runs.jsonl`, `driver.log` beside them |
| TH at four quadratures, TU at 16x32, TU uncollided flux files | production runs of 2026-12-06 and later | `~/repo/hull-paper-update/kobayashi/runs/real/T3/` |
| `kobayashi3_case_ii_*.csv` | `scripts/kobayashi_real/tu_vs_th_quadratures.py` | the files above |
