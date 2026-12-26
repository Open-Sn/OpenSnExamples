# 512 point sources against the volumetric source, with the same executable

2026-12-21. Kobayashi problem 3, case i (no scattering), mesh T2r (`T3` in file names),
32 MPI processes with one thread each. One new run was made, on request of the author: the
cube represented by 512 point sources, Trace-Hull without the conservation correction (`TU`
in the data), with the executable of OpenSn `32b531923` that produced the 933.7 s of the
volumetric source. No such run existed before; the only run of this case was the production
run of the paper at `49d968252`.

Nothing in `paper/`, `tables/` or `figures/` was changed. The volumetric run was not repeated.

## Result

| Row | Source | OpenSn | Solver time | Largest error, 20 points | Error at the center | Balance |
|---|---|---|---:|---:|---:|---:|
| a | 512 point sources, TH without correction | `49d968252` | 1064.5 s | 1.176% | -5.871% | 1.41e-6 |
| b | 512 point sources, TH without correction | `32b531923` | 1052.8 s | 1.176% | -5.871% | 1.41e-6 |
| c | volumetric source | `32b531923` | 933.7 s | 1.283% | +0.519% | 6.21e-5 |

- **Direct integration against 512 point sources, same executable (c against b): 11.3% less
  time** (933.7 s against 1052.8 s; ratio 0.887).
- The 512-point run takes the same time with the two codes within the variation between
  runs: 1052.8 s against 1064.5 s, 1.1% less. Repeated runs of one case on this machine have
  agreed within about 2% (`RESULTS_UPDATE_2026-12-20.md`, Part A). The changes made to the
  volumetric source between the two codes do not concern point sources.
- The flux of b agrees with that of a to round-off: relative L2 difference 6.7e-16, largest
  relative difference at a node 1.1e-11. The errors and the balance of a and b are equal to
  all the digits printed in `comparison.csv`.
- Against row a, the time of the paper, the volumetric source at `32b531923` takes 12.3%
  less. That ratio mixes two codes; the 11.3% does not.

The errors are those of the tables of the paper: relative error against the reference values
of the benchmark at the 20 points outside the source, signed relative error at the center of
the source (5, 5, 5), and the residual of the global balance divided by the source.

## What the manuscript can state

- With the two changes of the volumetric source, direct integration on T2r costs 934 s,
  against 1053 s for 512 point sources without the correction, both with OpenSn `32b531923`:
  11% less. As published (`49d968252`) it cost more: 1436 s against 1064 s.
- The accuracy is unchanged from the published values: 1.3% at most at the 20 points and
  +0.5% at the center for direct integration, 1.2% and -5.9% for 512 point sources.

Not measured: 512 point sources **with** the conservation correction at `32b531923`. The time
of the paper for that case is 1092 s at `49d968252`
(`data/kobayashi3_real_49d968252/summary.json`); the text of the manuscript on `main` quotes
this 1092 s, not the 1064 s of row a. If the manuscript keeps the corrected case in the
comparison, its time comes from another code than the 934 s.

## The new run (row b)

| | |
|---|---|
| OpenSn | `32b531923` (log: `OpenSn version 1.0.1+g32b531923`), public on the author's fork of OpenSn |
| Executable | `~/repo/opensn-vol-box/build-oneapi/python/opensn`, built 2026-12-20 16:49 and not rebuilt; it is the file that ran the 933.7 s case on 2026-12-20 at 17:09 |
| Build | Release, Intel oneAPI 2026.2.0 `icpx`, `-O3 -DNDEBUG -std=c++20 -fPIC -fp-model=precise`, module `opensn/oneapi/2026.2.0` |
| Input | `scripts/kobayashi_real/kobayashi3_real.py`, identical to the file of the production runs |
| Sources | `scripts/kobayashi_real/runs/real/sources/T3_n8.json`, identical to the file of the production run: 8 Gauss points per direction, 512 points, 526 physical sources (14 points are split, `split_points` of the run), 3682 images across the three reflecting planes |
| Launcher | `scripts/kobayashi_real/run_points_at_commit.sh P512_TU_32b531923 T3 8 TU` |
| Command | `mpiexec -n 32 -bind-to core <executable> -i kobayashi3_real.py --suppress-color --py mesh_file="<kobayashi_dog_leg_xfine.msh>" --py prefix="k3r_T3_n8_TU" --py mode="uncollided" --py variant="TU" --py sources_file="<T3_n8.json>" --py vtu=0 --py slices=1`, with `OPENSN_NUM_THREADS=1` (full paths in `run_record.json`) |
| Time | `SolverExecuteSeconds` of the log, the same definition as for the 933.7 s and for every time of the paper: 1052.759 s. Wall time of the whole command: 1057.8 s |
| Machine | the machine of the paper; 0.04 processor in use before the run (three samples), 32.11 on average during it; started 02:05:53, ended 02:23:31 |
| Peak memory | 10.39 GB |

Settings printed by the two codes, equal line for line (`run_record.json`):

- 3682 reflected image sources for 526 physical sources and 3 symmetry planes;
- material hull of 17,844 triangles, bvh tracer; unfolded hull of 91,104 triangles;
- search "source_directions" with 128 bins;
- conservation correction off.

## Differences that could affect the comparison

- **Single runs.** Rows a, b and c are one run each.
- **State of the machine for row a.** The production run of 2026-12-07 was made in the
  campaign of the paper on an idle machine, but the processors in use were not measured
  during the run (the launcher recorded a load of 32.01). Rows b and c were measured: 32.11
  and 32.08 processors in use.
- **VTU files.** The production run wrote them (`vtu=1`); rows b and c did not (`vtu=0`).
  They are written after the solver and are not part of its time.
- **Peak memory.** Row b used 10.39 GB against 8.58 GB for row a. The cause was not looked
  for. Row c used 7.16 GB.
- **Date.** Row c was run on 2026-12-20 at 17:09 and row b on 2026-12-21 at 02:05, with the
  same file of the executable.
- **Launcher.** Row a was started by `run_kobayashi3_real.sh`, rows b and c by launchers that
  wait for an idle machine. The `mpiexec` command is the same apart from `vtu`.

## Files

| File | Content | Written by |
|---|---|---|
| `comparison.csv` | the three rows: code, time, state of the machine, errors, balance, flux of b against a | `scripts/kobayashi_real/points_vs_volumetric.py` |
| `run_record.json` | the record of the new run: command, executable, times, memory, processors in use, flux against the production run, the settings printed by the two codes, the ratios | the same script |

Sources of the rows: a, `data/kobayashi3_real_49d968252/summary.json` and the production run
`~/repo/hull-paper-update/kobayashi/runs/real/T3/k3r_T3_n8_TU.*`; b,
`runs/points_vs_volumetric/P512_TU_32b531923/T3/` on the machine of the runs (not tracked);
c, `data/volumetric_box_followup_2026-12-20/box_followup.csv`, case `S_final_32b531923`.
