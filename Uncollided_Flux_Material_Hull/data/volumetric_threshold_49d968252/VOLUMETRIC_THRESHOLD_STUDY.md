# Angular quadrature of the volumetric source: study of the factor 1.25 R

Date of the runs: 2026-12-20. This is Part II of the brief of 2026-12-20. Nothing in the
manuscript, the production code or the production results was changed.

Paths are relative to the folder `data/volumetric_threshold_49d968252/` of this package unless
they start with `scripts/` or `runs/`. The package repeats the paths of the repository.

> Follow-up of 2026-12-20, after this report: the author decided to report the box test and
> the stop at the box in the manuscript, in a before/after form. See
> `data/volumetric_box_followup_2026-12-20/BOX_FOLLOWUP.md`, which replaces the last
> paragraph of Section 12 and adds a caution on the stop at the box.

## 1. Short answer

- The factor 1.25 is hard-coded and has no documented study behind it. It is not needed for
  correctness.
- It has no measurable effect on cost. The solver time is 1442 s at 1.25, 1442 s at 1.10,
  1426 s at 1.05 and 1450 s at 1.00 (single runs; the spread is noise). The reason: the code
  already skips the directions whose ray misses the bounding sphere, so a point of the shell
  R < rho <= 1.25 R traces 554 rays on average with the full sphere, against 512 with the
  cone. The shell holds 1.5% of the rays and 1.0% of the tracing time.
- It is not needed for accuracy on this benchmark. At single points of the shell the cone
  with 16 x 32 directions is more accurate than the full sphere with 32 x 64, and the switch
  at 1.25 R leaves a jump of 0.3% to 2.9% of the flux in the angular integral. The errors at
  the 20 points of the benchmark do not change, because none of them lies in the shell.
- The work that can be saved is elsewhere: 41% of all traced rays meet the bounding sphere
  but miss the source, and contribute exactly zero. Leaving out the rays that miss the
  bounding box of the source keeps the flux identical bit for bit and reduces the solver time
  by 23% (1442 s to 1116 s). Stopping the remaining rays where they leave that box reduces it
  by 35% (937 s), with a flux that differs at round-off (relative L2 difference 6e-16).
- 23% of the solver time on 32 processes is load imbalance: the slowest process takes 1442 s,
  the mean is 1106 s, and one process with 32 threads takes 1115 s. The slowest process holds
  no point near the source; the imbalance comes mostly from the cost of the far rays, which
  differs between processes.

## 2. Names

| In the data | In the manuscript |
|---|---|
| mesh T3 | T2r |
| variant TV, prefix `k3r_T3_TV` | Trace-Hull (TH) with the volumetric source |
| alpha | the factor 1.25: full sphere of directions for rho <= alpha R, cone beyond |
| R, rho | radius of the bounding sphere (17.3205 cm), distance of a point to its center |
| shell | the points with R < rho <= 1.25 R |
| near, far rule | full sphere with 32 x 64 = 2048 directions; cone with 16 x 32 = 512 |
| process, rank | MPI process |

## 3. Conditions

- Kobayashi problem 3, case i, mesh T2r (111,272 tetrahedra, 14,687,904 volume quadrature
  points), the cube as a volumetric source, reflecting planes x = 0, y = 0, z = 0. Input
  `scripts/kobayashi_real/kobayashi3_real.py`, unchanged; same cross sections, spatial
  quadrature and projection as the production run.
- OpenSn `49d968252` with the study switches of `opensn_hull_diag_49d968252_study.patch`,
  built in a separate tree with the compiler and options of the production executable (Intel
  oneAPI 2026.2.0, icpx, Release). All switches are environment variables and are off by
  default.
- Same machine as the campaign (2 x 16-core AMD EPYC 9115), 32 processes with one thread
  each, `mpiexec -n 32 -bind-to core`, as the production run. One case at a time; before each
  run the launcher waited until other processes used less than 0.5 processor (measured: 0.02
  to 0.07).
- One run per configuration. The two runs with counters are not used as timings.
- The matched baseline (case A, no switch set) reproduces the production flux bit for bit and
  takes 1442.0 s against 1435.9 s for the production run of 2026-12-07 (+0.4%).

Commands (the launcher `scripts/kobayashi_real/run_volumetric_threshold.sh` writes each of
them to `runs/volumetric_threshold/runs.jsonl`; the column `command` of `case_inventory.csv`
repeats them):

```sh
# build (tree ~/repo/opensn-hull-diag = 49d968252 + the patch; build directory configured as
# the production one: cmake -DCMAKE_BUILD_TYPE=Release with icpx)
module purge; module load opensn/oneapi/2026.2.0
make -C ~/repo/opensn-hull-diag/build-oneapi -j 24 opensn

# one case; NAME=VALUE pairs set the switches
scripts/kobayashi_real/run_volumetric_threshold.sh D_alpha1.00 T3 OPENSN_VOL_ALPHA=1.00
# which runs, in runs/volumetric_threshold/D_alpha1.00/T3/:
OPENSN_NUM_THREADS=1 OPENSN_VOL_ALPHA=1.00 mpiexec -n 32 -bind-to core \
  ~/repo/opensn-hull-diag/build-oneapi/python/opensn -i scripts/kobayashi_real/kobayashi3_real.py \
  --suppress-color --py mesh_file="<meshes>/kobayashi_dog_leg_xfine.msh" --py prefix="k3r_T3_TV" \
  --py mode="uncollided" --py variant="TV" --py vtu=0 --py slices=1

# reduction, pointwise tests, figures, package
python3 scripts/kobayashi_real/volumetric_study_reduce.py accuracy ranks counts derived workload shell
python3 scripts/kobayashi_real/volumetric_pointwise.py solid lines shell jump opensn
python3 scripts/kobayashi_real/volumetric_study_figures.py
python3 scripts/kobayashi_real/volumetric_study_package.py
```

Switches of the study build:

| Variable | Effect |
|---|---|
| `OPENSN_VOL_ALPHA=a` | replaces the factor 1.25 by a |
| `OPENSN_VOL_BOX=1` | also leaves out the directions whose ray misses the bounding box of the emitting cells and their images (enlarged by 1e-9 R) |
| `OPENSN_VOL_BOX=2` | as 1, and stops each ray where it leaves that box |
| `OPENSN_VOL_STATS=1` | counts points, directions, rays, triangle tests and time by region and by process |
| `OPENSN_VOL_QP_FILE=name` | writes the flux and the number of rays at each volume quadrature point within 2.5 R |

## 4. Cases (`case_inventory.csv`, `cases.csv`)

| Case | alpha | Change | Processes x threads | Solver time (s) | Against its baseline | Flux against production |
|---|---|---|---|---|---|---|
| A | 1.25 | none (matched baseline) | 32 x 1 | 1442.0 | | identical |
| B | 1.10 | | 32 x 1 | 1441.6 | 0.0% | differs in 1783 cells |
| C | 1.05 | | 32 x 1 | 1425.9 | -1.1% | differs in 2077 cells |
| D | 1.00 | | 32 x 1 | 1450.0 | +0.6% | differs in 2368 cells |
| E | 1.25 | box test | 32 x 1 | 1115.6 | -22.6% | identical |
| F | 1.00 | box test | 32 x 1 | 1106.2 | -23.3% | as D |
| I | 1.25 | box test, rays stopped at the box | 32 x 1 | 936.8 | -35.0% | round-off (6.1e-16 in relative L2) |
| G | 1.25 | none (baseline for threads) | 1 x 32 | 1114.7 | | identical |
| H | 1.25 | box test | 1 x 32 | 798.6 | -28.4% | identical |
| A_stats | 1.25 | counters, point file | 32 x 1 | 1434.5, not a timing | | identical |
| D_stats | 1.00 | counters, point file | 32 x 1 | 1439.2, not a timing | | as D |

All runs returned 0. The volumetric source is the whole solver time (the phase takes all but
0.06 s). Peak memory: 7.59 GB on 32 processes in every timing case, 1.45 GB with one process.
Four short runs on the coarse mesh T1 validated the build and the switches (section 9). The
cases ran in the order of `runs/volumetric_threshold/chain.log`; case I was started by hand
after the others.
No earlier calculation varied the factor; none was running or partial when the study started.

## 5. Implementation at `49d968252` (`IMPLEMENTATION.md`)

`IMPLEMENTATION.md` answers items a to k of the brief with file, function and line
references. The points that decide the rest:

1. The sphere bounds the box of all emitting cells and of their images across every
   combination of reflecting planes; for this problem the box is [-10, 10]^3 and R = 17.3205 cm.
2. The factor is `constexpr double near_factor = 1.25;` in `VolumetricDirections`
   (`uncollided_problem.cc`, line 2540). Only the numbers of directions are parameters.
3. The switch is applied at every volume quadrature point and at the quadrature points of the
   vacuum boundary faces, never at centroids.
4. **Directions whose ray misses the bounding sphere are already skipped before any tracing**
   (lines 2571-2581), for both rules. The hypothesis that 50% to 80% of the directions of the
   shell are traced for nothing does not hold.
5. **There is no test against the source itself.** A ray that meets the sphere is traced over
   its whole chord of the sphere.
6. History: the factor, the two rules and the sphere test arrive together in commit
   `c58d85190` (2026-12-06). The only stated reason is a code comment, "Within this multiple
   of the radius the cone of the bounding sphere is too wide to pay". No study of the value
   exists in the repository, in the theory manual or in `data/`.

## 6. Existing diagnostics, verified

`data/diagnostics_49d968252/` (copied into this package):

- `volumetric_directions.csv`: the three rows (far rule 16 x 32, 8 x 16, 4 x 8: largest error
  1.28%, 3.90%, 16.44%; 1435.9 s, 1277.5 s, 1248.4 s) are confirmed against their logs. All
  three kept the factor 1.25 and the near rule 32 x 64. The largest error is the largest
  absolute relative error at the 20 points of the benchmark outside the source.
- `volumetric_near_far.csv` holds geometric estimates, not counts: points were counted at
  sub-cell centroids, and the column of near rays is an upper bound (2048 per point) that
  ignores the sphere test. Exact counts of this study: 659,607 points within 1.25 R
  (estimate 658,944) and 14,028,297 beyond (estimate 14,028,960).
- The concentration on two processes is confirmed with exact counts: process 15 holds
  447,702 of the points within 1.25 R and process 14 holds 203,177, together 98.7%. Its
  consequence for the solver time is smaller than that suggests (section 10).
- `volumetric_threads.csv` (1435.9 s on 32 x 1, 1242.2 s on 4 x 8, 1106.9 s on 1 x 32) is
  consistent with this study: 1114.7 s on 1 x 32 today.

The times of the direction study hardly fall when the far rule is made 4 and 16 times
smaller (1436, 1278, 1248 s). The counters explain it: process 15 spends 1385 s on points
within 1.25 R, which the far rule does not touch, so it becomes the slowest process as soon as
the far work shrinks. This reading is an inference: those two logs have no times by process.

## 7. Counts by region (`region_counts.csv`, `region_counts_per_rank.csv`)

Switch at 1.25 R (run A_stats), all 32 processes:

| Region | Points | Directions generated | Skipped (miss the sphere) | Rays traced | Traced rays that miss the source box | Triangle tests per ray | Tracing time summed (s) | Share of time |
|---|---|---|---|---|---|---|---|---|
| rho <= R | 441,794 | 904.8 M | 0 | 904.8 M | 43.6% | 14.8 | 1,436 | 4.0% |
| R < rho <= 1.05 R | 42,546 | 87.1 M | 60.9% | 34.0 M | 56.9% | 20.7 | 86 | 0.2% |
| 1.05 R < rho <= 1.10 R | 41,977 | 86.0 M | 69.5% | 26.2 M | 52.0% | 23.1 | 75 | 0.2% |
| 1.10 R < rho <= 1.25 R | 133,290 | 273.0 M | 77.9% | 60.4 M | 46.7% | 25.4 | 194 | 0.5% |
| rho > 1.25 R | 14,028,297 | 7,182.5 M | 0 | 7,182.5 M | 40.3% | 37.5 | 33,473 | 94.2% |
| boundary face points | 96,336 | 49.3 M | 0 | 49.3 M | 39.7% | 43.8 | 254 | 0.7% |

- Every ray that enters the hull routine meets the bounding sphere; the skipped ones never
  enter it.
- A ray that misses the box of the source gives exactly zero. Of the rays that meet the box,
  all but 24 of 4.89 billion give a non-zero flux.
- In the shell 325 M of 446 M generated directions (73%) are skipped by the sphere test, so
  120.6 M rays are traced: 554 per point, where the cone would trace 512.
- The time of the counters is small: the runs with counters took 1434 s and 1439 s.

Fraction of the directions of the full sphere that meet the sphere, against the theoretical
f(rho) = 0.5 [1 - sqrt(1 - (R/rho)^2)] (`solid_angle_opensn_points.csv`, 4000 quadrature
points of OpenSn in the shell; `solid_angle_check.csv`):

| rho / R | By count (rays traced by OpenSn / 2048) | By weight | Theory |
|---|---|---|---|
| 1.00 to 1.05 | 0.3910 | 0.3991 | 0.3990 |
| 1.05 to 1.10 | 0.3035 | 0.3179 | 0.3180 |
| 1.10 to 1.25 | 0.2222 | 0.2397 | 0.2397 |

With the weights the measured fraction equals the theoretical one (means to four digits,
single points within 3%). By count it is lower and scatters by up to 44% at single points,
because the Gauss points in the cosine are not uniform. At all 4000 points the Python replica
of the rule keeps exactly as many directions as OpenSn traced.

## 8. The switching factor

### 8.1 Cost (`rays_by_switching_factor.csv`, figures `solver_time_vs_switching_factor.png`, `rays_traced_vs_switching_factor.png`)

| alpha | Directions generated (volume points) | Rays traced | Rays traced in the shell | Tracing time summed, shell (s) | Solver time (s) |
|---|---|---|---|---|---|
| 1.25 | 8.533 G | 8.208 G | 120.6 M | 354 | 1442.0 |
| 1.10 | 8.329 G | 8.216 G | 128.5 M | 378 | 1441.6 |
| 1.05 | 8.264 G | 8.211 G | 123.8 M | 367 | 1425.9 |
| 1.00 | 8.199 G | 8.199 G | 111.5 M | 340 | 1450.0 |

The counts for 1.10 and 1.05 are assembled from the regions of the two runs with counters
(full sphere from A_stats, cone from D_stats); they are exact, since a region uses one rule
or the other. Moving the switch from 1.25 R to R removes 9 M of 8,208 M rays (0.1%) and 14 s
of 35,264 s of summed tracing time. The differences of solver time between the four cases
(-1.1% to +0.6%) are single-run noise, not an effect of the factor.

### 8.2 Accuracy of the projected flux (`cases.csv`, `accuracy_points.csv`, `accuracy_lines.csv`, `shell_l2.csv`, figure `error_vs_switching_factor.png`)

| Measure | 1.25 | 1.10 | 1.05 | 1.00 |
|---|---|---|---|---|
| Largest error at the 20 points | 1.2827% | 1.2827% | 1.2827% | 1.2827% |
| Mean error at the 20 points | 0.34973% | 0.34973% | 0.34973% | 0.34979% |
| Source center (5, 5, 5) | +0.5190% | +0.5190% | +0.5190% | +0.5190% |
| Box averages, largest / mean | 0.624% / 0.2330% | 0.624% / 0.2346% | 0.624% / 0.2349% | 0.624% / 0.2353% |
| Lines, largest / mean of four | 9.10% / 0.3433% | 9.10% / 0.3443% | 9.10% / 0.3443% | 9.10% / 0.3443% |
| Global balance residual / source | 6.21e-5 | 5.20e-5 | 7.40e-5 | 8.90e-5 |
| Negative nodal values, most negative | 158, -0.0386 | 158, -0.0379 | 158, -0.0380 | 158, -0.0372 |
| Relative L2 difference to production | 0 | 1.17e-3 | 1.38e-3 | 1.56e-3 |
| Relative L2 error, cells of the shell | 2.158% | 2.139% | 2.133% | 2.129% |
| Relative L2 error, all cells within 1.6 R | 1.2432% | 1.2422% | 1.2419% | 1.2416% |

- Definitions are those of `compare_kobayashi3_real.py`, unchanged: errors at the points
  against the analytic values of the benchmark, boxes and lines against the reference
  integrator. The 9.10% is on line 3B; the center line has 6.78%, the value of the existing
  diagnostics. The L2 errors are against the reference integrator at 44 points per cell
  (7,478 cells within 1.6 R, of which 1,633 in the shell).
- **None of the 20 points lies in the shell.** Points 1 and 2 are inside R (rho/R = 0.50 and
  0.96), point 3 is at 1.50 R. Only point 2 changes, by 1e-5 and only with the switch at R,
  through its cell. The 20 points cannot see the switch.
- In the shell the L2 error of the projected flux is dominated by the mesh (median cell error
  0.5% to 0.7%), so the factor moves it by 0.03 percentage point. It decreases as the cone
  replaces the full sphere.
- The balance residual stays between 5e-5 and 9e-5 of the source and is not monotone in
  alpha. It is the residual of two quadratures and no value of alpha is favored by it.
- The 158 negative nodal values sit at the same nodes in every case. They are undershoots of
  the linear projection in coarse cells of the shield next to the duct wall, where the flux
  falls by a factor 3 across one cell (example: a node at (14.8, 11.6, 6.7) with -0.039 where
  the exact flux is 0.40, the other three nodes of the cell on the duct wall near 1.4). Three
  of the 158 cells are within 1.25 R. They are not an effect of the switch.
- Differences to production are confined to the cells with a quadrature point in the shell.
  The largest nodal relative differences (0.6 to 1.3) are at nodes where the production value
  is itself near zero (8.5e-4 where the exact flux is 0.24); relative to the largest value of
  the cell the largest difference is 4.9% and the median 0.1% to 0.2%.

### 8.3 Accuracy of the angular integral at single points (`pointwise_lines.csv`, `pointwise_shell_sample.csv`, `pointwise_shell_summary.csv`, `opensn_points_error.csv`, figure `error_vs_rho.png`)

`volumetric_pointwise.py` repeats the two rules of OpenSn in Python and evaluates the angular
flux analytically along each direction. The reference, `kobayashi_reference.flux`, integrates
over the faces of the source cube and uses no angular quadrature (it gives 5.95657 at the
center, Table 4 of the benchmark: 5.95659). At 7000 quadrature points of OpenSn the flux of
OpenSn and the replica agree to 4e-14, so the pointwise results below are those of the code.

Relative error of the angular integral, 1500 random points of the first octant:

| Shell | Rule | Directions | r.m.s. | 95th percentile | Largest |
|---|---|---|---|---|---|
| 1.00 to 1.05 R | full sphere 32 x 64 | 2048 | 0.56% | 1.33% | 2.4% |
| | cone 16 x 32 | 512 | 0.36% | 0.77% | 2.5% |
| | cone 24 x 48 | 1152 | 0.16% | 0.45% | 0.7% |
| | cone 32 x 64 | 2048 | 0.10% | 0.21% | 0.6% |
| | full sphere 64 x 128 | 8192 | 0.22% | 0.48% | 1.1% |
| 1.05 to 1.10 R | full sphere 32 x 64 | 2048 | 0.62% | 1.47% | 2.9% |
| | cone 16 x 32 | 512 | 0.31% | 0.63% | 1.6% |
| | cone 32 x 64 | 2048 | 0.09% | 0.14% | 0.7% |
| 1.10 to 1.25 R | full sphere 32 x 64 | 2048 | 0.67% | 1.73% | 3.5% |
| | cone 16 x 32 | 512 | 0.27% | 0.52% | 1.8% |
| | cone 32 x 64 | 2048 | 0.06% | 0.12% | 0.3% |
| 1.25 to 1.50 R | full sphere 32 x 64 | 2048 | 1.03% | 2.48% | 5.2% |
| | cone 16 x 32 (production) | 512 | 0.23% | 0.45% | 1.4% |

The same at the quadrature points of OpenSn on T2r, from the two runs with the point file
(4000 points of the shell):

| rho / R | Switch at 1.25 R: median / 95th percentile / largest | Switch at R: median / 95th percentile / largest |
|---|---|---|
| 1.00 to 1.02 | 0.18% / 1.23% / 2.7% | 0.15% / 0.77% / 1.9% |
| 1.02 to 1.05 | 0.19% / 1.31% / 2.7% | 0.13% / 0.75% / 1.7% |
| 1.05 to 1.10 | 0.19% / 1.51% / 2.8% | 0.11% / 0.58% / 1.5% |
| 1.10 to 1.15 | 0.20% / 1.56% / 2.7% | 0.10% / 0.58% / 1.4% |
| 1.15 to 1.20 | 0.20% / 2.05% / 4.3% | 0.10% / 0.55% / 2.1% |
| 1.20 to 1.25 | 0.24% / 1.94% / 3.9% | 0.10% / 0.49% / 2.1% |
| 1.25 to 1.30 (cone in both) | 0.07% / 0.35% / 0.8% | the same |

What this separates (item 17 of the brief):

- **Resolution is not what the full sphere buys.** Outside the sphere only the directions of
  the cap that holds the sphere can contribute. The full sphere puts 20% to 50% of its 2048
  directions there, on a grid about the z axis that is not aligned with the source; 170 to
  360 of them meet the source. The cone puts all 512 in the cap, about the direction to the
  center; 170 to 320 meet the source. The two rules sample the source with about the same
  number of directions, and the cone samples it more evenly.
- **The error of both rules is a ray effect of the edge of the source.** The angular flux is
  discontinuous at the silhouette of the cube, so the error falls slowly with the number of
  directions (cone: 0.36%, 0.16%, 0.10% r.m.s. for 512, 1152, 2048 directions) and scatters
  from point to point. The error of the cone grows mildly towards R, where the cone widens to
  a half space (r.m.s. 0.23% beyond 1.25 R, then 0.27%, 0.31% and 0.36% in the three zones of
  the shell); its largest single errors, 1% to 2.5%, are along the corner of the cube close to
  R. Nothing fails at tangency.
- **The full sphere degrades with distance** (1.0% r.m.s. between 1.25 and 1.5 R; up to 4% at
  2 R and up to 9% at 3 R on the tested lines), which is the reason a cone is needed at all.
- **The switch at 1.25 R leaves a discontinuity** in the numerical flux (`switch_jump.csv`).
  Along seven orientations the relative error jumps across 1.25 R by 0.3% (face normal) to
  2.9% (direction (1, 4, 2)), while the error of one rule changes by less than 0.02% between
  1.2499 R and 1.2501 R. With the switch at R the jump there would be 0.05% to 0.7%. The
  exact flux is continuous at both surfaces. The projection hides the jump at the nodes.

## 9. Alternative that keeps the quadrature (item 18)

The rejection of the rays that miss the bounding sphere exists already (section 5). The
experiment therefore tests its natural extension: the bounding box of the emitting cells and
of their images, which the code computes to build the sphere.

- `OPENSN_VOL_BOX=1`: a direction whose ray misses that box (enlarged by 1e-9 R, a slab test)
  is skipped. Points, weights, factor and rules are unchanged.
- `OPENSN_VOL_BOX=2`: in addition a ray that meets the box is traced only to where it leaves
  it, instead of to the far side of the sphere.

| | Rays traced | Summed time of the processes (s) | Solver time 32 x 1 (s) | Solver time 1 x 32 (s) | Flux against production |
|---|---|---|---|---|---|
| as implemented | 8.257 G | 35,394 | 1442.0 | 1114.7 | identical |
| box test | 4.891 G (-40.8%) | 25,336 (-28.4%) | 1115.6 (-22.6%) | 798.6 (-28.4%) | identical, bit for bit |
| box test, rays stopped at the box | 4.891 G | 22,313 (-37.0%) | 936.8 (-35.0%) | not run | relative L2 6.1e-16, largest nodal 1.1e-12 |

- That the skipped rays contribute exactly zero is verified twice: the flux file and the
  balance attributes are identical bit for bit (cases E and H against production, and on
  T1), and the counters show no ray with a non-zero flux among those that miss the box.
- The time falls less than the number of rays because the rays that miss the source are the
  cheaper ones.
- Stopping the ray at the box is exact in the model, since nothing emits beyond the box
  along the ray; the flux changes at round-off because the last piece of the ray is cut
  elsewhere.
- Coarse mesh T1 (32 x 1): 44.4 s as implemented, 34.6 s with the box test, 27.9 s with the
  rays stopped at the box; same agreement of the flux.
- With the box test the switch at R changes nothing either (case F: 1106.2 s against 1115.6 s).

## 10. Load balance and threads (`load_balance.csv`, `per_rank_seconds.csv`, `per_rank_workload.csv`, `rays_per_process.csv`, figures `work_per_process.png`, `solver_time_alternatives.png`)

The time of a process below is its own time in the projection, measured around its loop over
cells; it contains no waiting. The solver time is that of the slowest process.

| Case | Slowest (s) | Mean (s) | Fastest (s) | Slowest / mean | Mean / slowest | 1 x 32 threads (s) |
|---|---|---|---|---|---|---|
| A, as implemented | 1441.9 (process 20) | 1106.1 | 825.1 | 1.30 | 0.77 | 1114.7 |
| D, switch at R | 1449.9 (process 20) | 1107.8 | 824.2 | 1.31 | 0.76 | |
| E, box test | 1115.5 (process 15) | 791.7 | 561.3 | 1.41 | 0.71 | 798.6 |
| I, box test, rays stopped | 936.8 (process 20) | 697.3 | 480.9 | 1.34 | 0.74 | |

- **23% of the solver time on 32 processes is imbalance** (1442 s against a mean of 1106 s).
  One process with 32 threads, which hands the cells to the threads one at a time, takes
  1115 s, the mean of the 32 processes within 1%. With the box test the imbalance is 29%
  (1116 s against 792 s; 799 s with threads).
- **The points near the source are not what sets the solver time.** Process 20, the slowest,
  has no point within 1.25 R. Its rays are the most expensive of all: 6.2 microseconds and 49
  triangle tests per ray, against 3.6 microseconds and 31 tests on the cheapest far
  processes. The partition gives every process about the same number of cells (3316 to
  3651), hence of far rays (225 M to 250 M), but not the same cost per ray.
- **Process 15, which holds the source, is a close second** (1404 s). It traces 844 M rays,
  3.3 times the mean, at 1.7 microseconds per ray; 97% of its time is spent within 1.25 R and
  90% inside R, where the full sphere is used whatever the factor. The factor cannot relieve
  it: its shell costs 107 s of 1420 s. Process 14, with the other 31% of the points near the
  source, is the fastest of all (825 s).
- Rays per process: least 225 M, mean 258 M, most 844 M (ratio 3.27), the same within 1% for
  every factor (`rays_per_process.csv`).
- The reduction of time by the box test is a reduction of work (fewer rays), not a better
  balance: the summed time falls by 28% and the imbalance grows.

## 11. Answers to the ten questions

1. **Why was 1.25 introduced?** The only record is the code comment that within this multiple
   of the radius the cone "is too wide to pay" (at 1.25 R the cone is 20% of the sphere, at R
   half of it). It is a judgment of cost against resolution made when the feature was
   written, with no measurement kept.
2. **Is it necessary for geometric correctness?** No. The cone is defined for every rho > R,
   and the full sphere is correct everywhere. Any factor of 1 or more gives a correct method.
3. **Is it necessary for accuracy with the current rules?** No, on this benchmark. In the
   shell the cone with 512 directions is more accurate than the full sphere with 2048 (r.m.s.
   0.3% against 0.6%; 95th percentile 0.5% to 0.8% against 1.2% to 2.0% at the quadrature
   points of OpenSn), and the factor leaves a jump of up to 2.9% in the angular integral at
   1.25 R. After projection the difference is hidden by the error of the mesh.
4. **Does the code trace directions that cannot contribute?** Not those that miss the
   bounding sphere: they are skipped before tracing (73% of the directions generated in the
   shell). It does trace the rays that meet the sphere and miss the source: 3.37 of 8.26
   billion, 40.8% of all traced rays, 86% of them from the cone rule beyond 1.25 R.
5. **How much work goes to them?** 28% of the summed time of the processes; 23% of the solver
   time on 32 processes and 28% with 32 threads. The shell itself is 1.5% of the rays and
   1.0% of the time.
6. **How much of the time is uneven distribution of near-source work?** The imbalance as a
   whole is 23% of the solver time. Little of it is near-source work: the slowest process
   has none, and the process that holds the source is 2.7% faster than the slowest. The
   near-source process becomes the limit when the far work is reduced (box test, or fewer
   far directions as in the existing direction study).
7. **Would switching at R improve performance without degrading accuracy or conservation?**
   It does not improve performance (+0.6%, within noise; 0.1% fewer rays). It does not degrade
   accuracy: the 20 points are unchanged, the L2 error in the shell goes from 2.16% to 2.13%,
   the pointwise error in the shell is halved. The balance residual goes from 6.2e-5 to
   8.9e-5, both at the level of the quadratures.
8. **Is keeping the quadrature and rejecting non-intersecting rays preferable?** Yes, in the
   form of a test against the box of the source: the sphere test is already there. The box
   test changes no number of the result and saves 23% to 28%; stopping the rays at the box
   saves 35% at round-off.
9. **Is an intermediate factor or resolution justified?** No intermediate factor: cost is
   flat and accuracy does not favor one. No change of resolution on this mesh: the cone with
   24 x 48 or 32 x 64 directions halves or thirds the pointwise error, but the projected flux
   is limited by the mesh. The existing direction study shows that the far rule cannot be
   coarser than 16 x 32 (3.9% with 8 x 16).
10. **Recommended algorithm and defaults.** Keep the two rules and their numbers of
    directions. Add the box test and the stop at the box; both are exact. Make the factor a
    parameter; its value does not matter for cost, and 1.0 is the simplest choice and removes
    the jump at 1.25 R, but it changes the flux of the cells of the shell (1.6e-3 in relative
    L2 here), so it should be adopted only with a rerun of the affected results and after a
    test on a source that is not a cube. For runs on many processes, weigh the partition by
    work or use threads within a process.

Established for this benchmark only: the accuracy ranking of the two rules in the shell (a
cube that fills 37% of its sphere); the gain of the box test (it depends on how much of the
sphere and of the cone the box of the source fills, 60% of the far directions here; a source
made of separate regions would need one box per region); the size and cause of the
imbalance (this partition, this duct). Reasonably general: the factor is not needed for
correctness; because of the sphere test the full sphere traces 2048 f(rho) rays by weight,
between 1024 at R and 410 at 1.25 R, against 512 for the cone, so the factor can never
change the cost of a shell point by more than a factor 2, and the shell is a small part of
any domain much larger than the source; the full sphere wastes resolution outside the sphere
and degrades with distance; rays that miss the box of the source contribute zero.

Limits: single runs, so differences of 1% are not resolved; one benchmark and one mesh for
the timings (the coarse mesh agrees); the explanation of the times of the earlier direction
study is an inference; the box test was run with the reflecting planes of this problem only.

## 12. Recommendation for the manuscript

Nothing in the results of the paper changes: the production calculation is reproduced bit for
bit, and no alternative was adopted.

Can be retained:

- The description of the two rules and of the factor 1.25 (Section on the volumetric source,
  and the caption of its figure), as a description of what the code does.
- The largest error of 1.3%, the +0.5% at the center, the balance of 6.2e-5, the 1436 s on 32
  processes. These hold for any factor between 1 and 1.25 within the digits quoted, except
  the balance (5e-5 to 9e-5).

Needs qualification:

- "one ray is traced for every direction of the quadrature over direction, 2048 near the
  source and 512 farther away": 2048 rays are traced only inside the bounding sphere. Outside
  it the directions that miss the sphere are skipped, and a point between R and 1.25 R traces
  554 rays on average. The cost per point is therefore about the same on both sides of the
  switch.
- The factor should not be presented as a requirement of accuracy or as tuned. An accurate
  sentence: the value 1.25 is a choice of the implementation; between 1 and 1.25 it changes
  neither the solver time (within 1%) nor the errors at the points of the benchmark.
- If the time of 1436 s is discussed, two facts are available: 23% of it is imbalance between
  the processes (1107 s to 1115 s with one process and 32 threads, already in
  `volumetric_threads.csv`), and 41% of the traced rays miss the source.

The algorithm need not be reconsidered for this paper. The box test and the stop at the box
are improvements of the implementation (23% and 35% on this problem, with an unchanged
flux); they are not in the code at `49d968252`, so the paper can mention them at most as a
possible improvement, not as a result. Adopting them, or a factor of 1, is a decision for the
author and would need the production runs repeated with the changed code.

## 13. Files

| File | Content |
|---|---|
| `IMPLEMENTATION.md` | implementation at `49d968252`, items a to k, history of the factor |
| `opensn_hull_diag_49d968252_study.patch` | the study build against `49d968252` (also holds the log-only diagnostics of Part I) |
| `case_inventory.csv` | every run: switches, command, status, time, raw output |
| `cases.csv` | times, memory, accuracy, balance, negative values, differences to production |
| `accuracy_points.csv`, `accuracy_lines.csv` | the 21 points of the benchmark and the four lines, for each case |
| `shell_l2.csv` | relative L2 error against the reference integrator by zone of rho |
| `region_counts.csv`, `region_counts_per_rank.csv` | counters by region, all processes and by process |
| `rays_by_switching_factor.csv`, `rays_per_process.csv` | directions, rays and time for each factor; rays by process |
| `load_balance.csv`, `per_rank_seconds.csv`, `per_rank_workload.csv` | times and work of each process |
| `pointwise_lines.csv`, `pointwise_shell_sample.csv`, `pointwise_shell_summary.csv`, `switch_jump.csv` | angular integral at single points, six rules against the reference |
| `opensn_points_vs_replica.csv`, `opensn_points_error.csv` | flux of OpenSn at 7000 of its quadrature points, both factors |
| `solid_angle_check.csv`, `solid_angle_opensn_points.csv` | fraction of directions meeting the sphere against theory |
| `figures/*.png` | six figures of the study (not figures of the manuscript) |
| `logs/` | the log of each run |
| `scripts/kobayashi_real/volumetric_*.py`, `run_volumetric_threshold.sh` | launcher, reduction, pointwise tests, figures, package |

Not in the archive, kept on the machine: the flux files and point files of the runs
(`runs/volumetric_threshold/<case>/`), and `shell_reference.npz` (the reference flux at
329,032 points, 9 MB, rebuilt by the step `shell` in 12 minutes on 32 processes).
