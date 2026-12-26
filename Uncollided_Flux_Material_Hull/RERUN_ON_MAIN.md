# The cases of the manuscript run again on OpenSn `main`

The manuscript reports runs of OpenSn `49d968252` (tag `hull-paper-results` of
`github.com/ragusa/opensn`). Every case was run again on `51815830b`, the `main` branch of
2026-12-22, with the scripts of this example. Same machine (two AMD EPYC 9115, 32 cores, 64
hardware threads, 250 GB), same compiler and options (Intel oneAPI 2026.2.0, Release).

The methods are named as in the manuscript: Sweep-Walk (SW, key `A`), Trace-Walk (TW, `W`),
Trace-Hull (TH, `C`; `U` without the conservation correction). The key `B` is the sweep with
the cells near the source traced in the hull, which the manuscript does not report.

## How the times were taken

| | `49d968252` | `51815830b` |
|---|---|---|
| Runs of each timed case of the campaign | three | two |
| Time kept | the shortest | the shorter |
| Other load allowed during a run | less than one processor | less than one processor |
| Kobayashi benchmark study | one run | one run |
| TW on the large meshes (`followup_walk`) | one run | not run |

A run during which other processes used one processor or more is not counted and is made
again. `scripts/compare_commits.py 49d968252 51815830b` wrote
`data/comparison_51815830b_against_49d968252.csv`, one row per case, and the two tables of
the next section.

Not run again on `51815830b`: the five cases of TW on the large meshes (`followup_walk`, about
14 hours) and the two longest SW runs of the Kobayashi benchmark study (mesh T3 with 216 and
512 point sources, about 10 hours). The example carries the data of `49d968252` for them.

## Point-source campaign

Flux: the 281 cases that both commits have differ by at most 2.7e-15 of the largest flux of
the case. No flux file is the same bit for bit.

Solver time of the 245 timed cases:

| Method | Timed cases | Sum at `49d968252` (s) | Sum at `51815830b` (s) | Ratio of the sums | Median ratio | Smallest | Largest |
|---|---:|---:|---:|---:|---:|---:|---:|
| TH (`C`) | 168 | 1866 | 1835 | 0.98 | 1.00 | 0.70 | 1.10 |
| TH without correction (`U`) | 28 | 192 | 190 | 0.99 | 1.00 | 0.96 | 1.10 |
| SW (`A`) | 21 | 1201 | 1892 | 1.58 | 1.81 | 0.29 | 2.51 |
| sweep, hull near the source (`B`) | 18 | 466 | 688 | 1.48 | 2.00 | 0.28 | 2.53 |
| TW (`W`) | 10 | 4526 | 4610 | 1.02 | 1.02 | 0.99 | 1.02 |

### TH and TW: unchanged

Of the 140 TH cases that take 1 s or more, 136 are within 5% of the time of the manuscript.
The four others:

| Case | Processes x threads | `49d968252` (s) | `51815830b` (s) | Ratio |
|---|---|---:|---:|---:|
| `search_T3_C_segment_np1_nt32` | 1 x 32 | 2.31 | 1.62 | 0.70 |
| `search_T3_C_sd128_np1_nt32` | 1 x 32 | 1.20 | 1.10 | 0.91 |
| `dogleg_T3_C_np1_nt32` | 1 x 32 | 1.18 | 1.10 | 0.93 |
| `search_blocks_b3_sd256_np16_nt1` | 16 x 1 | 1.34 | 1.42 | 1.06 |

The ratios up to 1.10 of the table above belong to cases shorter than 1 s.

### SW: the sweep is slower on one thread and faster on several

The time of SW changed, and the change is in the phase "Bulk sweep" alone. On one thread
this phase takes 1.5 to 2.5 times as long as at `49d968252` (median 2.1 over 31 cases); the
rest of the solve is unchanged (median ratio 1.03). On 16 and 32 threads the phase is 4.5 to
5.6 times shorter.

| Case | Processes x threads | Solve `49d968252` (s) | Solve `51815830b` (s) | Sweep `49d968252` (s) | Sweep `51815830b` (s) |
|---|---|---:|---:|---:|---:|
| dog-leg, mesh T3 (`dogleg_T3_A_np1_nt1`) | 1 x 1 | 5.81 | 10.61 | 4.34 | 9.12 |
| dog-leg, mesh T3 (`dogleg_T3_A_np1_nt16`) | 1 x 16 | 4.72 | 1.36 | 4.30 | 0.95 |
| dog-leg, mesh T3r (`dogleg_T3r_A_np1_nt1`) | 1 x 1 | 50.48 | 89.58 | 34.08 | 72.74 |
| dog-leg, polyhedra (`dogleg_P_A_np1_nt1`) | 1 x 1 | 29.63 | 74.43 | 29.28 | 74.06 |
| chamber, 5 cm, two refinements (`chamber_h5p2_A_np1_nt1`) | 1 x 1 | 242.14 | 452.31 | 206.34 | 421.19 |
| Kobayashi 3, eight point sources (`kobayashi3_uncollided_A`) | 1 x 32 | 382.53 | 348.98 | 34.58 | 6.19 |

Between the two commits the sweep of the uncollided flux was changed to run its integrals on
threads (OpenSn pull request 1311). This explains the shorter times on several threads.

The longer time on one thread comes from the machine code that the compiler writes for
`UncollidedProblem::ComputeUncollidedIntegrals`, not from a change of that routine: its source
and the source of the functions it calls are the same at the two commits, and it is called
once per cell with the same quadrature points. Hardware counters over the sweep of
`dogleg_T3_A_np1_nt1`:

| | `49d968252` | `51815830b` | Ratio |
|---|---:|---:|---:|
| Time of the sweep (s) | 4.29 | 9.20 | 2.1 |
| Instructions | 6.17e10 | 6.09e10 | 0.99 |
| Processor cycles | 1.78e10 | 3.77e10 | 2.1 |
| Cache misses | 9.8e6 | 2.1e7 | 2.1 |
| Store-to-load conflicts | 1.5e8 | 7.0e8 | 4.7 |

`VolumetricFiniteElementData::QPointXYZ` and `ShapeGrad` return a vector of three components,
which they write as (x, y) and then z. In the inner loop over the quadrature points the build
of `49d968252` reads it as (x, y) and z, and the build of `51815830b` as x and (y, z). The
processor cannot take the second read from the two writes that are still pending, and waits
for them, twice per quadrature point. The allocator settings and the size of the environment
do not change the time. Which change of the file made the compiler choose the other reading
was not looked for.

The tables of the manuscript give SW on one thread. Their SW times are therefore 1.4 to 2.5
times larger when they are made from the data of `51815830b`; their TH and TW times are
the same within the ranges above.

### One long run of SW on 32 threads

The two runs of `kobayashi3_uncollided_A` (1 process, 32 threads) took 590.7 s and 349.0 s.
The other load was 0.1 and 0.2 processor. The difference is in the phase "Image sources"
alone (582.1 s and 340.4 s), which traces the cells near the 56 images of the sources with
the walk from cell to cell on 32 threads. The three runs of the manuscript took 382.5, 394.0
and 392.3 s. The shorter time is the one kept.

Seven more runs of this case on an idle machine: 352, 366 and 369 s without a restriction
of the processors; 599 and 373 s on the processors 0 to 31, one per core; 390 s on 31 cores
with two processors of one core. The long time therefore comes back in about one run out of
five, and two threads on one core do not explain it. In the long runs the processor time
summed over the threads is the same as in the others (11.0e3 s against 10.7e3 s): 26 or more
of the 32 threads end after about 330 s and the last ones about 250 s later. The cells are
divided among the threads once, so the run lasts as long as its slowest thread. The reason
why a few threads are slower in some runs was not found.

### Peak memory

Median ratio 1.00 over the 281 cases. The largest increases: 15% for TH on 32 processes on
Kobayashi 3 with eight point sources (8.5 to 9.8 GB), 17 to 18% for the sweep on the
polyhedral mesh (2.0 to 2.3 GB).

For TH the increase is limited to the cases that build a table of the search by direction:

| Case | Processes | `49d968252` (GB) | `51815830b` (GB) | Per process (MB) |
|---|---:|---:|---:|---:|
| Kobayashi 3, eight point sources, 128 bins (`kobayashi3_uncollided_C`) | 32 | 8.52 | 9.79 | +40 |
| same, search by path (`search_k3_C_segment_np32_nt1`) | 32 | 6.06 | 6.09 | +1 |
| cubes of 3 cm, 256 bins (`search_blocks_b3_sd256_np16_nt1`) | 16 | 5.23 | 5.53 | +19 |
| cubes of 3 cm, 128 bins (`search_blocks_b3_sd128_np16_nt1`) | 16 | 3.72 | 3.72 | 0 |
| cubes of 3 cm, 64 bins (`search_blocks_b3_sd64_np16_nt1`) | 16 | 3.35 | 3.31 | -3 |

The table has the same size at the two commits (31.0 MB per process for the first case, as
both logs report). What changed is the list of entries that is filled while the table is
built: since commit `9a055be78` it grows by steps that depend on the triangles and stop at
the limit, where it doubled before. The blocks that the list frees while it grows are of other
sizes, and the allocator keeps more or less of them, depending on the case. With the blocks
above 1 MB returned to the system when they are freed (`MALLOC_MMAP_THRESHOLD_=1048576`),
the first case peaks at 8.16 GB on `49d968252` and 8.34 GB on `51815830b` (2% more, 6 MB per
process), with the same solver time. The other 34 MB per process are freed memory that the
allocator had not returned.

## Search tables above 2 GiB

OpenSn does not build the table of the search by direction when it would need more than
2 GiB on a process while it is built; the source is then traced with the search by path. The
two commits count this memory differently: 68 bytes per entry at `49d968252`, 104 bytes at
`51815830b`. With 1024 bins and 16 processes, the table of the cube made of cubes of 3 cm
(4.10e8 entries over the 16 processes) was built at `49d968252` and is not built at
`51815830b`. One row of `tables/search_direction_table.tex` therefore differs: at
`51815830b` the row "cubes of 3 cm, 1024" shows the counts of the search by path. The
other rows of that table are the same at the two commits.

The count was changed on purpose in commit `9a055be78` (2026-12-11, part of pull request
1317): the former count left out the outlines of the triangles and the second copy of the list
while it grows, so that the peak could reach about 1.5 times the limit. With 25.6e6 entries
per process this table needs 1.74 GB by the former count and 2.67 GB by the present one.
The time is shorter without it: tracing with statistics takes 1.71 s on `51815830b` (search
by path) against 3.61 s on `49d968252` (table of 1024 bins, 50.6 s of processor time to
build it over the 16 processes). The default of 128 bins is not concerned.

## Cases added for Section 6 (`followup`)

27 cases of TH with and without the correction, two undisturbed runs each. The flux differs
from the runs of the manuscript by at most 4.9e-16 of the largest flux
(`data/followup_51815830b/flux_against_49d968252.csv`). Time relative to the manuscript:
median 0.99, smallest 0.95, largest 1.05; the ratios above 1.00 belong to cases shorter than
0.3 s.

## Kobayashi problem 3 with the source of the benchmark

TH, TH without the correction and the volumetric source (`kobayashi_benchmark/`, one run
each, 32 processes, nothing else on the machine):

| Runs | Number | Largest difference of the values of `summary.json` | Median ratio of the times |
|---|---:|---|---:|
| case i, uncollided | 33 | 2e-16 absolute | TH 0.99, without correction 0.99, volumetric source 1.00 |
| case ii, with scattering | 51 | 4.4e-13 relative | TH 0.94, without correction 1.01, volumetric source 0.97 |
| discrete ordinates alone | 12 | 2e-13 relative | 0.97 |

The largest ratio of the times is 1.04.

SW (one run each, 1 process and 32 threads for case i, nothing else on the machine during
the run; a run during which another user loaded the machine was made again):

| Mesh | Point sources | `49d968252` (s) | `51815830b` (s) | Ratio |
|---|---:|---:|---:|---:|
| T1 | 8, 27, 64, 216, 512 | 11.3, 40.0, 78.9, 412.2, 490.0 | 12.1, 22.8, 52.0, 174.7, 410.6 | 1.07, 0.57, 0.66, 0.42, 0.84 |
| T2 | 8, 27, 64, 216, 512 | 28.8, 99.9, 228.3, 781.5, 1777.1 | 23.9, 86.7, 200.1, 637.4, 1625.8 | 0.83, 0.87, 0.88, 0.82, 0.91 |
| T3 | 8, 27, 64 | 381.1, 1431.3, 3228.5 | 364.2, 1246.9, 3001.9 | 0.96, 0.87, 0.93 |

The values of `summary.json` of these 13 runs differ from those of the manuscript by at most
3.6e-11 relative for case i and 8.5e-14 for case ii; the times of case ii are within 0.91 to
1.05. The runs on T3 with 216 and 512 point sources were not made on `51815830b`.

## Volumetric source with the source box of pull request 1368

OpenSn pull request 1368 (head `f6666e67b`) changes the volumetric source alone: a direction
whose ray misses the bounding box of the source and of its images is left out, and the other
rays end a hundredth of the bounding radius past the box. It is not in `51815830b`. The
volumetric source was run on `51815830b` and on `51815830b` merged with the pull request
(`data/kobayashi3_volumetric_51815830b_plus_f6666e67b/`), 32 processes:

| Mesh | `49d968252` (s) | `51815830b` (s) | with the pull request (s) | Ratio to `51815830b` | Flux against `51815830b` |
|---|---:|---:|---:|---:|---:|
| T1 | 44.3 | 43.5 | 28.4 | 0.65 | 1.9e-15 |
| T2 | 144.0 | 146.0 | 93.8 | 0.64 | 7.6e-15 |
| T3 | 1435.9 | 1436.2 | 939.7 | 0.65 | 9.2e-15 |

The last column is the largest difference of the flux, relative to the largest flux. The
errors against Table 4 of the benchmark and the balance are the same with and without the
pull request.

## Regression tests

Two cases of TH are in `test.py` of this repository:

| Input | Processes | Time (s) | What is compared |
|---|---:|---:|---|
| `regression_kobayashi3_th.py` | 32 | 20 | the uncollided flux at six points of the benchmark, on the case `kobayashi3_uncollided_C` |
| `regression_blocks_th.py` | 16 | 3 | the uncollided flux at six points of the cube made of cubes of 3 cm, and its distance to the exact flux (3.5% at most) |

Their values were taken on `51815830b`. Three faster cases are proposed as tests of OpenSn
itself.
