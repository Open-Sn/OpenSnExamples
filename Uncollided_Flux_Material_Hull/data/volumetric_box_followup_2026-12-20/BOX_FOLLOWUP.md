# Volumetric source: two changes that reduce the cost (follow-up of 2026-12-20)

Status on 2026-12-20, 19:00: complete; Section 4 extended at 23:40 with the account of the
factor of two on T2r. Every time marked valid is a single run on a machine
with no other load. From 16:30 on, the processor use was recorded during each run (32.0 to
32.1 processors for 32 processes). The earlier version of this file listed the times on T2
and of the branch as pending and the slowdown of current OpenSn as unexplained; both are
settled here (Sections 2, 4 and 5).

This follows the study of the switching factor
(`data/volumetric_threshold_49d968252/VOLUMETRIC_THRESHOLD_STUDY.md`, Sections 9 and 12).
Decision of the author on 2026-12-20: the two changes below are to be reported in the
manuscript in a before/after form. The times of the paper stay as the "before"; the tables
are not changed. The factor 1.25 stays.

Problem and conditions as in the study: Kobayashi problem 3, case i, the cube as a volumetric
source (TH), 32 processes with one thread each, Intel oneAPI 2026.2.0, single runs. Mesh
names are those of the paper (T2r is `T3` in file names).

## 1. The two changes

The source and its images across the reflecting planes lie in a box, here [-10, 10]^3 cm.
The code at `49d968252` only uses the sphere around this box (radius R = 17.32 cm): it leaves
out the directions whose ray misses the sphere and traces the others to the far side of the
sphere.

- **Skip.** A direction whose ray misses the box is left out. Its flux is exactly zero, so
  the result is the same bit for bit.
- **Stop.** A ray that meets the box is traced from the point to where it leaves the box, not
  to the far side of the sphere. Beyond the box it meets no source. The result changes at
  round-off only.

Why they pay: 41% of the rays traced at `49d968252` meet the sphere but miss the box (3.37 of
8.26 billion on T2r; `data/volumetric_threshold_49d968252/region_counts.csv`), and the part
of a ray between the box and the sphere crosses the hull near the source for nothing.

## 2. Times on the code of the paper (study build, `49d968252` + switches)

| Mesh | Paper | Unchanged | Skip | Skip and stop |
|---|---:|---:|---:|---:|
| T1 | 44.3 s | 44.4 s | 34.6 s (-22%) | 27.9 s (-37%) |
| T2 | 144.0 s | 144.8 s | 104.0 s (-28%) | 93.6 s (-35%) |
| T2r | 1435.9 s | 1442.0 s | 1115.6 s (-23%) | 936.8 s (-35%) |

The percentages are against the unchanged run of the same build. "Stop" here ends the ray
exactly on the box (see Section 3).

- The flux with "skip" is identical to that of the paper on the three meshes. With "skip and
  stop" the relative L2 difference is 4.8e-16, 6.5e-16 and 6.1e-16 (largest nodal relative
  difference 1.4e-11).
- No ray was traced again or left out in any run.
- With both changes the volumetric source on T2r (937 s) costs less than TH with 512 point
  sources (1092 s, Table of case i). Without them it costs more (1436 s).
- The time of a parallel run is that of its slowest process, so the gain depends on the
  partition. On T2r "skip" moves the slowest process from one that holds no point near the
  source (1442 s) to the one that holds the source (1116 s), which gains little from "skip"
  because all rays from a point inside the box meet the box; "stop" then helps that process
  most (`data/volumetric_threshold_49d968252/per_rank_seconds.csv`). The mean time per process
  falls from 1106 s to 792 s and 697 s.
- The T2 row was measured at 16:40 to 16:48 (rows `*_rerun` of `box_followup.csv`). A first
  set at 15:19 to 15:28 (144.4, 144.7, 116.9 s) ran while another session used the machine
  and is discarded (Section 6).

## 3. "Stop" needs a margin: finding from the tests of OpenSn

On current OpenSn (`main`, `877d8b46d`), a ray that ends exactly on the box fails one
regression test (`uncollided_volumetric_corner.py`: a cube that is all source, three
reflecting planes, rays along the body diagonals). The faces of the box carry triangles of
the hull. A ray that ends on them crosses them at its very end, and when a reflecting plane
passes there the last piece of the folded ray has no length and the crossing is missed. Two
rays were left out, with a warning, and the outflow was 0.3% low.

The remedy is to end the ray a little past the box: **0.01 R past the point where it leaves
the box**. With 0.001 R to 0.25 R all tests pass.

Consequences for the manuscript:

- The times of Section 2 for "skip and stop" were measured with the ray ending exactly on the
  box. On this benchmark that is harmless (no ray left out, flux at round-off). The version
  proposed for OpenSn has the margin, and its times are the same within about 1% (Section 5:
  28.0, 92.6 and 933.7 s against 27.9, 93.6 and 936.8 s). The manuscript should say that the
  ray ends just past the box, not on it.
- The code at `49d968252` did not yet have the check that exposes this case (a ray may not end
  in a material that emits); it was added to OpenSn afterwards.

## 4. Current OpenSn is slower for the volumetric source: cause and correction

Unchanged `main` (`877d8b46d`) against the paper, same problem and settings:

| Mesh | Paper (`49d968252`) | `main` | `main`, exclusions checked once |
|---|---:|---:|---:|
| T1 | 44.3 s | 51.0 s (+15%) | 43.9 s |
| T2 | 144.0 s | 176.9 s (+23%) | 144.6 s |
| T2r | 1435.9 s | 2920.2 s (+103%) | 1428.0 s |

**Cause.** Commit `550aeab98` of OpenSn (2026-12-08, a correction made in review of the
tracer) made the tracer verify, in every trace, that the list of triangles it is told to
ignore is sorted. For a volumetric source with reflecting planes that list holds all the
triangles of the hull that lie on those planes: 814 on T1, 1614 on T2, 6456 on T2r. The whole
list was read once per ray. Point sources pass short lists and are not concerned.

**Origin (added 2026-12-21).** The verification was asked for by a maintainer in the review
of the tracer on 2026-12-08, and `550aeab98` placed it inside the trace. At that time nothing
called the tracer; the rays of the volumetric source came with a later merge, and the
volumetric source was not timed again after it. The code of the paper, `49d968252`, is of
2026-12-06 and precedes the verification: its trace does not contain it (read in the source
at that commit). Nothing was disabled to obtain the results of the paper.

**Evidence.**

- A test build of `main` with only that verification removed from the trace took 43.4 s on T1
  and 142.8 s on T2 (rows `Q_main_nocheck`).
- The correction (first commit of the branch, Section 5) verifies the list once, when it is
  built. It restores the times of the paper within 1% on the three meshes (last column).
- The flux files of `main` and of the correction are identical bit for bit on the three
  meshes.

**Why a factor of two on T2r.** Two things multiply (`check_cost_summary.csv`,
`check_cost_per_process.csv`):

- The cost of one verification is proportional to the length of the list. Timed alone with the
  compiler flags of the runs (`is_sorted_timing_*.cc`), it is 0.21, 0.40 and 1.58 microseconds
  for 814, 1614 and 6456 triangles.
- A parallel run lasts as long as its slowest process, and every process pays one verification
  per ray it traces. The process that holds the source traces about three times the mean
  number of rays: 34 of 372 million on T1, 100 of 1038 million on T2, 844 of 8257 million on
  T2r. Without the verification it is not the slowest process (42 s, 127 s and 1420 s, against
  44 s, 144 s and 1434 s for the slowest); with it, it is.

| Mesh | Rays of that process | Its time without the check | Plus one check per ray, timed alone | `main`, measured |
|---|---:|---:|---:|---:|
| T1 | 33.8 million | 42.3 s | 49.2 s | 51.0 s |
| T2 | 100.3 million | 127.2 s | 167.2 s | 176.9 s |
| T2r | 843.8 million | 1420.5 s | 2749.4 s | 2920.2 s |

The verification timed alone gives about 80 to 90% of the time added on that process. The time
of `main` is reached with 0.26, 0.50 and 1.78 microseconds per ray, 1.13 to 1.26 times the cost
timed alone. A likely reason for the rest, not verified: in the timing program the list stays
in the first cache, and in a run the tracing of the previous ray has displaced it. Rays and
times per process are those of the runs `A_stats` of the study build (`49d968252`, no
verification), added for T1 and T2 at 23:30.

An earlier version of this file compared the time added with the mean number of rays per
process times 0.56, 0.98 and 3.76 microseconds, from a first timing program that was not kept.
That comparison was wrong on both counts; it is replaced by the table above.

**Consequence for the manuscript.** `550aeab98` is part of the merge commit `0c39589b3` that
the footnote of the manuscript names. That commit therefore does not reproduce the times of
the paper for the volumetric source; the times of the paper are those of `49d968252`. This
was measured on `877d8b46d`, not on `0c39589b3` itself. What the footnote should say is for
the author to decide (Section 7).

## 5. The branch for OpenSn

Two commits on OpenSn `main` `877d8b46d`, saved as patches in `patches/`. **State on
2026-12-21:** both are public on the author's fork of OpenSn (`github.com/ragusa/opensn`),
the first as branch `hull-tracer-check-exclusions-once`, the second on top of it as branch
`volumetric-source-box`. The first is proposed to OpenSn (pull request 1364, open, not
merged). The second will be proposed after the first is merged. Decision of the author
(2026-12-21): the verification stays, done once.

**State on 2026-12-22:** the first is merged in OpenSn (pull request 1364, merge commit
`903456fe6`). The review asked for one more commit, `32fecaa60`: the two verifications made
for each source point are moved after the handling of the error "source on an interface", so
that a list out of order is not reported as a misplaced source. They are still made once per
source point; no time was measured with it. The second is proposed to OpenSn (pull request
1368, open, not merged) as commit `b2449a76a`: the same change as `32b531923`, replayed on
OpenSn `main` after the merge. Unit tests, the regression tests of the uncollided problem
and the tutorials pass on `b2449a76a`; no time was measured with it. The branch
`volumetric-source-box` of the fork now points to `b2449a76a`, and `32b531923` is kept as the
tag `hull-paper-volumetric-box` of the fork.

1. `b94b0784a` "Check the sorted exclusions of the hull tracer once, not in every trace":
   the correction of Section 4.
2. `32b531923` "Trace the rays of volumetric sources against the box of the sources": the two
   changes of Section 1, always on, with the margin of 0.01 R; about 50 lines in
   `uncollided_problem.cc`, its header and the theory page. The factor 1.25 is unchanged.

Times:

| Mesh | `main` | First commit | Both commits |
|---|---:|---:|---:|
| T1 | 51.0 s | 43.9 s | 28.0 s (-36%) |
| T2 | 176.9 s | 144.6 s | 92.6 s (-36%) |
| T2r | 2920.2 s | 1428.0 s | 933.7 s (-35%) |

The percentages are against the first commit.

Checks on `32b531923`:

- Unit tests on 1, 2 and 4 processes: pass.
- All 143 regression tests of the uncollided problem pass, and the 13 tests of three other
  folders that use it.
- Tutorial suite: 84 run, 0 failed.
- clang-format 19 and clang-tidy 22 on the changed files: no finding.
- Flux against the production runs of the paper: relative L2 difference 2.3e-15 (T1), 3.2e-15
  (T2), 4.9e-15 (T2r). Unchanged `main` itself differs from `49d968252` by 2.3e-15, 3.1e-15
  and 4.9e-15, from changes of arithmetic made in review. The two changes alone move the flux
  by 5.2e-16, 7.8e-16 and 7.7e-16.
- Errors, as in the paper: on T2r largest 1.2827%, mean 0.3497%, center +0.519%, balance
  6.21e-5. No ray traced again or left out on any mesh.

Checks on `b94b0784a` alone (2026-12-20 and 21): unit tests on 1, 2 and 4 processes pass; the
143 regression tests of the uncollided problem pass; clang-format 19 and clang-tidy 22 on its
changed files, no finding.

The full regression suite of OpenSn was not run; the tracer that the first commit touches is
used by the uncollided problem only.

## 6. Runs that are not timings

Between 15:05 and about 16:25 another session of the author ran a build of OpenSn and a
series of calculations on the same machine. The launcher then checked the machine only before
each run. The column `time_is_a_timing` of `box_followup.csv` marks the affected runs with
"no": the first three runs on T2 with the study build, the first runs of the branch before the
correction of Section 4 (43.7 s on T1, 108.6 s on T2, 1832.9 s on T2r), and the exploratory
runs `X_experiment_pad_*` on T1. They are kept as a record; their fluxes are valid.

Since 16:30 the launcher waits for a sustained idle machine and records the mean number of
processors in use during each run (column `machine`).

## 7. What the manuscript can state

Supported by tracked data (single runs):

- The two changes, as a description of the method, with the margin of Section 3.
- Before/after on the code of the paper, three meshes (Section 2): 44.3, 144.0 and 1435.9 s as
  published; with the rays that miss the box left out, 34.6, 104.0 and 1115.6 s; with the
  other rays stopped at the box as well, 27.9, 93.6 and 936.8 s. Same flux (identical, then to
  round-off). Against the matched unchanged runs the reductions are 22 to 28% and 35 to 37%.
- The reason: 41% of the traced rays meet the bounding sphere but miss the source.
- The comparison with 512 point sources on T2r (1092 s) is reversed by the two changes.
- The version written for OpenSn, with the margin, gives the same times within about 1%
  (Section 5).

Which code can be cited for which numbers (state on 2026-12-22):

| Numbers | Code | Can a reader obtain it |
|---|---|---|
| every result of the paper, and the "before" times 44.3, 144.0, 1435.9 s | `49d968252` | yes, since 2026-12-21: tag `hull-paper-results` of the author's fork (`github.com/ragusa/opensn`); not a commit of OpenSn itself |
| "skip" alone 34.6, 104.0, 1115.6 s; "skip and stop" 27.9, 93.6, 936.8 s (Section 2) | `49d968252` with the switches of the study | no: not a commit; the patch is `data/volumetric_threshold_49d968252/opensn_hull_diag_49d968252_study.patch` in this repository |
| verification once 43.9, 144.6, 1428.0 s | `b94b0784a` | yes, in OpenSn since 2026-12-22 (merged with `903456fe6`) |
| verification once and the two changes 28.0, 92.6, 933.7 s | `32b531923` | yes: tag `hull-paper-volumetric-box` of the author's fork (`github.com/ragusa/opensn`); not a commit of OpenSn itself. The same change is proposed to OpenSn as `b2449a76a`, not merged and not timed |
| named in the footnote | `0c39589b3` | yes, in OpenSn; it is not the code of the results and is slower for the volumetric source |

The two series agree within about 1% (27.9, 93.6, 936.8 s against 28.0, 92.6, 933.7 s).

Decision of the author (2026-12-21) for the "after" numbers: 28.0, 92.6 and 933.7 s
(`32b531923`) against 43.9, 144.6 and 1428.0 s (`b94b0784a`), because both commits are
public. The series of Section 2 comes from the same code as every other time of the paper
and is the only one with "skip" alone, but it cannot be cited as a commit: it stays as the
record of the study, and its times with "skip" alone are not quoted in the manuscript.

For the author to decide:

- The footnote that names the commit of OpenSn. The times of the paper are those of
  `49d968252`, public since 2026-12-21 as the tag `hull-paper-results` of the author's fork,
  so the footnote can name the code of the results. The merge commit `0c39589b3` contains the verification of Section 4 and is
  slower for the volumetric source (on T2r by a factor of two, measured on `877d8b46d`).

Not to be written:

- That the commit named in the footnote contains the two changes. It does not.
- That the factor 1.25 was changed. It was not.

## 8. Files

| File | Content | Written by |
|---|---|---|
| `box_followup.csv` | one row per run: code, mesh, change, solver time, state of the machine, whether the time is a timing, ratio to the unchanged run of the same code, flux against the production run, errors, balance, rays traced again or left out | `scripts/kobayashi_real/volumetric_box_followup.py` |
| `logs/` | the log of each run; on the machine of the runs only (`*.log` is not tracked) | the same script (copies) |
| `check_cost_summary.csv`, `check_cost_per_process.csv` | rays and time of each process, and the cost of one verification per ray (Section 4) | the same script, argument `check` |
| `is_sorted_timing_main.cc`, `is_sorted_timing_check.cc` | the program that times the verification alone | |
| `patches/` | the two commits of the branch, on OpenSn `877d8b46d` | `git format-patch` |
| `runs/volumetric_threshold/chain*.sh`, `runs.jsonl` | the queues and the record of the runs (not tracked) | |
| `scripts/kobayashi_real/run_volumetric_threshold.sh` | the launcher; `EXE` selects the executable | |

Names of the cases in `box_followup.csv`:

| Case | Code |
|---|---|
| `production` | the runs of the paper |
| `smoke_*`, `A_*`, `E_*`, `I_*` | study build, `49d968252` + switches: unchanged, skip, skip and stop |
| `M_main_877d8b46d*` | unchanged `main` |
| `Q_main_nocheck` | `main` with the verification removed from the trace (test) |
| `R_fix_b94b0784a` | first commit of the branch |
| `S_final_32b531923` | both commits of the branch |
| `N_branch_volumetric_source_box`, `X_experiment_pad_*` | earlier state of the branch (the two changes without the correction); not timings |
