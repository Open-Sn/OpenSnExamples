# Kobayashi problem 3 with the source of the benchmark

Problem 3 of NEA/NSC/DOC(2000)4 (Kobayashi, Sugimura and Nagaya): the octant
[0,60] x [0,100] x [0,60] cm with reflecting planes x = 0, y = 0, z = 0 and vacuum elsewhere, a
source of 1 /cm^3/s in the cube [0,10]^3, a dog-leg duct, and a shield. The total cross section is
0.1 /cm in the source and in the shield and 1e-4 /cm in the duct. Case i is a pure absorber. In
case ii the scattering ratio is 0.5 everywhere.

`inputs/kobayashi3.py` of the campaign replaces the cube by eight point sources. Here the cube is
either n^3 point sources (n = 2, 3, 4, 6, 8) or a volumetric source, and the results are compared
with the values of the benchmark.

## Run keys

| Key | Uncollided flux |
|---|---|
| `SW` | Sweep-Walk, one process and `NT` threads (32) |
| `TH` | Trace-Hull, `NP_TH` processes (32) |
| `TU` | Trace-Hull without the conservation correction |
| `TV` | Trace-Hull with the cube as a volumetric source (no point source) |
| `DO` | no uncollided flux: discrete ordinates alone with the volumetric source |

The manuscript does not use the keys `TU` and `TV`; it writes "Trace-Hull without the conservation
correction" and "Trace-Hull, volumetric source". Meshes `T1`, `T2`, `T3` are the files
`kobayashi_dog_leg.msh` (4,826 tetrahedra), `kobayashi_dog_leg_fine.msh` (13,909) and
`kobayashi_dog_leg_xfine.msh` (111,272, the uniform refinement of `T2`) of
`test/assets/mesh/kobayashi` in the OpenSn source tree. `T3` is `T2r` in the manuscript.

## Files

| File | Purpose |
|---|---|
| `kobayashi3_real.py` | OpenSn input. `mode="uncollided"` writes the flux file `<prefix>.h5` and the samples `<prefix>_case_i.json`. `mode="collided"` solves case ii by discrete ordinates with the first-collision source of an uncollided file and writes `<prefix>_case_ii.json`. `mode="sn"` is discrete ordinates alone. The docstring lists every argument. |
| `run_kobayashi3_real.sh` | Runs the study. A run whose result exists is skipped. `DRY_RUN=1` prints the commands. |
| `kobayashi_mesh.py` | `sources MESH N OUT.json` writes the n^3 point sources for one mesh (the driver calls it). `check MESH...` prints the blocks, the extents and where the Gauss points fall. |
| `kobayashi_reference.py` | Exact uncollided flux of case i by integration over the source cube; Table 4 of the report. Does not use OpenSn. |
| `point_source_reference.py` | Exact uncollided flux of the same n^3 point sources at the same samples. |
| `kobayashi_fields.py`, `refine_boxes.py`, `run_reference_checks.sh` | Make the files of `reference/` (see below). |
| `check_mcnp_source.py`, `check_mcnp_boxes.py` | Checks of the integrator against the MCNP box averages of Hanus et al. (2019), Table 8, whose source is the cube without its corners. |
| `compare_kobayashi3_real.py` | Reads the runs and writes `summary.json` and tables (Markdown and LaTeX). |
| `tu_vs_th_quadratures.py` | Case ii on `T3`, n = 2 and 8: `TU` against `TH` for each angular quadrature. |
| `paper_tables_real.py` | The three Kobayashi tables of the manuscript and `numbers.md` from `summary.json`. |
| `kobayashi_figures.py`, `paper_style.py` | Figures of the manuscript (matplotlib). |
| `kobayashi_visit_figures.py`, `visit_figures_real.sh` | Pictures of the flux on three planes and a cutaway (VisIt 3.5.0). |

## Reference values

`reference/` holds the values that do not depend on OpenSn:

| File | Made by | Content |
|---|---|---|
| `fields.npz` | `kobayashi_fields.py` | exact case i flux on the planes z = 5, z = 35, x = 35, on the lines 3A, 3B, 3C of the report and on the duct centreline |
| `boxes_b8.json` | `kobayashi_reference.py boxes --box-order 8 --order 8` | exact case i averages over the 10 cm boxes that hold the points of Table 4 |
| `boxes_refined_s4_m6.json` | `refine_boxes.py 4 6` | the six of these boxes that a shadow edge of the duct crosses, each split into 4^3 sub-boxes |
| `ps_reference.json` | `point_source_reference.py` | exact flux of the n^3 point sources (about one minute) |

The difference between OpenSn and `ps_reference.json` is the spatial error alone. The difference
between `ps_reference.json` and the analytic value is the error of the source quadrature alone.

## Point sources

The source of the octant is 1000 /s. Point source k of the tensor Gauss-Legendre rule with n
points per direction on [0,10]^3 has the strength 1000 w_i w_j w_k / 8, with the weights w on
[-1,1]. The strengths sum to 1000; n = 2 gives 125 each. All points are strictly inside the
octant, and OpenSn adds their images across the three reflecting planes.

OpenSn rejects a point source within 1e-6 cm of a face shared by two cells. The source block of
the three meshes has faces on the planes x = z and x + z = 10, and the tensor rule puts some
points on them (none for n = 2; 2 for n = 3; up to 18 for n = 8). `kobayashi_mesh.py sources`
replaces each such point by two points of half the strength at 1e-2 cm on either side of the
face, along its normal. The strength and the first moments are kept. This is why the files of
`T3` list 8, 29, 66, 223 and 526 sources for n = 2, 3, 4, 6, 8.

Point sources represent the inside of the cube poorly. At (5, 5, 5) the exact flux of the n^3
point sources differs from the analytic value by 45% for n = 2 and by 13% for n = 8, and an odd n
puts a source on that point. The tables list (5, 5, 5) apart from the 20 other points of Table 4.

## Box averages

The meshes do not conform to the 10 cm grid of these boxes, so a box average cannot be the
average of whole cells. The input samples the finite-element flux at m^3 Gauss points per
box (m = 4, 8, 12). For the source box, which the meshes do conform to, it also writes the exact
average over the cells of the source block.

## Running

```bash
export OPENSN_SRC=<OpenSn source tree>            # commit recorded with every run; meshes
export OPENSN=<opensn executable>                 # default $OPENSN_SRC/build/python/opensn
export HULL_RUNS=<folder for the raw runs>        # default ../runs
export PYTHON=<python with numpy and h5py>

./run_kobayashi3_real.sh                          # SW, TH, TU, TV, then the collided solves
STAGES=sn ./run_kobayashi3_real.sh                # discrete ordinates alone
SKIP_SW_T3_LARGE=0 MESHES=T3 NS="6 8" VARIANTS=SW VOLUMETRIC=0 ./run_kobayashi3_real.sh

$PYTHON compare_kobayashi3_real.py --out ../data/kobayashi3_real_<commit>
$PYTHON tu_vs_th_quadratures.py --out ../data/kobayashi3_real_<commit>
$PYTHON paper_tables_real.py --commit <commit>
$PYTHON kobayashi_figures.py                      # to ../figures/kobayashi
./visit_figures_real.sh                           # to ../figures/kobayashi_visit
```

A short check of the whole chain is `MESHES=T1 NS=2 ./run_kobayashi3_real.sh` (a few minutes).

The default call makes 116 runs. The uncollided runs are the three meshes with n = 2, 3, 4, 6, 8
for `SW`, `TH` and `TU`, and `TV` once per mesh. `SW` on `T3` with n = 6 and 8 is left out unless
`SKIP_SW_T3_LARGE=0`; these two are the longest runs. The collided runs use the 16x32
Gauss-Legendre-Chebyshev quadrature for every uncollided file, and also 4x8, 8x16 and 24x96 for
the `TH` and `TV` files of `T3` and for the `TU` files of `T3` with n = 2 and 8. `STAGES=sn` adds
12 runs. Results go to `$HULL_RUNS/kobayashi_benchmark/<mesh>/`, with one log per run and one line
per run in `runs.jsonl` (wall time, peak memory, OpenSn commit, load of the machine).

These runs are made once each. Their times are single measurements, not the timings of the
campaign, which follow the rule of the top-level README.

Measured with OpenSn `51815830b` on the machine of the top-level README, 32 processes:

| Part | Time |
|---|---|
| `TH`, `TU`, `TV` on the three meshes and their collided solves | 2 h 17 min |
| discrete ordinates alone | 7 min |
| `SW` on the three meshes without `T3`, n = 6 and 8 (1 process, 32 threads) and their collided solves | 2 h 15 min |
| `SW` on `T3`, n = 6 / 8 | not run at `51815830b`; 3 h / 7 h at `49d968252`, the commit of the manuscript |
| `TH` on `T3`, n = 2 / 4 / 8 | 17 s / 137 s / 1088 s, 10 GB |
| `TV` on `T3` | 1436 s, 7 GB |
| collided solve on `T3`, 4x8 / 8x16 / 16x32 / 24x96 | 2.5 s / 7.4 s / 26 s / 161 s; 10 / 12 / 16 / 38 GB |
