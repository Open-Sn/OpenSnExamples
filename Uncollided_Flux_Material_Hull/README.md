# Uncollided flux of point and volumetric sources by ray tracing in the material hull

This example holds the calculations of the manuscript

> J. C. Ragusa, "Material-hull ray tracing for the uncollided flux on unstructured meshes",
> in preparation for Annals of Nuclear Energy.

It contains the OpenSn inputs, the mesh generators, the scripts that run the cases, reduce
the raw output and write the tables and figures, and the reduced data. Every case can be run
again with a current OpenSn.

The uncollided flux of a source is computed by `UncollidedProblem` and `UncollidedSolver`
in three ways, which the manuscript compares:

| Name in the manuscript | Key in the files | Method |
|---|---|---|
| Sweep-Walk (SW) | `A` | The cells near the source are ray traced with a walk from cell to cell. The other cells are computed by a sweep that starts from them. |
| Trace-Walk (TW) | `W` | Every cell is ray traced with the walk from cell to cell. One process only. |
| Trace-Hull (TH) | `C` | Every cell is ray traced in the material hull: the faces of the mesh that separate two materials, or a material and the outside. A ray crosses only these faces. Any number of processes. |
| TH without the conservation correction | `U` | As TH, without the scale factor that closes the balance of each cell. |

The files also keep the key `B`: the sweep with the cells near the source traced in the
material hull. The manuscript does not report it.

## Problems

| Problem | Input | Reference solution |
|---|---|---|
| Homogeneous cube, source at a vertex: tetrahedra, hexahedra and prisms | `inputs/homogeneous_cube.py` | analytic |
| Dog-leg duct of Kobayashi problem 3 with a point source at the corner; one to 64 groups; 4,826 to 890,176 cells | `inputs/kobayashi_dog_leg.py` | analytic (`scripts/kobayashi.py`) |
| Cube of two materials in a checkerboard or at random: time against the size of the hull | `inputs/material_blocks.py` | analytic for the checkerboards |
| Target chamber with 52 ports, one octant, 0.37 to 5.05 million tetrahedra | `inputs/target_chamber.py` | analytic (`scripts/target_chamber.py`) |
| Kobayashi problem 3 with eight point sources and three reflecting planes, with and without scattering | `inputs/kobayashi3.py` | Table 4 of NEA/NSC/DOC(2000)4 |
| Kobayashi problem 3 with the source of the benchmark: the cube as 8 to 512 point sources or as a volumetric source, cases i and ii | `kobayashi_benchmark/kobayashi3_real.py` | Table 4, and an integration of the exact flux (`kobayashi_benchmark/kobayashi_reference.py`) |

## Layout

| Path | Content |
|---|---|
| `inputs/` | OpenSn inputs of the point-source cases, and the cross sections of the multigroup cases |
| `scripts/campaign_cases.py` | the cases, in sets: name, input, arguments, processes, threads |
| `scripts/campaign.py`, `run_campaign.sh` | run the cases and record how each run was made |
| `scripts/reduce_campaign.py` | raw runs to `data/<set>_<OpenSn commit>/` |
| `scripts/make_paper_tables.py`, `scripts/make_paper_figures.py` | `data/` to LaTeX tables and figures |
| `scripts/export_vtk.py`, `scripts/visit_figures.py`, `scripts/make_hull_figures.py` | pictures of the hull and maps of the flux and of the error (VisIt) |
| `make_meshes.sh`, `meshes/` | mesh generators, the list of the meshes with their SHA-256 |
| `kobayashi_benchmark/` | Kobayashi problem 3 with the source of the benchmark: input, driver, reference values, tables and figures |
| `search_counts/` | counts of the work of the searches of the hull (tests per path, size of the tables) |
| `data/` | reduced data: small JSON and CSV files, one folder per set and OpenSn commit |
| `reference/` | values published for the cube in the earlier paper on the sweep method |
| `record_49d968252/` | the scripts that made the runs of the manuscript on the machine of the author, kept as a record; they contain paths of that machine and are not needed to run the cases again |

No raw output and no mesh is stored here: the flux files of one pass take about 20 GB and the
meshes 733 MB. `meshes/README.md` gives the command that makes each mesh.

## Results stored in `data/`

Two OpenSn commits appear in the names of the folders.

- `49d968252`: the results of the manuscript. The commit is the tag `hull-paper-results` of
  `github.com/ragusa/opensn`. Built with Intel oneAPI 2026.2.0, Release. Each timed case was
  run three times on a machine used by nothing else, and the shortest time is kept.
- `51815830b`: OpenSn `main` of 2026-12-22, same compiler and options, same machine (two AMD
  EPYC 9115, 32 cores, 250 GB). Each timed case was run twice on a machine used by nothing
  else, and the shorter time is kept. `RERUN_ON_MAIN.md` compares the two commits. The
  longest runs of Trace-Walk and Sweep-Walk were not made again at this commit (the cases of
  `followup_walk`, and Sweep-Walk with 216 and 512 point sources on the finest Kobayashi
  mesh); their data are those of `49d968252`.

Folders without a counterpart at `51815830b` hold studies that used a build with added
diagnostics, which is not an OpenSn commit: `data/volumetric_threshold_49d968252/`,
`data/diagnostics_49d968252/` and part of `data/section6_followup_49d968252/`. They are
copies of the data of the manuscript.

The names of the meshes in the files differ from those of the manuscript in two places: the
mesh `T3` of the files is `T2r` in the manuscript, and `T3r` is `T2rr`.

## Running the cases

Requirements: OpenSn built with its Python console (`opensn`), MPI, and a Python with
`numpy` and `h5py` for the scripts (`matplotlib` for the figures, the `gmsh` module for the
meshes).

```sh
export OPENSN_SRC=/path/to/opensn            # source tree: its commit is recorded, and its
                                             # test suite holds the dog-leg meshes
export OPENSN=$OPENSN_SRC/build/python/opensn
export HULL_RUNS=/path/with/space/runs       # raw output, about 20 GB
export HULL_MESHES=/path/with/space/meshes   # 733 MB
export SWEEP_UNCOLLIDED=/path/to/sweep_uncollided   # clone of github.com/ragusa/sweep_uncollided,
                                                    # branch reflected: meshes of the earlier paper

./make_meshes.sh                             # all meshes; ./make_meshes.sh cube blocks for a part
./run_campaign.sh                            # every point-source case, once
./run_campaign.sh cube dogleg                # or some sets only
python3 scripts/campaign.py followup --repeat 1 --no-wait      # cases added for Section 6
kobayashi_benchmark/run_kobayashi3_real.sh   # Kobayashi problem 3, source of the benchmark
search_counts/run_counts.sh                  # counts of the searches

python3 scripts/reduce_campaign.py cube dogleg blocks kobayashi3 chamber search followup
python3 scripts/make_paper_tables.py --commit <commit> --out tables
python3 scripts/make_paper_figures.py --commit <commit> --out figures
```

`<commit>` is the first nine characters of the commit of `OPENSN_SRC`. Without `--commit`
the two scripts read the data of the manuscript (`49d968252`) and write the tables and the
data figures of the manuscript.

A set is a function of `scripts/campaign_cases.py`. `python3 scripts/campaign.py SET --list`
prints its cases.

| Sets | Cases | Content |
|---|---:|---|
| `cube` | 34 | homogeneous cube, accuracy only |
| `dogleg`, `scaling`, `nested`, `scaling_large`, `multigroup` | 80 | dog-leg: accuracy, time by phase, processes and threads, groups |
| `blocks` | 26 | cube of two materials |
| `kobayashi3` | 15 | Kobayashi problem 3 with eight point sources, uncollided and with scattering |
| `chamber`, `chamber_walk` | 33 | target chamber |
| `search_dogleg`, `search_scaling`, `search_position`, `search_blocks`, `search_chamber`, `search_reflecting` | 105 | the searches of the hull compared |
| `followup`, `followup_walk` | 31 | cases added after the campaign: TH with and without the correction on 1 and 32 processes, and TW on larger meshes |

Times: `run_campaign.sh` runs each case once and does not wait for an idle machine. It
records the number of processors that other processes used during each run
(`other_processors_during`), so that a time taken on a busy machine can be recognized.
`HULL_REPEAT=2 HULL_WAIT=1 ./run_campaign.sh` waits for an idle machine before each run of a
timed case and keeps the shorter of two undisturbed runs; the data of `51815830b` were made
this way. `python3 scripts/campaign.py SET` without options applies the rule of the
manuscript: three undisturbed runs of each timed case.

The longest cases are the ones that trace every cell with the walk from cell to cell
(`chamber_walk`, `followup_walk`, the `W` cases of `dogleg`, `nested` and `blocks`): up to
7 hours each on one process, 14 hours for the four cases of `followup_walk`. The sweep with
216 and 512 point sources on the finest Kobayashi mesh (`SKIP_SW_T3_LARGE=0`, see
`kobayashi_benchmark/README.md`) takes 3 and 7 hours on 32 threads.

## Regression tests

`test.py` at the root of the repository runs two cases of Trace-Hull:

| Input | Processes | Time (s) | Case of this example | What is compared |
|---|---:|---:|---|---|
| `regression_kobayashi3_th.py` | 32 | 20 | `kobayashi3_uncollided_C`: Kobayashi problem 3 with eight point sources and three reflecting planes, mesh T3 | the uncollided flux at six points of the benchmark |
| `regression_blocks_th.py` | 16 | 3 | the cube made of cubes of 3 cm of two materials (`blocks_b3`) | the uncollided flux at six points, and its distance to the exact flux |

Each runs the input of the campaign (`inputs/kobayashi3.py`, `inputs/material_blocks.py`) and
then evaluates the flux. The first reads `meshes/kobayashi_dog_leg_xfine.msh`, a copy of the
mesh of the OpenSn test suite and the only mesh stored in this example; the second writes its
mesh with `scripts/make_cube_mesh.py`, which needs numpy. The other cases are run by hand
with `run_campaign.sh`.

Three of the smallest cases are tests of the OpenSn repository itself, in
`test/python/modules/linear_boltzmann_solvers/transport_uncollided/`:

| Test | Case of this example |
|---|---|
| `uncollided_hull_dog_leg_corner_source.py` | dog-leg duct, mesh T1, Trace-Hull with and without the conservation correction (`dogleg`) |
| `uncollided_hull_kobayashi_reflecting.py` | Kobayashi problem 3 with eight point sources and three reflecting planes, mesh T1 (`kobayashi3` uses the mesh T3) |
| `uncollided_hull_checkerboard.py` | checkerboard of two materials in cubes of 3 cm (`blocks_b3`), on 24^3 hexahedra instead of tetrahedra |

Each compares the flux at a few points with the exact flux and checks the balance.
