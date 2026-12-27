# Uncollided flux by ray tracing in the material hull

This example computes the uncollided flux of a point source or of a volumetric source with the
`UncollidedProblem` and `UncollidedSolver` of OpenSn, on five problems. It gives the results of
the manuscript

> J. C. Ragusa, "Material-hull ray tracing for the uncollided flux on unstructured meshes",
> in preparation for Annals of Nuclear Energy.

The material hull is the set of mesh faces that separate two materials, or a material and the
outside. A ray traced in the hull crosses only these faces, and not the faces of every cell on its
path. Three methods are compared:

| Name | Method | Processes |
|---|---|---|
| `SW`, Sweep-Walk | Rays walk from cell to cell near the source; a discontinuous Galerkin sweep computes the other cells. | 1 |
| `TW`, Trace-Walk | Rays walk from cell to cell to every cell. | 1 |
| `TH`, Trace-Hull | Rays are traced in the material hull to every cell. | any number |

TH scales the flux of each cell so that the particle balance of the cell closes. `TH_uncorrected`
is TH without this conservation correction.

## Problems

Each problem has its folder, with the OpenSn input (`<problem>.py`), the list of its cases
(`run.sh`) and the script that prints its tables and draws its figures (`results.py`).

| Folder | Problem | Results |
|---|---|---|
| [`cube/`](#homogeneous-cube) | homogeneous cube, point source at a vertex | order of convergence on tetrahedra, hexahedra and prisms |
| [`duct/`](#dog-leg-duct) | dog-leg duct in a shield, point source | accuracy, time, parallel speed-up, search of the hull |
| [`kobayashi3/`](#kobayashi-problem-3) | the same duct with the cubic source of the benchmark | point sources and volumetric source, without and with scattering |
| [`chamber/`](#target-chamber) | spherical chamber with 52 ports, point source | accuracy at the edges of the beams, time |
| [`two_materials/`](#cube-of-two-materials) | cube of two materials | time against the size of the hull |

`common/` holds what the problems share: the functions of the `run.sh` files, the reading of the
OpenSn output and the error integrals, and the drawing of the hull and of the error maps.

## Running

The cases need OpenSn, MPI, and a Python with `numpy`, `h5py`, `matplotlib` and `gmsh`.

```sh
export OPENSN_SRC=/path/to/opensn               # its test suite holds four of the duct meshes
export OPENSN=$OPENSN_SRC/build/python/opensn
export HULL_OUTPUT=/path/with/space             # default: the folder of this example

duct/run.sh accuracy                            # one group of cases; without argument, all
python3 duct/results.py                         # tables, and figures in $HULL_OUTPUT/duct/figures
```

The first lines of each `run.sh` list its groups of cases, and `common/run_case.sh` lists the other
settings. A case that has run is not run again. `results.py` shows a dash for a case that has not
run. The meshes of all cases take 0.7 GB, and the output about 20 GB.

The three published tetrahedral meshes of the cube also need `SWEEP_UNCOLLIDED`, the path of a clone
of `github.com/ragusa/sweep_uncollided`, branch `reflected`.

`duct/pictures.py` and `chamber/pictures.py` draw the material hull and write the VTK files of the
error maps, which `common/visit_maps.py` draws with VisIt. `assets/` holds reduced copies of these
figures, from the runs with OpenSn `51815830b` (see below).

The longest calculations are

| Calculation | Time |
|---|---|
| `chamber/run.sh walk` | 13 h on one process |
| `kobayashi3/run.sh`, SW with 216 and 512 point sources on T2r | 3 h and 7 h on 32 threads; `SKIP_LONG=1` leaves them out |
| `duct/run.sh walk` | 1 h 50 min on one process |
| meshes of the chamber refined along the beams, made by `chamber/run.sh` before their first case | 25 min for 10(5), 40 min for 10(3), 1 h 20 min for 10(2), 2 h 20 min for 5(2) |

## Results

These are the values of the manuscript, computed with OpenSn `49d968252` (tag
`hull-paper-results` of `github.com/ragusa/opensn`) on two AMD EPYC 9115 processors with 32 cores in
total. The errors are relative $L^2$ errors against the analytic flux unless stated otherwise. The
times are wall times of the solver, without the reading and the partitioning of the mesh.

The point-source cases were also run with OpenSn `51815830b`, the `main` branch of 2026-12-22. The
fluxes differ by at most 2.7e-15 of the largest flux of the case. The median ratio of the times of TH
is 1.00, and SW on one thread takes 1.6 to 2.5 times as long.

### Homogeneous cube

A point source at a vertex of a cube of side 1 cm with a total cross section of 1 /cm. The error
excludes a cube of side 0.1 cm at the source.

| Cells | Number | SW (%) | Order | TH uncorrected (%) | TH (%) | Order |
|---|---:|---:|---:|---:|---:|---:|
| tetrahedra | 2,862 | 0.9429 | | 0.6687 | 0.6686 | |
| | 17,908 | 0.2802 | 1.99 | 0.1945 | 0.1945 | 2.02 |
| | 135,017 | 0.07332 | 1.99 | 0.05159 | 0.05159 | 1.97 |
| hexahedra | 999 | 8.354 | | | 6.183 | |
| | 7,992 | 2.782 | 1.59 | | 1.905 | 1.70 |
| | 63,936 | 0.7725 | 1.85 | | 0.5067 | 1.91 |
| | 511,488 | 0.2024 | 1.93 | | 0.129 | 1.97 |
| prisms | 2,458 | 6.971 | | | 5.211 | |
| | 18,902 | 2.546 | 1.48 | | 1.68 | 1.67 |
| | 147,860 | 0.6394 | 2.02 | | 0.4202 | 2.02 |

### Dog-leg duct

The duct of Kobayashi problem 3 (1e-4 /cm) bends three times through a shield (0.1 /cm). A point
source at the origin replaces the cubic source. T1 and T2 are tetrahedral meshes, each `r` in a name
is one uniform refinement, and P is a mesh of polyhedra.

<p align="center">
  <img src="assets/duct-hull.png" width="520" alt="Triangles of the material hull of the dog-leg duct">
</p>

Material hull on the mesh T2: the interfaces of the source region (blue) and of the duct (orange) with
the shield, and the outer boundary (gray).

Errors (%) outside the source region, SW and uncorrected TH: relative $L^2$ error, median error of a
cell, and largest error along the centerline of the duct. The last two columns are the global
imbalance of TH as a fraction of the source.

| Mesh | Cells | $L^2$, SW | $L^2$, TH | Median cell, SW | Median cell, TH | Centerline, SW | Centerline, TH | Uncorrected | Corrected |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| T1 | 4,826 | 5.03 | 3.96 | 8.78 | 3.23 | 56.2 | 25.4 | 1.1e-6 | 0 |
| T1r | 38,608 | 2.01 | 1.39 | 2.86 | 0.836 | 34 | 15.8 | 1.6e-6 | 2.3e-16 |
| T1rr | 308,864 | 0.677 | 0.424 | 0.75 | 0.202 | 21.8 | 8.11 | 3.8e-7 | 0 |
| T2 | 13,909 | 3.97 | 3.07 | 6 | 1.56 | 36.4 | 16.6 | 3.2e-7 | 2.3e-16 |
| T2r | 111,272 | 1.52 | 1.04 | 1.97 | 0.387 | 23 | 6.47 | 1.2e-7 | 2.3e-16 |
| T2rr | 890,176 | 0.505 | 0.314 | 0.503 | 0.0923 | 16.2 | 4.21 | 4.9e-8 | 1.1e-15 |
| P | 9,024 | 1.86 | 1.24 | 2.56 | 0.558 | 31.4 | 19.6 | 3.5e-6 | 1.1e-16 |

Relative $L^2$ error of each cell on the plane z = 5 cm of the mesh T2r:

| SW | TH uncorrected |
|:---:|:---:|
| <img src="assets/duct-error-sw.png" width="380" alt="Cell error of SW in the duct"> | <img src="assets/duct-error-th-uncorrected.png" width="380" alt="Cell error of uncorrected TH in the duct"> |

Time (s):

| Mesh | SW, 1 process | TW, 1 | TH uncorrected, 1 | 16 | 32 | TH, 1 | 16 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| T1 | 0.356 | 24.15 | 0.288 | 0.048 | 0.040 | 0.292 | 0.052 | 0.044 |
| T2 | 0.764 | 61.94 | 0.851 | 0.107 | 0.070 | 0.874 | 0.115 | 0.078 |
| T2r | 5.82 | 568.21 | 6.76 | 0.733 | 0.390 | 7.04 | 0.802 | 0.464 |
| T2rr | 50.86 | 5916.71 | 56.62 | 5.92 | 3.12 | 58.87 | 6.47 | 3.70 |
| P | 29.93 | 135.82 | 3.55 | 0.424 | 0.236 | 3.61 | 0.439 | 0.250 |

A ray to a point source searches the triangles of the hull by direction, in a table of 128 x 128
bins for each face of a cube around the source. The search by ray in a hierarchy of bounding boxes
gives the same flux. On T2r it tests 20.9 triangles per ray, against 2.3 for the search by
direction, and TH takes 2.7 to 3.0 times as long on the tetrahedral meshes and 2.1 times on P.

### Kobayashi problem 3

The benchmark itself (NEA/NSC/DOC(2000)4), on the mesh T2r: the source fills a cube of side 10 cm,
and the planes x = 0, y = 0 and z = 0 are reflecting. The source is replaced by 8 or 512 point
sources, or integrated along the rays as a volumetric source, with TH only.

Case i, without scattering. Largest error at the 20 points of the benchmark outside the source,
error of TH at the center of the source, and time of SW on 32 threads and of TH on 32 processes:

| Source | SW (%) | TH (%) | Center, TH (%) | Time, SW (s) | Time, TH (s) |
|---|---:|---:|---:|---:|---:|
| 8 points | 3.4 | 3.4 | -47.5 | 381 | 16.6 |
| 512 points | 2.1 | 1.2 | -5.9 | 25081 | 1052.8 |
| volumetric | | 1.3 | +0.5 | | 933.7 |

The last two times of TH were measured with OpenSn `32b531923` (tag `hull-paper-volumetric-box` of
`github.com/ragusa/opensn`), which contains the change of Open-Sn/opensn#1368. Without this change,
the volumetric source takes 1436 s.

Case ii, with a scattering ratio of 0.5. Largest difference (%) from the Monte Carlo values of the
benchmark at the same 20 points, for discrete ordinates alone and for discrete ordinates with the
uncollided flux of TH:

| Directions | $S_N$ alone | TH, 8 points | TH, 512 points | TH, volumetric |
|---:|---:|---:|---:|---:|
| 32 | 539.5 | 159.6 | 156.8 | 156.6 |
| 128 | 56.8 | 14.0 | 14.4 | 14.6 |
| 512 | 22.8 | 6.5 | 6.8 | 6.7 |
| 2,304 | 8.9 | 2.3 | 1.6 | 1.7 |

### Target chamber

A point source at the center of a spherical void of radius 5 m, inside a wall of 10 cm (0.10 /cm)
and a shield of 40 cm (0.12 /cm) with 52 cylindrical ports. Air (1e-4 /cm) extends to a radius of
8 m. One octant is meshed. The mesh 10(2) has cells of 10 cm in the wall, the shield and the ports,
and of 2 cm in the air along the edges of the beams; its name in the files is `10_2`.

Material hull on the mesh of 7 cm, without the outer boundary: inner face of the wall (blue), ports
(orange) and shield (gray).

| Meshed octant | Whole chamber, by symmetry | One port |
|:---:|:---:|:---:|
| <img src="assets/chamber-hull-octant.png" width="270" alt="Material hull of the octant of the chamber"> | <img src="assets/chamber-hull-whole.png" width="270" alt="Material hull of the whole chamber"> | <img src="assets/chamber-hull-port.png" width="270" alt="Triangles of the hull around a port"> |

Errors (%) in all the air, and in the air cells that no beam edge cuts:

| Mesh (cm) | Cells | All air, SW | TH uncorrected | TH | Uncut cells, SW | TH uncorrected | TH | Imbalance, TH uncorrected |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 374,528 | 29.8 | 21.8 | 22.1 | 9.17 | 0.0677 | 0.624 | 6.9e-7 |
| 7 | 1,019,148 | 25.1 | 17.5 | 17.7 | 6.73 | 0.00842 | 0.464 | 4.6e-6 |
| 5 | 2,735,658 | 21.6 | 13.8 | 13.9 | 5.62 | 0.00395 | 0.33 | 2.0e-6 |
| 10(5) | 619,400 | 18.3 | 9.25 | 9.3 | 5.66 | 0.00395 | 0.175 | 7.9e-7 |
| 10(3) | 1,300,131 | 14.1 | 5.81 | 5.83 | 4.4 | 0.0026 | 0.0837 | 3.8e-7 |
| 10(2) | 2,927,083 | 11.1 | 3.85 | 3.86 | 3.58 | 0.00212 | 0.0457 | 3.4e-8 |
| 5(2) | 5,054,120 | 11.1 | 3.84 | 3.85 | 3.55 | 0.00158 | 0.0461 | 2.5e-8 |

Relative $L^2$ error of each cell of the mesh 5(2), on a plane that contains the z axis and the axes of
three ports, and change of the flux by the conservation correction (distance of the scale factor to 1):

| SW | TH |
|:---:|:---:|
| <img src="assets/chamber-error-sw.png" width="410" alt="Cell error of SW in the chamber"> | <img src="assets/chamber-error-th.png" width="410" alt="Cell error of TH in the chamber"> |
| **TH uncorrected** | **Change by the correction** |
| <img src="assets/chamber-error-th-uncorrected.png" width="410" alt="Cell error of uncorrected TH in the chamber"> | <img src="assets/chamber-scale-change.png" width="410" alt="Distance of the scale factor to 1"> |

Time (s):

| Mesh (cm) | SW, 1 process | TW, 1 | TH uncorrected, 1 | 16 | 32 | TH, 1 | 16 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 20.47 | 1395.58 | 22.74 | 2.31 | 1.21 | 23.73 | 2.60 | 1.48 |
| 7 | 51.26 | 4567.82 | 63.50 | 5.98 | 3.30 | 67.05 | 6.78 | 4.02 |
| 5 | 131.74 | 14901.27 | 179.56 | 16.69 | 9.33 | 188.43 | 19.32 | 11.44 |
| 10(2) | 135.78 | 25722.99 | 265.43 | 30.41 | 16.43 | 276.45 | 33.42 | 18.66 |
| 5(2) | 243.87 | | 412.84 | 46.59 | 26.60 | 440.12 | 51.81 | 29.57 |

The manuscript also gives the largest residual of a cell before the correction. OpenSn does not
write this quantity, and it is not computed here.

### Cube of two materials

A cube of side 24 cm of 82,944 tetrahedra, made of cubes of two materials (0.05 and 0.2 /cm) with a
point source at a vertex. When the side of these cubes decreases from 24 to 1 cm, the hull grows from
0.08 to 1.04 triangles per cell of the mesh, and the tracing time of TH on one process from 2.8 to
22.9 s. TW takes 225 to 228 s.

## Regression tests

`test.py` at the root of the repository runs two short cases of TH, `kobayashi3/regression_test.py`
(mesh T2r with 8 point sources, 32 processes) and `two_materials/regression_test.py` (cubes of 3 cm,
16 processes), and compares the uncollided flux at six points with stored values.
`kobayashi3/kobayashi_dog_leg_xfine.msh`, the mesh T2r, is the copy of the OpenSn mesh that the first
one reads.
