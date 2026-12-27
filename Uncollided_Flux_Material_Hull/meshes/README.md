# Meshes

The meshes are not stored in this repository (25 files, 733 MB). `../make_meshes.sh` makes them
with the generators of `../scripts/`, and says whether each file is the one that the manuscript
used.

```sh
export OPENSN_SRC=/path/to/opensn                   # dog-leg meshes of the OpenSn test suite
export SWEEP_UNCOLLIDED=/path/to/sweep_uncollided   # github.com/ragusa/sweep_uncollided, branch
                                                    # reflected, commit 908cb74
../make_meshes.sh                                   # every mesh, into this folder
../make_meshes.sh square blocks dogleg pne          # all but the target chamber
HULL_MESHES=/other/folder ../make_meshes.sh chamber
```

All generators but `make_cube_mesh.py` use the Python module of Gmsh. The files of the
manuscript were made with the development build 5.0.0.dev20261110 without graphics
(`pip install --no-deps -i https://gmsh.info/python-packages-dev-nox gmsh`), on one thread.
With this build, `make_meshes.sh` made the 25 files of the manuscript again without any
difference. Another version of Gmsh can give other meshes; the results then change by the
difference between two meshes of the same size. The two largest chamber meshes, `h10p2` and
`h5p2`, take 1.4 and 2.3 hours.

Four meshes of the dog-leg are files of the OpenSn test suite (`test/assets/mesh/kobayashi/`)
and are not made here: `kobayashi_dog_leg.msh` (T1, 4,826 tetrahedra),
`kobayashi_dog_leg_fine.msh` (T2, 13,909), `kobayashi_dog_leg_xfine.msh` (T3, 111,272) and
`kobayashi_dog_leg_pmesh` (P, 9,024 polyhedra). The hexahedral meshes of the cube are made in
the input (`inputs/homogeneous_cube.py`). A copy of `kobayashi_dog_leg_xfine.msh` is stored in
this folder for the regression test `regression_kobayashi3_th.py`.

| File | Generator in `scripts/` and arguments | Cells | MB |
|---|---|---:|---:|
| `square_n10.obj` | `make_square_mesh.py 10` | 246 triangles | 0.0 |
| `square_n20.obj` | `make_square_mesh.py 20` | 946 triangles | 0.0 |
| `square_n40.obj` | `make_square_mesh.py 40` | 3,700 triangles | 0.2 |
| `blocks_n24_b0.msh` | `make_cube_mesh.py 24 --side 24 --blocks 0` | 82,944 tetrahedra | 3.2 |
| `blocks_n24_b12.msh` | `make_cube_mesh.py 24 --side 24 --blocks 12` | 82,944 tetrahedra | 3.2 |
| `blocks_n24_b1.msh` | `make_cube_mesh.py 24 --side 24 --blocks 1` | 82,944 tetrahedra | 3.2 |
| `blocks_n24_b24.msh` | `make_cube_mesh.py 24 --side 24 --blocks 24` | 82,944 tetrahedra | 3.2 |
| `blocks_n24_b2.msh` | `make_cube_mesh.py 24 --side 24 --blocks 2` | 82,944 tetrahedra | 3.2 |
| `blocks_n24_b3.msh` | `make_cube_mesh.py 24 --side 24 --blocks 3` | 82,944 tetrahedra | 3.2 |
| `blocks_n24_b6.msh` | `make_cube_mesh.py 24 --side 24 --blocks 6` | 82,944 tetrahedra | 3.2 |
| `dog_leg_T1r.msh` | `refine_mesh.py kobayashi_dog_leg.msh` | 38,608 tetrahedra | 1.8 |
| `dog_leg_T1rr.msh` | `refine_mesh.py kobayashi_dog_leg.msh --times 2` | 308,864 tetrahedra | 14.2 |
| `dog_leg_T3r.msh` | `refine_mesh.py kobayashi_dog_leg_xfine.msh` | 890,176 tetrahedra | 40.7 |
| `pne_cube_k40.msh` | `pne_mesh.py cube 40` | 3,139 tetrahedra | 0.1 |
| `pne_cube_k20.msh` | `pne_mesh.py cube 20` | 18,917 tetrahedra | 0.7 |
| `pne_dog_leg_k20.msh` | `pne_mesh.py dog_leg 20` | 28,483 tetrahedra | 1.1 |
| `pne_cube_k10.msh` | `pne_mesh.py cube 10` | 139,202 tetrahedra | 5.9 |
| `pne_dog_leg_k10.msh` | `pne_mesh.py dog_leg 10` | 206,945 tetrahedra | 9.1 |
| `target_chamber_h10.msh` | `make_target_chamber_mesh.py 10` | 374,528 tetrahedra | 17.1 |
| `target_chamber_h10p5.msh` | `make_target_chamber_mesh.py 10 --port-size 5` | 619,400 tetrahedra | 28.3 |
| `target_chamber_h7.msh` | `make_target_chamber_mesh.py 7` | 1,019,148 tetrahedra | 46.4 |
| `target_chamber_h10p3.msh` | `make_target_chamber_mesh.py 10 --port-size 3` | 1,300,131 tetrahedra | 59.2 |
| `target_chamber_h5.msh` | `make_target_chamber_mesh.py 5` | 2,735,658 tetrahedra | 124.1 |
| `target_chamber_h10p2.msh` | `make_target_chamber_mesh.py 10 --port-size 2` | 2,927,083 tetrahedra | 132.9 |
| `target_chamber_h5p2.msh` | `make_target_chamber_mesh.py 5 --port-size 2` | 5,054,120 tetrahedra | 229.2 |

Notes.

- `square_n*.obj` are triangles of the unit square, which the input extrudes into prisms.
- `blocks_n24_b<B>.msh`: the cube [0, 24 cm]^3, 24 boxes per side, each cut into six
  tetrahedra; two materials in a checkerboard of cubes of B boxes per side, or assigned at
  random to each tetrahedron for B = 0 (seed 1).
- `dog_leg_T1r.msh` and `dog_leg_T1rr.msh` are one and two uniform refinements of T1;
  `dog_leg_T3r.msh` is one uniform refinement of T3. The manuscript calls T3 and T3r "T2r" and
  "T2rr", since T3 is itself the uniform refinement of T2.
- `pne_*.msh` are the meshes of Woodsford, Ragusa and Morel, Prog. Nucl. Energy 200 (2026)
  106524, in which the cube at the source was left out; `pne_mesh.py` fills it with
  tetrahedra. The counts of the cube include the cells added.
- `target_chamber_h<H>.msh`: cell size H cm in the wall and the shield; `p<S>` refines to S cm
  along the ports and the edges of their beams.
