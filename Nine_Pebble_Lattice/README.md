# Nine-Pebble Lattice

This example computes the k-eigenvalue of an infinite lattice of fuel pebbles in helium with
nine energy groups. It is a small three-dimensional problem on a tetrahedral mesh, and it runs in
about 10 seconds on 8 MPI ranks. It shows how to

- build a mesh of spheres in a box with [Gmsh](https://gmsh.info/) and name its regions and faces,
- assign cross sections in the OpenSn text format to the mesh blocks,
- model an infinite lattice with reflecting boundaries,
- solve the eigenvalue problem with the nonlinear solver, and
- export the group fluxes and the power density for visualization.

## Problem description

The pebbles have a radius of 3 cm and form a body-centered cubic lattice with a packing fraction
of 0.61. The cell is a cube with an edge of 7.1843 cm. It holds one whole pebble at its center and
one eighth of a pebble at each of its eight corners. The pebbles do not touch: the smallest gap
between them is 0.22 cm. The six faces of the cube are reflecting boundaries.

<img src="assets/geometry.png" alt="Mesh of the nine pebbles in the cubic cell" width="600"/>

*Figure 1. Mesh of the pebbles. The helium between them (block 10) is hidden.*

| Blocks | Region | Cross sections |
|---|---|---|
| 1 to 8 | Corner pebbles | [xs/corner_pebble.xs](xs/corner_pebble.xs) |
| 9 | Center pebble | [xs/center_pebble.xs](xs/center_pebble.xs) |
| 10 | Helium gap | [xs/helium.xs](xs/helium.xs) |

Each pebble is a homogeneous mixture. The cross sections have P0 and P1 scattering moments and
three significant digits. The files give no absorption cross section, so OpenSn takes the
difference between the total cross section and the scattering out of each group. That difference is
small in the pebbles and close to zero in helium, and the rounding of the data changes it
noticeably. In groups 6 and 7 of helium it is slightly negative, about -2e-6 and -2e-7 per cm, and
OpenSn prints a warning. Use this example to learn the workflow, not as a criticality benchmark.

## Running the example

```sh
mpirun -n 8 /path/to/opensn -i nine_pebbles.py
```

The input [nine_pebbles.py](nine_pebbles.py) reads the mesh `nine_pebbles.msh`, prints the
eigenvalue, and writes two sets of files for ParaView or VisIt:

- `nine_pebbles_mesh.pvtu`: the block and the MPI rank of each cell
- `nine_pebbles.pvtu`: the scalar flux of each group, and the power density in W/cm³ for a cell
  power of 2 kW

The scale of the exported fluxes is arbitrary, as for any eigenvector.

The mesh was made with Gmsh 4.15.2. To make it again, or to change the cell size:

```sh
python3 generate_mesh.py --size 1.0
```

## Results

The eigenvalue is `0.93806`. It changes by 2e-5 on a finer mesh and by less than 1e-5 with four
times as many directions:

| Tetrahedra | Polar x azimuthal angles | k-eigenvalue |
|---:|:---:|:---:|
| 3,432 | 4 x 8 | 0.93806 |
| 3,432 | 8 x 16 | 0.93806 |
| 10,331 (`--size 0.6`) | 4 x 8 | 0.93808 |

The two kinds of pebbles are nearly the same, and no neutrons leak out of the lattice, so the flux
of every group stays within 0.3% of its average over the cell. With a uniform flux, the eigenvalue
would be that of an infinite homogeneous medium with the volume-averaged cross sections of the
cell. That eigenvalue is also 0.93806.

Figure 2 shows the differences from the average in two groups. In group 0 the flux is higher in the
corner pebbles, because a larger fraction of their fission neutrons is born in this group. In
group 7 the flux varies by less than 0.02%.

<img src="assets/flux.png" alt="Flux of groups 0 and 7 on a diagonal cut of the cell" width="800"/>

*Figure 2. Scalar flux of groups 0 and 7 in one half of the cell, cut along a diagonal plane
through the center pebble and four corner pebbles. The two color scales differ.*
