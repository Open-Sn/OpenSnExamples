#!/usr/bin/env python3
"""Uncollided flux of a point source in a cube made of two alternating materials.

The cube [0, 24 cm]^3 is meshed by scripts/make_cube_mesh.py (--side 24 --blocks B): 24 boxes
per side, each cut into six tetrahedra, with blocks 1 and 2 alternating as a checkerboard of
cubes of B boxes per side, or assigned at random to each tetrahedron (B = 0). The total cross
sections are 0.05 /cm in block 1 and 0.2 /cm in block 2. A unit point source is at the
origin, a corner of the mesh. The smaller the cubes, the larger the material hull: with
B = 24 it is the boundary of the domain only, with B = 0 about half of all the mesh faces.

Arguments (set with --py name=value):

    mesh_file   mesh of the cube with blocks 1 and 2
    strategy    "A", "B": bulk sweep with the near-source cube [0, 3 cm]^3 traced with the
                cell walk or the material hull
                "C": every cell traced with the material hull
                "W": every cell traced with the cell walk (one rank only)
    prefix      prefix of the output files, relative to the working directory

Outputs: <prefix>.h5 (uncollided flux moments) and <prefix>_diagnostics.h5. The log gets the
wall time of solver.Execute() on rank 0 as "SolverExecuteSeconds=".

Options of the material-hull ray tracer, passed to the problem when given (OpenSn e4c7cccf9
and later): hull_tracer_search ("segment", "cell_shaft" or "source_directions"),
hull_tracer_direction_bins, hull_tracer_leaf_size, hull_tracer_statistics.
"""

import sys
import time

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.mesh import FromFileMeshGenerator
    from pyopensn.solver import UncollidedProblem, UncollidedSolver
    from pyopensn.source import PointSource
    from pyopensn.xs import MultiGroupXS

if "strategy" not in globals():
    strategy = "C"
if "prefix" not in globals():
    prefix = f"blocks_{strategy}"

SIGMA_T = {1: 0.05, 2: 0.2}

if __name__ == "__main__":
    grid = FromFileMeshGenerator(filename=mesh_file).Execute()

    xs_map = []
    for block_id, sigma_t in SIGMA_T.items():
        xs = MultiGroupXS()
        xs.CreateSimpleOneGroup(sigma_t=sigma_t, c=0.0)
        xs_map.append({"block_ids": [block_id], "xs": xs})

    options = {
        "A": {"method": "sweep", "ray_tracer": "cell_walk"},
        "B": {"method": "sweep", "ray_tracer": "material_hull"},
        "C": {"method": "ray_trace", "ray_tracer": "material_hull"},
        # U: as C without the conservation correction (OpenSn 42fea7481 and later).
        "U": {"method": "ray_trace", "ray_tracer": "material_hull",
              "conservation_correction": False},
        "W": {"method": "ray_trace", "ray_tracer": "cell_walk"},
    }[strategy]
    if options["method"] == "sweep":
        options["near_source"] = [
            RPPLogicalVolume(xmin=-1.0, xmax=3.0, ymin=-1.0, ymax=3.0, zmin=-1.0, zmax=3.0)
        ]

    options.update({name: globals()[name] for name in (
        "hull_tracer_search", "hull_tracer_direction_bins", "hull_tracer_leaf_size",
        "hull_tracer_statistics") if name in globals()})
    problem = UncollidedProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": [0, 0]}],
        xs_map=xs_map,
        point_sources=[PointSource(location=[0.0, 0.0, 0.0], strength=[1.0])],
        exact_near_source_leakage=True,
        scattering_order=0,
        **options,
    )
    solver = UncollidedSolver(
        problem=problem,
        file_name=f"{prefix}.h5",
        diagnostics_file=f"{prefix}_diagnostics.h5",
        progress_interval=0,
    )
    solver.Initialize()
    start = time.perf_counter()
    solver.Execute()
    execute_seconds = time.perf_counter() - start
    if rank == 0:
        print(f"SolverExecuteSeconds={execute_seconds:.6f}")
        print(f"RunDone={strategy},{size}")
        sys.stdout.flush()
