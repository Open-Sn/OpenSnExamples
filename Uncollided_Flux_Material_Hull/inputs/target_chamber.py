#!/usr/bin/env python3
"""Uncollided flux of a point source at the centre of a target chamber (OpenSn console input).

The geometry, the materials and the exact solution are in scripts/target_chamber.py: a
spherical vacuum chamber of radius 500 cm, a wall (10 cm), a shield (40 cm) and air to a
radius of 800 cm, with 52 cylindrical ports through the wall and the shield. The mesh is the
octant x, y, z > 0 with the source at its corner; its three planes are vacuum boundaries,
which is exact for the uncollided flux.

Arguments (set with --py name=value):

    mesh_file   mesh made by scripts/make_target_chamber_mesh.py (blocks 1 to 4)
    strategy    "A": bulk sweep, near-source region traced with the cell walk
                "B": bulk sweep, near-source region traced with the material hull
                "C": every cell traced with the material hull
                "W": every cell traced with the cell walk (one rank only)
    prefix      prefix of the output files, relative to the working directory

Outputs: <prefix>.h5 (uncollided flux moments) and <prefix>_diagnostics.h5. The log gets the
wall time of solver.Execute() on rank 0 as "SolverExecuteSeconds=". The flux along the lines
of the figures is evaluated from the flux file by scripts/reduce_campaign.py; doing it here,
with OpenSn's point interpolation, took 47 minutes on the largest mesh.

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
    prefix = f"target_chamber_{strategy}"

SIGMA_T = {1: 0.0, 2: 0.10, 3: 0.12, 4: 1.0e-4}  # as in scripts/target_chamber.py
NEAR_SOURCE = 60.0  # side (cm) of the near-source cube of strategies A and B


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
            RPPLogicalVolume(xmin=-1.0, xmax=NEAR_SOURCE, ymin=-1.0, ymax=NEAR_SOURCE,
                             zmin=-1.0, zmax=NEAR_SOURCE)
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
