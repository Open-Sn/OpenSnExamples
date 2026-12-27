#!/usr/bin/env python3
"""Uncollided flux of a point source at the center of a target chamber.

The geometry and the exact solution are in geometry.py: a spherical vacuum chamber, a wall and a
shield crossed by 52 cylindrical ports, and air outside. The mesh is the octant x, y, z > 0 with
the source at its corner. Its three planes are vacuum boundaries, which is exact for the
uncollided flux.

Arguments (--py name=value):

    mesh_file   mesh made by make_mesh.py, with the blocks 1 to 4
    method      "SW": sweep, with a cube of 60 cm at the source traced cell by cell
                "TW": every cell traced cell by cell (one process)
                "TH": every cell traced in the material hull, with the conservation correction
                "TH_uncorrected": the same without the correction
    prefix      prefix of the output files
    hull_tracer_search, hull_tracer_direction_bins, hull_tracer_statistics
                options of the material-hull ray tracer, passed to OpenSn when given

Writes <prefix>.h5 (flux) and <prefix>_diagnostics.h5 (scale factors of the correction).
"""

import sys
import time

from mpi4py import MPI

if "opensn_console" not in globals():
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.mesh import FromFileMeshGenerator
    from pyopensn.solver import UncollidedProblem, UncollidedSolver
    from pyopensn.source import PointSource
    from pyopensn.xs import MultiGroupXS

rank = MPI.COMM_WORLD.rank

SIGMA_T = {1: 0.0, 2: 0.10, 3: 0.12, 4: 1.0e-4}  # 1/cm, by block, as in geometry.py
NEAR_SOURCE = 60.0

METHODS = {
    "SW": {"method": "sweep", "ray_tracer": "cell_walk"},
    "TW": {"method": "ray_trace", "ray_tracer": "cell_walk"},
    "TH": {"method": "ray_trace", "ray_tracer": "material_hull"},
    "TH_uncorrected": {"method": "ray_trace", "ray_tracer": "material_hull",
                       "conservation_correction": False},
}

if __name__ == "__main__":
    grid = FromFileMeshGenerator(filename=mesh_file).Execute()

    xs_map = []
    for block_id, sigma_t in SIGMA_T.items():
        xs = MultiGroupXS()
        xs.CreateSimpleOneGroup(sigma_t=sigma_t, c=0.0)
        xs_map.append({"block_ids": [block_id], "xs": xs})

    options = dict(METHODS[method])
    if method == "SW":
        options["near_source"] = [
            RPPLogicalVolume(xmin=-1.0, xmax=NEAR_SOURCE, ymin=-1.0, ymax=NEAR_SOURCE,
                             zmin=-1.0, zmax=NEAR_SOURCE)
        ]
    options.update({name: globals()[name] for name in (
        "hull_tracer_search", "hull_tracer_direction_bins", "hull_tracer_statistics")
        if name in globals()})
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
    solver = UncollidedSolver(problem=problem, file_name=f"{prefix}.h5",
                              diagnostics_file=f"{prefix}_diagnostics.h5", progress_interval=0)
    solver.Initialize()
    start = time.perf_counter()
    solver.Execute()
    if rank == 0:
        print(f"SolverExecuteSeconds={time.perf_counter() - start:.6f}")
        print("RunDone")
        sys.stdout.flush()
