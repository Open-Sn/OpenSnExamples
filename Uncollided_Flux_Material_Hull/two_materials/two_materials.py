#!/usr/bin/env python3
"""Uncollided flux of a point source in a cube of two alternating materials.

The cube [0, 24 cm]^3 is cut into 24^3 boxes of six tetrahedra (make_mesh.py). Its two materials,
0.05 and 0.2 /cm, alternate as a checkerboard of smaller cubes or are drawn at random for each
tetrahedron. A unit point source is at the origin. The smaller the cubes, the more faces
separate two materials and the larger the material hull.

Arguments (--py name=value):

    mesh_file   mesh with the blocks 1 and 2
    method      "TW": every cell traced cell by cell (one process)
                "TH": every cell traced in the material hull, with the conservation correction
    prefix      prefix of the output files

Writes <prefix>.h5 (flux).
"""

import sys
import time

from mpi4py import MPI

if "opensn_console" not in globals():
    from pyopensn.mesh import FromFileMeshGenerator
    from pyopensn.solver import UncollidedProblem, UncollidedSolver
    from pyopensn.source import PointSource
    from pyopensn.xs import MultiGroupXS

rank = MPI.COMM_WORLD.rank

SIGMA_T = {1: 0.05, 2: 0.2}  # 1/cm, by block
RAY_TRACER = {"TW": "cell_walk", "TH": "material_hull"}

if __name__ == "__main__":
    grid = FromFileMeshGenerator(filename=mesh_file).Execute()

    xs_map = []
    for block_id, sigma_t in SIGMA_T.items():
        xs = MultiGroupXS()
        xs.CreateSimpleOneGroup(sigma_t=sigma_t, c=0.0)
        xs_map.append({"block_ids": [block_id], "xs": xs})

    problem = UncollidedProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": [0, 0]}],
        xs_map=xs_map,
        point_sources=[PointSource(location=[0.0, 0.0, 0.0], strength=[1.0])],
        method="ray_trace",
        ray_tracer=RAY_TRACER[method],
        exact_near_source_leakage=True,
        scattering_order=0,
    )
    solver = UncollidedSolver(problem=problem, file_name=f"{prefix}.h5", progress_interval=0)
    solver.Initialize()
    start = time.perf_counter()
    solver.Execute()
    if rank == 0:
        print(f"SolverExecuteSeconds={time.perf_counter() - start:.6f}")
        print("RunDone")
        sys.stdout.flush()
