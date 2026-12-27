#!/usr/bin/env python3
"""Uncollided flux of a point source at a vertex of a homogeneous cube.

The cube of Woodsford, Ragusa and Morel, Prog. Nucl. Energy 200 (2026) 106524: side 1 cm, total
cross section 1 /cm, unit isotropic point source at the origin.

Arguments (--py name=value):

    cells       "tetrahedra" (mesh_file), "hexahedra" (n per side) or "prisms" (the triangles of
                mesh_file extruded over n layers)
    mesh_file, n
    method      "SW": sweep, with the cube of side 0.1 cm at the source traced cell by cell
                "TH": every cell traced in the material hull, with the conservation correction
                "TH_uncorrected": the same without the correction
    prefix      prefix of the output files

Writes <prefix>.h5 (flux).
"""

import sys
import time

from mpi4py import MPI

if "opensn_console" not in globals():
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.mesh import (ExtruderMeshGenerator, FromFileMeshGenerator,
                               OrthogonalMeshGenerator)
    from pyopensn.solver import UncollidedProblem, UncollidedSolver
    from pyopensn.source import PointSource
    from pyopensn.xs import MultiGroupXS

rank = MPI.COMM_WORLD.rank

NEAR_SOURCE = 0.1

METHODS = {
    "SW": {"method": "sweep", "ray_tracer": "cell_walk"},
    "TH": {"method": "ray_trace", "ray_tracer": "material_hull"},
    "TH_uncorrected": {"method": "ray_trace", "ray_tracer": "material_hull",
                       "conservation_correction": False},
}

if __name__ == "__main__":
    if cells == "tetrahedra":
        grid = FromFileMeshGenerator(filename=mesh_file).Execute()
    elif cells == "hexahedra":
        planes = [i / n for i in range(n + 1)]
        grid = OrthogonalMeshGenerator(node_sets=[planes, planes, planes]).Execute()
    elif cells == "prisms":
        grid = ExtruderMeshGenerator(
            inputs=[FromFileMeshGenerator(filename=mesh_file)],
            layers=[{"z": (i + 1) / n, "n": 1} for i in range(n)]).Execute()
    grid.SetUniformBlockID(0)

    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=1.0, c=0.0)

    options = dict(METHODS[method])
    if method == "SW":
        options["near_source"] = [
            RPPLogicalVolume(xmin=-NEAR_SOURCE, xmax=NEAR_SOURCE, ymin=-NEAR_SOURCE,
                             ymax=NEAR_SOURCE, zmin=-NEAR_SOURCE, zmax=NEAR_SOURCE)
        ]
    problem = UncollidedProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": [0, 0]}],
        xs_map=[{"block_ids": [0], "xs": xs}],
        point_sources=[PointSource(location=[0.0, 0.0, 0.0], strength=[1.0])],
        exact_near_source_leakage=True,
        scattering_order=0,
        **options,
    )
    solver = UncollidedSolver(problem=problem, file_name=f"{prefix}.h5", progress_interval=0)
    solver.Initialize()
    start = time.perf_counter()
    solver.Execute()
    if rank == 0:
        print(f"SolverExecuteSeconds={time.perf_counter() - start:.6f}")
        print("RunDone")
        sys.stdout.flush()
