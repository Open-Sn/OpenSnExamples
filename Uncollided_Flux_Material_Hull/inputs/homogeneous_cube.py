#!/usr/bin/env python3
"""Uncollided flux of a point source at a corner of a homogeneous cube (OpenSn console input).

This is the convergence problem of Woodsford, Ragusa and Morel, "Sweep-based uncollided-flux
treatment on unstructured grids", Progress in Nuclear Energy 200 (2026) 106524, section 5: a
cube of side 1 cm with a total cross section of 1 /cm and a unit isotropic point source at one
of its vertices. In that paper the cube of side 0.1 cm at the source corner is removed from the
mesh; here it is meshed and is the near-source region of the sweep method.

Arguments (set with --py name=value):

    mesh_kind    "file" (default): mesh_file is a mesh of the cube [0, 1]^3
                 "hex": hexahedra, n per side, node planes at (i / n)^grading
                 "prism": mesh_file is a triangular mesh of the square [0, 1]^2, extruded
                 over n layers with node planes at (i / n)^grading
    mesh_file    see mesh_kind
    n, grading   see mesh_kind; grading is 1 by default
    strategy     "A": bulk sweep, near-source region traced with the cell walk
                 "B": bulk sweep, near-source region traced with the material hull
                 "C": every cell traced with the material hull
                 "main": bulk sweep with the options that upstream OpenSn has (no choice of
                 method or ray tracer, no diagnostics file)
    prefix       prefix of the output files, relative to the working directory
    near_source  distance (cm) from the source to the faces of the near-source box, 0.1 by
                 default: with the source at the origin the box is the cube of side 0.1 cm
    source_x, source_y, source_z
                 position of the source, the origin by default; upstream OpenSn accepts a
                 source strictly inside a cell only

Outputs: <prefix>.h5 (uncollided flux moments), <prefix>_diagnostics.h5 (scale factors and
balance residuals of the cells) and <prefix>_samples.csv, the flux that OpenSn interpolates
at 200 fixed points, used to check the evaluation of the solution in the error scripts. The
log gets the wall time of solver.Execute() on rank 0 as "SolverExecuteSeconds=".
"""

import csv
import sys
import time

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
    from pyopensn.fieldfunc import FieldFunctionInterpolationPoint
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.math import Vector3
    from pyopensn.mesh import (ExtruderMeshGenerator, FromFileMeshGenerator,
                               OrthogonalMeshGenerator)
    from pyopensn.solver import UncollidedProblem, UncollidedSolver
    from pyopensn.source import PointSource
    from pyopensn.xs import MultiGroupXS

if "mesh_kind" not in globals():
    mesh_kind = "file"
if "grading" not in globals():
    grading = 1.0
if "strategy" not in globals():
    strategy = "C"
if "prefix" not in globals():
    prefix = f"cube_{strategy}"
if "near_source" not in globals():
    near_source = 0.1
source = [globals().get(name, 0.0) for name in ("source_x", "source_y", "source_z")]

SIGMA_T = 1.0
NUM_SAMPLES = 200


def sample_points():
    """Fixed points of the cube, from a linear congruential generator."""
    state = 12345
    points = []
    while len(points) < NUM_SAMPLES:
        point = []
        for _ in range(3):
            state = (1103515245 * state + 12345) % 2**31
            point.append(0.02 + 0.96 * state / 2**31)
        points.append(tuple(point))
    return points


if __name__ == "__main__":
    if mesh_kind == "file":
        grid = FromFileMeshGenerator(filename=mesh_file).Execute()
    elif mesh_kind == "hex":
        planes = [(i / n) ** grading for i in range(n + 1)]
        grid = OrthogonalMeshGenerator(node_sets=[planes, planes, planes]).Execute()
    elif mesh_kind == "prism":
        layers = [{"z": ((i + 1) / n) ** grading, "n": 1} for i in range(n)]
        grid = ExtruderMeshGenerator(inputs=[FromFileMeshGenerator(filename=mesh_file)],
                                     layers=layers).Execute()
    grid.SetUniformBlockID(0)

    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=SIGMA_T, c=0.0)

    options = {
        "A": {"method": "sweep", "ray_tracer": "cell_walk"},
        "B": {"method": "sweep", "ray_tracer": "material_hull"},
        "C": {"method": "ray_trace", "ray_tracer": "material_hull"},
        "U": {"method": "ray_trace", "ray_tracer": "material_hull",
              "conservation_correction": False},
        "main": {},
    }[strategy]
    if options.get("method", "sweep") == "sweep":
        options["near_source"] = [
            RPPLogicalVolume(xmin=source[0] - near_source, xmax=source[0] + near_source,
                             ymin=source[1] - near_source, ymax=source[1] + near_source,
                             zmin=source[2] - near_source, zmax=source[2] + near_source)
        ]

    problem = UncollidedProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": [0, 0]}],
        xs_map=[{"block_ids": [0], "xs": xs}],
        point_sources=[PointSource(location=list(source), strength=[1.0])],
        exact_near_source_leakage=True,
        scattering_order=0,
        **options,
    )
    files = {"file_name": f"{prefix}.h5"}
    if strategy != "main":
        files["diagnostics_file"] = f"{prefix}_diagnostics.h5"
    solver = UncollidedSolver(problem=problem, progress_interval=0, **files)
    solver.Initialize()
    start = time.perf_counter()
    solver.Execute()
    execute_seconds = time.perf_counter() - start

    scalar_flux = problem.GetScalarFluxFieldFunction()[0]
    rows = []
    for point in sample_points():
        interpolation = FieldFunctionInterpolationPoint()
        interpolation.SetPointOfInterest(Vector3(*point))
        interpolation.AddFieldFunction(scalar_flux)
        interpolation.Execute()
        rows.append((*point, interpolation.GetPointValue()))
    if rank == 0:
        with open(f"{prefix}_samples.csv", "w", newline="") as file:
            writer = csv.writer(file)
            writer.writerow(["x", "y", "z", "phi"])
            writer.writerows(rows)
        print(f"SolverExecuteSeconds={execute_seconds:.6f}")
        print(f"RunDone={strategy},{size}")
        sys.stdout.flush()
