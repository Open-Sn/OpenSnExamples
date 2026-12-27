#!/usr/bin/env python3
"""Uncollided flux of a point source in the dog-leg duct of Kobayashi problem 3.

The modification of Woodsford, Ragusa and Morel, Prog. Nucl. Energy 200 (2026) 106524: a point
source of strength 1000 at the origin replaces the cubic source of the benchmark. The mesh is one
eighth of the benchmark, with the source at its corner. The three planes through the source are
vacuum boundaries, which is exact for the uncollided flux.

Arguments (--py name=value):

    mesh_file   mesh with the blocks 1 (source region), 2 (duct) and 3 (shield)
    method      "SW": sweep, with the source region traced cell by cell
                "TW": every cell traced cell by cell (one process)
                "TH": every cell traced in the material hull, with the conservation correction
                "TH_uncorrected": the same without the correction
    prefix      prefix of the output files
    lineout     True: also write the flux along the centerline of the duct
    hull_tracer_search, hull_tracer_direction_bins, hull_tracer_statistics
                options of the material-hull ray tracer, passed to OpenSn when given

Writes <prefix>.h5 (flux), <prefix>_diagnostics.h5 (scale factors of the correction) and, with
lineout, <prefix>_lineout.csv.
"""

import csv
import math
import sys
import time

from mpi4py import MPI

if "opensn_console" not in globals():
    from pyopensn.fieldfunc import FieldFunctionInterpolationPoint
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.math import Vector3
    from pyopensn.mesh import FromFileMeshGenerator
    from pyopensn.solver import UncollidedProblem, UncollidedSolver
    from pyopensn.source import PointSource
    from pyopensn.xs import MultiGroupXS

rank = MPI.COMM_WORLD.rank

SIGMA_T = {1: 0.1, 2: 1.0e-4, 3: 0.1}  # 1/cm, by block
CENTERLINE = [(5.0, 5.0, 5.0), (5.0, 55.0, 5.0), (35.0, 55.0, 5.0), (35.0, 55.0, 35.0),
              (35.0, 95.0, 35.0)]
SPACING = 0.5  # cm between the points of the centerline

METHODS = {
    "SW": {"method": "sweep", "ray_tracer": "cell_walk"},
    "TW": {"method": "ray_trace", "ray_tracer": "cell_walk"},
    "TH": {"method": "ray_trace", "ray_tracer": "material_hull"},
    "TH_uncorrected": {"method": "ray_trace", "ray_tracer": "material_hull",
                       "conservation_correction": False},
}


def centerline_points():
    """Points along the centerline, each with its path length from the source center."""
    points = [(0.0, CENTERLINE[0])]
    for a, b in zip(CENTERLINE[:-1], CENTERLINE[1:]):
        length, start = math.dist(a, b), points[-1][0]
        for i in range(1, round(length / SPACING) + 1):
            t = i * SPACING / length
            points.append((start + i * SPACING,
                           tuple(p + t * (q - p) for p, q in zip(a, b))))
    return points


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
            RPPLogicalVolume(xmin=-1.0, xmax=10.0, ymin=-1.0, ymax=10.0, zmin=-1.0, zmax=10.0)
        ]
    options.update({name: globals()[name] for name in (
        "hull_tracer_search", "hull_tracer_direction_bins", "hull_tracer_statistics")
        if name in globals()})
    problem = UncollidedProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": [0, 0]}],
        xs_map=xs_map,
        point_sources=[PointSource(location=[0.0, 0.0, 0.0], strength=[1000.0])],
        exact_near_source_leakage=True,
        scattering_order=0,
        **options,
    )
    solver = UncollidedSolver(problem=problem, file_name=f"{prefix}.h5",
                              diagnostics_file=f"{prefix}_diagnostics.h5", progress_interval=0)
    solver.Initialize()
    start = time.perf_counter()
    solver.Execute()
    seconds = time.perf_counter() - start

    if globals().get("lineout", False):
        scalar_flux = problem.GetScalarFluxFieldFunction()[0]
        rows = []
        for s, point in centerline_points():
            interpolation = FieldFunctionInterpolationPoint()
            interpolation.SetPointOfInterest(Vector3(*point))
            interpolation.AddFieldFunction(scalar_flux)
            interpolation.Execute()
            rows.append((s, *point, interpolation.GetPointValue()))
        if rank == 0:
            with open(f"{prefix}_lineout.csv", "w", newline="") as file:
                writer = csv.writer(file)
                writer.writerow(["s", "x", "y", "z", "phi"])
                writer.writerows(rows)
    if rank == 0:
        print(f"SolverExecuteSeconds={seconds:.6f}")
        print("RunDone")
        sys.stdout.flush()
