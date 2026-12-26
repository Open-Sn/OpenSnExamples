#!/usr/bin/env python3
"""Kobayashi benchmark problem 3 with scattering, with and without the uncollided flux.

OECD/NEA benchmark problem 3 (NSC/DOC(2000)4), case ii: the dog-leg duct with a uniform
source of 1 /cm^3/s in the cube [0, 10 cm]^3, total cross sections of 0.1 /cm (source and
shield) and 1e-4 /cm (duct), and a scattering ratio of 0.5 everywhere. The model is one
eighth of the problem with reflecting planes at x = 0, y = 0 and z = 0.

Arguments (set with --py name=value):

    mesh_file    mesh of the dog-leg with blocks 1 (source), 2 (duct), 3 (shield)
    mode         "uncollided": writes the uncollided flux of the source, which is replaced
                 by eight point sources at the points of the two-point Gauss rule of the
                 source cube, as in the OpenSn test suite (the reflecting planes are treated
                 with image sources)
                 "collided": discrete-ordinates solve of the collided flux with the first-
                 collision source read from uncollided_file; the result is the total flux
                 "sn": discrete-ordinates solve of the whole problem with the volume source
    strategy     for "uncollided": "A", "B" (bulk sweep; the near-source region of every
                 point is the source cube) or "C" (every cell traced with the material hull)
    uncollided_file   for "collided": the file written by an "uncollided" run
    n_polar, n_azimuthal   for "collided" and "sn": Gauss-Legendre-Chebyshev product
                 quadrature, n_polar * n_azimuthal directions
    prefix       prefix of the output files, relative to the working directory

Outputs: <prefix>.h5 for "uncollided"; <prefix>_points.csv for the two others, with the
scalar flux at the 22 points of the benchmark. The log gets the wall time of
solver.Execute() on rank 0 as "SolverExecuteSeconds=".

Options of the material-hull ray tracer, passed to the problem when given (OpenSn e4c7cccf9
and later): hull_tracer_search ("segment", "cell_shaft" or "source_directions"),
hull_tracer_direction_bins, hull_tracer_leaf_size, hull_tracer_statistics.
"""

import csv
import sys
import time
from itertools import product
from math import sqrt

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
    from pyopensn.aquad import GLCProductQuadrature3DXYZ
    from pyopensn.fieldfunc import FieldFunctionInterpolationPoint
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.math import Vector3
    from pyopensn.mesh import FromFileMeshGenerator
    from pyopensn.solver import (DiscreteOrdinatesProblem, SteadyStateSourceSolver,
                                 UncollidedProblem, UncollidedSolver)
    from pyopensn.source import PointSource, VolumetricSource
    from pyopensn.xs import MultiGroupXS

if "strategy" not in globals():
    strategy = "C"
if "prefix" not in globals():
    prefix = f"kobayashi3_{mode}"

SIGMA_T = {1: 0.1, 2: 1.0e-4, 3: 0.1}
SCATTERING_RATIO = 0.5
BOUNDARIES = [
    {"name": "xmin", "type": "reflecting"}, {"name": "xmax", "type": "vacuum"},
    {"name": "ymin", "type": "reflecting"}, {"name": "ymax", "type": "vacuum"},
    {"name": "zmin", "type": "reflecting"}, {"name": "zmax", "type": "vacuum"},
]
# Points of the benchmark: lines 3A (x = z = 5), 3B (y = 55, z = 5) and 3C (y = 95, z = 35).
POINTS = ([("3A", (5.0, y, 5.0)) for y in range(5, 100, 10)]
          + [("3B", (x, 55.0, 5.0)) for x in range(5, 60, 10)]
          + [("3C", (x, 95.0, 35.0)) for x in range(5, 60, 10)])


def point_sources():
    """The unit volume source of the cube [0, 10]^3 as the two-point Gauss rule per axis."""
    nodes = (5.0 - 5.0 / sqrt(3.0), 5.0 + 5.0 / sqrt(3.0))
    return [PointSource(location=list(point), strength=[125.0])
            for point in product(nodes, repeat=3)]


if __name__ == "__main__":
    grid = FromFileMeshGenerator(filename=mesh_file).Execute()
    grid.SetOrthogonalBoundaries()

    xs_map = []
    for block_id, sigma_t in SIGMA_T.items():
        xs = MultiGroupXS()
        xs.CreateSimpleOneGroup(sigma_t=sigma_t, c=SCATTERING_RATIO)
        xs_map.append({"block_ids": [block_id], "xs": xs})

    if mode == "uncollided":
        sources = point_sources()
        options = {
            "A": {"method": "sweep", "ray_tracer": "cell_walk"},
            "B": {"method": "sweep", "ray_tracer": "material_hull"},
            "C": {"method": "ray_trace", "ray_tracer": "material_hull"},
        }[strategy]
        if options["method"] == "sweep":
            cube = RPPLogicalVolume(xmin=0.0, xmax=10.0, ymin=0.0, ymax=10.0, zmin=0.0,
                                    zmax=10.0)
            options["near_source"] = [cube] * len(sources)
        options.update({name: globals()[name] for name in (
            "hull_tracer_search", "hull_tracer_direction_bins", "hull_tracer_leaf_size",
            "hull_tracer_statistics") if name in globals()})
        problem = UncollidedProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[{"groups_from_to": [0, 0]}],
            xs_map=xs_map,
            point_sources=sources,
            boundary_conditions=BOUNDARIES,
            exact_near_source_leakage=True,
            scattering_order=0,
            **options,
        )
        solver = UncollidedSolver(problem=problem, file_name=f"{prefix}.h5",
                                  diagnostics_file=f"{prefix}_diagnostics.h5",
                                  progress_interval=0)
    else:
        quadrature = GLCProductQuadrature3DXYZ(n_polar=n_polar, n_azimuthal=n_azimuthal,
                                               scattering_order=0)
        settings = {}
        if mode == "collided":
            settings["uncollided_flux"] = uncollided_file
        else:
            settings["volumetric_sources"] = [VolumetricSource(block_ids=[1],
                                                               group_strength=[1.0])]
        problem = DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[
                {
                    "groups_from_to": [0, 0],
                    "angular_quadrature": quadrature,
                    "angle_aggregation_type": "single",
                    "inner_linear_method": "petsc_gmres",
                    "gmres_restart_interval": 30,
                    "l_abs_tol": 1.0e-10,
                    "l_max_its": 300,
                }
            ],
            xs_map=xs_map,
            boundary_conditions=BOUNDARIES,
            options={"verbose_inner_iterations": True},
            **settings,
        )
        solver = SteadyStateSourceSolver(problem=problem, compute_balance=True)

    solver.Initialize()
    start = time.perf_counter()
    solver.Execute()
    execute_seconds = time.perf_counter() - start

    rows = []
    if mode != "uncollided":
        scalar_flux = problem.GetScalarFluxFieldFunction()[0]
        for line, point in POINTS:
            interpolation = FieldFunctionInterpolationPoint()
            interpolation.SetPointOfInterest(Vector3(*point))
            interpolation.AddFieldFunction(scalar_flux)
            interpolation.Execute()
            rows.append((line, *point, interpolation.GetPointValue()))
    if rank == 0:
        if rows:
            with open(f"{prefix}_points.csv", "w", newline="") as file:
                writer = csv.writer(file)
                writer.writerow(["line", "x", "y", "z", "phi"])
                writer.writerows(rows)
        print(f"SolverExecuteSeconds={execute_seconds:.6f}")
        print(f"RunDone={mode},{size}")
        sys.stdout.flush()
