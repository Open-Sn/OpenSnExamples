#!/usr/bin/env python3
"""Kobayashi problem 3 (NEA/NSC/DOC(2000)4) with the cubic source of the benchmark.

The octant [0, 60] x [0, 100] x [0, 60] cm of a dog-leg duct in a shield, with reflecting planes
x = 0, y = 0 and z = 0 and vacuum elsewhere. The source of 1 /cm^3/s fills the cube [0, 10 cm]^3.
The total cross section is 0.1 /cm in the source region (block 1) and the shield (block 3) and
1e-4 /cm in the duct (block 2). Case i has no scattering; in case ii the scattering ratio is 0.5.

Arguments (--py name=value):

    mode             "uncollided": uncollided flux, which is the solution of case i
                     "collided": case ii by discrete ordinates, with the first-collision source
                     of an uncollided flux
                     "sn": case ii by discrete ordinates alone
    mesh_file        mesh of the duct
    prefix           prefix of the output files
    sources_file     mode "uncollided": point sources that stand for the cube (make_sources.py);
                     without it, the cube is a volumetric source integrated along the rays (TH)
    method           mode "uncollided": "SW" (sweep, with the cube traced cell by cell), "TH"
                     (every cell traced in the material hull) or "TH_uncorrected" (the same
                     without the conservation correction)
    uncollided_file  mode "collided": flux file written by a run of mode "uncollided"
    n_polar, n_azimuthal   modes "collided" and "sn": Gauss-Legendre-Chebyshev quadrature

Writes <prefix>.json, the scalar flux at the points of the benchmark and along its lines 3A, 3B
and 3C, and <prefix>.h5, the uncollided flux, in mode "uncollided".
"""

import json
import sys
import time

from mpi4py import MPI

if "opensn_console" not in globals():
    from pyopensn.aquad import GLCProductQuadrature3DXYZ
    from pyopensn.fieldfunc import FieldFunctionGridBased
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.math import Vector3
    from pyopensn.mesh import FromFileMeshGenerator
    from pyopensn.solver import (DiscreteOrdinatesProblem, SteadyStateSourceSolver,
                                 UncollidedProblem, UncollidedSolver)
    from pyopensn.source import PointSource, VolumetricSource
    from pyopensn.xs import MultiGroupXS

rank = MPI.COMM_WORLD.rank

SIGMA_T = {1: 0.1, 2: 1.0e-4, 3: 0.1}  # 1/cm, by block
BOUNDARIES = [{"name": name, "type": "reflecting" if name.endswith("min") else "vacuum"}
              for name in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")]
METHODS = {
    "SW": {"method": "sweep", "ray_tracer": "cell_walk"},
    "TH": {"method": "ray_trace", "ray_tracer": "material_hull"},
    "TH_uncorrected": {"method": "ray_trace", "ray_tracer": "material_hull",
                       "conservation_correction": False},
}
SAMPLES = {
    "points": ([(5.0, y, 5.0) for y in range(5, 100, 10)]
               + [(x, 55.0, 5.0) for x in range(15, 60, 10)]
               + [(x, 95.0, 35.0) for x in range(5, 60, 10)]),
    "3A": [(5.0, 0.25 + 0.5 * i, 5.0) for i in range(200)],
    "3B": [(0.25 + 0.5 * i, 55.0, 5.0) for i in range(120)],
    "3C": [(0.25 + 0.5 * i, 95.0, 35.0) for i in range(120)],
}


def uncollided_solver(grid, xs_map):
    options = dict(METHODS[method])
    if "sources_file" in globals():
        with open(sources_file) as file:
            sources = json.load(file)
        options["point_sources"] = [PointSource(location=s["location"], strength=[s["strength"]])
                                    for s in sources]
        if method == "SW":
            cube = RPPLogicalVolume(xmin=0.0, xmax=10.0, ymin=0.0, ymax=10.0, zmin=0.0, zmax=10.0)
            options["near_source"] = [cube] * len(sources)
    else:
        options["volumetric_sources"] = [VolumetricSource(block_ids=[1], group_strength=[1.0])]
    problem = UncollidedProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": [0, 0]}],
        xs_map=xs_map,
        boundary_conditions=BOUNDARIES,
        exact_near_source_leakage=True,
        scattering_order=0,
        **options,
    )
    solver = UncollidedSolver(problem=problem, file_name=f"{prefix}.h5", progress_interval=0)
    return problem, solver


def discrete_ordinates_solver(grid, xs_map):
    if mode == "collided":
        source = {"uncollided_flux": uncollided_file}
    else:
        source = {"volumetric_sources": [VolumetricSource(block_ids=[1], group_strength=[1.0])]}
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": [0, 0],
                "angular_quadrature": GLCProductQuadrature3DXYZ(
                    n_polar=n_polar, n_azimuthal=n_azimuthal, scattering_order=0),
                "angle_aggregation_type": "single",
                "inner_linear_method": "petsc_gmres",
                "gmres_restart_interval": 30,
                "l_abs_tol": 1.0e-10,
                "l_max_its": 300,
            }
        ],
        xs_map=xs_map,
        boundary_conditions=BOUNDARIES,
        **source,
    )
    return problem, SteadyStateSourceSolver(problem=problem)


if __name__ == "__main__":
    grid = FromFileMeshGenerator(filename=mesh_file).Execute()
    grid.SetOrthogonalBoundaries()

    xs_map = []
    for block_id, sigma_t in SIGMA_T.items():
        xs = MultiGroupXS()
        xs.CreateSimpleOneGroup(sigma_t=sigma_t, c=0.0 if mode == "uncollided" else 0.5)
        xs_map.append({"block_ids": [block_id], "xs": xs})

    make_solver = uncollided_solver if mode == "uncollided" else discrete_ordinates_solver
    problem, solver = make_solver(grid, xs_map)
    solver.Initialize()
    start = time.perf_counter()
    solver.Execute()
    seconds = time.perf_counter() - start

    scalar_flux = problem.GetScalarFluxFieldFunction()[0]
    flux = {}
    for name, points in SAMPLES.items():
        values = FieldFunctionGridBased.GetPointValues([scalar_flux],
                                                       [Vector3(*point) for point in points])
        flux[name] = [value[0] for value in values[0]]
    if rank == 0:
        with open(f"{prefix}.json", "w") as file:
            json.dump(flux, file)
        print(f"SolverExecuteSeconds={seconds:.6f}")
        print("RunDone")
        sys.stdout.flush()
