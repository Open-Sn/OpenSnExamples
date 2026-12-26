#!/usr/bin/env python3
"""Uncollided flux of a point source in the Kobayashi dog-leg geometry (OpenSn console input).

The modification of Kobayashi problem 3 used by Woodsford, Ragusa and Morel, Prog. Nucl. Energy
200 (2026) 106524: the 10 cm cube source is replaced by a point source of strength 1000 at the
origin, which is a corner of the mesh (one eighth of the benchmark). The three planes through
the source are vacuum boundaries, which is exact for the uncollided flux.

Total cross sections of group 0: 0.1 /cm in the source region (block 1) and in the shield
(block 3), 1e-4 /cm in the duct (block 2).

Arguments (set with --py name=value):

    mesh_file   mesh of the dog-leg with blocks 1 (source region), 2 (duct), 3 (shield)
    strategy    "A": bulk sweep, near-source region traced with the cell walk
                "B": bulk sweep, near-source region traced with the material hull
                "C": every cell traced with the material hull
                "W": every cell traced with the cell walk (one rank only)
    prefix      prefix of the output files, relative to the working directory
    xs_file     optional OpenSn cross-section file prefix for a multigroup run: block b reads
                <xs_file>_block<b>.cxs; every group has a source of strength 1000
    num_groups  number of groups of that file (1 without it)
    lineout     0 to skip the line-out along the centerline of the duct

Outputs: <prefix>.h5 (uncollided flux moments), <prefix>_diagnostics.h5 (scale factors and
balance residuals of the cells) and <prefix>_lineout.csv. The log gets the wall time of
solver.Execute() on rank 0 as "SolverExecuteSeconds=".

    source_x, source_y, source_z   position of the point source (default: the origin). Used
                by the study of the hull searches only; the exact solution of the scripts
                assumes the origin.

Options of the material-hull ray tracer, passed to the problem when given (OpenSn e4c7cccf9
and later): hull_tracer_search ("segment", "cell_shaft" or "source_directions"),
hull_tracer_direction_bins, hull_tracer_leaf_size, hull_tracer_statistics.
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
    from pyopensn.mesh import FromFileMeshGenerator
    from pyopensn.solver import UncollidedProblem, UncollidedSolver
    from pyopensn.source import PointSource
    from pyopensn.xs import MultiGroupXS

if "strategy" not in globals():
    strategy = "C"
if "prefix" not in globals():
    prefix = f"kobayashi_{strategy}"
if "num_groups" not in globals():
    num_groups = 1
if "lineout" not in globals():
    lineout = 1

# Block ids of the benchmark regions and their total cross sections (1/cm).
SIGMA_T = {1: 0.1, 2: 1.0e-4, 3: 0.1}
SOURCE_STRENGTH = 1000.0
# Centerline of the duct: straight legs between these points, 150 cm in all.
CENTERLINE = [(5.0, 5.0, 5.0), (5.0, 55.0, 5.0), (35.0, 55.0, 5.0), (35.0, 55.0, 35.0),
              (35.0, 95.0, 35.0)]
NUM_LINEOUT_POINTS = 301


def centerline_points():
    """Points equally spaced in path length along the centerline, with their path length."""
    legs = []
    total = 0.0
    for a, b in zip(CENTERLINE[:-1], CENTERLINE[1:]):
        length = sum((q - p) ** 2 for p, q in zip(a, b)) ** 0.5
        legs.append((total, length, a, b))
        total += length
    points = []
    for n in range(NUM_LINEOUT_POINTS):
        s = total * n / (NUM_LINEOUT_POINTS - 1)
        start, length, a, b = next(leg for leg in reversed(legs) if s >= leg[0])
        t = min(1.0, (s - start) / length)
        points.append((s, tuple(p + t * (q - p) for p, q in zip(a, b))))
    return points


if __name__ == "__main__":
    grid = FromFileMeshGenerator(filename=mesh_file).Execute()

    xs_map = []
    for block_id, sigma_t in SIGMA_T.items():
        xs = MultiGroupXS()
        if "xs_file" in globals():
            xs.LoadFromOpenSn(f"{xs_file}_block{block_id}.cxs")
        else:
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
        # The near-source region is the source region of the benchmark, as in the PNE paper.
        options["near_source"] = [
            RPPLogicalVolume(xmin=-1.0, xmax=10.0, ymin=-1.0, ymax=10.0, zmin=-1.0, zmax=10.0)
        ]

    options.update({name: globals()[name] for name in (
        "hull_tracer_search", "hull_tracer_direction_bins", "hull_tracer_leaf_size",
        "hull_tracer_statistics") if name in globals()})
    problem = UncollidedProblem(
        mesh=grid,
        num_groups=num_groups,
        groupsets=[{"groups_from_to": [0, num_groups - 1]}],
        xs_map=xs_map,
        point_sources=[
            PointSource(location=[float(globals().get(k, 0.0)) for k in
                                  ("source_x", "source_y", "source_z")],
                        strength=[SOURCE_STRENGTH] * num_groups)
        ],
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

    rows = []
    if lineout:
        scalar_flux = problem.GetScalarFluxFieldFunction()[0]
        for s, point in centerline_points():
            interpolation = FieldFunctionInterpolationPoint()
            interpolation.SetPointOfInterest(Vector3(*point))
            interpolation.AddFieldFunction(scalar_flux)
            interpolation.Execute()
            rows.append((s, *point, interpolation.GetPointValue()))
    if rank == 0:
        if rows:
            with open(f"{prefix}_lineout.csv", "w", newline="") as file:
                writer = csv.writer(file)
                writer.writerow(["s", "x", "y", "z", "phi"])
                writer.writerows(rows)
        print(f"SolverExecuteSeconds={execute_seconds:.6f}")
        print(f"RunDone={strategy},{size}")
        sys.stdout.flush()
