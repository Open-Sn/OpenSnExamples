#!/usr/bin/env python3
"""Regression test of Trace-Hull on the cube made of cubes of two materials.

Runs inputs/material_blocks.py as the cases of the manuscript on the cube of 24 cm made of
cubes of 3 cm (total cross sections 0.05 and 0.2 /cm, unit point source at the corner at the
origin, 82944 tetrahedra): every cell is traced in the material hull. The mesh is written by
scripts/make_cube_mesh.py before the run and removed after it. The uncollided flux is
evaluated at six points and compared with the exact flux, the exponential of the optical
length of the ray divided by 4 pi r^2. The values are printed on one line for test.py, in
scaled units, because the tolerance of test.py is also absolute.

Run it from this directory:

    mpirun -n 16 opensn -i regression_blocks_th.py
"""

import math
import os
import runpy
import sys

from mpi4py import MPI
from pyopensn.fieldfunc import FieldFunctionInterpolationPoint
from pyopensn.math import Vector3

SIDE = 24.0
CUBE = 3.0
SIGMA = (0.05, 0.2)  # cubes of even and odd parity; the cube at the origin is even
MAX_RELATIVE_ERROR = 0.05

mesh_file = os.path.abspath("regression_blocks_th.msh")
strategy = "C"
prefix = "regression_blocks_th"

# Name in the output, point, factor applied to the printed flux.
SAMPLES = [
    ("a-x1e2", (1.4, 1.2, 1.3), 1.0e2),
    ("b-x1e3", (7.3, 4.4, 2.2), 1.0e3),
    ("c-x1e4", (10.6, 10.4, 10.7), 1.0e4),
    ("d-x1e5", (13.4, 19.7, 6.2), 1.0e5),
    ("e-x1e5", (20.5, 3.4, 13.3), 1.0e5),
    ("f-x1e6", (22.3, 22.6, 21.9), 1.0e6),
]


def exact_flux(point):
    """Uncollided flux at the point of a unit point source at the origin."""
    radius = math.sqrt(sum(x * x for x in point))
    cuts = {0.0, 1.0}
    for x in point:
        plane = CUBE
        while plane < x:
            cuts.add(plane / x)
            plane += CUBE
    cuts = sorted(cuts)
    optical_length = 0.0
    for t0, t1 in zip(cuts[:-1], cuts[1:]):
        middle = [0.5 * (t0 + t1) * x for x in point]
        parity = sum(int(x // CUBE) for x in middle) % 2
        optical_length += SIGMA[parity] * (t1 - t0) * radius
    return math.exp(-optical_length) / (4.0 * math.pi * radius * radius)


if __name__ == "__main__":
    comm = MPI.COMM_WORLD
    if comm.rank == 0:
        arguments = sys.argv
        sys.argv = ["make_cube_mesh.py", "24", "--side", "24", "--blocks", "3",
                    "--out", mesh_file]
        try:
            runpy.run_path(os.path.join("scripts", "make_cube_mesh.py"), run_name="__main__")
        finally:
            sys.argv = arguments
    comm.Barrier()

    with open(os.path.join("inputs", "material_blocks.py")) as file:
        exec(compile(file.read(), "inputs/material_blocks.py", "exec"))

    scalar_flux = problem.GetScalarFluxFieldFunction()[0]  # noqa: F821, set by the input
    values = []
    for _, point, _ in SAMPLES:
        interpolation = FieldFunctionInterpolationPoint()
        interpolation.SetPointOfInterest(Vector3(*point))
        interpolation.AddFieldFunction(scalar_flux)
        interpolation.Execute()
        values.append(interpolation.GetPointValue())
    errors = [abs(value - exact_flux(point)) / exact_flux(point)
              for value, (_, point, _) in zip(values, SAMPLES)]

    if comm.rank == 0:
        for name in (mesh_file, prefix + ".h5", prefix + "_diagnostics.h5"):
            if os.path.exists(name):
                os.remove(name)
        print("blocks-th: done " + " ".join(
            f"flux-{name}: {factor * value:.8e}"
            for (name, _, factor), value in zip(SAMPLES, values))
            + f" max-relative-error-x1e2: {100.0 * max(errors):.6e}"
            + f" error-ok: {'yes' if max(errors) <= MAX_RELATIVE_ERROR else 'no'}")
