#!/usr/bin/env python3
"""Regression test of Trace-Hull on the checkerboard of cubes of 3 cm (two_materials.py).

Compares the uncollided flux at six points with the exact flux, the exponential of the optical
length of the ray divided by 4 pi r^2. The values are printed on one line for test.py, scaled
because its tolerance is also absolute. The mesh is written before the run and removed after it.

    mpirun -n 16 opensn -i regression_test.py
"""

import math
import os
import runpy
import sys

from mpi4py import MPI
from pyopensn.fieldfunc import FieldFunctionInterpolationPoint
from pyopensn.math import Vector3

CUBE = 3.0
SIGMA = (0.05, 0.2)  # 1/cm in the cubes of even and odd parity; the cube at the origin is even
MAX_RELATIVE_ERROR = 0.05
# Name in the output, point, factor applied to the printed flux.
SAMPLES = [
    ("a-x1e2", (1.4, 1.2, 1.3), 1.0e2),
    ("b-x1e3", (7.3, 4.4, 2.2), 1.0e3),
    ("c-x1e4", (10.6, 10.4, 10.7), 1.0e4),
    ("d-x1e5", (13.4, 19.7, 6.2), 1.0e5),
    ("e-x1e5", (20.5, 3.4, 13.3), 1.0e5),
    ("f-x1e6", (22.3, 22.6, 21.9), 1.0e6),
]

prefix = "regression_test"
mesh_file = prefix + ".msh"
method = "TH"


def exact_flux(point):
    """Uncollided flux at the point of a unit point source at the origin."""
    radius = math.hypot(*point)
    cuts = {0.0, 1.0}
    for x in point:
        cuts.update(n * CUBE / x for n in range(1, math.ceil(x / CUBE)))
    cuts = sorted(cuts)
    optical_length = 0.0
    for t0, t1 in zip(cuts[:-1], cuts[1:]):
        parity = sum(int(0.5 * (t0 + t1) * x // CUBE) for x in point) % 2
        optical_length += SIGMA[parity] * (t1 - t0) * radius
    return math.exp(-optical_length) / (4.0 * math.pi * radius**2)


if __name__ == "__main__":
    comm = MPI.COMM_WORLD
    if comm.rank == 0:
        arguments, sys.argv = sys.argv, ["make_mesh.py", "3", mesh_file]
        runpy.run_path("make_mesh.py", run_name="__main__")
        sys.argv = arguments
    comm.Barrier()

    with open("two_materials.py") as file:
        exec(compile(file.read(), "two_materials.py", "exec"))

    scalar_flux = problem.GetScalarFluxFieldFunction()[0]
    values = []
    for _, point, _ in SAMPLES:
        interpolation = FieldFunctionInterpolationPoint()
        interpolation.SetPointOfInterest(Vector3(*point))
        interpolation.AddFieldFunction(scalar_flux)
        interpolation.Execute()
        values.append(interpolation.GetPointValue())
    error = max(abs(value / exact_flux(point) - 1.0)
                for value, (_, point, _) in zip(values, SAMPLES))

    if comm.rank == 0:
        os.remove(mesh_file)
        os.remove(prefix + ".h5")
        print("two-materials: " + " ".join(
            f"flux-{name}: {factor * value:.8e}"
            for (name, _, factor), value in zip(SAMPLES, values))
            + f" error-ok: {'yes' if error <= MAX_RELATIVE_ERROR else 'no'}")
