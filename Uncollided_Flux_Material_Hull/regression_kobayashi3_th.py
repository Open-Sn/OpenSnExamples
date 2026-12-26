#!/usr/bin/env python3
"""Regression test of Trace-Hull on Kobayashi problem 3 with eight point sources.

Runs inputs/kobayashi3.py as the case kobayashi3_uncollided_C of the campaign: the uncollided
flux of the eight point sources that replace the source cube, with image sources for the three
reflecting planes, every cell traced in the material hull, on the mesh T3 of the manuscript
(meshes/kobayashi_dog_leg_xfine.msh, 111272 tetrahedra, a copy of the mesh of the OpenSn test
suite). The uncollided flux is then evaluated at six points of the benchmark and printed on one
line for test.py. The values are printed in scaled units, because the tolerance of test.py is
also absolute.

Run it from this directory:

    mpirun -n 32 opensn -i regression_kobayashi3_th.py
"""

import os

from mpi4py import MPI
from pyopensn.fieldfunc import FieldFunctionInterpolationPoint
from pyopensn.math import Vector3

mesh_file = os.path.join("meshes", "kobayashi_dog_leg_xfine.msh")
mode = "uncollided"
strategy = "C"
prefix = "regression_kobayashi3_th"

# Name in the output, point of the benchmark, factor applied to the printed flux.
SAMPLES = [
    ("3A-5-x1", (5.0, 5.0, 5.0), 1.0),
    ("3A-35-x1e2", (5.0, 35.0, 5.0), 1.0e2),
    ("3A-55-x1e3", (5.0, 55.0, 5.0), 1.0e3),
    ("3B-35-x1e4", (35.0, 55.0, 5.0), 1.0e4),
    ("3A-95-x1e5", (5.0, 95.0, 5.0), 1.0e5),
    ("3C-35-x1e6", (35.0, 95.0, 35.0), 1.0e6),
]

if __name__ == "__main__":
    with open(os.path.join("inputs", "kobayashi3.py")) as file:
        exec(compile(file.read(), "inputs/kobayashi3.py", "exec"))

    scalar_flux = problem.GetScalarFluxFieldFunction()[0]  # noqa: F821, set by the input
    values = []
    for _, point, factor in SAMPLES:
        interpolation = FieldFunctionInterpolationPoint()
        interpolation.SetPointOfInterest(Vector3(*point))
        interpolation.AddFieldFunction(scalar_flux)
        interpolation.Execute()
        values.append(factor * interpolation.GetPointValue())

    if MPI.COMM_WORLD.rank == 0:
        for suffix in (".h5", "_diagnostics.h5"):
            if os.path.exists(prefix + suffix):
                os.remove(prefix + suffix)
        print("kobayashi3-th: done " + " ".join(
            f"flux-{name}: {value:.8e}" for (name, _, _), value in zip(SAMPLES, values)))
