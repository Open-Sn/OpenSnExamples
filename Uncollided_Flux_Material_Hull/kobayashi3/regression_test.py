#!/usr/bin/env python3
"""Regression test of Trace-Hull on case i of Kobayashi problem 3 with eight point sources.

Runs kobayashi3.py on the mesh T2r (kobayashi_dog_leg_xfine.msh, 111,272 tetrahedra, a copy of the
mesh of the OpenSn test suite) and prints the uncollided flux at six points of the benchmark on
one line for test.py, scaled because its tolerance is also absolute.

    mpirun -n 32 opensn -i regression_test.py
"""

import itertools
import json
import os

from mpi4py import MPI

prefix = "regression_test"
mesh_file = "kobayashi_dog_leg_xfine.msh"
sources_file = prefix + "_sources.json"
mode = "uncollided"
method = "TH"
# Name in the output, number of the point in SAMPLES["points"] of kobayashi3.py, factor.
PRINTED = [("3A-5-x1", 0, 1.0), ("3A-35-x1e2", 3, 1.0e2), ("3A-55-x1e3", 5, 1.0e3),
           ("3B-35-x1e4", 12, 1.0e4), ("3A-95-x1e5", 9, 1.0e5), ("3C-35-x1e6", 18, 1.0e6)]

if __name__ == "__main__":
    comm = MPI.COMM_WORLD
    if comm.rank == 0:
        # The two-point Gauss rule of the source cube; none of its points is on a mesh face.
        nodes = (5.0 - 5.0 / 3.0**0.5, 5.0 + 5.0 / 3.0**0.5)
        with open(sources_file, "w") as file:
            json.dump([{"location": point, "strength": 125.0}
                       for point in itertools.product(nodes, repeat=3)], file)
    comm.Barrier()

    with open("kobayashi3.py") as file:
        exec(compile(file.read(), "kobayashi3.py", "exec"))

    if comm.rank == 0:
        values = flux["points"]
        for name in (sources_file, prefix + ".h5", prefix + ".json"):
            os.remove(name)
        print("kobayashi3: " + " ".join(f"flux-{name}: {factor * values[point]:.8e}"
                                        for name, point, factor in PRINTED))
