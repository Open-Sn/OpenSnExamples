#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""
Weekly regression test of the target chamber example at low resolution.

This input runs both stages of chamber.py, with the same materials, point source, 64 groups,
P3 scattering, and solvers, on chamber_coarse.msh, a mesh of 61,368 tetrahedra made with

    python3 generate_mesh.py --size 20 --out chamber_coarse.msh

and with a Gauss-Legendre-Chebyshev product quadrature of 4 polar and 16 azimuthal angles,
64 directions, for the collided flux. Rank 0 prints one line of results that test.py compares
with stored values. The input unpacks chamber_coarse.msh.gz the first time it runs. Run it
from this directory on 32 ranks:

    mpirun -n 32 opensn -i chamber_coarse.py
"""

import gzip
import json
import os
import shutil

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

mesh_file = "chamber_coarse.msh"
n_polar = 4
n_azimuthal = 16
prefix = "chamber_coarse_test"

if rank == 0:
    # Rank 0 reads the mesh, so only rank 0 unpacks it. A partly written file is never left
    # under the final name.
    if not os.path.exists(mesh_file):
        with gzip.open(f"{mesh_file}.gz", "rb") as source, \
                open(f"{mesh_file}.part", "wb") as target:
            shutil.copyfileobj(source, target)
        os.replace(f"{mesh_file}.part", mesh_file)
    # Start from the uncollided stage, so that results left by an earlier run are not reused.
    for name in (f"{prefix}_uncollided.h5", f"{prefix}_uncollided.json",
                 f"{prefix}_results.json"):
        if os.path.exists(name):
            os.remove(name)
MPI.COMM_WORLD.Barrier()

# chamber.py runs in this namespace with the settings above: the uncollided stage, then the
# collided stage.
with open("chamber.py") as stream:
    exec(compile(stream.read(), "chamber.py", "exec"), globals())

# One line of results per source neutron for test.py. test.py uses its relative tolerance as
# an absolute tolerance too, so values much smaller than 1 are printed in scaled units.
if rank == 0:
    with open(f"{prefix}_results.json") as stream:
        results = json.load(stream)
    with open(f"{prefix}_uncollided.json") as stream:
        uncollided = json.load(stream)

    def flux(block, part=results):
        return sum(part["regions"][block]["flux"])

    summary = {
        "converged:": "yes" if results["converged"] else "no",
        "balance-ok:": "yes" if abs(results["relative_balance"]) < 1.0e-6 else "no",
        "cavity-flux-x1e-2:": 1.0e-2 * flux("cavity_and_ports"),
        "wall-flux:": flux("wall"),
        "shield-flux:": flux("shield"),
        "air-flux:": flux("air"),
        "air-uncollided-flux:": flux("air", uncollided),
        "wall-absorption-x10:": 1.0e1 * sum(results["regions"]["wall"]["absorption"]),
        "shield-absorption:": sum(results["regions"]["shield"]["absorption"]),
        "wall-n2n-x1e3:": 1.0e3 * sum(results["regions"]["wall"]["n2n"]),
        "leakage-x10:": 1.0e1 * sum(results["leakage_groups"]),
    }
    print("chamber-coarse " + " ".join(
        f"{key} {value}" if isinstance(value, str) else f"{key} {value:.8e}"
        for key, value in summary.items()))
