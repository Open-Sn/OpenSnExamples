#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""k-eigenvalue of an infinite body-centered cubic lattice of pebbles, in nine energy groups.

The cell holds one pebble at its center and one eighth of a pebble at each corner. The corner
pebbles and the center pebble have different homogenized cross sections, and helium fills the gap.
Reflecting boundaries on the six faces repeat the cell in every direction.
"""

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

from pyopensn.mesh import FromFileMeshGenerator, PETScGraphPartitioner
from pyopensn.xs import MultiGroupXS
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.solver import DiscreteOrdinatesProblem, NonLinearKEigenSolver
from pyopensn.fieldfunc import FieldFunctionGridBased

# Block IDs of the mesh, which are the physical volume tags of generate_mesh.py
CORNER_BLOCKS = [1, 2, 3, 4, 5, 6, 7, 8]
CENTER_BLOCK = 9
GAP_BLOCK = 10

SCATTERING_ORDER = 1  # The cross sections have two Legendre moments, P0 and P1.
CELL_POWER = 2000.0  # Power of the cell in W, for the exported power density: 1 kW per pebble


def load_xs(filename):
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(filename)
    return xs


if __name__ == "__main__":

    # Read the mesh and divide it among the MPI ranks
    meshgen = FromFileMeshGenerator(
        filename="nine_pebbles.msh",
        partitioner=PETScGraphPartitioner(type="parmetis"),
    )
    grid = meshgen.Execute()
    grid.ExportToPVTU("nine_pebbles_mesh")

    # Assign the materials to the blocks
    xs_corner = load_xs("xs/corner_pebble.xs")
    xs_center = load_xs("xs/center_pebble.xs")
    xs_helium = load_xs("xs/helium.xs")
    num_groups = xs_corner.num_groups

    phys = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=num_groups,
        groupsets=[
            {
                "groups_from_to": (0, num_groups - 1),
                "angular_quadrature": GLCProductQuadrature3DXYZ(
                    n_polar=4,
                    n_azimuthal=8,
                    scattering_order=SCATTERING_ORDER,
                ),
                "inner_linear_method": "petsc_gmres",
                "l_max_its": 100,
                "l_abs_tol": 1.0e-7,
            },
        ],
        xs_map=[
            {"block_ids": CORNER_BLOCKS, "xs": xs_corner},
            {"block_ids": [CENTER_BLOCK], "xs": xs_center},
            {"block_ids": [GAP_BLOCK], "xs": xs_helium},
        ],
        boundary_conditions=[
            {"name": name, "type": "reflecting"}
            for name in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
        ],
        options={"use_precursors": False},
        sweep_type="CBC",
    )

    # Two power iterations give the starting point of the Newton iteration
    k_solver = NonLinearKEigenSolver(
        problem=phys,
        nl_max_its=50,
        nl_abs_tol=1.0e-10,
        nl_rel_tol=1.0e-10,
        l_max_its=20,
        num_initial_power_iterations=2,
    )
    k_solver.Initialize()
    k_solver.Execute()

    converged = "yes" if k_solver.IsConverged() else "no"
    k = k_solver.GetEigenvalue()
    if rank == 0:
        print(f"converged: {converged} k-eigenvalue: {k:.7f}")

    # Export the scalar flux of each group and the power density in W/cm^3
    FieldFunctionGridBased.ExportMultipleToPVTU(
        phys.GetScalarFluxFieldFunction()
        + [phys.CreateFieldFunction("power_density", "power", CELL_POWER)],
        "nine_pebbles",
    )
