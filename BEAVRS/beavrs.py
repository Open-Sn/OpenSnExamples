# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Run one BEAVRS eigenvalue example in the current working directory."""
import gzip
import json
import os
from pathlib import Path
import shutil
import sys
import time

import numpy as np
from mpi4py import MPI
from pyopensn.aquad import GLCProductQuadrature2DXY, GLCProductQuadrature3DXYZ
from pyopensn.context import Log
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import (DistributedMeshGenerator, ExtruderMeshGenerator,
                           FromFileMeshGenerator, KBAGraphPartitioner, PETScGraphPartitioner)
from pyopensn.solver import (CMFDAcceleration, DiscreteOrdinatesProblem,
                             PowerIterationKEigenSolver)
from pyopensn.xs import MultiGroupXS

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from geometry import (ASSETS, G8_CASES, PITCH, assembly_layers, assembly_library,  # noqa: E402
                      core_edges, pin_edges, transport_edges)

from core_data import assignments  # noqa: E402
from pin_power import tally  # noqa: E402

COMM = MPI.COMM_WORLD
G8_AZIMUTHAL = [64, 32, 16, 24]
PIN_POWER = os.environ.get("BEAVRS_PIN_POWER", "0") == "1"


def cross_section(blocks, library, name):
    xs = MultiGroupXS()
    extras = ["kappa-fission"] if PIN_POWER and name in ("mat10", "mat11", "mat12") else []
    xs.LoadFromOpenMC(str(ASSETS / library), name, 566.483, extra_xs_names=extras)
    return dict(block_ids=blocks, xs=xs)


def mesh(inputs, case=None):
    if case in ("assembly213", "assembly228") and COMM.size == 4:
        # Keep complete axial columns on one rank to reduce interface storage.
        cut = 4.5 * PITCH
        partitioner = KBAGraphPartitioner(nx=2, ny=2, nz=1, xcuts=[cut], ycuts=[cut])
    else:
        partitioner = PETScGraphPartitioner(type="parmetis")
    return DistributedMeshGenerator(inputs=inputs, partitioner=partitioner).Execute()


def core(case):
    path = Path("core.obj")
    if COMM.rank == 0:
        with gzip.open(ASSETS / "core.obj.gz") as source, path.open("xb") as target:
            shutil.copyfileobj(source, target)
    COMM.Barrier()
    grid = mesh([FromFileMeshGenerator(filename=str(path.resolve()))])
    if COMM.rank == 0:
        path.unlink()
    grid.SetUniformBoundaryID("vacuum")
    grid.SetBoundaryIDFromLogicalVolume(
        RPPLogicalVolume(xmin=-0.001, xmax=0.001, infy=True, infz=True), "x0")
    grid.SetBoundaryIDFromLogicalVolume(
        RPPLogicalVolume(ymin=-0.001, ymax=0.001, infx=True, infz=True), "y0")
    if grid.GetGlobalNumberOfCells() != 1317516:
        raise ValueError("Incorrect quarter-core mesh size")
    names = json.loads((ASSETS / "blocks.json").read_text())
    rod_id = names.index("RCCA bank D axial 2: Borated Water")
    area = grid.ComputeVolumePerBlockID()[rod_id]
    if not np.isclose(area, 30 * np.pi * 0.48387**2, rtol=1.e-6):
        raise ValueError("Incorrect bank D cross-sectional area")
    xs = [cross_section(ids, library, name)
          for (library, name), ids in assignments(case).items()]
    quad = GLCProductQuadrature2DXY(n_polar=8, n_azimuthal=64, scattering_order=3)
    overlay = dict(type="cartesian", x_edges=core_edges(), y_edges=core_edges())
    return grid, xs, quad, overlay, ["x0", "y0"], [0, 13, 25, 36, 47, 58, 70], 5


def assembly(case):
    z, interfaces, blocks = assembly_layers(case)
    fine_z = transport_edges(case, z)
    base = f"{case}.vtu" if case in G8_CASES else "base.vtu"
    grid = mesh([FromFileMeshGenerator(filename=str(ASSETS / base)),
                 ExtruderMeshGenerator(layers=[dict(z=top, n=1) for top in fine_z[1:]])], case)
    grid.SetOrthogonalBoundaries()

    def material(centroid, column):
        return int(blocks[np.searchsorted(interfaces, centroid.z) - 1, column])

    grid.SetBlockIDFromFunction(material)
    volumes = grid.ComputeVolumePerBlockID()
    fuel = 66 * np.pi * 0.39218**2 * (402.508 - 36.748)
    if case in G8_CASES:
        fuel_id, absorber_id = 11, 15
        # Four full annuli of borosilicate glass in the quarter domain.
        absorber = 4 * np.pi * (0.42672**2 - 0.2413**2) * (401.238 - 40.558)
    else:
        fuel_id, absorber_id = 10, 3
        steps = int(case[-3:])
        absorber = 6 * np.pi * 0.38227**2 * (460 - (41.828 + steps * 1.58193))
    if not np.isclose(volumes[fuel_id], fuel, rtol=1.e-8, atol=0):
        raise ValueError("Incorrect fuel volume")
    if not np.isclose(volumes[absorber_id], absorber, rtol=1.e-8, atol=0):
        raise ValueError("Incorrect absorber volume")
    xs = [cross_section([i], assembly_library(case, i), f"mat{i}") for i in sorted(volumes)]
    cuts = [0, 18, 35, 53, 70] if case == "g8" else [0, 35, 70]
    if case == "g8":
        quad = [GLCProductQuadrature3DXYZ(n_polar=8, n_azimuthal=n, scattering_order=2)
                for n in G8_AZIMUTHAL]
    else:
        quad = GLCProductQuadrature3DXYZ(n_polar=8, n_azimuthal=64, scattering_order=1)
    # Keep sub-millimeter layers on the transport mesh only.
    coarse_z = [z[0]] + [hi for lo, hi in zip(z, z[1:]) if hi - lo > 0.1]
    overlay = dict(type="cartesian", x_edges=pin_edges(), y_edges=pin_edges(), z_edges=coarse_z)
    return grid, xs, quad, overlay, ["xmin", "xmax", "ymin", "ymax"], cuts, 8


def main():
    case = os.environ.get("BEAVRS_CASE", "assembly228")
    started = time.monotonic()
    if PIN_POWER and case not in ("mid", "assembly228"):
        raise ValueError("Pin tallies require mid or assembly228")
    if case in ("mid", "tip"):
        setup = core(case)
    elif case in ("assembly213", "assembly228", "g8"):
        setup = assembly(case)
    else:
        raise ValueError(f"Unknown BEAVRS case {case}")
    grid, xs, quad, overlay, mirrors, cuts, coarse_groups = setup
    angles = quad if case == "g8" else [quad] * (len(cuts) - 1)
    groupsets = [dict(groups_from_to=(a, b - 1), angular_quadrature=q,
                      angle_aggregation_type="polar", inner_linear_method="classic_richardson",
                      l_max_its=1, l_abs_tol=1.e-12)
                 for a, b, q in zip(cuts[:-1], cuts[1:], angles, strict=True)]
    problem = DiscreteOrdinatesProblem(
        mesh=grid, num_groups=cuts[-1], groupsets=groupsets, xs_map=xs,
        boundary_conditions=[dict(name=n, type="reflecting") for n in mirrors],
        options=dict(verbose_inner_iterations=False, verbose_outer_iterations=True),
        use_gpus=True)
    cmfd = CMFDAcceleration(problem=problem, coarse_mesh=overlay, coarse_groups=coarse_groups)
    solver = PowerIterationKEigenSolver(problem=problem, acceleration=cmfd, max_iters=300,
                                        k_tol=1.e-6, fission_source_tol=1.e-6)
    solver.Initialize()
    solver.Execute()
    if not solver.IsConverged():
        raise RuntimeError(f"{case} failed to converge")
    result = dict(case=case, groups=70, nested=False, n_polar=8, ranks=COMM.size,
                  keff=solver.GetEigenvalue(),
                  converged=solver.IsConverged(), iterations=solver.GetNumPowerIterations(),
                  applied=cmfd.GetNumAppliedCorrections(),
                  sweeps=solver.GetNumSweeps(), skipped=cmfd.GetNumSkippedCorrections(),
                  source_change=solver.GetFissionSourceChange(),
                  cells=grid.GetGlobalNumberOfCells(), coarse_cells=cmfd.GetNumCoarseCells(),
                  balance=solver.ComputeBalanceTable(), seconds=time.monotonic() - started)
    result["xs_source"] = "1d+2d-absorber" if case in ("assembly228", "assembly213") else "1d"
    if case in ("assembly213", "assembly228"):
        result["grid1_subdivisions"] = 3
    if case == "g8":
        result.update(n_azimuthal_by_groupset=G8_AZIMUTHAL, cuts=cuts)
    else:
        result["n_azimuthal"] = 64
    if PIN_POWER:
        tally(problem, case, COMM.rank)
    if COMM.rank == 0:
        Path("result.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
        Log(f"BEAVRS {case} k_eff = {result['keff']:.9f}")


if __name__ == "__main__":
    main()
