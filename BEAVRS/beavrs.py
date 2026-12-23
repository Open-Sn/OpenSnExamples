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
                           FromFileMeshGenerator, PETScGraphPartitioner)
from pyopensn.solver import (CMFDAcceleration, DiscreteOrdinatesProblem,
                             PowerIterationKEigenSolver)
from pyopensn.xs import MultiGroupXS

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from geometry import ASSETS, G8_CASES, assembly_layers, core_edges, pin_edges  # noqa: E402

from core_data import assignments  # noqa: E402
from pin_power import tally  # noqa: E402

COMM = MPI.COMM_WORLD
P0 = os.environ.get("BEAVRS_P0", "0") == "1"
PIN_POWER = os.environ.get("BEAVRS_PIN_POWER", "0") == "1"


def cross_section(blocks, library, name):
    xs = MultiGroupXS()
    extras = ["kappa-fission"] if PIN_POWER and name in ("mat10", "mat11", "mat12") else []
    xs.LoadFromOpenMC(str(ASSETS / library), name, 566.483, extra_xs_names=extras)
    return dict(block_ids=blocks, xs=xs)


def mesh(inputs):
    return DistributedMeshGenerator(
        inputs=inputs, partitioner=PETScGraphPartitioner(type="parmetis")).Execute()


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
    quad = GLCProductQuadrature2DXY(n_polar=4, n_azimuthal=64, scattering_order=3)
    overlay = dict(type="cartesian", x_edges=core_edges(), y_edges=core_edges())
    return grid, xs, quad, overlay, ["x0", "y0"], [0, 13, 25, 36, 47, 58, 70], 5


def assembly(case, groups, nested):
    z, interfaces, blocks = assembly_layers(case)
    base = f"{case}.vtu" if case in G8_CASES else "base.vtu"
    grid = mesh([FromFileMeshGenerator(filename=str(ASSETS / base)),
                 ExtruderMeshGenerator(layers=[dict(z=top, n=1) for top in z[1:]])])
    grid.SetOrthogonalBoundaries()

    def material(centroid, column):
        return int(blocks[np.searchsorted(interfaces, centroid.z) - 1, column])

    grid.SetBlockIDFromFunction(material)
    volumes = grid.ComputeVolumePerBlockID()
    fuel = 66 * np.pi * 0.39218**2 * (402.508 - 36.748)
    suffix = "nested70" if nested else str(groups)
    if case in G8_CASES:
        fuel_id, absorber_id = 11, 15
        # Four full annuli of borosilicate glass in the quarter domain.
        absorber = 4 * np.pi * (0.42672**2 - 0.2413**2) * (401.238 - 40.558)
        library = f"g8_{suffix}.h5"
    else:
        fuel_id, absorber_id = 10, 3
        steps = int(case[-3:])
        absorber = 6 * np.pi * 0.38227**2 * (460 - (41.828 + steps * 1.58193))
        library = "assembly.h5" if groups == 24 else f"h8_{suffix}.h5"
    if not np.isclose(volumes[fuel_id], fuel, rtol=1.e-8, atol=0):
        raise ValueError("Incorrect fuel volume")
    if not np.isclose(volumes[absorber_id], absorber, rtol=1.e-8, atol=0):
        raise ValueError("Incorrect absorber volume")
    if P0:
        library = "h8_p0.h5"
    xs = [cross_section([i], library, f"mat{i}") for i in sorted(volumes)]
    cuts = [0, groups // 2, groups]
    if P0:
        quad = GLCProductQuadrature3DXYZ(n_polar=4, n_azimuthal=32, scattering_order=0)
    elif case == "g8":
        quad = GLCProductQuadrature3DXYZ(n_polar=4, n_azimuthal=64, scattering_order=2)
        if groups == 70:
            cuts = [0, 18, 35, 53, 70]
    else:
        quad = GLCProductQuadrature3DXYZ(n_polar=4, n_azimuthal=32, scattering_order=1)
    # Keep sub-millimeter layers on the transport mesh only.
    coarse_z = [z[0]] + [hi for lo, hi in zip(z, z[1:]) if hi - lo > 0.1]
    overlay = dict(type="cartesian", x_edges=pin_edges(), y_edges=pin_edges(), z_edges=coarse_z)
    return grid, xs, quad, overlay, ["xmin", "xmax", "ymin", "ymax"], cuts, 8


SLICE_MESHES = {"g8_slice8": "g8", "g8_slice16": "g8_16", "g8_slice_fine": "g8_fine"}


def slice_geometry(case):
    """G8 at z=225 cm with the same 70-group data and P2 order on each grid."""
    base = SLICE_MESHES[case]
    with np.load(ASSETS / f"{base}_map.npz") as data:
        block = data["block_ids"][np.searchsorted(data["axial_edges_cm"], 225.) - 1]
    grid = mesh([FromFileMeshGenerator(filename=str(ASSETS / f"{base}.vtu"))])
    grid.SetOrthogonalBoundaries()
    grid.SetBlockIDFromFunction(lambda point, column: int(block[column]))
    volumes = grid.ComputeVolumePerBlockID()
    for mid, area in [(11, 66 * np.pi * .39218**2), (15, 4 * np.pi * (.42672**2 - .2413**2))]:
        if not np.isclose(volumes[mid], area, rtol=1.e-8, atol=0):
            raise ValueError(f"Incorrect area for material {mid}")
    xs = [cross_section([i], "g8_70.h5", f"mat{i}") for i in sorted(volumes)]
    quad = GLCProductQuadrature2DXY(n_polar=4, n_azimuthal=64, scattering_order=2)
    overlay = dict(type="cartesian", x_edges=pin_edges(), y_edges=pin_edges())
    return grid, xs, quad, overlay, ["xmin", "xmax", "ymin", "ymax"], [0, 18, 35, 53, 70], 8


def main():
    case = os.environ.get("BEAVRS_CASE", "assembly228")
    started = time.monotonic()
    groups = int(os.environ.get("BEAVRS_GROUPS", "70"))
    nested = os.environ.get("BEAVRS_NESTED", "0") == "1"
    if P0 and (case != "assembly228" or nested or groups != 70 or PIN_POWER):
        raise ValueError("The corrected P0 diagnostic requires assembly228 with 70 groups")
    if PIN_POWER and case not in ("mid", "assembly228"):
        raise ValueError("Pin tallies require mid or assembly228")
    if nested and (groups != 70 or case in ("mid", "tip")):
        raise ValueError("The nested grid is only available for 70-group assemblies")
    if groups not in (24, 70) or (groups == 24 and case in ("mid", "tip")):
        raise ValueError("Use 70 groups for the core and 70 or 24 for assemblies")
    if case in SLICE_MESHES:
        if groups != 70 or nested:
            raise ValueError("The G8 mesh comparison requires the default 70 groups")
        setup = slice_geometry(case)
    elif case in ("mid", "tip"):
        setup = core(case)
    elif case in ("assembly213", "assembly228", *G8_CASES):
        setup = assembly(case, groups, nested)
    else:
        raise ValueError(f"Unknown BEAVRS case {case}")
    grid, xs, quad, overlay, mirrors, cuts, coarse_groups = setup
    groupsets = [dict(groups_from_to=(a, b - 1), angular_quadrature=quad,
                      angle_aggregation_type="polar", inner_linear_method="classic_richardson",
                      l_max_its=1, l_abs_tol=1.e-12) for a, b in zip(cuts, cuts[1:])]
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
    result = dict(case=case, groups=groups, nested=nested, ranks=COMM.size,
                  keff=solver.GetEigenvalue(),
                  converged=solver.IsConverged(), iterations=solver.GetNumPowerIterations(),
                  applied=cmfd.GetNumAppliedCorrections(),
                  sweeps=solver.GetNumSweeps(), skipped=cmfd.GetNumSkippedCorrections(),
                  source_change=solver.GetFissionSourceChange(),
                  cells=grid.GetGlobalNumberOfCells(), coarse_cells=cmfd.GetNumCoarseCells(),
                  balance=solver.ComputeBalanceTable(), seconds=time.monotonic() - started)
    result["xs_source"] = "1d"
    if P0:
        result["p0"] = True
    if PIN_POWER:
        tally(problem, case, COMM.rank)
    if COMM.rank == 0:
        Path("result.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
        Log(f"BEAVRS {case} k_eff = {result['keff']:.9f}")


if __name__ == "__main__":
    main()
