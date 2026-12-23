# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Independent OpenMC transport check with the same corrected 70-group P0 data as OpenSn."""
import argparse
import json
from pathlib import Path
import shutil

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parent


def corrected(source, target):
    """Remove the within-group P1 term from total and diagonal P0 together."""
    shutil.copyfile(source, target)
    with h5py.File(target, "r+") as f:
        n = int(f.attrs["energy_groups"])
        for material in f.values():
            data = material["566K"]
            scatter = data["scatter_data"]
            np.testing.assert_array_equal(scatter["g_min"][:], 1)
            np.testing.assert_array_equal(scatter["g_max"][:], n)
            matrix = scatter["scatter_matrix"][:].reshape(n, n, -1)
            correction = matrix[:, :, 1].diagonal()
            total = data["total"][:] - correction
            transfer = matrix[:, :, 0] - np.diag(correction)
            if np.any(transfer < 0) or np.any(total <= 0):
                raise ValueError(f"Negative cross section for {material.name}")
            # MC samples scattering with probability (total - absorption) / total.
            # Give all outgoing groups the same weight multiplier per incident
            # row so its expected neutron production matches OpenSn's transfer.
            production = transfer.sum(axis=1)
            absorption = np.where(production == 0, total, data["absorption"][:])
            rate = total - absorption
            if np.any(rate < 0) or np.any((rate == 0) & (production > 0)):
                raise ValueError(f"Inconsistent collision rates for {material.name}")
            weight = np.divide(production, rate, out=np.ones(n), where=rate > 0)
            data["total"][:] = total
            data["absorption"][:] = absorption
            material.attrs.modify("order", 0)
            del scatter["scatter_matrix"]
            scatter["scatter_matrix"] = transfer.ravel()
            scatter["multiplicity_matrix"] = np.repeat(weight, n)


def run(threads):
    import openmc

    model = openmc.Model.from_model_xml(ROOT / "reference/assembly228.xml")
    # The B4C segment is wholly above the top vacuum plane in this state.
    segment = model.geometry.get_all_cells()[226]
    if segment.bounding_box.lower_left[2] <= 460.:
        raise ValueError("Unexpected B4C in H8 at 228 steps")
    segment.fill = None
    materials = {}
    for cell in model.geometry.get_all_material_cells().values():
        mid = cell.fill.id
        if mid not in materials:
            material = openmc.Material(name=f"mat{mid}")
            material.set_density("macro", 1.)
            material.add_macroscopic(material.name)
            materials[mid] = material
        cell.fill = materials[mid]
    model.materials = openmc.Materials(materials.values())
    model.materials.cross_sections = str((ROOT / "assets/h8_p0.h5").resolve())
    s = model.settings
    s.energy_mode = "multi-group"
    s.temperature = {"default": 566.483, "method": "nearest"}
    s.max_order = 0
    s.tabular_legendre = {"enable": False}
    s.particles = 50000
    s.batches = 1600
    s.inactive = 600
    s.seed = 7139081
    s.source = openmc.IndependentSource(
        space=openmc.stats.Box([-10.75182, -10.75182, 36.748], [10.75182, 10.75182, 402.508]),
        constraints={"fissionable": True})
    s.statepoint = {"batches": [s.batches]}
    model.tallies = openmc.Tallies()
    with openmc.StatePoint(model.run(threads=threads)) as sp:
        result = dict(case="assembly228", groups=70, order=0, keff=float(sp.keff.n),
                      std_dev=float(sp.keff.s), seed=s.seed, particles=s.particles,
                      batches=s.batches, inactive=s.inactive, version=openmc.__version__)
    Path("openmc.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads", type=int, default=12)
    parser.add_argument("--build", action="store_true")
    args = parser.parse_args()
    if args.build:
        corrected(ROOT / "assets/h8_70.h5", ROOT / "assets/h8_p0.h5")
    else:
        run(args.threads)
