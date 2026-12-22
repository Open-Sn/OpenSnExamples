# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Integrate kappa-fission in individual pins on the OpenSn quarter domain."""
import json
from pathlib import Path

import numpy as np

from geometry import ASSETS, PITCH, assembly_layers


def is_fuel(name):
    return name.startswith("Fuel rod active region") and "radial 0: Fuel" in name


def tally(problem, case, rank):
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.post import VolumePostprocessor

    if case == "mid":
        # Only the coordinates of the tally boxes are needed from the reference.
        with np.load(ASSETS.parent / "reference/mid_power.npz") as data:
            xy = data["xy"]
        names = json.loads((ASSETS / "blocks.json").read_text())
        fuel = [i for i, name in enumerate(names) if is_fuel(name)]
        bounds = [dict(infz=True)]
        z = [220., 230.]
    else:
        # The H8 guide sites are omitted. Each tally is one full transport layer.
        with np.load(ASSETS.parent / "reference/assembly228_power.npz") as data:
            y, x = np.nonzero(data["power"].sum(axis=0)[8:, 8:])
        xy = PITCH * np.column_stack([x, y])
        fuel = [10]
        z = [v for v in assembly_layers(case)[0] if 36.748 <= v <= 402.508]
        bounds = [dict(zmin=a, zmax=b) for a, b in zip(z, z[1:])]
    half = PITCH / 2
    boxes = [RPPLogicalVolume(xmin=x - half, xmax=x + half, ymin=y - half, ymax=y + half, **b)
             for b in bounds for x, y in xy]

    def integrate(regions):
        selection = dict(logical_volumes=regions) if regions else {}
        pp = VolumePostprocessor(problem=problem, block_ids=fuel, value_type="integral",
                                 xs_multiplier="kappa-fission", **selection)
        pp.Execute()
        return np.asarray(pp.GetValue()).sum(axis=1)

    raw = integrate(boxes).reshape(len(bounds), len(xy))
    total = integrate([])[0]
    if not np.all(raw > 0) or not np.isclose(raw.sum(), total, rtol=1.e-9, atol=0):
        raise ValueError("Pin integrals must be positive and sum to the fuel integral")
    # Recover full pins from the halves on the two mirror planes.
    full = raw * np.prod(np.where(xy == 0, 2., 1.), axis=1)
    if rank == 0:
        np.savez_compressed(Path("pin_power.npz"), xy=xy, z=z, power=full, quarter_total=total)
