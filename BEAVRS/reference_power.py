# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Extract the two OpenMC power comparisons from the supplied models' statepoints."""
import argparse
import json
from contextlib import chdir
from pathlib import Path
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET

import numpy as np
import openmc

from geometry import ASSETS, pin_centers


def midplane(folder, last):
    import openmc.lib

    xy = pin_centers("mid", json.loads((ASSETS / "blocks.json").read_text()))
    with openmc.StatePoint(folder / f"statepoint.{last}.h5", autolink=False) as sp:
        tallies = {t.name: (t.mean.ravel(), t.std_dev.ravel()) for t in sp.tallies.values()
                   if t.name.startswith("pin-power ")}
    # Let OpenMC write its initialization files in a separate working directory.
    means, errors, counts = [], [], []
    seen = set()
    with TemporaryDirectory() as tmp, chdir(tmp):
        openmc.lib.init(["-s", "1", str(folder)], output=False)
        try:
            for x, y in xy:
                values, variances = [], []
                for u in sorted({x, -x}):
                    for v in sorted({y, -y}):
                        cell, index = openmc.lib.find_cell((u, v, 225.))
                        mean, std = tallies["pin-power " + cell.name]
                        values.append(mean[index])
                        variances.append(std[index]**2)
                        seen.add((cell.id, index))
                counts.append(len(values))
                means.append(np.mean(values))
                errors.append(np.sqrt(sum(variances)) / len(values))
        finally:
            openmc.lib.finalize()
    if len(seen) != sum(counts) or len(seen) != 193 * 264:
        raise ValueError("Expected one distinct tallied instance per midplane fuel pin")
    return dict(xy=xy, power=means, std=errors, images=counts)


def assembly(folder, settings):
    batches = [int(b) for b in settings.findtext("state_point/batches").split()]
    inactive = int(settings.findtext("inactive"))
    active = np.array([b for b in batches if b > inactive])
    widths = np.diff(active, prepend=inactive)
    if (len(active) not in (8, 16) or np.any(widths != 250)
            or active[-1] != int(settings.findtext("batches"))):
        raise ValueError("Expected 8 or 16 consecutive blocks of 250 active batches")
    blocks = []
    digits = len(settings.findtext("batches"))
    previous = 0.
    for batch in active:
        with openmc.StatePoint(folder / f"statepoint.{batch:0{digits}d}.h5", autolink=False) as sp:
            if sp.current_batch != batch or sp.n_inactive != inactive:
                raise ValueError(f"Inconsistent batch counts in statepoint {batch}")
            mesh = sp.get_tally(name="pin_axial_fission_rates")
            z = np.array(mesh.find_filter(openmc.MeshFilter).mesh.z_grid)
            tally = sp.get_tally(name="global_fission_rates")
            power = mesh.get_values(scores=["kappa-fission"]).reshape(len(z) - 1, 17, 17)
            total_rate = tally.get_values(scores=["kappa-fission"]).item()
            np.testing.assert_allclose(power.sum(), total_rate, rtol=1.e-10)
            total = power * (batch - inactive)
            blocks.append((total - previous) / widths[0])
            previous = total
    return dict(z=z, power=power, blocks=blocks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("mid", "assembly228"))
    parser.add_argument("directory", type=Path, help="Directory with model.xml and statepoints")
    args = parser.parse_args()
    folder = args.directory.resolve()
    settings = ET.parse(folder / "model.xml").find("settings")
    if args.case == "mid":
        data = midplane(folder, int(settings.findtext("batches")))
    else:
        data = assembly(folder, settings)
    fields = ("seed", "particles", "inactive", "batches")
    run = tuple(int(settings.findtext(field)) for field in fields)
    with openmc.StatePoint(folder / f"statepoint.{run[3]}.h5", autolink=False) as sp:
        if (sp.seed, sp.n_particles, sp.n_inactive, sp.current_batch) != run:
            raise ValueError("Statepoint does not match model.xml")
    data["run"] = run
    with (folder / f"{args.case}_power.npz").open("xb") as output:
        np.savez_compressed(output, **data)
