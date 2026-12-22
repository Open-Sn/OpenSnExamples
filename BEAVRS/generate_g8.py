# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Tally G8 material data with a separate continuous-energy OpenMC calculation."""
import argparse
from pathlib import Path

import numpy as np
import openmc
import openmc.mgxs as mgxs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--export-only", action="store_true")
    args = parser.parse_args()
    model = openmc.Model.from_model_xml(Path(__file__).resolve().parent / "reference/g8.xml")
    model.settings.particles = 20000
    model.settings.inactive = 400
    model.settings.batches = 2400
    model.settings.seed = 67123591
    model.settings.statepoint = {"batches": [2400]}
    lib = mgxs.Library(model.geometry)
    lib.energy_groups = mgxs.EnergyGroups(mgxs.GROUP_STRUCTURES["SHEM-361"])
    lib.domain_type = "material"
    lib.domains = list(model.materials)
    lib.by_nuclide = False
    lib.scatter_format = "legendre"
    lib.legendre_order = 3
    lib.mgxs_types = ["total", "absorption", "nu-fission", "fission", "chi",
                      "consistent nu-scatter matrix", "multiplicity matrix", "kappa-fission"]
    lib.build_library()
    model.tallies = openmc.Tallies()
    add = getattr(lib, "add_to_tallies", None) or lib.add_to_tallies_file
    add(model.tallies, merge=True)
    if not args.export_only:
        model.run(threads=args.threads)
    library = openmc.MGXSLibrary(lib.energy_groups)
    spectra = {}
    with openmc.StatePoint("statepoint.2400.h5") as sp:
        lib.load_from_statepoint(sp)
        for mat in lib.domains:
            name = f"mat{mat.id}"
            flux = lib.get_mgxs(mat, "total").tallies["flux"].mean.ravel()[::-1]
            if not np.all(np.isfinite(flux) & (flux > 0)):
                raise ValueError(f"Insufficient statistics for {name}")
            spectra[name] = flux / flux.sum()
            xs = lib.get_xsdata(mat, name, xs_type="macro")
            xs.temperatures = [mat.temperature]
            library.add_xsdata(xs)
    library.export_to_hdf5("g8_361.h5")
    np.savez_compressed("g8_spectra.npz", **spectra)


if __name__ == "__main__":
    main()
