# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Select 1D material datasets for the two assemblies and the remaining core materials."""
import argparse
from pathlib import Path

import h5py
import numpy as np

from geometry import ASSETS

# Each entry identifies the training case and selected material IDs.
H8 = {"pin16": [5, 7, 10, 16], "axial": [2, 3, 6, 17, 18]}
G8 = {"pin24": [5, 7, 11, 16], "poison": [1, 2, 15], "axial": [6, 17, 18]}
OUTER = {"pin31": [5, 7, 12, 16], "vessel": [2, 8]}


def assemble(selections, library, weights, reuse_h8=False):
    spectra = {}
    with h5py.File(ASSETS / library, "w") as target:
        for case, ids in selections.items():
            base = Path(case)
            source = base / "mgxs.h5"
            if reuse_h8 and case == "axial":
                base = ASSETS
                source = base / "assembly361.h5"
            with h5py.File(source) as data, np.load(base / "spectra.npz") as flux:
                if spectra:
                    np.testing.assert_array_equal(target.attrs["group structure"],
                                                  data.attrs["group structure"])
                else:
                    target.attrs.update(data.attrs)
                for mid in ids:
                    name = f"mat{mid}"
                    data.copy(name, target)
                    target[name].attrs["environment"] = case
                    spectra[name] = flux[name]
    np.savez_compressed(ASSETS / weights, **spectra)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reuse-h8", action="store_true")
    args = parser.parse_args()
    cases = {"pin24", "pin31", "poison", "vessel"}
    if not args.reuse_h8:
        cases.update(H8)
    for case in sorted(cases):
        for filename in ("mgxs.h5", "spectra.npz"):
            path = Path(case) / filename
            if not path.is_file():
                parser.error(f"Missing {path}. First run generate_1d.py {case}")
    if not args.reuse_h8:
        assemble(H8, "assembly361.h5", "spectra.npz")
    assemble(G8, "g8_361.h5", "g8_spectra.npz", args.reuse_h8)
    assemble(OUTER, "outer_361.h5", "outer_spectra.npz")
