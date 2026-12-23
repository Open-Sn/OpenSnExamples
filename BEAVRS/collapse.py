# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Regenerate the transport libraries from SHEM-361 and OpenMC training spectra."""
from pathlib import Path

import h5py
import numpy as np

ASSETS = Path(__file__).resolve().parent / "assets"
# Group edges indexed from high to low energy. Keep extra resolution near the
# U-238 resonance at 6.67 eV and near thermal energies.
EDGES24 = [0, 12, 22, 30, 40, 52, 66, 85, 115, 150, 175, 205, 230, 241, 250,
           263, 276, 292, 305, 319, 330, 339, 345, 351, 361]

# Subdivide the 24 bands without moving any boundaries. Index 230
# (8.13027 eV) starts the second groupset in both calculations.
NESTED70 = [0, 3, 6, 9, 12, 15, 19, 22, 25, 27, 30, 33, 37, 40, 43, 46, 49, 52, 56, 59,
            62, 66, 72, 79, 85, 95, 105, 115, 132, 150, 162, 175, 190, 205, 218, 230,
            236, 241, 246, 250, 256, 263, 270, 276, 281, 287, 292, 296, 301, 305, 310,
            314, 319, 323, 326, 330, 333, 336, 339, 341, 343, 345, 347, 349, 351, 353,
            355, 357, 358, 359, 361]


def collapse(source, target, flux, edges):
    groups = len(edges) - 1
    restriction = np.eye(groups)[np.repeat(np.arange(groups), np.diff(edges))]
    spectrum = flux @ restriction
    weights = (flux[:, None] * restriction) / spectrum
    target.attrs.update(source.attrs)
    source.copy("kTs", target)
    data = source["566K"]
    out = target.create_group("566K")
    for name in data:
        if name == "scatter_data":
            continue
        fine = data[name][:]
        if name == "chi":
            out[name] = fine @ restriction
            np.testing.assert_allclose(out[name][:].sum(), fine.sum())
        else:
            out[name] = fine @ weights
            np.testing.assert_allclose(out[name][:] @ spectrum, fine @ flux, rtol=1e-12)

    # OpenMC packs one-based outgoing ranges for each incident energy group,
    # with Legendre order varying fastest. Store all outgoing groups on export.
    packed = data["scatter_data"]
    order = int(source.attrs["order"])
    matrix = np.zeros((len(flux), len(flux), order + 1))
    rows = packed["scatter_matrix"][:].reshape(-1, order + 1)
    offset = 0
    for i, (lo, hi) in enumerate(zip(packed["g_min"][:], packed["g_max"][:])):
        count = hi - lo + 1
        matrix[i, lo - 1:hi] = rows[offset:offset + count]
        offset += count
    if offset != len(rows):
        raise ValueError("Inconsistent scattering data")
    scatter = out.create_group("scatter_data")
    scatter["g_min"] = np.ones(groups, dtype=np.int32)
    scatter["g_max"] = np.full(groups, groups, dtype=np.int32)
    moments = np.stack([weights.T @ m @ restriction for m in matrix.transpose(2, 0, 1)],
                       axis=-1)
    np.testing.assert_allclose(spectrum @ moments[:, :, 0],
                               (flux @ matrix[:, :, 0]) @ restriction, rtol=1e-12)
    scatter["scatter_matrix"] = moments.ravel()


def casmo_edges(source):
    """Snap the core CASMO-70 structure to SHEM-361, retaining the entire energy range."""
    energies = source.attrs["group structure"][::-1]
    target = np.loadtxt(ASSETS / "casmo70.txt")[::-1]
    edges = [0] + [int(np.argmin(abs(energies - e))) for e in target[1:-1]] + [361]
    if len(edges) != 71 or min(np.diff(edges)) <= 0:
        raise ValueError("Cannot resolve the CASMO-70 bands on the source grid")
    return edges


def generate(prefix, grid):
    fine, spectra = {"h8": ("assembly361.h5", "spectra.npz"),
                     "g8": ("g8_361.h5", "g8_spectra.npz"),
                     "outer": ("outer_361.h5", "outer_spectra.npz")}[prefix]
    output = "assembly.h5" if (prefix, grid) == ("h8", "24") else f"{prefix}_{grid}.h5"
    with (h5py.File(ASSETS / fine) as source,
          np.load(ASSETS / spectra) as weights,
          h5py.File(ASSETS / output, "w") as target):
        other = {"24": EDGES24, "nested70": NESTED70}
        edges = casmo_edges(source) if grid == "70" else other[grid]
        n = len(edges) - 1
        target.attrs.update(source.attrs)
        target.attrs["energy_groups"] = n
        target.attrs["group structure"] = source.attrs["group structure"][::-1][edges][::-1]
        for name in source:
            collapse(source[name], target.create_group(name), weights[name], edges)


if __name__ == "__main__":
    for assembly in ("h8", "g8"):
        for bounds in ("70", "24", "nested70"):
            generate(assembly, bounds)
    generate("outer", "70")
