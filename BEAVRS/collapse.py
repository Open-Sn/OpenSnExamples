# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Condense fine-group material data on a shared 70-group energy grid."""
from pathlib import Path

import numpy as np

ASSETS = Path(__file__).resolve().parent / "assets"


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
