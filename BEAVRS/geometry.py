# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""BEAVRS quarter geometry, cm. The origin is the central guide tube."""
from pathlib import Path

import numpy as np

ASSETS = Path(__file__).resolve().parent / "assets"
PITCH = 1.25984
WIDTH = 21.50364
G8_CASES = ("g8",)


def assembly_library(case, material):
    """Return the library used by each verified full-height solve."""
    if case in G8_CASES:
        return "g8_p2.h5"
    if case in ("assembly228", "assembly213"):
        return "absorber_70.h5" if material == 3 else "h8_p1.h5"
    raise ValueError(f"Unknown assembly {case}")


def pin_edges():
    return [0.0] + [(i + 0.5) * PITCH for i in range(8)] + [WIDTH / 2]


def core_edges():
    # Pin-sized cells, assigning the interassembly water gap to the outer pins.
    edges = pin_edges()
    for index in range(1, 8):
        edges.extend(index * WIDTH + (i - 7.5) * PITCH for i in range(16))
        edges.append((index + 0.5) * WIDTH)
    start = edges[-1]
    count = round((213.6561 - start) / PITCH)
    edges.extend(np.linspace(start, 213.6561, count + 1)[1:].tolist())
    edges[-1] += 1.0
    return edges


def assembly_layers(case, max_width=6.0):
    """Retain every material interface. Move only the bank D rod interiors."""
    if case not in ("assembly228", "assembly213", *G8_CASES):
        raise ValueError(f"Unknown assembly {case}")
    filename = f"{case}_map.npz" if case in G8_CASES else "material_map.npz"
    with np.load(ASSETS / filename) as data:
        edges = data["axial_edges_cm"]
        blocks = data["block_ids"]
    if case == "assembly213":
        # The 228-step mesh resolves the steel tip and all three AIC pin rings.
        # Shift their two horizontal interfaces down by 15 steps. All other
        # interfaces, including the top of the fuel, stay fixed.
        tip, absorber = 400.63804, 402.50804
        shift = 15 * 1.58193
        steel = blocks[np.searchsorted(edges, 401.) - 1]
        aic = blocks[np.searchsorted(edges, 405.) - 1]
        rods = steel == 2
        old = edges
        edges = old.copy()
        for plane in (tip, absorber):
            index, = np.flatnonzero(abs(edges - plane) < 1.e-8)
            edges[index] = plane - shift
        edges.sort()
        centers = (edges[1:] + edges[:-1]) / 2
        blocks = blocks[np.searchsorted(old, centers) - 1]
        blocks[np.ix_(centers >= tip - shift, rods)] = steel[rods]
        blocks[np.ix_(centers >= absorber - shift, rods)] = aic[rods]
    z = [0.]
    for lo, hi in zip(edges, edges[1:]):
        n = int(np.ceil((hi - lo) / max_width))
        z.extend(np.linspace(lo, hi, n + 1)[1:].tolist())
    return z, edges, blocks


def transport_edges(case, edges):
    """Subdivide the lower H8 spacer for transport, preserving tally and CMFD edges."""
    if case in G8_CASES:
        return edges
    i = int(np.searchsorted(edges, 37.1621 - 1.e-8))
    if not np.allclose(edges[i:i + 2], [37.1621, 39.958], rtol=0, atol=1.e-8):
        raise ValueError("Expected consecutive H8 grid and dashpot interfaces")
    inside = np.linspace(edges[i], edges[i + 1], 4)[1:-1].tolist()
    return edges[:i + 1] + inside + edges[i + 1:]


def fuel_offsets():
    """Return the 264 fuel sites as (x, y) offsets in units of pin pitch."""
    tubes = {(i, j) for i in (0, 3, 6) for j in (0, 3, 6)} - {(6, 6)}
    tubes.add((5, 5))
    return np.array([(i, j) for j in range(-8, 9) for i in range(-8, 9)
                     if (abs(i), abs(j)) not in tubes])


def pin_centers(case, names=None):
    offsets = fuel_offsets()
    if case == "assembly228":
        return PITCH * offsets[np.all(offsets >= 0, axis=1)]
    if case != "mid" or names is None:
        raise ValueError("Pin centers require H8 at 228 steps or a midplane block list")
    sites = []
    for name in names:
        if "radial 0: Fuel" in name:
            label = name.split("[")[-1].rstrip("]").replace("_", "")
            center = WIDTH * np.array(["HGFEDCBA".index(label[0]), 8 - int(label[1])])
            xy = center + PITCH * offsets
            sites.extend(map(tuple, np.round(xy[np.all(xy >= 0, axis=1)], 6)))
    return np.array(sorted(sites))
