# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Separate axial profile differences from within-plane variation at H8 fuel ends."""
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np

if __package__:
    from .power import fold_h8, intervals, load
else:
    from power import fold_h8, intervals, load

ROOT = Path(__file__).resolve().parents[1]


def diagonal_pairs(xy, weights):
    """Map (x, y) to (y, x) for this square, reflected H8 lattice only."""
    geometry = ET.parse(ROOT / "reference/assembly228.xml").find("geometry")
    layout = np.fromstring(geometry.findtext("lattice/universes"), sep=" ").reshape(17, 17)
    for equivalent in (layout.T, layout[::-1], layout[:, ::-1]):
        np.testing.assert_array_equal(layout, equivalent)
    planes = {}
    for axis in "xy":
        planes[axis] = sorted((float(p.get("coeffs")), p.get("boundary", "transmission"))
                              for p in geometry.findall(f"surface[@type='{axis}-plane']"))
    if planes["x"] != planes["y"]:
        raise ValueError("H8 transverse planes do not have diagonal symmetry")
    indices = {tuple(v): i for i, v in enumerate(xy)}
    pairs = np.array([indices[tuple(v[::-1])] for v in xy])
    np.testing.assert_array_equal(pairs[pairs], np.arange(len(xy)))
    np.testing.assert_array_equal(weights[pairs], weights)
    return pairs


def compare(xy, weights, sn, z, blocks):
    """Return the ordinary comparison and a diagnostic of symmetry.

    Blocks contain equal numbers of histories. Fold transverse reflections before
    averaging power. The optional diagonal average applies to OpenMC alone.
    """
    pairs = diagonal_pairs(xy, weights)
    mc = (z, blocks.mean(axis=0))
    edges, s, m = intervals(sn, mc, weights)
    samples = np.stack([intervals(sn, (z, block), weights)[2] for block in blocks])
    diagonal = (m + m[:, pairs]) / 2
    np.testing.assert_allclose(diagonal @ weights, m @ weights, rtol=1.e-12)
    error = 100 * (s / m - 1)
    other = 100 * (s / diagonal - 1)
    profile = 100 * ((s @ weights) / (m @ weights) - 1)
    # Divide out the plane mean only for this diagnostic of transverse variation.
    local = 100 * ((s / m) / ((s @ weights) / (m @ weights))[:, None] - 1)
    se = 100 * samples.std(axis=0, ddof=1) / np.sqrt(len(blocks)) / m
    return dict(edges=edges, sn=s, mc=m, error=error, diagonal=other, profile=profile,
                local=local, se=se, pairs=pairs)


def saved():
    xy, w, sn, mc = load("assembly228")
    with np.load(ROOT / "reference/assembly228_power.npz") as f:
        lo = np.searchsorted(f["z"], mc[0][0])
        blocks = fold_h8(f["blocks"][:, lo:lo + len(mc[1])], xy, w)
        np.testing.assert_allclose(blocks.mean(axis=0), mc[1], rtol=1.e-12)
    return w, compare(xy, w, sn, mc[0], blocks)


def leave_one_out():
    """Remove all blocks of one seed at a time before normalizing."""
    xy, w, sn, mc = load("assembly228")
    with np.load(ROOT / "reference/assembly228_power.npz") as f:
        lo = np.searchsorted(f["z"], mc[0][0])
        blocks = fold_h8(f["blocks"][:, lo:lo + len(mc[1])], xy, w)
        seeds = f["block_seed"]
    if seeds.shape != (len(blocks),):
        raise ValueError("H8 seed schedule does not match the power blocks")
    result = {}
    for seed in np.unique(seeds):
        reduced = (mc[0], blocks[seeds != seed].mean(axis=0))
        _, s, m = intervals(sn, reduced, w)
        d = abs(100 * (s / m - 1))
        result[int(seed)] = (d.max(), int((d > 3).sum(axis=0) @ w))
    return result


if __name__ == "__main__":
    weights, data = saved()
    print("Intervals in cm. Differences and estimated standard errors in percent.")
    print("       Low       High    Profile    Max pin    Max local    Median SE    Max diagonal")
    for i, (a, b) in enumerate(zip(data["edges"][:-1], data["edges"][1:], strict=True)):
        print(f"{a:10.4f} {b:10.4f} {data['profile'][i]:10.3f}"
              f" {abs(data['error'][i]).max():10.3f} {abs(data['local'][i]).max():12.3f}"
              f" {np.median(data['se'][i]):12.3f} {abs(data['diagonal'][i]).max():15.3f}")
    for field in ("error", "diagonal"):
        absolute = abs(data[field])
        print(f"{field} maximum {absolute.max():.4f}%,"
              f" segments above 3% {int((absolute > 3).sum(0) @ weights)}")
    for seed, (worst, count) in leave_one_out().items():
        print(f"Omitting {seed} gives a maximum of {worst:.4f}%, {count} segments above 3%")
