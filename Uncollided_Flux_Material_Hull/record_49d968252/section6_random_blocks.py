#!/usr/bin/env python3
"""Follow-up of Section 6: relative L2 error of the uncollided flux in the cube of two
materials assigned at random to each tetrahedron (cubes_side_cm = 0 of
data/blocks_49d968252/blocks.csv), which reduce_campaign.py leaves empty.

Exact flux of a unit point source at the origin: exp(-tau) / (4 pi r^2), with tau the optical
depth of the straight path. The mesh (scripts/make_cube_mesh.py) cuts [0, 24]^3 into boxes of
1 cm and every box into the six tetrahedra that share its diagonal, one for each order of the
local coordinates. A path from the origin therefore changes tetrahedron only at the planes
x, y, z = integer and x - y, y - z, x - z = integer. The path to each point is cut at those
planes and each piece takes the total cross section of the tetrahedron that holds its middle.
That cross section is read from the flux file (dataset "cell sigma_t"), through a table from
(box, order of the local coordinates) to cell that is built from the cell centroids and
checked to be one-to-one. No ray is traced through the mesh connectivity, so this reference
shares no code with the OpenSn tracers.

Check: the same routine with the table of the checkerboard mesh of 1 cm cubes must give the
error that reduce_campaign.py obtained there with its checkerboard formula.

The error is the one of blocks.csv: quadrature rule and norm of io.tet_error_terms, over the
cells outside the near-source cube [0, 3 cm]^3.
Writes data/section6_followup_49d968252/blocks_random.csv.
"""

import csv
import itertools
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import campaign_io as io  # noqa: E402

RAW = os.path.expanduser(
    "~/repo/hull-upstream-gates/paper_runs/paper_update_49d968252_oneapi/blocks")
N = 24
ORDERS = {p: i for i, p in enumerate(itertools.permutations(range(3)))}
ORDER_CODE = np.zeros(27, dtype=int)   # code 9 a + 3 b + c of argsort -> index of the order
for p, i in ORDERS.items():
    ORDER_CODE[9 * p[0] + 3 * p[1] + p[2]] = i
PAIRS = ((0, 1), (1, 2), (0, 2))


def keys_of(points):
    """Index of the tetrahedron of make_cube_mesh that holds each point [n, 3]."""
    box = np.clip(np.floor(points).astype(int), 0, N - 1)
    order = np.argsort(-(points - box), axis=1, kind="stable")
    code = ORDER_CODE[9 * order[:, 0] + 3 * order[:, 1] + order[:, 2]]
    return ((box[:, 0] * N + box[:, 1]) * N + box[:, 2]) * 6 + code


def table_of(nodes, sigma_t):
    keys = keys_of(nodes.mean(axis=1))
    assert len(np.unique(keys)) == len(keys) == 6 * N**3, (
        "the cells are not the six-tetrahedra split")
    table = np.empty(6 * N**3)
    table[keys] = sigma_t
    return table


def exact_flux(points, table):
    radius = np.linalg.norm(points, axis=1)
    cuts = [np.zeros((len(points), 1)), np.ones((len(points), 1))]
    planes = np.arange(1, N, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        for axis in range(3):
            t = planes[None, :] / points[:, axis:axis + 1]
            cuts.append(np.where(np.isfinite(t) & (t > 0.0) & (t < 1.0), t, 1.0))
        offsets = np.concatenate([-planes[::-1], planes])
        for a, b in PAIRS:
            t = offsets[None, :] / (points[:, a] - points[:, b])[:, None]
            cuts.append(np.where(np.isfinite(t) & (t > 0.0) & (t < 1.0), t, 1.0))
    cuts = np.sort(np.hstack(cuts), axis=1)
    middle = 0.5 * (cuts[:, 1:] + cuts[:, :-1])
    length = cuts[:, 1:] - cuts[:, :-1]
    depth = np.zeros(len(points))
    for k in range(middle.shape[1]):   # one piece at a time: the arrays stay small
        piece = length[:, k] > 0.0
        if piece.any():
            depth[piece] += (length[piece, k]
                             * table[keys_of(middle[piece, k:k + 1] * points[piece])])
    return np.exp(-radius * depth) / (4.0 * np.pi * radius**2)


def relative_l2(prefix):
    _, nodes, phi, sigma_t, _ = io.read_flux(os.path.join(RAW, prefix + ".h5"))
    table = table_of(nodes, sigma_t[:, 0])
    phi = phi[:, :, 0]
    error, norm = np.zeros(len(nodes)), np.zeros(len(nodes))
    for start in range(0, len(nodes), 10000):
        piece = slice(start, start + 10000)
        error[piece], norm[piece], _ = io.tet_error_terms(
            nodes[piece], phi[piece], lambda points: exact_flux(points, table))
    away = ~np.all(nodes.mean(axis=1) < 3.0, axis=1)
    return float(np.sqrt(error[away].sum() / norm[away].sum())), int(len(nodes)), \
        int((phi[away] < 0.0).sum())


stored = {(r["cubes_side_cm"], r["strategy"], r["ranks"]): r for r in csv.DictReader(
    open(os.path.join(REPO, "data/blocks_49d968252/blocks.csv")))}
rows = []
for b, strategy, ranks in ((1, "C", 1), (1, "U", 16), (3, "C", 1), (0, "C", 1), (0, "C", 16),
                           (0, "U", 16), (0, "W", 1)):
    value, cells, negative = relative_l2(f"blocks_b{b}_{strategy}_np{ranks}")
    reference = stored[str(b), strategy, str(ranks)]["relative_l2"]
    rows.append([b, strategy, ranks, cells, f"{value:.16e}", reference,
                 f"{value / float(reference) - 1.0:.2e}" if reference else "", negative,
                 "check of the routine against the checkerboard formula" if b else "new result"])
    print(*rows[-1], flush=True)
out = os.path.join(REPO, "data", "section6_followup_49d968252", "blocks_random.csv")
with open(out, "w", newline="") as file:
    writer = csv.writer(file, lineterminator="\n")
    writer.writerow(["cubes_side_cm", "strategy", "ranks", "cells", "relative_l2_this_routine",
                     "relative_l2_of_blocks_csv", "relative_difference", "negative_nodes", "role"])
    writer.writerows(rows)
