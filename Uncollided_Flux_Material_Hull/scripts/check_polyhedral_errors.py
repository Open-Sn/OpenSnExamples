#!/usr/bin/env python3
"""Checks of the error norms on the polyhedral dog-leg mesh P (reduce_campaign.py).

usage: check_polyhedral_errors.py [RUNS]

RUNS holds the run folders dogleg/ and cube/ of the campaign of data/*_49d968252 (default:
$HULL_RUNS, or runs/). Needs scipy, for the convex hulls of the cube check.

1. pwl.polyhedron_side_tetrahedra on the tetrahedral mesh T1, each tetrahedron given by its
   four triangular faces (twelve sides), against the errors of data/dogleg_49d968252, which
   integrate each tetrahedron whole. With a quartic in place of the exact flux both integrate
   the squared error exactly, and they must agree to round-off. With the exact flux, which is
   not a polynomial, the L2 errors and the share of the worst 1% must agree to their printed
   digits; the median and 95th percentile of the cell error move by up to about 1%, the
   difference between the two quadratures (accepted by the author on 2026-12-10).
2. On a hexahedral and a prism case of the cube, the same routine with faces found from the
   convex hull of each cell, against pwl.side_tetrahedra: the same sides and the same
   per-cell error, norm and volume.
3. On P: every node of the flux file is the vertex of the mesh it should be (asserted by
   polyhedral_error_terms), and the volumes of the sides add up to the volume of the domain.
"""

import itertools
import json
import os
import sys

import numpy as np
from scipy.spatial import ConvexHull

import campaign_cases
import campaign_io as io
import kobayashi as kb
import pwl
import reduce_campaign as rc

RUNS = sys.argv[1] if len(sys.argv) > 1 else rc.RUNS
DATA = os.path.join(rc.REPO, "data", "dogleg_49d968252")
CASES = json.load(open(os.path.join(DATA, "cases.json")))
TET_FACES = [list(face) for face in itertools.combinations(range(4), 3)]


def record(name):
    return next(r for r in CASES if r["name"] == name)


def statistics(error, norm, centroids):
    region = kb.regions(centroids)
    outside = region != 0
    masks = {"outside_source_region": outside, "duct": region == 1, "shield": region == 2}
    cell_error = np.sqrt(error / norm)
    ranked = np.sort(error[outside])[::-1]
    cumulative = np.cumsum(ranked) / ranked.sum()
    return {
        "relative_l2": {k: float(np.sqrt(error[m].sum() / norm[m].sum()))
                        for k, m in masks.items()},
        "q50": float(np.quantile(cell_error[outside], 0.5)),
        "q95": float(np.quantile(cell_error[outside], 0.95)),
        "worst_1_percent": float(cumulative[max(0, int(np.ceil(0.01 * len(ranked))) - 1)]),
    }


def printed(stats):
    """The numbers as the accuracy table prints them."""
    return ([f"{v:.2e}" for v in stats["relative_l2"].values()]
            + [f"{stats['q50']:.2e}", f"{stats['q95']:.2e}",
               f"{100 * stats['worst_1_percent']:.0f}%"])


def general_terms(nodes, phi, faces_of_cell):
    sides, values, owner = [], [], []
    for cell in range(len(nodes)):
        s, v = pwl.polyhedron_side_tetrahedra(nodes[cell], phi[cell], faces_of_cell(cell))
        sides.append(s)
        values.append(v)
        owner.append(np.full(len(s), cell))
    return np.concatenate(sides), np.concatenate(values), np.concatenate(owner)


def check_t1():
    print("1. T1, tetrahedra cut into their twelve sides, against data/dogleg_49d968252")
    ok = True
    for strategy, ranks in (("A", 1), ("C", 1), ("U", 16)):
        name = f"dogleg_T1_{strategy}_np{ranks}_nt1"
        _, nodes, phi, _, _ = io.read_flux(os.path.join(RUNS, "dogleg", name + ".h5"))
        phi = phi[:, :, 0]
        sides, values, owner = general_terms(nodes, phi, lambda cell: TET_FACES)
        error, norm, volume = io.tet_error_terms(sides, values, kb.exact_flux)
        error, norm = (np.bincount(owner, weights=w, minlength=len(nodes)) for w in (error, norm))
        mine = statistics(error, norm, nodes.mean(axis=1))
        r = record(name)
        stored = {"relative_l2": r["relative_l2"], "q50": r["cell_error_quantiles"]["q50"],
                  "q95": r["cell_error_quantiles"]["q95"],
                  "worst_1_percent": r["squared_error_share"]["worst_1_percent"]}
        # L2 errors and the share of the worst 1%: columns 0-2 and 5 of printed().
        columns = (0, 1, 2, 5)
        same = [printed(mine)[i] for i in columns] == [printed(stored)[i] for i in columns]
        change = max(abs(mine["relative_l2"][k] / stored["relative_l2"][k] - 1.0)
                     for k in stored["relative_l2"])
        quantiles = max(abs(mine[k] / stored[k] - 1.0) for k in ("q50", "q95"))
        sides_quartic, _, _ = io.tet_error_terms(sides, values, quartic)
        whole_quartic, _, _ = io.tet_error_terms(nodes, phi, quartic)
        exact = np.max(np.abs(np.bincount(owner, weights=sides_quartic, minlength=len(nodes))
                              / whole_quartic - 1.0))
        ok &= same and quantiles < 1e-2 and exact < 1e-12
        print(f"   {strategy}: quartic, largest relative difference of a cell's squared error "
              f"{exact:.1e}; L2 errors and worst 1% equal to their printed digits: {same} "
              f"(largest relative change of an L2 error {change:.1e}); median and 95th "
              f"percentile change by {quantiles:.1e}\n      sides    {printed(mine)}\n"
              f"      stored   {printed(stored)}")
    return ok


def quartic(points):
    """A quartic in place of the flux: the squared error is of degree 8, which the rule
    integrates exactly on a whole tetrahedron and on its sides."""
    x, y, z = points[:, 0] / 60.0, points[:, 1] / 100.0, points[:, 2] / 60.0
    return 1.0e-3 * (1.0 + 0.3 * x - 0.7 * y**2 + 0.5 * z**3 + 0.2 * (x * y) ** 2 - 0.4 * z**4)


def hull_faces(points):
    """Faces of a convex cell as polygons of local node indices, from its convex hull."""
    hull = ConvexHull(points)
    size = np.ptp(points, axis=0).max()
    groups = {}
    for simplex, plane in zip(hull.simplices, hull.equations):
        key = tuple(np.round(np.append(plane[:3], plane[3] / size), 9))
        groups.setdefault(key, set()).update(simplex.tolist())
    faces = []
    for key, members in groups.items():
        members = np.array(sorted(members))
        normal = np.array(key[:3])
        center = points[members].mean(axis=0)
        u = points[members[0]] - center
        u /= np.linalg.norm(u)
        w = np.cross(normal, u)
        d = points[members] - center
        faces.append(members[np.argsort(np.arctan2(d @ w, d @ u))].tolist())
    return faces


def check_cube():
    print("2. cube, faces from the convex hull of each cell, against pwl.side_tetrahedra")
    ok = True
    for name in ("cube_hexg_n20_C", "cube_prism_n20_C"):
        _, nodes, phi, _, _ = io.read_flux(os.path.join(RUNS, "cube", name + ".h5"))
        phi = phi[:, :, 0]
        sides, values, owner = general_terms(nodes, phi, lambda cell: hull_faces(nodes[cell]))
        reference_sides, reference_values = pwl.side_tetrahedra(nodes, phi)
        # The same sides: per cell, the same sorted list of (side nodes, side values).
        same_sides = True
        per_cell = reference_sides.shape[1]
        assert len(sides) == len(nodes) * per_cell
        for cell in range(len(nodes)):
            a = np.concatenate([sides[owner == cell].reshape(per_cell, -1),
                                values[owner == cell]], axis=1)
            b = np.concatenate([reference_sides[cell].reshape(per_cell, -1),
                                reference_values[cell]], axis=1)
            a, b = a[np.lexsort(a.T[::-1])], b[np.lexsort(b.T[::-1])]
            same_sides &= bool(np.allclose(a, b, rtol=1e-14, atol=1e-14 * np.abs(b).max()))
        error, norm, volume = io.tet_error_terms(sides, values, cube_exact)
        error, norm, volume = (np.bincount(owner, weights=w, minlength=len(nodes))
                               for w in (error, norm, volume))
        reference = rc.cell_errors(nodes, phi, cube_exact)
        changes = [np.max(np.abs(x / y - 1.0)) for x, y in zip((error, norm, volume), reference)]
        good = same_sides and max(changes) < 1e-12
        ok &= good
        print(f"   {name}: {len(nodes)} cells, same sides: {same_sides}; largest relative "
              f"difference per cell of error, norm, volume: "
              + ", ".join(f"{c:.1e}" for c in changes))
    return ok


def cube_exact(points):
    radius = np.linalg.norm(points, axis=1)
    return np.exp(-radius) / (4.0 * np.pi * radius**2)


def check_p():
    print("3. P: nodes against the mesh, volume of the sides")
    folder = os.path.join(campaign_cases.DOG_LEG["P"], "constant", "polyMesh")
    ids, counts, flat_nodes, flat_phi = io.read_flux_any(
        os.path.join(RUNS, "dogleg", "dogleg_P_C_np1_nt1.h5"))
    error, norm, volume, centroids = rc.polyhedral_error_terms(
        folder, ids, counts, flat_nodes, flat_phi[:, 0], kb.exact_flux)
    lower, upper = map(np.array, kb.DOMAIN)
    domain = float(np.prod(upper - lower))
    print(f"   every one of the {len(flat_nodes)} nodes of the {len(ids)} cells is its mesh "
          f"vertex, bit for bit")
    print(f"   sum of the side volumes {volume.sum():.10f} cm3, domain {domain:.1f} cm3, "
          f"relative difference {volume.sum() / domain - 1.0:.1e}; smallest cell volume "
          f"{volume.min():.3e} cm3")
    return abs(volume.sum() / domain - 1.0) < 1e-12 and volume.min() > 0.0


if __name__ == "__main__":
    results = [check_t1(), check_cube(), check_p()]
    print("all checks pass" if all(results) else "A CHECK FAILED")
    sys.exit(0 if all(results) else 1)
