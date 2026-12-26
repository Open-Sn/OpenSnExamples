#!/usr/bin/env python3
"""Error norms of the homogeneous-cube runs against the exact point-kernel flux.

usage: cube_errors.py FLUX_FILE [FLUX_FILE ...] [--near-source 0.1] [--sigma-t 1.0]
                      [--source X Y Z] [--rule FILE] [--cell-errors FILE]

For each flux file written by inputs/homogeneous_cube.py, prints the number of cells, the
mean cell size (cube root of the mean cell volume) and the relative L2 error of the scalar
flux over the cells whose centroid is outside the near-source box (farther than --near-source
from the source along some axis), which is the region of the convergence plot of the PNE
paper. The numerical flux is linear on a tetrahedron and is evaluated exactly at the points of
the degree-4 rule of that paper; the exact flux exp(-sigma_t r) / (4 pi r^2) is sampled there.

    --rule FILE         another rule for the unit tetrahedron: lines "x, y, z, weight" with
                        weights that sum to 1/6, the format of the PNE Python code, which
                        computes its errors with its tetra_quad/tetrahedron08.txt
    --cell-errors FILE  writes the relative L2 error of each bulk cell, in file order
"""

import argparse
import json

import h5py
import numpy as np

import kobayashi as kb


def read_flux(path):
    with h5py.File(path, "r") as file:
        counts = file["cell node counts"][()].astype(int)
        phi = file["0,0"][()]
        xyz = np.stack([file["nodes x"][()], file["nodes y"][()], file["nodes z"][()]], 1)
    assert np.all(counts == 4), "only tetrahedral meshes"
    return xyz.reshape(-1, 4, 3), phi.reshape(-1, 4)


def error_terms(nodes, phi, sigma_t, source, rule):
    edges = nodes[:, 1:, :] - nodes[:, :1, :]
    volume6 = np.abs(np.linalg.det(edges))
    squared_error = np.zeros(len(nodes))
    squared_norm = np.zeros(len(nodes))
    for x, y, z, weight in rule:
        barycentric = np.array([1.0 - x - y - z, x, y, z])
        points = np.einsum("i,cid->cd", barycentric, nodes)
        radius = np.linalg.norm(points - source, axis=1)
        exact = np.exp(-sigma_t * radius) / (4.0 * np.pi * radius**2)
        squared_error += weight * volume6 * (phi @ barycentric - exact) ** 2
        squared_norm += weight * volume6 * exact**2
    return squared_error, squared_norm, volume6 / 6.0


def analyze(path, near_source, sigma_t, source, rule, cell_errors=None):
    nodes, phi = read_flux(path)
    squared_error, squared_norm, volume = error_terms(nodes, phi, sigma_t, source, rule)
    centroid = nodes.mean(axis=1)
    near = np.all(np.abs(centroid - source) < near_source, axis=1)
    cell_error = np.sqrt(squared_error / squared_norm)
    if cell_errors:
        np.savetxt(cell_errors, cell_error[~near])
    return {
        "file": path,
        "cells": int(len(nodes)),
        "bulk_cells": int((~near).sum()),
        "mean_cell_size": float(volume.mean() ** (1.0 / 3.0)),
        "relative_l2_bulk": float(np.sqrt(squared_error[~near].sum()
                                          / squared_norm[~near].sum())),
        "largest_cell_error_bulk": float(cell_error[~near].max()),
        "median_cell_error_bulk": float(np.median(cell_error[~near])),
        "negative_nodes_bulk": int((phi[~near] < 0.0).sum()),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("files", nargs="+")
    parser.add_argument("--near-source", type=float, default=0.1)
    parser.add_argument("--sigma-t", type=float, default=1.0)
    parser.add_argument("--source", type=float, nargs=3, default=[0.0, 0.0, 0.0])
    parser.add_argument("--rule")
    parser.add_argument("--cell-errors")
    parser.add_argument("--json")
    args = parser.parse_args()
    source = np.array(args.source)
    rule = kb.TET_RULE
    if args.rule:
        rule = np.loadtxt(args.rule, delimiter=",")
        assert abs(rule[:, 3].sum() - 1.0 / 6.0) < 1.0e-12
    results = [analyze(path, args.near_source, args.sigma_t, source, rule, args.cell_errors)
               for path in args.files]
    print(f"{'cells':>9} {'h':>8} {'L2 bulk':>10} {'order':>6} {'max cell':>10} {'median':>10} "
          f"{'negative':>8}  file")
    previous = None
    for r in results:
        order = ""
        if previous is not None and previous["cells"] != r["cells"]:
            order = (np.log(previous["relative_l2_bulk"] / r["relative_l2_bulk"])
                     / np.log((r["cells"] / previous["cells"]) ** (1.0 / 3.0)))
            order = f"{order:.2f}"
        print(f"{r['cells']:9d} {r['mean_cell_size']:8.4f} {r['relative_l2_bulk']:10.3e} "
              f"{order:>6} {r['largest_cell_error_bulk']:10.3e} "
              f"{r['median_cell_error_bulk']:10.3e} {r['negative_nodes_bulk']:8d}  {r['file']}")
        previous = r
    if args.json:
        json.dump(results, open(args.json, "w"), indent=1)


if __name__ == "__main__":
    main()
