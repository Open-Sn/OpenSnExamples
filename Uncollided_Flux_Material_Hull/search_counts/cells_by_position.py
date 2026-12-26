#!/usr/bin/env python3
"""Work of the hull searches by position of the cell, on the dog-leg problems.

usage: cells_by_position.py PROBLEM [--tag np1_nt1] [--configs segment source_directions_256]

Reads the diagnostics files that run_search_campaign.py --mode counts leaves in runs/: the
counts and the search time of each cell. The position of a cell is that of its centroid,
from the flux file. Cells are grouped three ways:

- by the angle between the direction from the source to the cell and the nearest of the
  three coordinate planes through the source (for a source at the corner of the mesh these
  are boundary planes, and a small angle means that the paths of the cell graze one);
- by region: source region, duct, shield within 5 cm of the duct, rest of the shield;
- by distance to the source.

Prints one table per grouping and writes data/cells_by_position_<problem>_<tag>.csv. The
per-path values of a group are sums over its cells divided by its number of paths.
"""

import argparse
import csv
import os

import h5py
import numpy as np

from run_search_campaign import DATA, PROBLEMS, RUNS

DUCT = [((0.0, 10.0, 0.0), (10.0, 50.0, 10.0)), ((0.0, 50.0, 0.0), (30.0, 60.0, 10.0)),
        ((30.0, 50.0, 0.0), (40.0, 60.0, 30.0)), ((30.0, 50.0, 30.0), (40.0, 100.0, 40.0))]
ANGLES = [0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 36.0]  # degrees; the largest possible is 35.3
DISTANCES = [0.0, 5.0, 10.0, 20.0, 40.0, 60.0, 80.0, 100.0, 140.0]
REGIONS = ["source region", "duct", "shield within 5 cm of the duct", "rest of the shield"]


def centroids(flux_file):
    """Cell ids, increasing, with the centroid and the total cross section of each cell."""
    with h5py.File(flux_file, "r") as file:
        ids = file["cell ids"][()]
        counts = file["cell node counts"][()].astype(int)
        sigma_t = file["cell sigma_t"][()].reshape(len(ids), -1)[:, 0]
        xyz = np.stack([file["nodes x"][()], file["nodes y"][()], file["nodes z"][()]], 1)
    owner = np.repeat(np.arange(len(ids)), counts)
    center = np.stack([np.bincount(owner, xyz[:, k]) for k in range(3)], 1) / counts[:, None]
    order = np.argsort(ids)
    return ids[order], center[order], sigma_t[order]


def distance_to_duct(points):
    distance = np.full(len(points), np.inf)
    for lower, upper in DUCT:
        outside = np.maximum(np.maximum(np.array(lower) - points, points - np.array(upper)), 0.0)
        distance = np.minimum(distance, np.linalg.norm(outside, axis=1))
    return distance


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("problem")
    parser.add_argument("--tag", default="np1_nt1")
    parser.add_argument("--configs", nargs="+", default=["segment", "source_directions_256"])
    args = parser.parse_args()
    arguments = PROBLEMS[args.problem][1]
    source = np.array([arguments.get(name, 0.0) for name in ("source_x", "source_y", "source_z")])

    cells = {}
    for config in args.configs:
        prefix = os.path.join(RUNS, f"{args.problem}_{config}_{args.tag}")
        with h5py.File(prefix + "_diagnostics.h5", "r") as file:
            cells[config] = {name: file["hull tracer cell " + name][()] for name in (
                "ids", "paths", "crossings", "box tests", "triangle tests", "search time")}
    ids, center, sigma_t = centroids(
        os.path.join(RUNS, f"{args.problem}_{args.configs[0]}_{args.tag}.h5"))
    for config in args.configs:
        assert np.array_equal(cells[config]["ids"], ids)
        assert np.array_equal(cells[config]["paths"], cells[args.configs[0]]["paths"])

    offset = center - source
    radius = np.linalg.norm(offset, axis=1)
    angle = np.degrees(np.arcsin(np.abs(offset).min(axis=1) / radius))
    duct = sigma_t < 1.0e-3
    in_source_region = np.all(center < 10.0, axis=1)
    near_duct = distance_to_duct(center) < 5.0
    region = np.where(in_source_region, 0, np.where(duct, 1, np.where(near_duct, 2, 3)))

    groupings = [
        ("angle to the nearest coordinate plane through the source (degrees)",
         [(f"{a:g} to {b:g}", (angle >= a) & (angle < b)) for a, b in zip(ANGLES, ANGLES[1:])]),
        ("region", [(name, region == n) for n, name in enumerate(REGIONS)]),
        ("distance to the source (cm)",
         [(f"{a:g} to {b:g}", (radius >= a) & (radius < b))
          for a, b in zip(DISTANCES, DISTANCES[1:])]),
    ]
    rows = []
    for title, groups in groupings:
        print(f"\n### {args.problem}: cells by {title}\n")
        header = "| Group | Cells | Paths | Crossings per path |"
        for config in args.configs:
            header += (f" `{config}`: bound tests per path | triangle tests per path | "
                       "search time per path (ns) | share of its search time |")
        print(header)
        print("|" + "---|" * header.count("|", 1))
        for name, mask in groups:
            if not mask.any():
                continue
            first = cells[args.configs[0]]
            paths = float(first["paths"][mask].sum())
            row = {"problem": args.problem, "grouping": title, "group": name,
                   "cells": int(mask.sum()), "paths": int(paths),
                   "crossings per path": first["crossings"][mask].sum() / paths}
            line = (f"| {name} | {row['cells']:,} | {row['paths']:,} | "
                    f"{row['crossings per path']:.2f} |")
            for config in args.configs:
                data = cells[config]
                values = {
                    "bound tests per path": data["box tests"][mask].sum() / paths,
                    "triangle tests per path": data["triangle tests"][mask].sum() / paths,
                    "search time per path (ns)": 1.0e9 * data["search time"][mask].sum() / paths,
                    "share of search time": (data["search time"][mask].sum()
                                             / data["search time"].sum()),
                }
                row.update({f"{config}: {key}": value for key, value in values.items()})
                line += (f" {values['bound tests per path']:.1f} | "
                         f"{values['triangle tests per path']:.1f} | "
                         f"{values['search time per path (ns)']:.0f} | "
                         f"{100 * values['share of search time']:.0f}% |")
            rows.append(row)
            print(line)

    path = os.path.join(DATA, f"cells_by_position_{args.problem}_{args.tag}.csv")
    with open(path, "w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
