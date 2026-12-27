#!/usr/bin/env python3
"""Prints the table of the homogeneous cube: relative L2 error outside the cube of side 0.1 cm at
the source, and observed order."""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import opensn_output as output

NEAR_SOURCE = 0.1
MESHES = {"tetrahedra": (40, 20, 10), "hexahedra": (10, 20, 40, 80), "prisms": (10, 20, 40)}
METHODS = ("SW", "TH_uncorrected", "TH")
# Errors of the sweep method in the earlier paper (convergence_data.txt of sweep_uncollided).
PUBLISHED = {40: 0.009428861660143183, 20: 0.00280135703492045, 10: 0.0007331295680946625}


def exact_flux(points):
    radius = np.linalg.norm(points, axis=1)
    return np.exp(-radius) / (4.0 * np.pi * radius**2)


def error(name):
    """Number of cells outside the excluded cube and relative L2 error over them, or None."""
    prefix = output.find("cube", name)
    if prefix is None:
        return None
    flux = output.Flux(prefix)
    flux = flux.subset(~np.all(flux.centroids() < NEAR_SOURCE, axis=1))
    return len(flux), output.relative_error(*output.cell_errors(flux, exact_flux), slice(None))


def main():
    rows = []
    names = [f"{cells}_{size}_{method}" for cells, sizes in MESHES.items() for size in sizes
             for method in METHODS]
    errors = dict(zip(names, output.in_parallel(error, names)))
    for cells, sizes in MESHES.items():
        previous = {}
        for size in sizes:
            found = {method: errors[f"{cells}_{size}_{method}"] for method in METHODS}
            count = next((value[0] for value in found.values() if value), None)
            row = [cells, count and f"{count:,}"]
            for method, value in found.items():
                row.append(value and f"{100.0 * value[1]:.4g}")
                if method != "TH_uncorrected":
                    order = None
                    if value and previous.get(method):
                        before = previous[method]
                        order = 3.0 * np.log(before[1] / value[1]) / np.log(count / before[0])
                        order = f"{order:.2f}"
                    row.append(order)
            row.append(f"{100.0 * PUBLISHED[size]:.4g}" if cells == "tetrahedra" else None)
            rows.append(row)
            previous = found
    output.table("Homogeneous cube: relative L2 error (%) and observed order",
                 ["cells", "number", "SW", "order", "TH uncorrected", "TH", "order",
                  "SW, earlier paper"], rows)


if __name__ == "__main__":
    main()
