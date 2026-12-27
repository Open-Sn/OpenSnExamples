#!/usr/bin/env python3
"""Prints the results of the target chamber and draws chamber/figures/chamber_profiles.png.

Tables: errors in the air, wall time, counts of the search. The figure gives the flux on the mesh
10(2) along the axis of a port, through the shield, and across the beam of the port.
"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import geometry
import opensn_output as output
import plot_style as style
from matplotlib.ticker import FixedLocator

AIR = geometry.SIGMA_T[4]


def find(mesh, method, ranks=(1,)):
    return output.find("chamber", f"{mesh}_{method}", ranks)


def label(mesh):
    size, _, edge = mesh.partition("_")
    return f"{size}({edge})" if edge else size


def errors(prefix):
    """Relative L2 errors in all the air and in the air cells that no beam edge cuts."""
    if prefix is None:
        return None, None
    flux = output.Flux(prefix)
    flux = flux.subset(flux.sigma_t == AIR)
    error, norm = output.cell_errors(flux, geometry.exact_flux)
    cut = geometry.cut_cells(flux.per_cell(flux.nodes))
    return (output.relative_error(error, norm, slice(None)),
            output.relative_error(error, norm, ~cut))


def accuracy():
    rows = []
    sizes = ("10", "7", "5", "10_5", "10_3", "10_2", "5_2")
    cases = [(find(mesh, "SW"), find(mesh, "TH_uncorrected", (16, 32, 1)),
              find(mesh, "TH", (16, 32, 1))) for mesh in sizes]
    computed = iter(output.in_parallel(errors, [prefix for case in cases for prefix in case]))
    for mesh, prefixes in zip(sizes, cases):
        first = next((prefix for prefix in prefixes if prefix), None)
        found = [next(computed) for _ in prefixes]
        rows.append([label(mesh), first and f"{output.number_of_cells(first):,}"]
                    + [output.percent(value[n]) for n in (0, 1) for value in found]
                    + [output.imbalance(prefixes[1])])
    output.table("Target chamber: relative L2 errors (%) in the air, and global imbalance of "
                 "uncorrected TH",
                 ["mesh (cm)", "cells", "all air, SW", "TH uncorrected", "TH",
                  "uncut cells, SW", "TH uncorrected", "TH", "imbalance"], rows)


def times():
    def time(mesh, method, ranks=1):
        return output.seconds(output.solver_seconds(find(mesh, method, (ranks,))))

    output.table("Target chamber: wall time (s) on 1, 16 and 32 processes",
                 ["mesh (cm)", "SW", "TW"]
                 + [f"{name}, {ranks}" for name in ("TH uncorrected", "TH")
                    for ranks in (1, 16, 32)],
                 [[label(mesh), time(mesh, "SW"), time(mesh, "TW")]
                  + [time(mesh, method, ranks) for method in ("TH_uncorrected", "TH")
                     for ranks in (1, 16, 32)] for mesh in ("10", "7", "5", "10_2", "5_2")])


def search():
    rows = []
    for mesh, case, bins in (("10", "TH_counts", 128), ("10", "TH_bins1024_counts", 1024),
                             ("5", "TH_counts", 128), ("10_2", "TH_counts", 128)):
        prefix = find(mesh, case, (16,))
        if prefix:
            entries, tests, rays = (output.log_value(prefix, name) for name in
                                    ("Candidate triangles", "Box tests", "Paths"))
            rows.append([label(mesh), bins, f"{entries:,.0f}", f"{tests / rays:.0f}"])
    if rows:
        output.table("Search by direction: entries of the direction table and rectangle tests per "
                     "ray", ["mesh (cm)", "bins", "entries", "tests per ray"], rows)


def chamber_profiles():
    prefixes = [find("10_2", "SW"), find("10_2", "TH_uncorrected", (16, 32, 1))]
    if None in prefixes:
        return
    fluxes = [output.Flux(prefix) for prefix in prefixes]
    figure = style.plt.figure(figsize=(8.5, 11))
    grid = figure.add_gridspec(2, 2, left=0.135, right=0.95, top=0.803, bottom=0.16, hspace=0.39,
                               wspace=0.39, height_ratios=[1, 1.11])
    panels = ((grid[0, 0], "port", "Port axis"), (grid[0, 1], "shield", "Through shield"),
              (grid[1, :], "arc", "Across beam at 650 cm"))
    lines = geometry.line_points()
    for cell, name, title in panels:
        axis = figure.add_subplot(cell)
        x, points = lines[name]
        arc = name == "arc"
        curves = [(geometry.exact_flux(points), "Exact", style.INK, "-", None, None)]
        curves += [(output.evaluate(flux, points), text, color, line, marker, every)
                   for flux, text, color, line, marker, every in zip(
                       fluxes, ("SW", "TH"), (style.BLUE, style.RED), ("--", ":"), ("s", "^"),
                       ([30, 60, 90, 120, 151, 180, 210], (15, 30)) if arc
                       else ((12, 48), (36, 48)))]
        for values, text, color, line, marker, every in curves:
            axis.plot(x, values, color=color, linestyle=line, label=text, linewidth=1.55,
                      marker=marker, markevery=every, markerfacecolor="none", markersize=5.3,
                      markeredgewidth=1.2)
        if arc:
            axis.set_yscale("symlog", linthresh=1.0e-9)
            axis.yaxis.set_major_locator(FixedLocator([-1e-8, -1e-9, 0, 1e-9, 1e-8, 1e-7]))
            axis.axhline(0.0, color=style.GRAY, linewidth=0.7)
            axis.set_xlabel("Angle (degrees)")
            axis.set_xticks(range(-12, 13, 3))
            axis.set_xlim(-12.3, 12.3)
        else:
            axis.set_yscale("log")
            axis.set_xlabel("Radius (cm)")
            axis.set_xticks([200, 400, 600, 800])
            axis.set_yticks([10.0**n for n in range(-7 if name == "port" else -9, -3)])
            axis.set_xlim(0, 810)
        if name != "shield":
            axis.set_ylabel("Uncollided scalar flux")
        axis.set_title(title)
        axis.minorticks_off()
        axis.margins(y=0.067)
    figure.legend(*axis.get_legend_handles_labels(), loc="upper center",
                  bbox_to_anchor=(0.515, 0.893), ncol=3, fontsize=12.2)
    style.save(figure, "chamber", "chamber_profiles")


if __name__ == "__main__":
    accuracy()
    times()
    search()
    chamber_profiles()
