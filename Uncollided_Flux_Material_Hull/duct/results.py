#!/usr/bin/env python3
"""Prints the results of the dog-leg duct and draws its figures.

Tables: accuracy, wall time, searches of the hull. Figures (duct/figures): duct_profile.png, the
flux along the centerline of the duct on T2r, and solver_scaling.png, the speed-up of TH on the
duct and, when chamber/run.sh has run, on the target chamber.
"""

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "common"))
import geometry
import meshes
import opensn_output as output
import plot_style as style

SOURCE_REGION_END = 5.0  # path length at which the centerline leaves the source region (cm)
POLYHEDRA = os.path.join(os.environ.get("OPENSN_SRC", ""), "test", "assets", "mesh",
                         "kobayashi", "kobayashi_dog_leg_pmesh")


def find(mesh, method, ranks=(1,), threads=1):
    return output.find("duct", f"{mesh}_{method}", ranks, threads)


def lineout(prefix):
    """Path length, exact flux and flux of the case along the centerline of the duct."""
    rows = np.loadtxt(prefix + "_lineout.csv", delimiter=",", skiprows=1)
    return rows[:, 0], geometry.exact_flux(rows[:, 1:4]), rows[:, 4]


def errors(case):
    """Cells; L2 error, median cell error (outside the source region) and largest error along
    the centerline. The case is (mesh, prefix of its files)."""
    mesh, prefix = case
    if prefix is None:
        return None, None, None, None
    flux = output.Flux(prefix)
    faces = None
    if mesh == "P":
        points, vertices, faces = meshes.read_foam_cells(POLYHEDRA)
        assert np.array_equal(points[np.concatenate(vertices)], flux.nodes)
    error, norm = output.cell_errors(flux, geometry.exact_flux, faces)
    outside = geometry.regions(flux.centroids()) != 0
    s, exact, phi = lineout(prefix)
    beyond = s > SOURCE_REGION_END
    return (len(flux), output.relative_error(error, norm, outside),
            np.median(np.sqrt(error / norm)[outside]),
            np.max(np.abs(phi / exact - 1.0)[beyond]))


def accuracy():
    rows = []
    names = ("T1", "T1r", "T1rr", "T2", "T2r", "T2rr", "P")
    cases = [(mesh, prefix) for mesh in names
             for prefix in (find(mesh, "SW"), find(mesh, "TH_uncorrected", (16, 1, 32)))]
    computed = output.in_parallel(errors, cases)
    for n, mesh in enumerate(names):
        sw, th, uncorrected = computed[2 * n], computed[2 * n + 1], cases[2 * n + 1][1]
        cells = sw[0] or th[0]
        rows.append([mesh, cells and f"{cells:,}"]
                    + [output.percent(value) for pair in zip(sw[1:], th[1:]) for value in pair]
                    + [output.imbalance(uncorrected),
                       output.imbalance(find(mesh, "TH", (16, 1, 32)))])
    output.table("Dog-leg duct: errors (%) outside the source region, TH uncorrected, and global "
                 "imbalance of TH",
                 ["mesh", "cells", "L2, SW", "L2, TH", "median cell, SW", "median cell, TH",
                  "centerline, SW", "centerline, TH", "imbalance, uncorrected", "corrected"], rows)


def times():
    def time(mesh, method, ranks=1):
        return output.seconds(output.solver_seconds(find(mesh, method, (ranks,))))

    output.table("Dog-leg duct: wall time (s) on 1, 16 and 32 processes",
                 ["mesh", "SW", "TW"] + [f"{name}, {ranks}" for name in ("TH uncorrected", "TH")
                                         for ranks in (1, 16, 32)],
                 [[mesh, time(mesh, "SW"), time(mesh, "TW")]
                  + [time(mesh, method, ranks) for method in ("TH_uncorrected", "TH")
                     for ranks in (1, 16, 32)] for mesh in ("T1", "T2", "T2r", "T2rr", "P")])


def searches():
    rows = []
    for mesh in ("T1", "T1r", "T1rr", "T2", "T2r", "T2rr", "P"):
        ray, direction = [output.solver_seconds(find(mesh, name)) for name in ("TH_by_ray", "TH")]
        if ray and direction:
            rows.append([mesh, output.seconds(ray), output.seconds(direction),
                         f"{ray / direction:.1f}"])
            for name in ("TH_bins64", "TH", "TH_bins256", "TH_bins512"):
                prefix = find(mesh, name)
                rows[-1].append(prefix and output.seconds(output.log_value(prefix, "Ray tracing")))
    if rows:
        output.table("Searches of the hull, one process: solver time (s) of the search by ray and "
                     "by direction, and tracing time (s) for four numbers of direction bins",
                     ["mesh", "by ray", "by direction", "ratio", "64 bins", "128", "256", "512"],
                     rows)
    for name, label in (("TH_by_ray_counts", "by ray"), ("TH_counts", "by direction")):
        prefix = find("T2r", name)
        if prefix:
            rays = output.log_value(prefix, "Paths")
            print(f"\nSearch {label} on T2r: "
                  f"{output.log_value(prefix, 'Triangle tests') / rays:.1f} triangle tests and "
                  f"{output.log_value(prefix, 'Crossings') / rays:.1f} crossings per ray")


def duct_profile():
    prefixes = [find("T2r", "SW"), find("T2r", "TH_uncorrected", (16, 1, 32))]
    if None in prefixes:
        return
    figure, (top, bottom) = style.plt.subplots(
        2, 1, figsize=(8.5, 6.75), sharex=True,
        gridspec_kw={"height_ratios": [1.5, 1.0], "hspace": 0.12})
    s, exact, _ = lineout(prefixes[0])
    top.semilogy(s, exact, color=style.INK, linewidth=1.5, label="Exact", zorder=3)
    for prefix, label, color, line in zip(prefixes, ("SW", "TH without correction"),
                                          (style.BLUE, style.RED), ("--", ":")):
        phi = lineout(prefix)[2]
        top.semilogy(s, phi, color=color, linestyle=line, linewidth=1.5, label=label)
        bottom.semilogy(s, np.abs(phi / exact - 1.0), color=color, linestyle=line, linewidth=1.5)
    for axis in (top, bottom):
        axis.axvspan(0.0, SOURCE_REGION_END, color=style.SHADE, alpha=0.6, linewidth=0)
        for turn in (50.0, 80.0, 110.0):
            axis.axvline(turn, color=style.GRAY, linewidth=0.5, linestyle=(0, (1, 2)))
        axis.set_xlim(0.0, 150.0)
        axis.tick_params(which="minor", length=0)
    for position, text in ((27.5, "Leg 1 (+y)"), (65.0, "Leg 2 (+x)"), (95.0, "Leg 3 (+z)"),
                           (130.0, "Leg 4 (+y)")):
        bottom.text(position, 0.94, text, ha="center", va="top", fontsize=10.4,
                    transform=bottom.get_xaxis_transform())
    top.set_title("111,272 tetrahedra")
    top.set_ylabel(r"Uncollided scalar flux (cm$^{-2}$ s$^{-1}$)")
    top.legend(loc="upper right")
    bottom.set_ylim(1.0e-6, 3.0)
    bottom.set_ylabel("Absolute relative error")
    bottom.set_xlabel("Path length along the duct centerline (cm)")
    figure.align_ylabels()
    style.save(figure, "duct", "duct_profile")


def solver_scaling():
    """Speed-up of TH (corrected) against its time on one process with one thread."""
    figure, (left, right) = style.plt.subplots(1, 2, figsize=(8.65, 3.32), sharey=True,
                                               gridspec_kw={"wspace": 0.12})
    counts = (1, 2, 4, 8, 16, 32, 64)

    def curve(axis, problem, mesh, look, cells, by_threads=False):
        times = {}
        for count in counts:
            ranks, threads = (1, count) if by_threads else (count, 1)
            times[count] = output.solver_seconds(
                output.find(problem, f"{mesh}_TH", (ranks,), threads))
        if times[1] and sum(time is not None for time in times.values()) > 1:
            done = [count for count in counts if times[count]]
            axis.loglog(done, [times[1] / times[count] for count in done], color=look[0],
                        marker=look[1], linewidth=1.55, markersize=6, markeredgecolor="white",
                        markeredgewidth=0.8, label=f"{cells} cells")

    curve(left, "duct", "T2r", (style.BLUE, "o"), "Duct, 111,272")
    curve(left, "duct", "T2rr", (style.RED, "s"), "Duct, 890,176")
    curve(left, "chamber", "7", (style.GREEN, "D"), "Chamber, 1,019,148")
    curve(right, "duct", "T2r", (style.BLUE, "o"), "Duct, 111,272", by_threads=True)
    if not left.lines:
        return
    for axis, text in ((left, "MPI processes, one thread each"),
                       (right, "Threads on one MPI process")):
        axis.loglog([1, 64], [1, 64], color=style.GRAY, linewidth=0.9)
        axis.axvline(32, color=style.GRAY, linewidth=0.9, linestyle=(0, (1, 2)))
        axis.set_xlabel(text)
        axis.set_xticks(counts, [str(count) for count in counts])
        axis.set_yticks(counts, [str(count) for count in counts])
        axis.set_ylim(0.85, 76)
        axis.minorticks_off()
    left.set_ylabel("Solver speed-up")
    left.annotate("32 cores", (32, 1.1), textcoords="offset points", xytext=(-3, 0), ha="right",
                  fontsize=10.3, color=style.GRAY)
    left.legend(loc="upper left", borderaxespad=0.3, labelspacing=0.32, handlelength=2)
    style.save(figure, "duct", "solver_scaling")


if __name__ == "__main__":
    accuracy()
    times()
    searches()
    duct_profile()
    solver_scaling()
