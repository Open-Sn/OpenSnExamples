#!/usr/bin/env python3
"""Draws the data figures of the manuscript from the reduced data of the campaign.

usage: make_paper_figures.py [FIGURE ...] --commit HASH

Reads data/<set>_<commit>/ only, written by reduce_campaign.py, and writes figures/*.pdf
(and a PNG copy for quick viewing). Without arguments, draws every figure whose data exist.
The OpenSn commit is part of the names of the data folders (--commit).
"""

import argparse
import csv
import json
import os

import numpy as np

import style
from style import plt

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
FIGURES = os.path.join(REPO, "figures")


def read_csv(path):
    with open(path) as file:
        return list(csv.DictReader(file))


def column(rows, key):
    return np.array([float(row[key]) for row in rows])


def cube_convergence(data):
    """Relative L2 error of the homogeneous cube against the number of cells."""
    rows = read_csv(os.path.join(data["cube"], "convergence.csv"))
    figure, (left, right) = plt.subplots(1, 2, figsize=(style.DOUBLE, 2.9), sharey=True,
                                         gridspec_kw={"wspace": 0.06})

    def series(family, strategy):
        selected = [r for r in rows if r["family"] == family and r["strategy"] == strategy]
        return column(selected, "bulk_cells"), column(selected, "relative_l2_bulk"), selected

    for key in ("A", "C"):
        look = style.STRATEGY[key]
        cells, error, selected = series("pne", key)
        left.loglog(cells, error, color=look["color"], linestyle=look["linestyle"],
                    marker=look["marker"], markeredgecolor="white", markeredgewidth=0.7,
                    label=look["label"])
        if key == "A":
            published = column(selected, "published_relative_l2")
            left.loglog(cells, published, linestyle="none", marker="x", color=style.INK,
                        markersize=7, markeredgewidth=0.9, zorder=4,
                        label="published values of the sweep method")
    cells, error, _ = series("pne", "C")
    guide = error[-1] * (cells / cells[-1]) ** (-2.0 / 3.0) * 0.55
    left.loglog(cells, guide, color=style.AXIS, linewidth=0.6)
    left.annotate(r"$N^{-2/3}$", (cells[0], guide[0]), textcoords="offset points",
                  xytext=(6, -3), fontsize=7, color=style.MUTED)
    left.set_title("tetrahedra, meshes of the earlier paper")

    markers = {"hex": ("s", "hexahedra, uniform"), "hexg": ("D", "hexahedra, graded"),
               "prism": ("^", "prisms")}
    for family, (marker, name) in markers.items():
        for key in ("A", "C"):
            look = style.STRATEGY[key]
            cells, error, _ = series(family, key)
            right.loglog(cells, error, color=look["color"], linestyle=look["linestyle"],
                         marker=marker, markeredgecolor="white", markeredgewidth=0.7,
                         linewidth=1.0)
        right.plot([], [], linestyle="none", marker=marker, color=style.MUTED, label=name)
    cells, error, _ = series("hexg", "C")
    guide = error[-1] * (cells / cells[-1]) ** (-2.0 / 3.0) * 0.55
    right.loglog(cells, guide, color=style.AXIS, linewidth=0.6)
    right.annotate(r"$N^{-2/3}$", (cells[0], guide[0]), textcoords="offset points",
                   xytext=(6, -3), fontsize=7, color=style.MUTED)
    right.set_title("hexahedra and prisms")
    right.legend(loc="upper right", handlelength=1.0)

    for axis in (left, right):
        axis.set_xlabel(r"number of cells outside the near-source cube, $N$")
    left.set_ylabel(r"relative $L^2$ error outside the near-source cube")
    handles, labels = left.get_legend_handles_labels()
    figure.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.97), ncol=3)
    style.save(figure, os.path.join(FIGURES, "cube_convergence"))


LEGS = [50.0, 80.0, 110.0]


def dog_leg_cases(data):
    return json.load(open(os.path.join(data["dogleg"], "cases.json")))


def cells_label(cases, mesh):
    record = next(r for r in cases if r["mesh"] == mesh and "num_cells" in r)
    return f"{record['num_cells']:,} {record['cell_type']}"


def dogleg_lineout(data):
    """Flux along the centerline of the duct and its relative error, one figure per mesh."""
    cases = dog_leg_cases(data)
    for mesh in ("T1", "T2", "T3", "T3r", "K1", "K2", "P"):
        path = os.path.join(data["dogleg"], f"lineout_{mesh}.csv")
        if not os.path.exists(path):
            continue
        table = read_csv(path)
        s, exact = column(table, "s"), column(table, "exact")
        figure, (top, bottom) = plt.subplots(
            2, 1, figsize=(style.ONE_AND_HALF, 4.3), sharex=True,
            gridspec_kw={"height_ratios": [1.5, 1.0], "hspace": 0.07})
        top.semilogy(s, exact, color=style.INK, linewidth=0.9, label="exact", zorder=3)
        for key in ("A", "C"):
            if f"phi_{key}" not in table[0]:
                continue
            look = style.STRATEGY[key]
            phi = column(table, f"phi_{key}")
            top.semilogy(s, np.abs(phi), color=look["color"], linestyle=look["linestyle"],
                         label=look["label"])
            bottom.semilogy(s, np.abs(phi - exact) / exact, color=look["color"],
                            linestyle=look["linestyle"], linewidth=1.0)
        for axis in (top, bottom):
            axis.axvspan(0.0, 5.0, color=style.GRID, alpha=0.6, linewidth=0)
            for leg in LEGS:
                axis.axvline(leg, color=style.AXIS, linewidth=0.5, linestyle=(0, (1, 2)))
            axis.set_xlim(0.0, 150.0)
            axis.grid(True, which="major")
        top.set_ylabel(r"uncollided scalar flux (cm$^{-2}$ s$^{-1}$)")
        top.set_title(cells_label(cases, mesh))
        top.legend(loc="upper right")
        for position, name in zip([27.5, 65.0, 95.0, 130.0],
                                  ["leg 1 (+y)", "leg 2 (+x)", "leg 3 (+z)", "leg 4 (+y)"]):
            bottom.text(position, 0.94, name, ha="center", va="top", fontsize=6.5,
                        color=style.MUTED, transform=bottom.get_xaxis_transform())
        bottom.set_ylim(1.0e-6, 3.0)
        bottom.set_ylabel("relative error")
        bottom.set_xlabel("path length along the centerline of the duct (cm)")
        figure.align_ylabels()
        style.save(figure, os.path.join(FIGURES, f"dogleg_lineout_{mesh}"))


def dogleg_cell_errors(data):
    """Cumulative distribution of the cell-wise errors on a refinement sequence."""
    cases = dog_leg_cases(data)
    meshes = [m for m in ("T2", "T3", "T3r")
              if os.path.exists(os.path.join(data["dogleg"], f"cell_errors_{m}.csv"))]
    figure, axes = plt.subplots(1, len(meshes), figsize=(style.DOUBLE, 2.5), sharey=True,
                                gridspec_kw={"wspace": 0.06}, squeeze=False)
    axes = axes[0]
    for axis, mesh in zip(axes, meshes):
        table = read_csv(os.path.join(data["dogleg"], f"cell_errors_{mesh}.csv"))
        edges = np.append(column(table, "bin_low"), float(table[-1]["bin_high"]))
        for key in ("A", "C"):
            look = style.STRATEGY[key]
            counts = column(table, f"cells_{key}")
            fraction = np.concatenate([[0.0], np.cumsum(counts) / counts.sum()])
            axis.semilogx(edges, fraction, color=look["color"], linestyle=look["linestyle"],
                          label=look["label"])
            record = next(r for r in cases if r["mesh"] == mesh and r["strategy"] == key
                          and "cell_error_quantiles" in r)
            median = record["cell_error_quantiles"]["q50"]
            axis.plot([median], [0.5], marker=look["marker"], color=look["color"],
                      markeredgecolor="white", markeredgewidth=0.8, markersize=5.5, zorder=4)
            axis.annotate(f"{median:.1e}".replace("e-0", r"$\times10^{-") + "}$",
                          (median, 0.5), textcoords="offset points",
                          xytext=(5, -9) if key == "A" else (-5, 4),
                          ha="left" if key == "A" else "right", fontsize=6.5, color=style.INK)
        axis.set_xlim(1.0e-5, 2.0)
        axis.set_ylim(0.0, 1.0)
        axis.set_title(cells_label(cases, mesh))
        axis.set_xlabel(r"relative $L^2$ error of a cell")
    axes[0].set_ylabel("fraction of cells with a smaller error")
    handles, labels = axes[0].get_legend_handles_labels()
    figure.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.97), ncol=2)
    style.save(figure, os.path.join(FIGURES, "dogleg_cell_error_distribution"))


def dogleg_convergence(data):
    """Relative L2 error against the mesh size along the two refinement sequences."""
    rows = read_csv(os.path.join(data["dogleg"], "convergence.csv"))
    regions = [("outside_source_region", "outside the source region"), ("duct", "duct"),
               ("shield", "shield")]
    figure, axes = plt.subplots(1, 3, figsize=(style.DOUBLE, 2.7), sharex=True, sharey=True,
                                gridspec_kw={"wspace": 0.06})
    # The two meshes of the earlier paper (family K) are in the supplementary material only.
    family_marker = {"T1": "^", "T2": "o"}
    for axis, (region, title) in zip(axes, regions):
        for key in ("A", "C"):
            look = style.STRATEGY[key]
            for family, marker in family_marker.items():
                selected = [r for r in rows if r["strategy"] == key and r["region"] == region
                            and r["family"] == family]
                if not selected:
                    continue
                h, error = column(selected, "mean_edge_cm"), column(selected, "relative_l2")
                nested = family != "K"
                axis.loglog(h, error, color=look["color"],
                            linestyle=look["linestyle"] if nested else "none", marker=marker,
                            markeredgecolor="white" if nested else look["color"],
                            markeredgewidth=0.7 if nested else 1.0, linewidth=1.0)
                if nested and len(selected) > 1 and family == "T2":
                    # Observed order between the two finest meshes of the longer sequence.
                    order = float(selected[-1]["order_from_previous_mesh"])
                    middle = np.sqrt(h[-1] * h[-2]), np.sqrt(error[-1] * error[-2])
                    axis.annotate(f"{order:.2f}", middle, textcoords="offset points",
                                  xytext=(-4, 4) if key == "A" else (4, -9),
                                  ha="right" if key == "A" else "left", fontsize=6.5)
        axis.set_title(title)
        axis.set_xlabel(r"mean edge length $h$ (cm)")
        axis.set_xticks([1.5, 2, 3, 4, 6, 8], labels=["1.5", "2", "3", "4", "6", "8"])
        axis.set_xticks([], minor=True)
        axis.set_xlim(1.15, 9.5)
    axes[0].set_ylabel(r"relative $L^2$ error")
    for key in ("A", "C"):
        look = style.STRATEGY[key]
        axes[0].plot([], [], color=look["color"], linestyle=look["linestyle"], label=look["label"])
    names = {"T1": "sequence from 4,826 cells", "T2": "sequence from 13,909 cells"}
    for family, marker in family_marker.items():
        axes[0].plot([], [], linestyle="none", marker=marker, color=style.MUTED,
                     label=names[family])
    handles, labels = axes[0].get_legend_handles_labels()
    figure.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.97), ncol=2)
    style.save(figure, os.path.join(FIGURES, "dogleg_convergence"))


def dogleg_alpha(data):
    """Size of the conservation correction against the distance from the source."""
    cases = dog_leg_cases(data)
    meshes = [m for m in ("T3", "T3r")
              if os.path.exists(os.path.join(data["dogleg"], f"alpha_{m}.csv"))]
    figure, axes = plt.subplots(1, len(meshes), figsize=(style.DOUBLE * 0.5 * len(meshes), 2.7),
                                sharey=True, gridspec_kw={"wspace": 0.06}, squeeze=False)
    dark = style.ORANGE_RAMP[2]
    for axis, mesh in zip(axes[0], meshes):
        table = read_csv(os.path.join(data["dogleg"], f"alpha_{mesh}.csv"))
        r = 0.5 * (column(table, "r_low") + column(table, "r_high"))
        axis.fill_between(r, column(table, "q10"), column(table, "q90"),
                          color=style.ORANGE_RAMP[0], alpha=0.55, linewidth=0,
                          label="10% to 90% of the cells")
        axis.semilogy(r, column(table, "q50"), color=dark, label="median")
        axis.semilogy(r, column(table, "q99"), color=dark, linestyle=(0, (4, 1.5)),
                      linewidth=0.9, label="99th percentile")
        axis.semilogy(r, column(table, "max"), color=dark, linestyle="none", marker="v",
                      markersize=3.2, label="largest")
        axis.set_xlim(0.0, 130.0)
        axis.set_ylim(1.0e-8, 1.0e-1)
        axis.set_xlabel("distance of the cell from the source (cm)")
        axis.set_title(cells_label(cases, mesh))
    axes[0][0].set_ylabel(r"$|\alpha - 1|$")
    axes[0][-1].legend(loc="lower right", fontsize=6.5, ncol=2, columnspacing=1.0,
                       handlelength=2.0)
    style.save(figure, os.path.join(FIGURES, "dogleg_alpha_distance"))


def blocks_cost(data):
    """Ray-tracing time against the size of the material hull, cube of two materials."""
    rows = read_csv(os.path.join(data["blocks"], "blocks.csv"))
    figure, axis = plt.subplots(figsize=(style.SINGLE, 2.8))
    hull = [r for r in rows if r["strategy"] == "C" and r["ranks"] == "1"]
    look = style.STRATEGY["C"]
    # The checkerboards as one line; the material drawn at random for each cell apart, since
    # its hull has nearly the triangles of the finest checkerboard and another shape.
    boards = [r for r in hull if r["cubes_side_cm"] != "0"]
    x = column(boards, "hull_triangles_per_cell")
    order = np.argsort(x)
    axis.loglog(x[order], column(boards, "ray_tracing_seconds")[order], color=look["color"],
                marker=look["marker"], markeredgecolor="white", markeredgewidth=0.7,
                label="trace-hull (TH), checkerboards")
    random = [r for r in hull if r["cubes_side_cm"] == "0"]
    axis.loglog(column(random, "hull_triangles_per_cell"), column(random, "ray_tracing_seconds"),
                color=look["color"], linestyle="none", marker=look["marker"],
                markerfacecolor="white", markeredgewidth=0.9,
                label="trace-hull (TH), material at random")
    walk = [r for r in rows if r["strategy"] == "W"]
    if walk:
        # The cell walk has no hull: its points are placed at the hull size of the same mesh.
        by_side = {r["cubes_side_cm"]: float(r["hull_triangles_per_cell"]) for r in hull}
        xw = np.array([by_side[r["cubes_side_cm"]] for r in walk])
        order = np.argsort(xw)
        axis.loglog(xw[order], column(walk, "ray_tracing_seconds")[order], color=style.AQUA,
                    linestyle=(0, (1, 1.5)), marker="D", markeredgecolor="white",
                    markeredgewidth=0.7, label="trace-walk (TW)")
    axis.set_xlabel("triangles of the material hull per cell")
    axis.set_ylabel("ray-tracing time on one process (s)")
    axis.set_xticks([0.25, 0.5, 1, 2, 3], ["0.25", "0.5", "1", "2", "3"])
    axis.minorticks_off()
    axis.set_ylim(2.0, 200.0)
    axis.legend(loc="upper left", fontsize=6.5)
    style.save(figure, os.path.join(FIGURES, "blocks_cost"))


def kobayashi3_points(data):
    """Error at the benchmark points against the number of directions."""
    cases = json.load(open(os.path.join(data["kobayashi3"], "cases.json")))
    figure, axis = plt.subplots(figsize=(style.SINGLE, 2.8))
    series = [("sn", None, style.MAGENTA, "^", (0, (1, 1.5)),
               "discrete ordinates alone"),
              # The curve of strategy A is not drawn: it lies under that of C (see the table).
              ("collided", "C", style.ORANGE, "o", "-",
               "with the uncollided flux (TH; SW coincides)")]
    for mode, strategy, color, marker, linestyle, label in series:
        selected = sorted((r for r in cases if r["mode"] == mode
                           and r.get("strategy") == strategy), key=lambda r: r["directions"])
        if not selected:
            continue
        axis.loglog([r["directions"] for r in selected],
                    [r["max_relative_error"] for r in selected], color=color, marker=marker,
                    linestyle=linestyle, markeredgecolor="white", markeredgewidth=0.7,
                    label=label)
    axis.set_xlabel("number of directions")
    axis.set_ylabel("largest relative error at the benchmark points")
    axis.legend(loc="upper right", fontsize=6.5)
    style.save(figure, os.path.join(FIGURES, "kobayashi3_points"))


def chamber_lines(data):
    """Flux along three lines of the target chamber: finest uniform and finest refined mesh."""
    for meshes in (("h5", "h7", "h10"), ("h10p2", "h10p3", "h10p5")):
        found = [m for m in meshes
                 if os.path.exists(os.path.join(data["chamber"], f"lines_{m}.csv"))]
        if found:
            chamber_lines_of(data, found[0])


def chamber_lines_of(data, mesh):
    table = read_csv(os.path.join(data["chamber"], f"lines_{mesh}.csv"))
    cases = json.load(open(os.path.join(data["chamber"], "cases.json")))
    cells = next(r["cells"] for r in cases if r["mesh"] == mesh)
    panels = [("port", "along the axis of a port", "distance from the source (cm)"),
              ("shield", "along a radius through the shield", "distance from the source (cm)"),
              ("arc", "across the beam of a port, 650 cm from the source",
               "angle to the axis of the port (degrees)")]
    figure, axes = plt.subplots(1, 3, figsize=(style.DOUBLE, 2.6), gridspec_kw={"wspace": 0.3})
    for axis, (name, title, xlabel) in zip(axes, panels):
        rows = [r for r in table if r["line"] == name]
        x = column(rows, "abscissa")
        axis.semilogy(x, column(rows, "exact"), color=style.INK, linewidth=0.9, label="exact",
                      zorder=3)
        for key in ("A", "C"):
            if f"phi_{key}" in rows[0]:
                look = style.STRATEGY[key]
                axis.semilogy(x, np.abs(column(rows, f"phi_{key}")), color=look["color"],
                              linestyle=look["linestyle"], label=look["label"])
        if name != "arc":
            for radius in (500.0, 510.0, 550.0):
                axis.axvline(radius, color=style.AXIS, linewidth=0.5, linestyle=(0, (1, 2)))
        axis.set_title(title)
        axis.set_xlabel(xlabel)
    axes[0].set_ylabel(r"uncollided scalar flux (cm$^{-2}$ s$^{-1}$)")
    handles, labels = axes[0].get_legend_handles_labels()
    figure.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.97), ncol=3,
                  title=f"{cells:,} tetrahedra")
    style.save(figure, os.path.join(FIGURES, f"chamber_lines_{mesh}"))


def chamber_convergence(data):
    """Error in the air outside the shield against the number of cells, two mesh families."""
    cases = json.load(open(os.path.join(data["chamber"], "cases.json")))
    families = [("uniform in the wall, shield and ports", ("h10", "h7", "h5"), "-", None),
                ("10 cm, refined along the beam edges", ("h10", "h10p5", "h10p3", "h10p2"),
                 (0, (4, 1.5)), "white"),
                ("5 cm, refined along the beam edges", ("h5", "h5p2"), (0, (1, 1.2)), "white")]
    panels = [("air", "all cells of the air"),
              ("air_not_cut", "cells of the air not cut by a beam edge")]
    figure, axes = plt.subplots(1, 2, figsize=(style.DOUBLE, 2.9), sharey=True,
                                gridspec_kw={"wspace": 0.06})

    def draw(axis, selected, values, color, marker, linestyle, face):
        axis.loglog([r["cells"] for r in selected], values, color=color, linestyle=linestyle,
                    marker=marker, markerfacecolor=face or color,
                    markeredgecolor="white" if face is None else color, markeredgewidth=0.7)

    for axis, (region, title) in zip(axes, panels):
        for name, meshes, linestyle, face in families:
            for key in ("A", "C"):
                look = style.STRATEGY[key]
                selected = [next((r for r in cases if r["mesh"] == m and r["strategy"] == key),
                                 None) for m in meshes]
                selected = [r for r in selected if r]
                if len(selected) < 2:
                    continue
                draw(axis, selected, [r["regions"][region]["relative_l2"] for r in selected],
                     look["color"], look["marker"], linestyle, face)
            if region == "air_not_cut":  # in all the air the two curves of TH coincide
                selected = [next((r for r in cases if r["mesh"] == m and r["strategy"] == "U"),
                                 None) for m in meshes]
                selected = [r for r in selected if r]
                if len(selected) >= 2:
                    draw(axis, selected, [r["regions"][region]["relative_l2"] for r in selected],
                         style.AQUA, "D", linestyle, face)
        axis.set_title(title)
        axis.set_xlabel("number of cells (millions)")
        # Labels at chosen values only: the minor labels of a log axis overlap here.
        ticks = [0.5e6, 1e6, 2e6, 5e6]
        axis.set_xticks(ticks)
        axis.set_xticklabels([f"{t / 1e6:g}" for t in ticks])
        axis.xaxis.set_minor_formatter(plt.NullFormatter())
    axes[0].set_ylabel(r"relative $L^2$ error")
    handles = [plt.Line2D([], [], color=style.STRATEGY[k]["color"],
                          marker=style.STRATEGY[k]["marker"], markeredgecolor="white",
                          label=label)
               for k, label in (("A", "SW"), ("C", "TH"))]
    handles.append(plt.Line2D([], [], color=style.AQUA, marker="D", markeredgecolor="white",
                              label="TH without the conservation correction"))
    handles += [plt.Line2D([], [], color=style.MUTED, linestyle=linestyle, label=name)
                for name, _, linestyle, _ in families]
    figure.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.97), ncol=3,
                  fontsize=6.5)
    style.save(figure, os.path.join(FIGURES, "chamber_convergence"))


# ----------------------------------------------------------------------------------------
# Cost. Only cases that met the timing rule are drawn.

TETRAHEDRAL_MESHES = ("T1", "T2", "T1r", "T3", "T1rr", "T3r")
PHASES = [("material_hull", "material hull"), ("cell_ordering", "cell ordering"),
          ("ray_tracing", "ray tracing"), ("conservation_correction", "conservation correction"),
          ("bulk_sweep", "bulk sweep"), ("balance_and_moments", "balance and moments")]
PHASE_COLORS = [style.GREEN, style.MAGENTA, style.ORANGE, style.YELLOW, style.BLUE, style.AXIS]


def timed(rows, **criteria):
    """Rows of a times.csv that met the timing rule and match the criteria."""
    return [r for r in rows if r["timing_rule_met"] == "yes"
            and all(r[k] == str(v) for k, v in criteria.items())]


def dogleg_times(data):
    """One-group cases of the dog-leg (the multigroup set has its own table)."""
    return [r for r in read_csv(os.path.join(data["dogleg"], "times.csv"))
            if r["groups"] == "1" and r["set"] != "multigroup"]


def dogleg_cost(data):
    """Solver time against the number of cells, tetrahedral meshes of the dog-leg."""
    rows = dogleg_times(data)
    series = [("A", 1, style.BLUE, (0, (4, 1.5)), "s", style.BLUE, "SW, 1 process"),
              ("W", 1, style.AQUA, (0, (1, 1.5)), "D", style.AQUA,
               "TW, 1 process"),
              ("C", 1, style.ORANGE, "-", "o", style.ORANGE,
               "TH, 1 process"),
              ("C", 16, style.ORANGE, (0, (4, 1.5)), "o", "white", "TH, 16 processes")]
    figure, axis = plt.subplots(figsize=(style.SINGLE, 3.0))
    drawn = False
    for strategy, ranks, color, linestyle, marker, face, label in series:
        selected = [r for r in timed(rows, strategy=strategy, ranks=ranks, threads=1)
                    if r["mesh"] in TETRAHEDRAL_MESHES]
        if not selected:
            continue
        selected.sort(key=lambda r: int(r["cells"]))
        axis.loglog(column(selected, "cells"), column(selected, "solver_seconds"), color=color,
                    linestyle=linestyle, marker=marker, markerfacecolor=face,
                    markeredgecolor="white" if face != "white" else color,
                    markeredgewidth=0.7, label=label)
        drawn = True
    if not drawn:
        plt.close(figure)
        return print("skipped dogleg_cost: no case met the timing rule")
    cells = np.array([5.0e3, 9.0e5])
    for power, text in ((1.0, r"$N$"), (4.0 / 3.0, r"$N^{4/3}$")):
        guide = 0.02 * (cells / cells[0]) ** power
        axis.loglog(cells, guide, color=style.AXIS, linewidth=0.6)
        axis.annotate(text, (cells[-1], guide[-1]), textcoords="offset points", xytext=(3, -2),
                      fontsize=7, color=style.MUTED)
    axis.set_xlabel("number of cells")
    axis.set_ylabel("solver time (s)")
    axis.set_ylim(None, 3.0e4)
    axis.legend(loc="upper left", fontsize=6.5)
    style.save(figure, os.path.join(FIGURES, "dogleg_cost"))


def dogleg_phases(data, mesh="T3"):
    """Solver time by phase on one mesh of the dog-leg, one rank."""
    rows = dogleg_times(data)
    # Without the cell walk for every cell (W), whose time would hide the others.
    bars = [(k, timed(rows, mesh=mesh, strategy=k, ranks=1, threads=1)) for k in "ABC"]
    bars = [(k, found[0]) for k, found in bars if found]
    if not bars:
        return print("skipped dogleg_phases: no case met the timing rule")
    figure, axis = plt.subplots(figsize=(style.SINGLE, 0.45 * len(bars) + 1.3))
    for n, (strategy, row) in enumerate(bars):
        left = 0.0
        for (key, label), color in zip(PHASES, PHASE_COLORS):
            value = float(row[key])
            axis.barh(n, value, left=left, height=0.62, color=color, edgecolor="white",
                      linewidth=0.8, label=label if n == 0 else None)
            left += value
        axis.annotate(f"{float(row['solver_seconds']):.1f} s", (left, n),
                      textcoords="offset points", xytext=(4, 0), va="center", fontsize=7.5)
    axis.set_yticks(range(len(bars)), [k for k, _ in bars])
    axis.invert_yaxis()
    axis.grid(axis="y", visible=False)
    axis.set_xlabel(f"time on one process (s), {int(bars[0][1]['cells']):,} tetrahedra")
    axis.set_xlim(0.0, 1.14 * max(float(r["solver_seconds"]) for _, r in bars))
    axis.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, fontsize=6.5)
    style.save(figure, os.path.join(FIGURES, "dogleg_phases"))


def scaling(data):
    """Speed-up of strategy C with ranks (three problems) and with threads (one)."""
    rows = dogleg_times(data)
    chamber = os.path.join(data["chamber"], "times.csv")
    chamber = read_csv(chamber) if os.path.exists(chamber) else []
    problems = [("dog-leg, {:,} cells", timed(rows, mesh="T3", strategy="C", threads=1),
                 style.ORANGE_RAMP[0], "o"),
                ("dog-leg, {:,} cells", timed(rows, mesh="T3r", strategy="C", threads=1),
                 style.ORANGE_RAMP[1], "s"),
                ("target chamber, {:,} cells", timed(chamber, mesh="h7", strategy="C", threads=1),
                 style.ORANGE_RAMP[2], "D")]
    figure, (left, right) = plt.subplots(1, 2, figsize=(style.DOUBLE, 2.9), sharey=True,
                                         gridspec_kw={"wspace": 0.06})
    drawn = False
    for label, selected, color, marker in problems:
        base = [r for r in selected if r["ranks"] == "1"]
        if not base or len(selected) < 2:
            continue
        selected.sort(key=lambda r: int(r["ranks"]))
        speedup = float(base[0]["solver_seconds"]) / column(selected, "solver_seconds")
        left.loglog(column(selected, "ranks"), speedup, color=color, marker=marker,
                    markeredgecolor="white", markeredgewidth=0.7,
                    label=label.format(int(base[0]["cells"])))
        drawn = True
    threads = timed(rows, mesh="T3", strategy="C", ranks=1)
    base = [r for r in threads if r["threads"] == "1"]
    if base and len(threads) > 1:
        threads.sort(key=lambda r: int(r["threads"]))
        right.loglog(column(threads, "threads"),
                     float(base[0]["solver_seconds"]) / column(threads, "solver_seconds"),
                     color=style.ORANGE_RAMP[0], marker="o", markeredgecolor="white",
                     markeredgewidth=0.7)
        drawn = True
    if not drawn:
        plt.close(figure)
        return print("skipped scaling: no case met the timing rule")
    for axis, name in ((left, "processes, one thread each"), (right, "threads on one process")):
        axis.loglog([1, 64], [1, 64], color=style.AXIS, linewidth=0.6)
        axis.axvline(32, color=style.AXIS, linewidth=0.5, linestyle=(0, (1, 2)))
        axis.set_xlabel(name)
        axis.set_xticks([1, 2, 4, 8, 16, 32, 64], ["1", "2", "4", "8", "16", "32", "64"])
        axis.minorticks_off()
    left.set_yticks([1, 2, 4, 8, 16, 32, 64], ["1", "2", "4", "8", "16", "32", "64"])
    left.set_ylabel("speed-up of the solver")
    left.annotate("32 cores", (32, 1.1), textcoords="offset points", xytext=(-3, 0),
                  ha="right", fontsize=7, color=style.MUTED)
    left.legend(loc="upper left", fontsize=6.5)
    style.save(figure, os.path.join(FIGURES, "scaling"))


SEGMENT = {"color": style.ORANGE, "linestyle": "-", "marker": "o",
           "label": "search by path"}
DIRECTIONS = {"color": style.GREEN, "linestyle": (0, (4, 1.5)), "marker": "^",
              "label": "search by direction, $n = 128$"}


def search_times(data):
    return read_csv(os.path.join(data["search"], "times.csv"))


def search_bins(data):
    """Ray-tracing time of source_directions against the number of bins, one rank."""
    rows = [r for r in timed(search_times(data), set="search_dogleg", ranks=1, threads=1)]
    figure, axis = plt.subplots(figsize=(style.SINGLE, 2.7))
    meshes = [("T1", "4,826 tetrahedra", style.ORANGE_RAMP[0], "o"),
              ("T2", "13,909 tetrahedra", style.ORANGE_RAMP[1], "s"),
              ("T3", "111,272 tetrahedra", style.ORANGE_RAMP[2], "D"),
              ("P", "9,024 polyhedra", style.BLUE, "v")]
    for mesh, label, color, marker in meshes:
        of_mesh = {r["search"]: float(r["ray_tracing"]) for r in rows
                   if r["problem"] == f"{mesh}_C"}
        bins = sorted(int(k[2:]) for k in of_mesh if k.startswith("sd"))
        if "segment" not in of_mesh or len(bins) < 2:
            continue
        axis.plot(bins, [of_mesh[f"sd{b}"] / of_mesh["segment"] for b in bins], color=color,
                  marker=marker, markeredgecolor="white", markeredgewidth=0.7, label=label)
    axis.set_xscale("log", base=2)
    axis.set_xticks([64, 128, 256, 512], ["64", "128", "256", "512"])
    axis.minorticks_off()
    axis.set_ylim(0.0, 0.6)
    axis.set_xlabel("bins along each side of a cube face")
    axis.set_ylabel("ray-tracing time relative to the search by path")
    axis.legend(loc="lower left", fontsize=6.5, ncol=2)
    style.save(figure, os.path.join(FIGURES, "search_bins"))


def search_scaling(data):
    """Solver time of the two searches against ranks and against threads, mesh T3."""
    rows = timed(search_times(data), problem="T3_C")
    figure, (left, right) = plt.subplots(1, 2, figsize=(style.DOUBLE, 2.9), sharey=True,
                                         gridspec_kw={"wspace": 0.06})
    for axis, vary, fixed, name in ((left, "ranks", "threads", "processes, one thread each"),
                                    (right, "threads", "ranks", "threads on one process")):
        for search, look in (("segment", SEGMENT), ("sd128", DIRECTIONS)):
            selected = sorted((r for r in rows if r["search"] == search and r[fixed] == "1"),
                              key=lambda r: int(r[vary]))
            axis.loglog(column(selected, vary), column(selected, "solver_seconds"),
                        color=look["color"], linestyle=look["linestyle"], marker=look["marker"],
                        markeredgecolor="white", markeredgewidth=0.7, label=look["label"])
        one = [r for r in rows if r["search"] == "segment" and r["ranks"] == r["threads"] == "1"]
        cores = np.array([1.0, 32.0])
        axis.loglog(cores, float(one[0]["solver_seconds"]) / cores, color=style.AXIS,
                    linewidth=0.6)
        axis.set_xlabel(name)
        axis.set_xticks([1, 2, 4, 8, 16, 32], ["1", "2", "4", "8", "16", "32"])
        axis.minorticks_off()
    left.set_ylabel("solver time (s), 111,272 tetrahedra")
    left.legend(loc="lower left", fontsize=6.5)
    style.save(figure, os.path.join(FIGURES, "search_scaling"))


def search_cells(data):
    """Work of the two searches by position of the cell: distance to the source, and angle
    between the direction to the cell and the nearest boundary plane through the source."""
    path = os.path.join(data["search_counts"], "cells_by_position_corner_xfine_np1_nt1.csv")
    if not os.path.exists(path):
        print(f"skipped search_cells: no {os.path.relpath(path, REPO)}")
        return
    rows = read_csv(path)
    figure, (left, right) = plt.subplots(1, 2, figsize=(style.DOUBLE, 2.9), sharey=True,
                                         gridspec_kw={"wspace": 0.06})
    for axis, start, name in (
            (left, "distance", "distance from the source to the cell (cm)"),
            (right, "angle", "angle to the nearest boundary plane through the source (degrees)")):
        groups = [r for r in rows if r["grouping"].startswith(start)]
        x = np.arange(len(groups))
        for key, look in (("segment", SEGMENT), ("source_directions_128", DIRECTIONS)):
            axis.plot(x, column(groups, f"{key}: bound tests per path"), color=look["color"],
                      linestyle=look["linestyle"], marker=look["marker"],
                      markeredgecolor="white", markeredgewidth=0.7, label=look["label"])
        axis.set_xticks(x, [r["group"].replace(" to ", "\u2013") for r in groups], fontsize=6.5)
        axis.set_xlabel(name)
    # The two panels share the axis: its range must hold the largest value of either.
    top = max(max(column(rows, f"{key}: bound tests per path"))
              for key in ("segment", "source_directions_128"))
    left.set_ylim(0.0, 1.05 * top)
    left.set_ylabel("bound tests per path")
    left.legend(loc="upper left", fontsize=6.5)
    style.save(figure, os.path.join(FIGURES, "search_cells"))


FIGURES_BY_SET = {
    "search_bins": ("search", search_bins),
    "search_scaling": ("search", search_scaling),
    "search_cells": ("search_counts", search_cells),
    "blocks_cost": ("blocks", blocks_cost),
    "kobayashi3_points": ("kobayashi3", kobayashi3_points),
    "chamber_lines": ("chamber", chamber_lines),
    "chamber_convergence": ("chamber", chamber_convergence),
    "cube_convergence": ("cube", cube_convergence),
    "dogleg_lineout": ("dogleg", dogleg_lineout),
    "dogleg_cell_errors": ("dogleg", dogleg_cell_errors),
    "dogleg_convergence": ("dogleg", dogleg_convergence),
    "dogleg_alpha": ("dogleg", dogleg_alpha),
    "dogleg_cost": ("dogleg", dogleg_cost),
    "dogleg_phases": ("dogleg", dogleg_phases),
    "scaling": ("dogleg", scaling),
}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("figures", nargs="*")
    parser.add_argument("--commit", required=True, help="first nine characters of the OpenSn "
                        "commit in the names of the folders of data/")
    parser.add_argument("--search-commit", help="the commit of the search data "
                        "(default: --commit)")
    parser.add_argument("--cube-commit",
                        help="the commit of the cube data (default: --commit)")
    parser.add_argument("--out", help="folder that receives the files (default: figures/)")
    args = parser.parse_args()
    args.search_commit = args.search_commit or args.commit
    args.cube_commit = args.cube_commit or args.commit
    if args.out:
        global FIGURES
        FIGURES = os.path.abspath(args.out)
    os.makedirs(FIGURES, exist_ok=True)
    style.apply()
    data = {name: os.path.join(REPO, "data", f"{name}_{args.commit}")
            for name in ("dogleg", "blocks", "kobayashi3", "chamber")}
    data["cube"] = os.path.join(REPO, "data", f"cube_{args.cube_commit}")
    data.update({name: os.path.join(REPO, "data", f"{name}_{args.search_commit}")
                 for name in ("search", "search_counts")})
    for name in args.figures or FIGURES_BY_SET:
        needed, draw = FIGURES_BY_SET[name]
        if os.path.exists(os.path.join(data[needed], "meta.json")) or needed == "search_counts":
            draw(data)
        else:
            print(f"skipped {name}: no data in {os.path.relpath(data[needed], REPO)}")


if __name__ == "__main__":
    main()
