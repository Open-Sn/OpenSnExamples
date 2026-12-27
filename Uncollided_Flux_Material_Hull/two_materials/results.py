#!/usr/bin/env python3
"""Prints the tracing time against the size of the material hull for the cube of two materials
and draws two_materials/figures/hull_tracing_time.png."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import opensn_output as output
import plot_style as style

CELLS = 6 * 24**3


def main():
    tracing = {}
    size = {}  # hull triangles per cell
    for b in (24, 12, 6, 3, 2, 1, 0):
        for method in ("TH", "TW"):
            prefix = output.find("two_materials", f"b{b}_{method}")
            if prefix:
                tracing[b, method] = output.log_value(prefix, "Ray tracing")
                if method == "TH":
                    size[b] = output.hull_triangles(prefix) / CELLS
    output.table("Cube of two materials: time spent tracing rays on one process",
                 ["cubes", "hull triangles per cell", "TH (s)", "TW (s)"],
                 [[f"{b} cm" if b else "at random", f"{size[b]:.3f}",
                   output.seconds(tracing[b, "TH"]),
                   output.seconds(tracing.get((b, "TW")))] for b in size])
    if not size:
        return

    figure, axis = style.plt.subplots(figsize=(6.55, 3.78))
    boards = [b for b in size if b > 0]
    axis.loglog([size[b] for b in boards], [tracing[b, "TH"] for b in boards], color=style.RED,
                linewidth=1.55, marker="o", markersize=6, markeredgecolor="white",
                markeredgewidth=0.7, label="TH, checkerboard")
    if 0 in size:
        axis.loglog(size[0], tracing[0, "TH"], color=style.RED, linestyle="none", marker="s",
                    markersize=7, markeredgewidth=1.3, markerfacecolor="none",
                    label="TH, random assignment")
    walk = sorted((size[b], tracing[b, "TW"]) for b in size if (b, "TW") in tracing)
    if walk:
        axis.loglog(*zip(*walk), color=style.GREEN, linewidth=1.65, linestyle=(0, (1, 1.5)),
                    marker="D", markersize=6, markeredgecolor="white", markeredgewidth=0.7,
                    label="TW")
    axis.set_xlabel("Hull triangles per cell")
    axis.set_ylabel("Ray-tracing time on one process (s)")
    axis.set_xlim(0.07, 1.28)
    axis.set_xticks([0.08, 0.125, 0.25, 0.5, 1], ["0.08", "0.125", "0.25", "0.5", "1"])
    axis.set_ylim(2.0, 330.0)
    ticks = [2, 5, 10, 20, 50, 100, 200]
    axis.set_yticks(ticks, [str(tick) for tick in ticks])
    axis.minorticks_off()
    axis.legend(loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=3, borderaxespad=0,
                handlelength=1.9, columnspacing=1.2)
    style.save(figure, "two_materials", "hull_tracing_time")


if __name__ == "__main__":
    main()
