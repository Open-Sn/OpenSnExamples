#!/usr/bin/env python3
"""Prints the results of Kobayashi problem 3 and draws its figures.

Tables: case i (no scattering), case ii (scattering ratio 0.5) and the number of point sources.
Figures (kobayashi3/figures): kobayashi3_profiles.png, the flux of case ii along the three lines of
the benchmark, and source_quadrature_error.png, the error of case i against the number of point
sources.
"""

import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "common"), os.path.join(HERE, "..", "duct")]
import opensn_output as output
import plot_style as style
from geometry import DUCT, SIGMA_DUCT, SIGMA_SHIELD, length_in_box

# Table 4 of NEA/NSC/DOC(2000)4: point (cm), exact flux of case i, Monte Carlo (GMVP) flux of
# case ii and its fractional standard deviation (%).
BENCHMARK = np.array([
    (5, 5, 5, 5.95659e0, 8.61578e0, 0.044),
    (5, 15, 5, 1.37185e0, 2.16130e0, 0.010),
    (5, 25, 5, 5.00871e-1, 8.93784e-1, 0.008),
    (5, 35, 5, 2.52429e-1, 4.78052e-1, 0.008),
    (5, 45, 5, 1.50260e-1, 2.89424e-1, 0.009),
    (5, 55, 5, 9.91726e-2, 1.92698e-1, 0.010),
    (5, 65, 5, 4.22623e-2, 1.04982e-1, 0.077),
    (5, 75, 5, 1.14703e-2, 3.37544e-2, 0.107),
    (5, 85, 5, 3.24662e-3, 1.08158e-2, 0.163),
    (5, 95, 5, 9.48324e-4, 3.39632e-3, 0.275),
    (15, 55, 5, 2.45041e-2, 6.72147e-2, 0.019),
    (25, 55, 5, 4.54477e-3, 2.21799e-2, 0.028),
    (35, 55, 5, 1.42960e-3, 9.90646e-3, 0.033),
    (45, 55, 5, 2.64846e-4, 3.39066e-3, 0.195),
    (55, 55, 5, 9.14210e-5, 1.05629e-3, 0.327),
    (5, 95, 35, 3.27058e-5, 3.44804e-4, 0.793),
    (15, 95, 35, 2.68415e-5, 2.91825e-4, 0.659),
    (25, 95, 35, 1.70019e-5, 2.05793e-4, 0.529),
    (35, 95, 35, 3.37981e-5, 2.62086e-4, 0.075),
    (45, 95, 35, 6.04893e-6, 1.05367e-4, 0.402),
    (55, 95, 35, 3.36460e-6, 4.44962e-5, 0.440),
])
POINTS, CASE_I, CASE_II, DEVIATION = (BENCHMARK[:, :3], *BENCHMARK[:, 3:].T)
# Lines of the benchmark: title, axis, label, abscissae of the samples of kobayashi3.py, and the
# numbers of the points of the table that lie on the line.
LINES = {
    "3A": (r"3A    $x=z=5$ cm", 1, r"$y$ (cm)", 0.25 + 0.5 * np.arange(200), range(10)),
    "3B": (r"3B    $y=55$, $z=5$ cm", 0, r"$x$ (cm)", 0.25 + 0.5 * np.arange(120),
           (5, 10, 11, 12, 13, 14)),
    "3C": (r"3C    $y=95$, $z=35$ cm", 0, r"$x$ (cm)", 0.25 + 0.5 * np.arange(120),
           range(15, 21)),
}
QUADRATURES = ("4x8", "8x16", "16x32", "24x96")


def flux(name, sweep=False):
    """Samples of a case (points, 3A, 3B, 3C), or None; SW runs on one process, 32 threads."""
    prefix = output.find("kobayashi3", name, (1,) if sweep else (32,), 32 if sweep else 1)
    if prefix is None:
        return None
    with open(prefix + ".json") as file:
        samples = {key: np.array(value) for key, value in json.load(file).items()
                   if key in ("points", *LINES)}
    samples["seconds"] = output.solver_seconds(prefix)
    return samples


def largest(samples, reference):
    """Largest relative error (%) at the 20 points outside the source, or None."""
    return samples and 100.0 * np.max(np.abs(samples["points"] / reference - 1.0)[1:])


def text(value, form=".1f"):
    return None if value is None else format(value, form)


def case_i():
    rows = []
    for label, sweep, hull in (("8 points", "SW_n2", "TH_uncorrected_n2"),
                               ("512 points", "SW_n8", "TH_uncorrected_n8"),
                               ("volumetric", None, "TH_volume")):
        sw, th = sweep and flux(f"T2r_{sweep}", True), flux(f"T2r_{hull}")
        rows.append([label, text(largest(sw, CASE_I)), text(largest(th, CASE_I)),
                     text(th and 100.0 * (th["points"][0] / CASE_I[0] - 1.0), "+.1f"),
                     text(sw and sw["seconds"], ".0f"), text(th and th["seconds"])])
    output.table("Kobayashi problem 3, case i, mesh T2r: largest error (%) at the 20 points "
                 "outside the source, error (%) at the center of the source, and wall time (s)",
                 ["source", "SW", "TH", "center, TH", "time, SW", "time, TH"], rows)


def case_ii():
    rows = []
    for quadrature in QUADRATURES:
        polar, azimuthal = map(int, quadrature.split("x"))
        names = [f"SN_{quadrature}"] + [f"TH_{source}_collided_{quadrature}"
                                        for source in ("n2", "n8", "volume")]
        rows.append([f"{polar * azimuthal:,}"]
                    + [text(largest(flux(f"T2r_{name}"), CASE_II)) for name in names])
    output.table("Kobayashi problem 3, case ii, mesh T2r: largest difference (%) from the Monte "
                 "Carlo values at the 20 points outside the source",
                 ["directions", "SN alone", "TH, 8 points", "TH, 512 points", "TH, volumetric"],
                 rows)


def profiles():
    """Case ii on T2r along the three lines, and differences from the Monte Carlo values."""
    volume, finest = flux("T2r_TH_volume"), flux("T2r_TH_volume_collided_24x96")
    curves = [  # samples, label, color, line style, marker of the differences
        (volume, "Uncollided", style.GRAY, ":", None),
        (flux("T2r_TH_volume_collided_16x32"), "TH volumetric, 512", style.BLUE, (0, (4, 2)), "v"),
        (finest, "TH volumetric, 2,304", style.BLUE, "-", "v"),
        (flux("T2r_TH_n8_collided_24x96"), "TH (512 pts), 2,304", style.RED, "-", "o"),
        (flux("T2r_SN_16x32"), r"$S_N$ alone, 512", style.GREEN, (0, (4, 2)), "^"),
        (flux("T2r_SN_24x96"), r"$S_N$ alone, 2,304", style.GREEN, "-", "^"),
        (volume and finest and {line: finest[line] - volume[line] for line in LINES},
         "Collided, 2,304", style.GRAY, (0, (5, 2, 1, 2)), None),
    ]
    if any(samples is None for samples, *_ in curves):
        return
    figure = style.plt.figure(figsize=(8.5, 11))
    grid = figure.add_gridspec(3, 2, left=0.139, right=0.947, bottom=0.246, top=0.85, hspace=0.58,
                               wspace=0.36, width_ratios=[1.14, 1])
    flux_limits = ((2.8e-4, 19.0), (3.5e-5, 0.34), (2.5e-6, 4.6e-4))
    difference_limits = ((-25.0, 16.0), (-10.0, 8.7), (-9.0, 5.5))
    for row, (line, (title, axis, label, x, points)) in enumerate(LINES.items()):
        points = sorted(points, key=lambda point: POINTS[point, axis])
        left, right = figure.add_subplot(grid[row, 0]), figure.add_subplot(grid[row, 1])
        for samples, name, color, dashes, marker in curves:
            left.semilogy(x, samples[line], color=color, linestyle=dashes, linewidth=1.28)
            if marker:
                right.plot(POINTS[points, axis],
                           100.0 * (samples["points"] / CASE_II - 1.0)[points], color=color,
                           linestyle=dashes, linewidth=1.12, marker=marker, markersize=4.6,
                           markeredgewidth=1.1, markerfacecolor="white")
        left.errorbar(POINTS[points, axis], CASE_II[points],
                      yerr=(CASE_II * DEVIATION / 100.0)[points], fmt="o", color=style.INK,
                      markerfacecolor="white", markersize=4.7, markeredgewidth=1.05, capsize=2,
                      elinewidth=0.8, zorder=10)
        right.axhline(0.0, color=style.INK, linewidth=0.7)
        for panel in (left, right):
            panel.set_xlim((-3, 103) if axis == 1 else (-2, 62))
            panel.set_xticks([0, 25, 50, 75, 100] if axis == 1 else [0, 20, 40, 60])
            panel.set_title(title)
            panel.set_xlabel(label)
        left.set_ylim(*flux_limits[row])
        right.set_ylim(*difference_limits[row])
        right.set_yticks([-20, -10, 0, 10] if row == 0 else [-5, 0, 5])
        left.set_yticks([10.0**n for n in range(-6, 2)
                         if flux_limits[row][0] <= 10.0**n <= flux_limits[row][1]])
        left.minorticks_off()
        left.set_ylabel(r"Scalar flux (cm$^{-2}$ s$^{-1}$)")
        right.set_ylabel("Difference (%)")
    handles = [style.plt.Line2D([], [], color=color, linestyle=dashes, linewidth=1.45,
                                marker=marker, markersize=5, markerfacecolor="white", label=name)
               for _, name, color, dashes, marker in curves]
    handles.append(style.plt.Line2D([], [], color=style.INK, linestyle="none", marker="o",
                                    markersize=5, markerfacecolor="white", label="GMVP"))
    figure.legend(handles=[handles[n] for n in (1, 2, 3, 7, 4, 5, 0, 6)], ncol=2,
                  loc="upper center", bbox_to_anchor=(0.512, 0.193), fontsize=10.7)
    style.save(figure, "kobayashi3", "kobayashi3_profiles")


def exact_point_sources(n):
    """Exact flux of case i at the points of the benchmark when n^3 Gauss points stand for the
    source. The reflecting planes are unfolded: the sources and the duct are mirrored."""
    x, w = np.polynomial.legendre.leggauss(n)
    x = 5.0 * x + 5.0
    sources = np.stack(np.meshgrid(x, x, x, indexing="ij"), axis=-1).reshape(-1, 3)
    strengths = np.tile(1000.0 / 8.0 * np.einsum("i,j,k->ijk", w, w, w).ravel(), 8)
    signs = np.array(np.meshgrid([1, -1], [1, -1], [1, -1])).reshape(3, -1).T
    sources = (sources[None] * signs[:, None]).reshape(-1, 3)
    boxes = [np.sort(np.array(box) * sign, axis=0) for box in DUCT for sign in signs]
    values = np.zeros(len(POINTS))
    for index, point in enumerate(POINTS[1:], start=1):  # (5, 5, 5) is a source for odd n
        path = sources - point
        distance = np.linalg.norm(path, axis=1)
        in_duct = sum(length_in_box(path, lower - point, upper - point) for lower, upper in boxes)
        depth = SIGMA_SHIELD * distance - (SIGMA_SHIELD - SIGMA_DUCT) * in_duct
        values[index] = np.sum(strengths * np.exp(-depth) / (4.0 * np.pi * distance**2))
    return values


def source_quadrature():
    """Largest error of case i against the number of point sources, on three meshes."""
    counts, meshes = (2, 3, 4, 6, 8), ("T1", "T2", "T2r")
    exact = [largest({"points": exact_point_sources(n)}, CASE_I) for n in counts]
    found = {(mesh, method): [largest(flux(f"{mesh}_{method}_n{n}", method == "SW"), CASE_I)
                              for n in counts] for mesh in meshes for method in ("SW", "TH")}
    volume = {mesh: largest(flux(f"{mesh}_TH_volume"), CASE_I) for mesh in meshes}
    header = ["source", "exact flux of the points"] + [f"{method}, {mesh}" for mesh in meshes
                                                       for method in ("SW", "TH")]
    rows = [[f"{n**3} points", text(exact[i], ".2f")]
            + [text(found[mesh, method][i], ".2f") for mesh in meshes for method in ("SW", "TH")]
            for i, n in enumerate(counts)]
    rows.append(["volumetric", None] + [value for mesh in meshes
                                        for value in (None, text(volume[mesh], ".2f"))])
    output.table("Kobayashi problem 3, case i: largest error (%) at the 20 points outside the "
                 "source, TH with the correction of the direct contribution", header, rows)
    figure, axis = style.plt.subplots(figsize=(6.6, 4.25))
    handles = []
    for mesh, color in zip(meshes, (style.BLUE, style.RED, style.GREEN)):
        for method, marker, dashes in (("SW", "s", "--"), ("TH", "o", "-")):
            errors = [np.nan if value is None else value for value in found[mesh, method]]
            handles += axis.semilogy(counts, errors, color=color, linestyle=dashes,
                                     marker=marker, linewidth=1.5, markersize=5.7,
                                     markeredgewidth=1.15, markerfacecolor="white",
                                     label=f"{method}, {mesh}")
        handles.append(axis.axhline(volume[mesh] or np.nan, color=color, linestyle=":",
                                    linewidth=1.5, label=f"Volumetric, {mesh}"))
    axis.semilogy(counts, exact, color=style.INK, marker="x", linewidth=1.4, markersize=6,
                  markeredgewidth=1.2)
    axis.text(0.62, 0.145, "Point sources, exact flux", ha="right", fontsize=10.5,
              color=style.INK, transform=axis.transAxes)
    axis.set_xlabel(r"Gauss points per coordinate, $n$")
    axis.set_ylabel("Maximum absolute relative error (%)")
    axis.set_xticks(counts)
    axis.set_yticks([0.5, 1, 2, 5, 10], ["0.5", "1", "2", "5", "10"])
    axis.set_ylim(0.35, 16)
    axis.minorticks_off()
    axis.legend(handles=handles, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.01),
                handlelength=2.1, columnspacing=1.35)
    style.save(figure, "kobayashi3", "source_quadrature_error")


if __name__ == "__main__":
    case_i()
    case_ii()
    source_quadrature()
    profiles()
