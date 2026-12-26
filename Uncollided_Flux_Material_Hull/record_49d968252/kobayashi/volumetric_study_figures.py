#!/usr/bin/env python3
"""Study of the switch of the angular quadrature of the volumetric source: figures.

Reads only the CSV files of data/volumetric_threshold_49d968252/ (written by
volumetric_study_reduce.py and volumetric_pointwise.py) and writes PNG files to
data/volumetric_threshold_49d968252/figures/. These are figures of the study, not of the
manuscript.

  python3 volumetric_study_figures.py [time] [variants] [error] [rays] [processes] [rho]
  (default: all)
"""

import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
DATA = os.path.join(REPO, "data", "volumetric_threshold_49d968252")
OUT = os.path.join(DATA, "figures")

BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
INK, SOFT, GRID = "#1f2430", "#5b6472", "#e3e6eb"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10, "text.color": INK, "axes.labelcolor": INK,
    "axes.edgecolor": "#b6bcc6", "axes.linewidth": 0.8, "axes.spines.top": False,
    "axes.spines.right": False, "xtick.color": SOFT, "ytick.color": SOFT,
    "xtick.labelcolor": INK, "ytick.labelcolor": INK, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.8, "axes.axisbelow": True, "legend.frameon": False,
    "figure.facecolor": "white", "axes.facecolor": "white", "savefig.dpi": 200,
    "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
})


def table(name):
    return list(csv.DictReader(open(os.path.join(DATA, name))))


def save(figure, name):
    os.makedirs(OUT, exist_ok=True)
    figure.savefig(os.path.join(OUT, name), bbox_inches="tight")
    plt.close(figure)
    print("wrote figures/" + name)


def alpha_axis(axis):
    axis.set_xticks([1.00, 1.05, 1.10, 1.25])
    axis.set_xticklabels(["1.00", "1.05", "1.10", "1.25\n(production)"])
    axis.set_xlim(0.975, 1.275)
    axis.set_xlabel("switching factor (full sphere of directions within this multiple of R)")
    axis.grid(axis="x", visible=False)


def time():
    cases = {r["case"]: r for r in table("cases.csv")}
    figure, axis = plt.subplots(figsize=(7.4, 4.4))
    series = [
        ("32 processes, as implemented", BLUE, "o",
         ["D_alpha1.00", "C_alpha1.05", "B_alpha1.10", "A_alpha1.25"], (0, 9)),
        ("32 processes, rays that miss the box of the source left out", ORANGE, "s",
         ["F_alpha1.00_box", "E_alpha1.25_box"], (0, -15)),
    ]
    for label, color, marker, names, offset in series:
        names = [n for n in names if n in cases]
        if not names:
            continue
        x = [float(cases[n]["alpha"]) for n in names]
        y = [float(cases[n]["solver_seconds"]) for n in names]
        axis.plot(x, y, color=color, marker=marker, markersize=8, linewidth=2, label=label,
                  markeredgecolor="white", markeredgewidth=1.5,
                  linestyle="-" if len(x) > 1 else "none")
        for a, b in zip(x, y):
            axis.annotate(f"{b:.0f}", (a, b), textcoords="offset points", xytext=offset,
                          ha="center", va="center", fontsize=9, color=INK)
    alpha_axis(axis)
    axis.set_ylim(0, 1700)
    axis.set_ylabel("solver time (s)")
    axis.set_title("Solver time against the switching factor")
    axis.legend(loc="lower left", fontsize=9)
    figure.text(0.125, -0.08, "Kobayashi problem 3, case i, mesh T2r, one run per configuration.",
                fontsize=8.5, color=SOFT)
    save(figure, "solver_time_vs_switching_factor.png")


def variants():
    cases = {r["case"]: r for r in table("cases.csv")}
    rows = [("as implemented (production)", "A_alpha1.25", "32 processes x 1 thread"),
            ("rays that miss the box of the source left out", "E_alpha1.25_box",
             "32 processes x 1 thread"),
            ("same, and rays stopped where they leave the box", "I_alpha1.25_box2",
             "32 processes x 1 thread"),
            ("as implemented", "G_alpha1.25_np1_nt32", "1 process x 32 threads"),
            ("rays that miss the box of the source left out", "H_alpha1.25_box_np1_nt32",
             "1 process x 32 threads")]
    rows = [r for r in rows if r[1] in cases]
    figure, axis = plt.subplots(figsize=(8.4, 3.6))
    y = np.arange(len(rows))[::-1]
    seconds = np.array([float(cases[r[1]]["solver_seconds"]) for r in rows])
    axis.barh(y, seconds, height=0.62, color=BLUE)
    for position, value, row in zip(y, seconds, rows):
        base = float(cases["A_alpha1.25" if "32 processes" in row[2]
                           else "G_alpha1.25_np1_nt32"]["solver_seconds"])
        note = "" if value == base else f"  ({100 * (value / base - 1):+.0f}%)"
        axis.annotate(f"{value:.0f} s{note}", (value, position), textcoords="offset points",
                      xytext=(5, 0), ha="left", va="center", fontsize=9, color=INK)
    axis.set_yticks(y)
    axis.set_yticklabels([f"{r[0]}\n{r[2]}" for r in rows], fontsize=8.5)
    axis.set_xlim(0, 1750)
    axis.set_xlabel("solver time (s)")
    figure.text(0.125, -0.08,
                "Percentages: against the run as implemented with the same processes and threads. "
                "One run each.", fontsize=8.5, color=SOFT)
    axis.set_title("Solver time of the alternatives, switching factor 1.25")
    axis.grid(axis="y", visible=False)
    save(figure, "solver_time_alternatives.png")


def error():
    cases = {r["case"]: r for r in table("cases.csv")}
    shell = {(r["case"], r["zone_of_the_cell_centroid"]): float(r["relative_l2_error"])
             for r in table("shell_l2.csv")}
    names = ["D_alpha1.00", "C_alpha1.05", "B_alpha1.10", "A_alpha1.25"]
    x = [float(cases[n]["alpha"]) for n in names]
    series = [
        ("largest error at the 20 points", BLUE, "o",
         [float(cases[n]["max_abs_rel_error_20_points"]) for n in names]),
        ("L2 error, cells with R < rho <= 1.25 R", ORANGE, "s",
         [shell[n, "R < rho <= 1.25 R"] for n in names]),
        ("mean error at the 20 points", AQUA, "D",
         [float(cases[n]["mean_abs_rel_error_20_points"]) for n in names]),
        ("global balance residual / source", YELLOW, "^",
         [abs(float(cases[n]["relative_balance"])) for n in names]),
    ]
    figure, axis = plt.subplots(figsize=(7.4, 4.6))
    for label, color, marker, y in series:
        axis.plot(x, y, color=color, marker=marker, markersize=8, linewidth=2, label=label,
                  markeredgecolor="white", markeredgewidth=1.5)
        axis.annotate(f"{y[-1]:.2e}", (x[-1], y[-1]), textcoords="offset points", xytext=(10, 0),
                      ha="left", va="center", fontsize=8.5, color=INK)
        axis.annotate(f"{y[0]:.2e}", (x[0], y[0]), textcoords="offset points", xytext=(-10, 0),
                      ha="right", va="center", fontsize=8.5, color=INK)
    alpha_axis(axis)
    axis.set_xlim(0.94, 1.31)
    axis.set_yscale("log")
    axis.set_ylim(2e-5, 1e-1)
    axis.set_ylabel("relative error")
    axis.set_title("Errors against the switching factor")
    axis.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, fontsize=9)
    save(figure, "error_vs_switching_factor.png")


def rays():
    rows = table("rays_by_switching_factor.csv")
    names = [r["alpha"] for r in rows]
    x = np.arange(len(rows))
    figure, axes = plt.subplots(1, 2, figsize=(10.2, 4.3), gridspec_kw={"wspace": 0.28})
    width = 0.36
    panels = [
        (axes[0], "All volume quadrature points", 1e9, "rays traced (billions)",
         "rays_traced_all_points", "rays_meeting_the_source_box_all_points", "{:.2f}"),
        (axes[1], "Points with R < rho <= 1.25 R only", 1e6, "rays traced (millions)",
         "rays_traced_shell", "rays_meeting_the_source_box_shell", "{:.1f}"),
    ]
    for axis, title, unit, label, first, second, form in panels:
        a = np.array([float(r[first]) for r in rows]) / unit
        b = np.array([float(r[second]) for r in rows]) / unit
        axis.bar(x - width / 2 - 0.01, a, width, color=BLUE, label="as implemented")
        axis.bar(x + width / 2 + 0.01, b, width, color=ORANGE,
                 label="rays that miss the box of the source left out")
        for position, value in (list(zip(x - width / 2 - 0.01, a))
                                + list(zip(x + width / 2 + 0.01, b))):
            axis.annotate(form.format(value), (position, value), textcoords="offset points",
                          xytext=(0, 3), ha="center", fontsize=8.5, color=INK)
        axis.set_xticks(x)
        axis.set_xticklabels(names)
        axis.set_xlabel("switching factor")
        axis.set_ylabel(label)
        axis.set_title(title)
        axis.grid(axis="x", visible=False)
        axis.set_ylim(0, 1.15 * max(a.max(), b.max()))
    axes[0].legend(loc="upper center", bbox_to_anchor=(1.1, -0.17), ncol=2, fontsize=9)
    save(figure, "rays_traced_vs_switching_factor.png")


def processes():
    rows = table("per_rank_seconds.csv")
    local = {}
    for r in rows:
        local.setdefault(r["case"], {})[int(r["rank"])] = float(
            r["local_seconds_in_the_projection"])
    a, e = local["A_alpha1.25"], local["E_alpha1.25_box"]
    order = sorted(a, key=a.get)
    x = np.arange(len(order))
    figure, axis = plt.subplots(figsize=(8.6, 4.4))
    last = len(order) - 1
    for values, color, marker, label, below in (
            (a, BLUE, "o", "as implemented", False),
            (e, ORANGE, "s", "rays that miss the box of the source left out", True)):
        y = np.array([values[r] for r in order])
        axis.plot(x, y, color=color, marker=marker, markersize=7, linestyle="none", label=label,
                  markeredgecolor="white", markeredgewidth=1.2)
        axis.hlines(y.mean(), -0.6, last + 0.6, color=color, linewidth=1.2, linestyle=(0, (4, 3)))
        axis.annotate(f"mean {y.mean():.0f} s", (-0.6, y.mean()), textcoords="offset points",
                      xytext=(0, -5 if below else 5), ha="left", va="top" if below else "bottom",
                      fontsize=9, color=INK)
        top = int(y.argmax())
        axis.annotate(f"slowest: {y.max():.0f} s,\nthe solver time", (x[top], y.max()),
                      xytext=(last + 1.6, y.max() + (60 if below else 0)), ha="left", va="center",
                      fontsize=9, color=INK,
                      arrowprops={"arrowstyle": "-", "color": SOFT, "linewidth": 0.8,
                                  "shrinkA": 2, "shrinkB": 5})
    axis.set_xticks(x)
    axis.set_xticklabels([str(r) for r in order], fontsize=7.5)
    axis.set_xlim(-0.8, len(order) + 6.5)
    axis.set_ylim(0, 1650)
    axis.set_xlabel("MPI process (rank), ordered by its time in the run as implemented")
    axis.set_ylabel("time of the process in the projection (s)")
    axis.set_title("Ray-tracing work of each of the 32 processes, switching factor 1.25")
    axis.grid(axis="x", visible=False)
    axis.legend(loc="lower right", fontsize=9)
    save(figure, "work_per_process.png")


def rho():
    sample = table("pointwise_shell_sample.csv")
    ratio = np.array([float(r["rho_over_R"]) for r in sample])
    figure, axes = plt.subplots(1, 2, figsize=(11.0, 4.5), gridspec_kw={"wspace": 0.24})
    axis = axes[0]
    edges = np.linspace(1.0, 1.5, 11)
    middle = 0.5 * (edges[:-1] + edges[1:])
    for name, color, marker, label in (
            ("sphere_32x64", BLUE, "o", "full sphere, 32 x 64 directions"),
            ("cone_16x32", ORANGE, "s", "cone, 16 x 32 directions")):
        e = np.abs(np.array([float(r[name + "_rel_error"]) for r in sample]))
        axis.plot(ratio, np.maximum(e, 2e-6), color=color, marker=marker, markersize=3,
                  linestyle="none", alpha=0.28, markeredgewidth=0)
        rms = [np.sqrt((e[(ratio > lo) & (ratio <= hi)] ** 2).mean())
               for lo, hi in zip(edges[:-1], edges[1:])]
        axis.plot(middle, rms, color=color, marker=marker, markersize=7, linewidth=2,
                  markeredgecolor="white", markeredgewidth=1.2,
                  label=label + " (line: r.m.s. per bin)")
    axis.axvline(1.25, color=SOFT, linewidth=1, linestyle=(0, (4, 3)))
    axis.annotate("production switch\n1.25 R", (1.25, 1.6e-1), textcoords="offset points",
                  xytext=(5, 0), ha="left", va="top", fontsize=8.5, color=INK)
    axis.set_yscale("log")
    axis.set_ylim(2e-6, 2e-1)
    axis.set_xlim(1.0, 1.5)
    axis.set_xlabel("rho / R")
    axis.set_ylabel("|relative error| of the angular integral")
    axis.set_title("(a) Angular integral at 1500 points, no mesh")
    axis.legend(loc="upper center", bbox_to_anchor=(0.5, -0.24), fontsize=9)

    axis = axes[1]
    rows = table("opensn_points_error.csv")
    low = np.array([float(r["rho_over_R_above"]) for r in rows])
    high = np.array([float(r["rho_over_R_up_to"]) for r in rows])
    keep = high <= 1.6
    position = np.arange(int(keep.sum()))
    for prefix, color, marker, label in (("alpha_1.25", BLUE, "o", "switching factor 1.25"),
                                         ("alpha_1.00", ORANGE, "s", "switching factor 1.00")):
        p95 = np.array([float(r[prefix + "_p95"]) for r in rows])[keep]
        median = np.array([float(r[prefix + "_median"]) for r in rows])[keep]
        axis.plot(position, p95, color=color, marker=marker, markersize=7, linewidth=2,
                  markeredgecolor="white", markeredgewidth=1.2, label=label + ", 95th percentile")
        axis.plot(position, median, color=color, marker=marker, markersize=5, linewidth=1.4,
                  linestyle=(0, (4, 3)), markeredgecolor="white", markeredgewidth=1.0,
                  label=label + ", median")
    axis.set_xticks(position)
    axis.set_xticklabels([f"{a:g}-{b:g}" for a, b in zip(low[keep], high[keep])], fontsize=8,
                         rotation=30)
    axis.set_yscale("log")
    axis.set_ylim(2e-6, 2e-1)
    axis.set_xlabel("rho / R of the quadrature point")
    axis.set_ylabel("|relative error| of the flux at the point")
    axis.set_title("(b) OpenSn at its own quadrature points, mesh T2r")
    axis.legend(loc="upper center", bbox_to_anchor=(0.5, -0.24), ncol=1, fontsize=9)
    save(figure, "error_vs_rho.png")


if __name__ == "__main__":
    steps = {"time": time, "variants": variants, "error": error, "rays": rays,
             "processes": processes, "rho": rho}
    for step in sys.argv[1:] or list(steps):
        steps[step]()
