"""Style of the figures of the manuscript."""

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import opensn_output

INK, GRAY, GRID, SHADE = "#19242c", "#626d75", "#d9dfe4", "#cbd7df"
BLUE, RED, GREEN = "#185b99", "#b44712", "#00745c"

plt.rcParams.update({
    "font.family": "DejaVu Serif", "mathtext.fontset": "dejavuserif", "font.size": 11,
    "axes.titlesize": 12, "axes.labelsize": 11.3, "legend.fontsize": 10.4,
    "xtick.labelsize": 10.5, "ytick.labelsize": 10.5,
    "axes.edgecolor": "#595f65", "axes.labelcolor": "#182530", "text.color": "#182530",
    "axes.linewidth": 0.66, "axes.spines.right": False, "axes.spines.top": False,
    "axes.grid": True, "axes.axisbelow": True, "grid.linewidth": 0.55, "grid.color": GRID,
    "legend.frameon": False, "legend.handlelength": 2.5, "legend.handletextpad": 0.55,
    "legend.columnspacing": 1.4,
})


def save(figure, problem, name):
    path = os.path.join(opensn_output.folder(problem, "figures"), name + ".png")
    figure.savefig(path, dpi=450, bbox_inches="tight", pad_inches=0.035)
    plt.close(figure)
    print("wrote", path)
