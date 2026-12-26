"""Shared style of the manuscript figures.

Colors follow the entity, in a fixed order: the sweep-based strategies A and B are blue (they
give the same flux, so one curve stands for both), strategy C is orange, the exact solution
is black. Every series also differs by line style or marker, so the figures read in gray
scale. Widths are those of an Elsevier single column (90 mm) and double column (190 mm).
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

SINGLE = 90.0 / 25.4
ONE_AND_HALF = 140.0 / 25.4
DOUBLE = 190.0 / 25.4

INK = "#0b0b0b"
MUTED = "#52514e"
GRID = "#e1e0d9"
AXIS = "#898781"
# Categorical slots, used in this order and never cycled.
BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN = (
    "#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300")
# One hue, light to dark, for an ordered quantity such as mesh refinement.
ORANGE_RAMP = ["#f4b59a", "#eb6834", "#a53d14"]

STRATEGY = {
    "A": {"color": BLUE, "linestyle": (0, (4, 1.5)), "marker": "s",
          "label": "SW: sweep outside the near-source region"},
    "C": {"color": ORANGE, "linestyle": "-", "marker": "o",
          "label": "TH: every cell traced with the hull"},
    "U": {"color": GREEN, "linestyle": (0, (1, 1.2)), "marker": "^",
          "label": "TH without the conservation correction"},
}
MESH_LABEL = {"coarse": "4,826 tetrahedra", "fine": "13,909 tetrahedra",
              "xfine": "111,272 tetrahedra", "polyhedra": "9,024 polyhedra"}


def apply():
    plt.rcParams.update({
        "font.family": "STIXGeneral",
        "mathtext.fontset": "stix",
        "font.size": 8.5,
        "axes.labelsize": 8.5,
        "axes.titlesize": 8.5,
        "legend.fontsize": 7.5,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "axes.edgecolor": AXIS,
        "axes.labelcolor": INK,
        "axes.linewidth": 0.6,
        "text.color": INK,
        "xtick.color": AXIS,
        "ytick.color": AXIS,
        "xtick.labelcolor": INK,
        "ytick.labelcolor": INK,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.minor.width": 0.4,
        "ytick.minor.width": 0.4,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 0.5,
        "axes.axisbelow": True,
        "lines.linewidth": 1.2,
        "lines.markersize": 4.5,
        "legend.frameon": False,
        "legend.handlelength": 2.6,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02,
        "pdf.fonttype": 42,
    })


def save(figure, path):
    figure.savefig(path + ".pdf")
    figure.savefig(path + ".png", dpi=200)
    plt.close(figure)
    print("wrote", path + ".pdf")
