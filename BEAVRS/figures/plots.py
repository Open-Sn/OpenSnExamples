# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Build figures from the distributed geometry, cross sections, histories and tallies."""
import argparse
import csv
import gzip
import json
import sys
from pathlib import Path
import xml.etree.ElementTree as ET

import h5py
import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402
from matplotlib.patches import Circle, Rectangle  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ASSETS = ROOT / "assets"
sys.path.insert(0, str(ROOT))
BG, FG, SOFT, RULE = "#0c1c2c", "#f0f5fa", "#b2c6d8", "#345069"
BLUE, GOLD, MINT, RED, VIOLET = "#71b6ff", "#ffb251", "#50ddc3", "#ff7970", "#c2a8ff"
NAMES = {"mid": "Midplane", "tip": "Rod tips", "assembly228": "H8 · 228",
         "assembly213": "H8 · 213", "g8": "G8", "g8_p1": "G8 · P1"}
mpl.rcParams.update({"axes.facecolor": BG, "figure.facecolor": BG, "axes.edgecolor": RULE,
                     "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT,
                     "font.size": 12, "text.color": FG, "axes.spines.top": False,
                     "axes.spines.right": False, "grid.color": RULE, "grid.linewidth": .55,
                     "legend.frameon": False, "axes.titleweight": "bold",
                     "axes.titlelocation": "left", "axes.titlepad": 13})


def plate(title, height=6):
    fig = plt.figure(figsize=(13, height))
    fig.text(.046, 1 - .48 / height, title, weight="bold", size=21)
    return fig


def save(fig, name):
    fig.savefig(HERE / (name + ".png"), dpi=180, facecolor=BG)
    plt.close(fig)


def key(fig, x, y, label, color):
    fig.text(x, y, "●", fontsize=14, color=color, va="center")
    fig.text(x + .022, y, label, fontsize=12, va="center")


def cover():
    fig = plt.figure(figsize=(13, 7))
    ax = fig.add_axes([.35, .01, .65, .98])
    ax.imshow(plt.imread(HERE / "rods.png"))
    ax.axis("off")
    fig.text(.05, .86, "BEAVRS     /     CYCLE 1", size=14, weight="bold", color=MINT)
    fig.text(.047, .745, "Assembly G8", weight="bold", size=31)
    fig.text(.05, .677, "17 × 17 lattice     ·     1.25984 cm pitch", size=13, color=SOFT)
    profiles = [
        ("264 fuel pins", "2.4% enriched UO₂", [(37, "#98afc4"), (36, BG), (35, GOLD)]),
        ("16 poison rods", "Borosilicate glass", [(45, "#98afc4"), (44, RULE), (58, SOFT),
                                                  (57, BG), (56, MINT), (55, BG),
                                                  (54, SOFT), (53, BG)]),
        ("9 other sites", "Guide and central tubes", [(45, "#98afc4"), (44, RULE)])]
    for i, (title, desc, rings) in enumerate(profiles):
        y = .515 - i * .172
        ax = fig.add_axes([.045, y - .065, .071, .13], aspect="equal")
        ax.set(xlim=(-.66, .66), ylim=(-.66, .66))
        ax.axis("off")
        for radius, color in rings:
            ax.add_patch(Circle((0, 0), radii[radius], color=color, lw=0))
        fig.text(.14, y + .007, title, size=15, weight="bold")
        fig.text(.14, y - .041, desc, color=SOFT, size=12.5)
    save(fig, "g8")


def color(name):
    if name.startswith("Fuel rod") and "radial 0:" in name:
        return next(c for s, c in [("1.6%", BLUE), ("2.4%", GOLD), ("3.1%", RED)] if s in name)
    if "Borosilicate" in name:
        return MINT
    if "bank D" in name:
        return "#ffffff"
    if "Water" in name or name == "Downcomer":
        return "#23445e"
    if "Zircaloy" in name or "Helium" in name:
        return "#67839c"
    return "#91a5b9"


def core(ax):
    # Batch by OBJ block and polygon size to limit temporary storage.
    names = json.loads((ASSETS / "blocks.json").read_text())
    vertex_rows, faces = [], {}
    points = index = None

    def draw(index):
        for rows in faces.values():
            vertices = points[np.asarray(rows, dtype=int) - 1]
            ax.add_collection(PolyCollection(vertices, facecolors=color(names[index]),
                                             edgecolors="none", antialiased=False), autolim=False)
        faces.clear()

    with gzip.open(ASSETS / "core.obj.gz", "rt") as f:
        for line in f:
            if line.startswith("v "):
                vertex_rows.append(line[2:])
            elif line.startswith("usemtl block"):
                if points is None:
                    points = np.fromstring("".join(vertex_rows), sep=" ").reshape(-1, 3)[:, :2]
                    vertex_rows.clear()
                else:
                    draw(index)
                index = int(line.split("block")[1])
            elif line.startswith("f "):
                ids = line.split()[1:]
                faces.setdefault(len(ids), []).append(ids)
        draw(index)
    ax.set(xlim=(0, 183), ylim=(0, 183), aspect="equal", xlabel="x  (cm)", ylabel="y  (cm)")
    ax.set_xticks([0, 40, 80, 120, 160])
    ax.set_yticks([0, 40, 80, 120, 160])
    a = 21.50364
    ax.add_patch(Rectangle((0, 0), 1.5 * a, a / 2, fill=False, ec="white", lw=1.5))
    ax.plot([a / 2, a / 2], [0, a / 2], color="white", lw=1.5)


def polygons(filename):
    part = ET.parse(ASSETS / filename).find("./UnstructuredGrid/Piece")

    def data(path, dtype=int):
        return np.fromstring(part.find(path).text, sep=" ", dtype=dtype)

    points = data("Points/DataArray", float).reshape(-1, 3)[:, :2]
    nodes = data("Cells/DataArray[@Name='connectivity']")
    offsets = data("Cells/DataArray[@Name='offsets']")
    return (np.split(points[nodes], offsets[:-1]),
            data("CellData/DataArray[@Name='BlockID']"))


def geometry():
    from geometry import PITCH, pin_edges

    fig = plate("Quarter core and G8 assembly meshes", 7.7)
    ax = fig.add_axes([.076, .178, .403, .68])
    core(ax)
    ax.set_title("Quarter core  /  tip elevation", size=14)
    zoom = fig.add_axes([.546, .178, .403, .68])
    verts, ids = polygons("g8.vtu")
    with np.load(ASSETS / "g8_map.npz") as m:
        blocks = m["block_ids"][np.searchsorted(m["axial_edges_cm"], 225.) - 1, ids]
    colors = {11: GOLD, 15: MINT, 16: "#224660", 7: "#91a5b9", 2: "#c4d5e3"}
    zoom.add_collection(PolyCollection(verts, facecolors=[colors.get(b, BG) for b in blocks],
                                       edgecolors=BG, linewidths=.16))
    for v in pin_edges():
        zoom.axvline(v, lw=.65, color=FG, alpha=.85)
        zoom.axhline(v, lw=.65, color=FG, alpha=.85)
    # Outline exactly the four sites in the refinement comparison.
    zoom.add_patch(Rectangle((4.5 * PITCH, 2.5 * PITCH), 2 * PITCH, 2 * PITCH,
                             fill=False, edgecolor=FG, linewidth=2.5, zorder=3))
    zoom.set(xlim=(0, 10.75182), ylim=(0, 10.75182), aspect="equal", xlabel="x  (cm)")
    zoom.set_title("G8  /  3D base mesh and CMFD overlay", size=14)
    labels = [(.06, "1.6% fuel", BLUE), (.219, "2.4% fuel", GOLD), (.373, "3.1% fuel", RED),
              (.53, "Poison", MINT), (.675, "Water", "#386283"), (.812, "Structures", "#91a5b9")]
    for x, name, c in labels:
        key(fig, x, .049, name, c)
    save(fig, "geometry")


radii = {int(v.get("id")): float(v.get("coeffs").split()[-1])
         for v in ET.parse(ROOT / "reference/g8.xml").findall("geometry/surface")
         if v.get("type") == "z-cylinder"}


def refinement():
    from geometry import PITCH

    fig = plate("G8 transverse mesh at 225 cm", 6.3)
    for x, base, title in [(.044, "g8", "8 sectors"), (.363, "g8_16", "16 sectors"),
                           (.682, "g8_fine", "16 sectors with fuel refinement")]:
        ax = fig.add_axes([x, .217, .276, .566])
        verts, ids = polygons(base + ".vtu")
        with np.load(ASSETS / (base + "_map.npz")) as m:
            blocks = m["block_ids"][np.searchsorted(m["axial_edges_cm"], 225.) - 1, ids]
        colors = {11: GOLD, 15: MINT, 16: "#224660", 7: "#91a5b9", 2: "#c4d5e3"}
        ax.add_collection(PolyCollection(verts, facecolors=[colors.get(b, BG) for b in blocks],
                                         edgecolors=BG, linewidths=.48))
        for i in [4.5, 5.5, 6.5]:
            ax.axvline(i * PITCH, lw=.95, color=FG)
            ax.axhline((i - 2) * PITCH, lw=.95, color=FG)
        for i, j, radius in [(5, 3, .39218), (6, 3, .42672)]:
            ax.add_patch(Circle((i * PITCH, j * PITCH), radius, fill=False,
                                ec="white", lw=1.2, ls=(0, (2, 2))))
        ax.set(xlim=(4.48 * PITCH, 6.52 * PITCH), ylim=(2.48 * PITCH, 4.52 * PITCH),
               aspect="equal")
        ax.set_title(title, size=13)
        ax.axis("off")
        fig.text(x, .16, f"{len(ids):,} polygons per quarter assembly", size=12, color=SOFT)
    for x, name, c in [(.045, "Fuel", GOLD), (.16, "Glass", MINT), (.275, "Water", "#386283"),
                       (.405, "Metal", "#91a5b9")]:
        key(fig, x, .07, name, c)
    fig.text(.535, .06, "Dashed lines trace the physical fuel and glass radii", size=12)
    save(fig, "refinement")


def read_result(folder, case):
    return json.loads((ROOT / folder / case / "result.json").read_text())


def comparison():
    with (ROOT / "reference/keff.csv").open() as source:
        refs = {row["case"]: (float(row["keff"]), 1e5 * float(row["std_dev"]))
                for row in csv.DictReader(source)}
    refs["g8_p1"] = refs["g8"]
    fig = plate("Eigenvalue differences from continuous-energy OpenMC", 6.1)
    ax = fig.add_axes([.17, .19, .765, .59])
    ax.axvspan(-200, 200, color=MINT, alpha=.065)
    ax.axvline(-200, color=SOFT, lw=1.5, ls=(0, (3, 3)))
    ax.axvline(0, color=FG, lw=1)
    points = []
    for i, (name, label) in enumerate(NAMES.items()):
        ref, sigma = refs[name]
        paths = [("validation", MINT, "o", 0), ("validation24", GOLD, "s", -.24),
                 ("sensitivity", RED, "D", .24)]
        if name == "g8_p1":
            paths[0] = ("sensitivity/70", MINT, "o", 0)
            paths[1] = ("sensitivity/24", GOLD, "s", -.24)
        for folder, c, marker, offset in paths:
            if not (ROOT / folder / name / "result.json").exists():
                continue
            value = (read_result(folder, name)["keff"] - ref) * 1.e5
            points.append(value)
            ax.errorbar(value, i + offset, xerr=sigma, color=c, fmt=marker, lw=1.7,
                        markersize=7, capsize=3)
            if not offset:
                ax.text(value + sigma + 12, i, f"{value:+.1f}".replace("-", "−"), color=c,
                        va="center", size=12, weight="bold")
        ax.axhline(i + .5, color=RULE, lw=.6)
    ax.set_xlim(min(-220, min(points) - 40), max(4, max(points) + 95))
    ax.set_ylim(len(NAMES) - .46, -.46)
    ax.set_yticks(range(len(NAMES)), labels=list(NAMES.values()))
    ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=10))
    ax.set_xlabel("100,000 × (OpenSn k − OpenMC k)    [pcm]", labelpad=9)
    ax.grid(axis="x", alpha=.45)
    ax.tick_params(axis="y", length=0, pad=14)
    ax.spines["left"].set_visible(False)
    for x, lab, c, m in [(.048, "70 groups", MINT, "●"), (.199, "24 groups", GOLD, "■"),
                         (.345, "70 nested", RED, "◆")]:
        fig.text(x, .842, m, color=c)
        fig.text(x + .022, .842, lab, size=12)
    fig.text(.943, .842, "Whiskers show ±1 OpenMC standard error", ha="right", color=SOFT)
    save(fig, "comparison")


def convergence():
    fig = plate("Convergence of the five 70-group calculations", 5.9)
    axs = [fig.add_axes([x, .19, .386, .55]) for x in (.095, .59)]
    history = np.genfromtxt(HERE / "iterations.csv", delimiter=",", names=True, encoding="utf8",
                            dtype=None)
    for i, (case, c) in enumerate(zip(NAMES, [MINT, BLUE, GOLD, RED, VIOLET])):
        data = history[history["case"] == case]
        for ax, field in zip(axs, ["keff_change", "source_change"]):
            line, = ax.semilogy(data["iteration"], data[field], lw=1.9, c=c)
            if i in [1, 3]:
                line.set_dashes([3, 2])
            ax.scatter(data["iteration"][-1], data[field][-1], color=c, s=23)
        key(fig, .05 + .19 * i, .832, NAMES[case], c)
    for ax, label in zip(axs, ("Relative change in k", "Fission source change")):
        ax.set_title(label, size=14)
        ax.set(xlim=(0, history["iteration"].max() + 2), xlabel="Power iteration")
        ax.set_xticks([0, 20, 40, 60, 80])
        ax.grid(which="major", alpha=.65)
        ax.yaxis.set_major_locator(mpl.ticker.LogLocator(base=10, numticks=7))
    save(fig, "convergence")


def resonance():
    fig = plate("Energy boundaries around the 6.67 eV resonance", 6)
    ax = fig.add_axes([.10, .18, .535, .647])
    ax.set(yscale="log", xlim=(5.7, 7.8), ylim=(.045, 235),
           xlabel="Neutron energy  (eV)", ylabel="H8 fuel absorption  (cm⁻¹)")
    ax.grid(alpha=.6)
    ax.axvline(6.67, color=SOFT, lw=1, ls=":")
    records = [("assembly361", "SHEM-361", SOFT), ("h8_70", "Nearest CASMO edges", MINT),
               ("assembly", "24 groups", GOLD), ("h8_nested70", "70 nested", RED)]
    for i, (library, label, c) in enumerate(records):
        with h5py.File(ASSETS / (library + ".h5")) as f:
            edges = f.attrs["group structure"]
            a = f["mat10/566K/absorption"][:][::-1]
        index = np.searchsorted(edges, 6.67) - 1
        lo, hi = edges[index:index + 2]
        ax.stairs(a, edges, baseline=None, color=c, lw=1.8 if i == 0 else 2.1)
        y = .772 - .172 * i
        fig.text(.678, y, label, weight="bold", size=13.5, color=c)
        fig.text(.678, y - .062, f"{lo:.4f} – {hi:.4f} eV", color=SOFT)
        fig.text(.678, y - .111, f"Σₐ = {a[index]:.4g} cm⁻¹")
    save(fig, "resonance")


heat = mpl.colors.LinearSegmentedColormap.from_list(
    "relative", ["#233878", "#2365ae", "#188f9f", "#57c589", "#dce459", "#ffb344", "#ff704e"])


def core_power():
    from power import load, pin_factor

    xy, weights, sn, mc, _ = load("mid")
    s, m = pin_factor(sn, weights), pin_factor(mc, weights)
    err = 100 * (s / m - 1)
    fig = plate("Midplane pin power across the quarter core", 6.1)
    diff = mpl.colors.LinearSegmentedColormap.from_list(
        "signed", ["#3c80d5", "#a1cbff", "#f2f3e7", "#ffa761", "#ce483d"])
    radius = max(1, int(np.ceil(np.max(abs(err)))))
    maps = [(s, "OpenSn"), (m, "OpenMC"), (err, "Relative difference")]
    for i, (values, title) in enumerate(maps):
        ax = fig.add_axes([.046 + i * .314, .238, .284, .605])
        ax.set_title(title, size=14)
        ax.axis("off")
        x, y = xy.T
        # Squares fill lattice sites, with the first row and column clipped to the quarter.
        pins = ax.scatter(x, y, c=values, s=4.1, marker="s", linewidths=0,
                          cmap=heat if i < 2 else diff,
                          vmin=0 if i < 2 else -radius, vmax=1.8 if i < 2 else radius)
        ax.set(xlim=(0, 162), ylim=(0, 162), aspect="equal")
        if i == 2:
            cax = fig.add_axes([.68, .171, .27, .028])
            cb = fig.colorbar(pins, cax=cax, orientation="horizontal")
            cb.set_ticks(np.linspace(-radius, radius, 5))
            cb.set_label("100 × (OpenSn / OpenMC − 1)   [%]")
        elif i == 0:
            cax = fig.add_axes([.051, .171, .583, .028])
            cb = fig.colorbar(pins, cax=cax, orientation="horizontal")
            cb.set_ticks(np.linspace(0, 1.8, 7))
            cb.set_label("Pin power / full-core mean")
    save(fig, "midplane")


def rods(ax, xy, values, edges):
    # Orthographic projection of the pin cylinders. Draw far pins first.
    yaw, elevation = np.radians([29, 20])
    x, y = xy.T
    along = x * np.cos(yaw) + y * np.sin(yaw)
    depth = -x * np.sin(yaw) + y * np.cos(yaw)
    slope = np.sin(elevation)
    z = (edges - edges[0]) / 16 * np.cos(elevation)
    phi = np.linspace(0, np.pi, 14)
    dx, dy = .39218 * np.cos(phi), -.39218 * slope * np.sin(phi)
    light = .55 + .45 * np.sin(.5 * (phi[1:] + phi[:-1]) - .36)
    for k in np.argsort(-depth):
        u, v = along[k], depth[k] * slope
        vertices = np.stack(np.broadcast_arrays(u + dx, v + z[:, None] + dy), axis=2)
        quads = np.stack((vertices[:-1, :-1], vertices[1:, :-1],
                          vertices[1:, 1:], vertices[:-1, 1:]), axis=2)
        color_values = heat(values[:, k] / 1.8)[:, None, :3] * light[None, :, None]
        ax.add_collection(PolyCollection(quads.reshape(-1, 4, 2),
                                         facecolors=color_values.reshape(-1, 3),
                                         antialiased=False, edgecolors="none"))
        ax.add_patch(mpl.patches.Ellipse((u, v + z[-1]), .78436, .78436 * slope,
                                         color=heat(values[-1, k] / 1.8), lw=0))
    ax.autoscale_view()
    ax.set_aspect("equal")
    ax.axis("off")


def axial():
    from power import common_axial, line_power, load, sampling_errors

    xy, weights, sn, mc = load("assembly228")
    fig = plate("H8 at 228 steps  /  Axial power distribution", 7.8)
    ax = fig.add_axes([.01, .117, .355, .79])
    rods(ax, xy, line_power(*sn, weights), sn[0])
    cax = fig.add_axes([.056, .109, .264, .017])
    cb = fig.colorbar(mpl.cm.ScalarMappable(mpl.colors.Normalize(0, 1.8), heat),
                      cax=cax, orientation="horizontal")
    cb.set_ticks([0, .45, .9, 1.35, 1.8])
    cb.set_label("OpenSn relative linear power")
    chart = fig.add_axes([.464, .473, .491, .343])
    chart.grid(alpha=.55)
    chart.set_ylabel("Mean linear power\nrelative to active-length mean")
    key(fig, .464, .868, "OpenSn", MINT)
    key(fig, .611, .868, "OpenMC", GOLD)
    key(fig, .768, .868, "Spacer grids", "#66859d")
    for (z, p), c, dash in [(mc, GOLD, "-"), (sn, MINT, "--")]:
        profile = np.average(line_power(z, p, weights), axis=1, weights=weights)
        chart.stairs(profile, z, baseline=None, color=c, lw=2, ls=dash)
    chart.set_ylim(0, 1.69)
    chart.set_xticklabels([])
    residual = fig.add_axes([.464, .144, .491, .218])
    z, s, m = common_axial(sn, mc, weights)
    residual.set_title("Difference over shared axial intervals", size=13, pad=10)
    residual.set(xlabel="Elevation above the assembly model base  (cm)",
                 ylabel="Difference  (%)")
    residual.axhline(0, color=SOFT, lw=1)
    _, error = sampling_errors(xy, weights, sn, mc)
    residual.stairs(error, z, baseline=-error, fill=True, color=GOLD, alpha=.24)
    residual.stairs(100 * (s / m - 1), z, color=BLUE, lw=2., baseline=None)
    residual.grid(alpha=.55)
    planes = {e.get("name"): float(e.get("coeffs")) for e in
              ET.parse(ROOT / "reference/assembly228.xml").findall("geometry/surface")
              if e.get("type") == "z-plane"}
    for panel in [chart, residual]:
        panel.set_xlim(z[0], z[-1])
        for i in range(1, 8):
            panel.axvspan(planes[f"Bottom of grid {i}"], planes[f"Top of grid {i}"],
                          color="#66859d", alpha=.32)
    save(fig, "axial")


def section(ax, case, low, high):
    from geometry import PITCH, WIDTH, assembly_layers

    g8 = case == "g8"
    polygons_xy, ids = polygons("g8.vtu" if g8 else "base.vtu")
    offset = 6 * PITCH + .30 if g8 else 3 * PITCH + .08
    _, z, table = assembly_layers(case)
    materials = {1: BG, 2: "#d5e3ed", 3: RED, 5: BG, 6: "#8194a8", 7: "#91a5b9",
                 10: BLUE, 11: GOLD, 15: MINT, 16: "#244361", 17: "#355d7c", 18: "#a4b1c0"}
    patches, colors = [], []
    length = 0.
    for poly, idx in zip(polygons_xy, ids):
        a, b = poly, np.roll(poly, -1, axis=0)
        crosses = (a[:, 1] > offset) != (b[:, 1] > offset)
        if not crosses.any():
            continue
        a, b = a[crosses], b[crosses]
        ends = a[:, 0] + (b[:, 0] - a[:, 0]) * (offset - a[:, 1]) / (b[:, 1] - a[:, 1])
        x1, x2 = sorted(ends)
        length += x2 - x1
        for lo, hi, material in zip(z, z[1:], table[:, idx]):
            if hi <= low or lo >= high:
                continue
            for s in (1, -1):
                patches.append([(lo, s * x1), (hi, s * x1), (hi, s * x2), (lo, s * x2)])
                colors.append(materials[material])
    np.testing.assert_allclose(length, WIDTH / 2, rtol=1.e-9)
    ax.add_collection(PolyCollection(patches, facecolors=colors, antialiased=False,
                                     edgecolors="none"))
    ax.set(xlim=(low, high), ylim=(-WIDTH / 2, WIDTH / 2), aspect="equal")
    ax.set_yticks([])
    ax.tick_params(labelsize=10)
    ax.spines["left"].set_visible(False)


def elevations():
    fig = plate("Full-height sections and the position of bank D", 7.6)
    for case, y, label in [("assembly213", .744, "H8   /   213 steps withdrawn"),
                           ("g8", .552, "G8   /   fixed burnable poisons")]:
        ax = fig.add_axes([.05, y, .90, .072])
        section(ax, case, 0, 460)
        ax.set_title(label, size=13, pad=8)
        ax.set_xticks([0, 50, 100, 150, 200, 250, 300, 350, 400, 460])
        if case == "assembly213":
            ax.add_patch(Rectangle((360, -10.75), 56, 21.5, ec=FG, lw=2, fill=False))
    for x, case in [(.05, "assembly228"), (.527, "assembly213")]:
        ax = fig.add_axes([x, .139, .423, .278])
        section(ax, case, 360, 416)
        ax.set_title("H8   /   " + case[-3:] + " steps withdrawn", size=13, pad=8)
        ax.set_xlabel("Elevation  (cm)", size=11)
    for x, label, c in [(.05, "H8 fuel", BLUE), (.217, "G8 fuel", GOLD), (.38, "Glass", MINT),
                        (.526, "Ag–In–Cd", RED), (.708, "Water", "#386283"), (.84, "Metal", SOFT)]:
        key(fig, x, .032, label, c)
    save(fig, "elevations")


if __name__ == "__main__":
    plots = {"refinement": refinement, "g8": cover,
             "geometry": geometry, "comparison": comparison,
             "convergence": convergence, "resonance": resonance,
             "elevations": elevations, "midplane": core_power, "axial": axial}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names", nargs="*", help="Build any of " + ", ".join(plots)
                        + ". The default skips g8, which needs a separate Blender render.")
    for name in parser.parse_args().names or [k for k in plots if k != "g8"]:
        if name not in plots:
            parser.error(f"Unknown figure {name}")
        plots[name]()
