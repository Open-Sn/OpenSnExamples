# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Build figures from the distributed geometry, histories and tallies."""
import argparse
import gzip
import json
import sys
from pathlib import Path
import xml.etree.ElementTree as ET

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
         "assembly213": "H8 · 213", "g8": "G8"}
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
    from geometry import pin_edges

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


def comparison():
    from compare import REFERENCES, check

    fig = plate("OpenSn and continuous-energy OpenMC", 5.8)
    ax = fig.add_axes([.153, .17, .784, .59])
    ax.axvspan(-20, 20, color=MINT, alpha=.09)
    ax.axvline(0, color=SOFT, lw=1)
    ax.grid(axis="x", alpha=.6)
    for i, case in enumerate(NAMES):
        result = json.loads((ROOT / "validation" / case / "result.json").read_text())
        delta, _ = check(result, case)
        sigma = REFERENCES[case][1] * 1.e5
        ax.errorbar(delta, i, xerr=sigma, fmt="o", ms=8, lw=2, capsize=5, color=BLUE)
        ax.text(53, i, f"{delta:+.2f}", ha="right", va="center", weight="bold")
    ax.set(xlim=(-50, 55), xticks=range(-50, 51, 10), ylim=(4.55, -.55),
           yticks=np.arange(5), yticklabels=list(NAMES.values()),
           xlabel="100,000 × (OpenSn k − OpenMC k)   [pcm]")
    key(fig, .05, .823, "Signed difference and ±1 OpenMC standard error", BLUE)
    key(fig, .568, .823, "Shaded region within ±20 pcm", MINT)
    save(fig, "comparison")


def errors():
    """Locate the large residuals without changing any power normalizations."""
    from power import PITCH, core_indices, intervals, load, pin_factor

    xy, w, s, m, _ = load("mid")
    sn, mc = pin_factor(s, w), pin_factor(m, w)
    delta = 100 * (sn / mc - 1)
    i, j = core_indices(xy).T
    grid = np.full((128, 128), np.nan)
    grid[j, i] = delta
    fig = plate("Midplane pins outside ±1%", 7.1)
    ax = fig.add_axes([.059, .15, .40, .72])
    colors = mpl.colors.ListedColormap(["#2486ec", "#72c9ff", "#34495c", "#ffba67", "#f35e44"])
    norm = mpl.colors.BoundaryNorm([-np.inf, -1.5, -1, np.nextafter(1., 2.), 1.5, np.inf], 5)
    ax.imshow(grid, origin="lower", cmap=colors, norm=norm, interpolation="nearest")
    ticks = [4, *range(17, 128, 17)]
    ax.set_xticks(ticks, list("HGFEDCBA"))
    ax.set_yticks(ticks, list("87654321"))
    for x, y in np.unique((core_indices(xy) + 8) // 17, axis=0):
        ax.add_patch(Rectangle((17 * x - 8.5, 17 * y - 8.5), 17, 17, fill=False,
                               edgecolor=SOFT, lw=.45, alpha=.52))
    ax.text(.97, .93, f"{w[abs(delta) > 1].sum():,}", transform=ax.transAxes,
            ha="right", size=22, weight="bold")
    ax.text(.97, .87, "of 50,952 pins", transform=ax.transAxes, ha="right", color=SOFT)
    chart = fig.add_axes([.551, .20, .415, .62])
    chart.set(xlabel="OpenMC pin power / full-core mean", ylabel="Relative error  (%)")
    chart.axhspan(-1, 1, color=RULE, alpha=.55)
    chart.grid(alpha=.36)
    mask = abs(delta) > 1
    chart.scatter(mc[mask], delta[mask], s=11, alpha=.85, c=delta[mask], cmap=colors,
                  norm=norm, edgecolors="none")
    chart.set(xlim=(0, max(mc) * 1.08), ylim=(-2.9, 2.9))
    chart.text(.5, .50, "Within ±1%", color=SOFT, ha="center", transform=chart.transAxes)
    for idx in [delta.argmin(), delta.argmax()]:
        x, y = (core_indices(xy)[idx] + 8) // 17
        name = "HGFEDCBA"[x] + str(8 - y)
        chart.annotate(f"{name}   {delta[idx]:+.2f}%", xy=(mc[idx], delta[idx]),
                       xytext=(12, 9 if delta[idx] > 0 else -18), textcoords="offset points")
    for x, label, color in zip([.06, .23, .42, .605, .815],
                               ["Below −1.5%", "−1.5% to −1%", "Within ±1%",
                                "+1% to +1.5%", "Above +1.5%"],
                               colors.colors):
        key(fig, x, .055, label, color)
    save(fig, "errors")

    xy, w, sn, mc = load("assembly228")
    z, s, m = intervals(sn, mc, w)
    fig = plate("H8 pin errors along the fuel column", 10)
    i, j = np.rint(xy.T / PITCH).astype(int)
    for n, layer in enumerate([None, *reversed(range(len(z) - 1))]):
        if layer is None:
            a, b = (pin_factor(p.sum(0), w) for _, p in (sn, mc))
            title = "Integrated"
        else:
            a, b = s[layer], m[layer]
            title = f"{z[layer]:.2f}–{z[layer + 1]:.2f} cm"
        d = 100 * (a / b - 1)
        full = np.full((17, 17), np.nan)
        for sx in [-1, 1]:
            for sy in [-1, 1]:
                full[8 + sy * j, 8 + sx * i] = d
        panel = fig.add_axes([.051 + (n % 5) * .19, .732 - (n // 5) * .212, .123, .147])
        panel.imshow(full, origin="lower", cmap=colors, norm=norm, interpolation="nearest")
        panel.set_title(title, size=10.5, pad=6, loc="center")
        panel.text(.5, -.14, f"{w[abs(d) > 1].sum()} / 264    {d[abs(d).argmax()]:+.2f}%",
                   transform=panel.transAxes, ha="center", size=10, color=SOFT)
        panel.axis("off")
    for x, label, color in zip([.06, .23, .42, .605, .815],
                               ["Below −1.5%", "−1.5% to −1%", "Within ±1%",
                                "+1% to +1.5%", "Above +1.5%"],
                               colors.colors):
        key(fig, x, .032, label, color)
    save(fig, "intervals")


def fuel_ends():
    from ends import saved

    w, data = saved()
    z = data["edges"]
    fig = plate("H8   /   Power differences at the fuel ends", 7.1)
    key(fig, .049, .86, "Reflected pin", BLUE)
    key(fig, .27, .86, "Axial mean", GOLD)
    key(fig, .461, .86, "With diagonal symmetry in OpenMC", MINT)
    fig.text(.048, .787, "Axial interval (cm)", weight="bold", size=12)
    fig.text(.747, .787, "Power", weight="bold", size=12, ha="center")
    fig.text(.847, .787, "Median SE", weight="bold", size=12, ha="center")
    fig.text(.943, .787, "Over 3%", weight="bold", size=12, ha="center")
    ax = fig.add_axes([.244, .202, .448, .554])
    ax.axvspan(-3, 3, color=SOFT, alpha=.056)
    ax.axvline(0, color=SOFT, lw=1)
    for limit in [-3, 3]:
        ax.axvline(limit, color=RED, lw=1.2, ls="--")
    idx = [18, 2, 1, 0]
    bound = max(4, np.ceil(abs(data["error"][idx]).max() + .25))
    ax.set(xlim=(-bound, bound), ylim=(-.5, 3.5), yticks=[],
           xlabel="100 × (OpenSn / OpenMC − 1)    [%]")
    ax.spines["left"].set_visible(False)
    ax.grid(axis="x")
    for row, i in enumerate(idx):
        y = 3 - row
        yc = .202 + .554 * (y + .5) / 4
        for field, offset, color in [("error", .14, BLUE), ("diagonal", -.14, MINT)]:
            values = data[field][i]
            # Stack nearby points within the row. Preserve the exact horizontal coordinate.
            slots = np.round(values * 12)
            dy = np.zeros_like(values)
            for j in np.unique(slots):
                selected = slots == j
                n = selected.sum()
                dy[selected] = (np.arange(n) - (n - 1) / 2) * min(.045, .21 / n)
            ax.scatter(values, y + offset + dy, s=14, c=color, alpha=.66, lw=0, zorder=3)
        ax.scatter(data["profile"][i], y, marker="D", s=56, c=GOLD, ec=BG, zorder=4)
        ax.axhline(y - .5, color=RULE, lw=.7)
        text = f"{z[i]:.4f} – {z[i + 1]:.4f}"
        fig.text(.048, yc, text, size=12, va="center")
        avg = np.average(data["mc"][i], weights=w)
        se = np.median(data["se"][i])
        n = w[abs(data["error"][i]) > 3].sum()
        for x, value in [(.747, f"{avg:.3f}"), (.847, f"{se:.2f}%"), (.943, str(n))]:
            fig.text(x, yc, value, ha="center", va="center", size=13)
    fig.text(.048, .045, "Power is relative to the mean over all active fuel. Counts include"
             " reflections. Each row shows 72 quarter-assembly sites.", color=SOFT, size=11)
    save(fig, "fuel_ends")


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
    plots = {"g8": cover, "errors": errors,
             "geometry": geometry, "comparison": comparison,
             "convergence": convergence, "fuel_ends": fuel_ends,
             "elevations": elevations, "midplane": core_power, "axial": axial}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names", nargs="*", help="Build any of " + ", ".join(plots)
                        + ". The default skips g8, which needs a separate Blender render.")
    for name in parser.parse_args().names or [k for k in plots if k != "g8"]:
        if name not in plots:
            parser.error(f"Unknown figure {name}")
        plots[name]()
