#!/usr/bin/env python3
"""Draws the material hull of the target chamber and writes the VTK files of the errors on the mesh
5(2) for common/visit_maps.py. Needs the runs of the group accuracy.

The figures are chamber/figures/hull_octant.png (the meshed octant), hull_whole.png (with its
seven mirror images) and hull_port.png (one port, with the edges of the triangles), on the mesh
of 7 cm.
"""

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "common"))
import geometry
import opensn_output as output
import hull_pictures
from hull_pictures import BLUE, DARK, GRAY, ORANGE


def hull():
    """Triangles of the interfaces and the pair of regions (blocks) on their two sides."""
    prefix = output.find("chamber", "7_SW")
    flux = output.Flux(prefix)
    block = {sigma_t: number for number, sigma_t in geometry.SIGMA_T.items()}
    region = np.array([block[sigma_t] for sigma_t in flux.sigma_t])
    points, faces, sides = hull_pictures.hull_faces(flux.per_cell(flux.nodes), region)
    th = output.find("chamber", "7_TH", (16, 32, 1))
    assert th is None or len(faces) == output.hull_triangles(th)  # the hull of OpenSn
    inside = sides[:, 1] > 0
    return points[faces[inside]], 10 * sides[inside, 0] + sides[inside, 1]


def layers(kind, opacity, edge=0.0, width=0.0):
    """Colors of the wall (21), of the ports in the shield (31) and in the air (41), of the outside
    of the shield (43) and of the interface of the wall and the shield (32)."""
    return [(kind == pair, color, opacity[pair], edge and edge + 0.1 * (pair in (31, 41)), width)
            for pair, color in ((21, BLUE), (31, ORANGE), (41, DARK), (43, GRAY), (32, GRAY))
            if pair in opacity]


def main():
    if output.find("chamber", "7_SW"):
        triangles, kind = hull()
        hull_pictures.draw_hull("chamber", "hull_octant", triangles,
                                layers(kind, {21: 0.30, 32: 0.12, 31: 0.60, 41: 0.75, 43: 0.16}),
                                view=(24.0, 32.0), width=5.51, shade=0.45)

        shown = kind != 32
        signs = [np.array([x, y, z]) for z in (1, -1) for y in (1, -1) for x in (1, -1)]
        hull_pictures.draw_hull("chamber", "hull_whole",
                                np.concatenate([triangles[shown] * sign for sign in signs]),
                                layers(np.tile(kind[shown], 8), {21: 0.30, 31: 0.60, 41: 0.80,
                                                                 43: 0.22}),
                                view=(24.0, 32.0), width=5.51, shade=0.45, zoom=1.45)

        # The port farthest from the three planes of the octant, up to 8 degrees from its axis;
        # the faces fade out from 5.5 degrees.
        axes, _ = geometry.ports()
        axis = axes[np.argmax(axes.min(axis=1))]
        center = triangles.mean(axis=1)
        angle = np.degrees(np.arccos(center @ axis / np.linalg.norm(center, axis=1)))
        near = shown & (angle < 8.0)
        hull_pictures.draw_hull("chamber", "hull_port", triangles[near],
                                layers(kind[near], {21: 0.42, 31: 0.65, 41: 0.80, 43: 0.16}, 0.75,
                                       0.22),
                                view=(20.0, 18.0), width=3.54, shade=0.35, dpi=300,
                                fade=np.clip((8.0 - angle[near]) / 2.5, 0.0, 1.0))
    for method, ranks in (("SW", (1,)), ("TH", (16, 32, 1)), ("TH_uncorrected", (16, 32, 1))):
        prefix = output.find("chamber", f"5_2_{method}", ranks)
        if prefix:
            hull_pictures.error_map("chamber", f"5_2_{method}", prefix, geometry.exact_flux,
                                    corrected=method == "TH")


if __name__ == "__main__":
    main()
