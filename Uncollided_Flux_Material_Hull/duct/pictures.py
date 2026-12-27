#!/usr/bin/env python3
"""Draws the material hull of the duct on T2 (duct/figures/hull_T2.png) and writes the VTK files of
the errors on T2r for common/visit_maps.py. Needs the runs of the group accuracy."""

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "common"))
import geometry
import opensn_output as output
import hull_pictures


def main():
    prefix = output.find("duct", "T2_SW")
    if prefix:
        flux = output.Flux(prefix)
        points, faces, sides = hull_pictures.hull_faces(flux.per_cell(flux.nodes),
                                                        geometry.regions(flux.centroids()))
        th = output.find("duct", "T2_TH", (16, 1, 32))
        assert th is None or len(faces) == output.hull_triangles(th)  # the hull of OpenSn
        boundary = sides[:, 1] == -1
        source = ~boundary & (sides[:, 1] == 0)
        hull_pictures.draw_hull("duct", "hull_T2", points[faces],
                                [(boundary, hull_pictures.GRAY, 0.04, 0.30, 0.25),
                                 (~boundary & ~source, hull_pictures.ORANGE, 0.38, 0.70, 0.30),
                                 (source, hull_pictures.BLUE, 0.45, 0.80, 0.30)],
                                view=(24.0, -52.0), width=5.51)
    for method, ranks in (("SW", (1,)), ("TH_uncorrected", (16, 1, 32))):
        prefix = output.find("duct", f"T2r_{method}", ranks)
        if prefix:
            hull_pictures.error_map("duct", f"T2r_{method}", prefix, geometry.exact_flux)


if __name__ == "__main__":
    main()
