#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Mesh the body-centered cubic cell of a pebble lattice with Gmsh.

The cell is a cube centered at the origin. It holds one whole pebble at its center and one eighth
of a pebble at each of its eight corners, so two pebbles in total. The edge of the cube follows
from the pebble radius and the packing fraction. Lengths are in cm.

Volume tags are 1 to 8 for the corner pebbles, 9 for the center pebble, and 10 for the gap. The
faces of the cube are the physical surfaces ``xmin``, ``xmax``, ``ymin``, ``ymax``, ``zmin``, and
``zmax``.

Usage::

    python3 generate_mesh.py [--size H] [--output nine_pebbles.msh]

``--size`` is the target edge length of the tetrahedra. The default 1.0 gives the mesh used by
``nine_pebbles.py``.
"""

import argparse
import itertools
import math

import gmsh

PEBBLE_RADIUS = 3.0
PACKING_FRACTION = 0.61

CENTER_TAG = 9
GAP_TAG = 10


def cell_edge():
    """Return the edge of the cube that holds two pebbles at the packing fraction."""
    pebble_volume = 4.0 / 3.0 * math.pi * PEBBLE_RADIUS**3
    return (2.0 * pebble_volume / PACKING_FRACTION) ** (1.0 / 3.0)


def build_geometry(edge):
    """Build the cell and return the volume tags of the pebbles, corners first, and of the gap."""
    occ = gmsh.model.occ
    half = 0.5 * edge
    box = (3, occ.addBox(-half, -half, -half, edge, edge, edge))
    centers = list(itertools.product((-half, half), repeat=3)) + [(0.0, 0.0, 0.0)]
    spheres = [(3, occ.addSphere(x, y, z, PEBBLE_RADIUS)) for x, y, z in centers]

    # Keep the part of each sphere inside the cube, then cut the pebbles out of the cube. The
    # pebbles and the gap share their faces, so the mesh conforms at the pebble surfaces.
    # OpenCASCADE warns that it is unable to orient the shape, because the poles of the corner
    # spheres lie on edges of the cube. The volumes of the parts are nevertheless exact.
    pebbles, _ = occ.intersect(spheres, [box], removeTool=False)
    gap, _ = occ.cut([box], pebbles, removeTool=False)
    occ.synchronize()
    if len(pebbles) != len(centers) or len(gap) != 1:
        raise RuntimeError("Expected one volume for each pebble and one for the gap")
    return [volume for _, volume in pebbles], gap[0][1]


def tag_geometry(pebbles, gap, edge):
    """Create the physical volumes and the physical surfaces of the cube faces."""
    model = gmsh.model
    for tag, volume in enumerate(pebbles, start=1):
        name = "center_pebble" if tag == CENTER_TAG else f"corner_pebble_{tag}"
        model.addPhysicalGroup(3, [volume], tag, name)
    model.addPhysicalGroup(3, [gap], GAP_TAG, "gap")

    half = 0.5 * edge
    tolerance = 1.0e-6 * edge
    faces = {}
    for dim, surface in model.getBoundary([(3, v) for v in pebbles + [gap]], oriented=False):
        center = model.occ.getCenterOfMass(dim, surface)
        for axis, coordinate in zip("xyz", center):
            if abs(abs(coordinate) - half) < tolerance:
                faces.setdefault(axis + ("min" if coordinate < 0.0 else "max"), []).append(surface)
    for tag, name in enumerate(("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"), start=101):
        model.addPhysicalGroup(2, sorted(set(faces[name])), tag, name)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--size", type=float, default=1.0, help="tetrahedron edge length in cm")
    parser.add_argument("--output", default="nine_pebbles.msh")
    args = parser.parse_args()

    gmsh.initialize()
    gmsh.option.setNumber("General.Verbosity", 2)
    gmsh.option.setNumber("Mesh.MeshSizeMin", args.size)
    gmsh.option.setNumber("Mesh.MeshSizeMax", args.size)
    gmsh.model.add("nine_pebbles")
    edge = cell_edge()
    pebbles, gap = build_geometry(edge)
    tag_geometry(pebbles, gap, edge)
    gmsh.model.mesh.generate(3)
    gmsh.write(args.output)

    num_cells = sum(len(tags) for tags in gmsh.model.mesh.getElements(3)[1])
    print(f"Wrote {args.output}: cell edge {edge:.6f} cm, {num_cells} tetrahedra")
    gmsh.finalize()


if __name__ == "__main__":
    main()
