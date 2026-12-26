#!/usr/bin/env python3
"""Writes an unstructured triangular mesh of the square [0, side]^2 with Gmsh.

usage: make_square_mesh.py N [--side 1.0] [--out FILE]

The triangles have edges of about side / N. OpenSn extrudes the mesh into prisms
(inputs/homogeneous_cube.py, mesh_kind "prism"). Needs the gmsh Python module.
"""

import argparse
import os

import gmsh

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("n", type=int)
    parser.add_argument("--side", type=float, default=1.0)
    parser.add_argument("--out")
    args = parser.parse_args()
    out = args.out or os.path.join(REPO, "meshes", f"square_n{args.n}.obj")
    os.makedirs(os.path.dirname(out), exist_ok=True)

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("square")
    gmsh.model.occ.addRectangle(0.0, 0.0, 0.0, args.side, args.side)
    gmsh.model.occ.synchronize()
    size = args.side / args.n
    gmsh.option.setNumber("Mesh.MeshSizeMin", size)
    gmsh.option.setNumber("Mesh.MeshSizeMax", size)
    gmsh.model.mesh.generate(2)
    tags, coordinates, _ = gmsh.model.mesh.getNodes()
    _, triangles = gmsh.model.mesh.getElementsByType(2)
    version = gmsh.option.getString("General.Version")
    gmsh.finalize()

    # Wavefront file: the format of the two-dimensional meshes of the OpenSn test suite.
    number = {int(tag): i + 1 for i, tag in enumerate(tags)}
    coordinates = coordinates.reshape(-1, 3).tolist()
    with open(out, "w") as file:
        file.write("o square\n")
        for x, y, _ in coordinates:
            file.write(f"v {x!r} {y!r} 0.0\n")
        file.write("vn 0.0 0.0 1.0\n")
        for a, b, c in triangles.reshape(-1, 3).tolist():
            file.write(f"f {number[a]}//1 {number[b]}//1 {number[c]}//1\n")
    print(f"wrote {out}: {len(triangles) // 3} triangles, Gmsh {version}")


if __name__ == "__main__":
    main()
