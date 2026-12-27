#!/usr/bin/env python3
"""Writes a triangular mesh of the square [0, 1]^2 with edges of about 1 / N.

usage: make_square_mesh.py N OUTPUT.obj

cube.py extrudes it into prisms. Needs the gmsh Python module.
"""

import sys

import gmsh


def main():
    n, out = int(sys.argv[1]), sys.argv[2]
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.occ.addRectangle(0.0, 0.0, 0.0, 1.0, 1.0)
    gmsh.model.occ.synchronize()
    gmsh.option.setNumber("Mesh.MeshSizeMin", 1.0 / n)
    gmsh.option.setNumber("Mesh.MeshSizeMax", 1.0 / n)
    gmsh.model.mesh.generate(2)
    tags, coordinates, _ = gmsh.model.mesh.getNodes()
    _, triangles = gmsh.model.mesh.getElementsByType(2)
    gmsh.finalize()

    number = {int(tag): i + 1 for i, tag in enumerate(tags)}
    with open(out, "w") as file:
        file.write("o square\n")
        for x, y, _ in coordinates.reshape(-1, 3).tolist():
            file.write(f"v {x!r} {y!r} 0.0\n")
        file.write("vn 0.0 0.0 1.0\n")
        for a, b, c in triangles.reshape(-1, 3).tolist():
            file.write(f"f {number[a]}//1 {number[b]}//1 {number[c]}//1\n")
    print(f"{len(triangles) // 3} triangles")


if __name__ == "__main__":
    main()
